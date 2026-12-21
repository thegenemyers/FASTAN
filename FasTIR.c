/*******************************************************************************************
 *
 *  Search an assembly for Terminal Inverted Repeats
 *
 *  Inverted 8-mer pairs (an 8-mer and a later occurrence of its reverse complement) are
 *    sorted on anti-diagonal, grouped in overlapping bands of anti-diagonals and cut into
 *    local runs, so the evidence for a TIR is neither split by indels nor pooled with
 *    unrelated seeds on the same anti-diagonal.  One alignment of the forward contig against
 *    its reverse complement is launched per run.
 *
 *  Author:   Chenxi Zhou & Gene Myers
 *  Creation: May 2026
 *  Last Mod: Nov 2026
 *
 ********************************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <strings.h>
#include <ctype.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zlib.h>
#include <dirent.h>

#include "GDB.h"
#include "ANO.h"
#include "align.h"
#include "alncode.h"

#undef   PROLOG
#undef   SHOW_SEEDS
#undef   SHOW_SEARCH
#undef   SHOW_ALIGNMENTS

static char *Usage = "[-vamp] [-T(8)] [-o<target>] <source:path>[<fa_extn>|<1_extn>|.1gdb]";

static int NTHREADS;
static int VERBOSE;
static int MAKE_ALN;
static int MAKE_ANO;
static int PARSE;

  //  Block scheme: 32Kbp panels stepped by TIR_MAX, so consecutive panels
  //    overlap by 0x8000-TIR_MAX and every element up to that length lies wholly
  //    within at least one panel.  Masking stops an element being reported twice.

#define TIR_MAX         16000  //  panel step; must be less than 24K

  //  Acceptance test, applied to each alignment

#define MINARM             20   //  min average arm length of a reported TIR
#define MINGAP             50   //  min interior length between the two arms

  //  Seeding: Inverted 8-mer pairs, grouped in bands of anti-diagonals and cut
  //    into local runs

#ifndef TIR_MIN
#define TIR_MIN            58   //  min distance between the starts of paired 8-mers (MINGAP+8)
#endif
#ifndef MIN_COVER
#define MIN_COVER          12   //  min # of bases covered by the seeds of a run
#endif
#ifndef BAND_SHIFT
#define BAND_SHIFT          3   //  bands of 8 anti-diagonals, windows of 2 bands
#endif
#ifndef MIN_SEEDS
#define MIN_SEEDS           7   //  min # of seeds in a run
#endif
#ifndef RUN_GAP
#define RUN_GAP            20   //  max distance between consecutive seeds of a run
#endif

#define NBAND   (0x10000 >> BAND_SHIFT)
#define MAX_KMER_OCC      100   //  skip over-represented k-mers
#define INDEL_TOL           4   //  extra band half-width around the run's diagonals

#define TSPACE     100
#define VERSION  "0.9"

static char dna[4] = { 'a', 'c', 'g', 't' };

static void Print_Seq(uint8 *seq, int len)
{ int j;

  for (j = 0; j < len; j++)
    printf("%c",dna[seq[j]]);
}

static char *emer(int x, int unit)
{ static char mer[9];
  int i;

  mer[unit] = '\0';
  for (i = unit-1; i >= 0; i--)
    { mer[i] = dna[x&0x3];
      x >>= 2;
    }
  return (mer);
}

/*******************************************************************************************
 *
 *  INVERTED HITS DETECTOR
 *
 ********************************************************************************************/

typedef struct
  { uint16  anti;     //  anti-diagonal i+x of an inverted 8-mer pair at panel positions i < x
    uint16  ibeg;     //  i
  } Seed;

typedef struct
  { int     cover;    //  # of bases of [ibeg,iend+8) covered by the run's seeds
    uint16  ibeg;     //  first and last seed position
    uint16  iend;
    uint16  amin;     //  range and mean of the seeds' anti-diagonals
    uint16  amax;
    uint16  amean;
    uint16  afirst;   //  anti-diagonal of the first seed
  } Run;

static int RSORT(const void *l, const void *r)
{ Run *x = (Run *) l;
  Run *y = (Run *) r;

  return (y->cover - x->cover);
}

  //  Thread bundle

typedef struct
   { int         tid;
     OneFile    *ofile;
     GDB        _gdb, *gdb;

     Work_Data  *work;     //  alignment machinery
     Align_Spec *spec;
     Overlap     _over, *over;
     Alignment   _align, *align;

     uint8      *forseq;   //  contig
     uint8      *revseq;   //  reverse complement of contig
     int         clen;     //  contig length

     void       *block;    //  memory block for k-mer index (448KB used of 512KB)
     void       *seeds;    //  memory block for seeds (dynamically grown)
     int64       ssize;    //  size of seeds block in # seeds

     int         tmax;     //  i64 trace vector for 1-file
     int64      *trace;

     OneFile    *mfile;    //  .1ano output
     int         mscf;
     int64       moff;

     Run        *runs;     //  runs of a panel (dynamically grown)
     int64       rmax;

     int64       nhits;    //  # of TIRs found by this thread
   } S_Bundle;

  //  comph/compl map the high/low byte of an 8-mer to the reverse complement of that
  //    4-mer, shifted into the opposite byte (set up in main)

static uint16 comph[256];
static uint16 compl[256];

  //  Mask [beg,end) of the forward contig with 4's, and the corresponding interval of the
  //    reverse complement, so that forward and reverse stay consistent for later panels.

static void mask_interval(S_Bundle *bundle, int beg, int end)
{ uint8 *forseq = bundle->forseq;
  uint8 *revseq = bundle->revseq;
  int    clen   = bundle->clen;
  int    x;

  for (x = beg; x < end; x++)
    forseq[x] = 4;
  for (x = clen-end; x < clen-beg; x++)
    revseq[x] = 4;
}

  //  Align with a temporary 4 at forward position cpos (the centre of the putative TIR) and at
  //    its image in the reverse complement.  Both mirror copies of a TIR lie on the same
  //    diagonal of forward vs. reverse complement, and when the interior is short the aligner
  //    otherwise bridges it and returns one self-overlapping palindromic alignment.  A 4 is a
  //    hard boundary for the alignment waves, so this confines the alignment to one arm pair.

static void align_tir(S_Bundle *bundle, int cpos, int low, int hgh, int anti, int wide)
{ uint8 *f = bundle->forseq + cpos;
  uint8 *r = bundle->revseq + (bundle->clen-1-cpos);
  uint8  fs = *f, rs = *r;

  *f = *r = 4;
  Local_Alignment(bundle->align,bundle->work,bundle->spec,low,hgh,anti,wide,wide);
  *f = fs;
  *r = rs;
}

  //  Process the panel [off,off+len) of the contig.
  //    Every 8-mer at panel position i is paired with each occurrence x >= i+TIR_MIN of its
  //    reverse complement in the forward panel.  The two arms of a TIR lie on (nearly) constant
  //    anti-diagonal i+x, so seeds are sorted into bands of 2^BAND_SHIFT anti-diagonals.  Each
  //    window of two adjacent bands is merged in i order and cut into runs wherever consecutive
  //    seeds are more than RUN_GAP apart.  Runs with >= MIN_SEEDS seeds covering >= MIN_COVER
  //    bases are tried in order of decreasing coverage, one alignment per run started from its
  //    first seed.  Alignments are computed in whole-contig coordinates (A = forward contig,
  //    B = its reverse complement).

static void spectrum_block(S_Bundle *bundle, int off, int len)
{ Alignment  *align = bundle->align;
  Overlap    *over  = bundle->over;
  Align_Spec *spec  = bundle->spec;
  Work_Data  *work  = bundle->work;
  OneFile    *ofile = bundle->ofile;
  OneFile    *mfile = bundle->mfile;
  int         mscf  = bundle->mscf;
  int64       moff  = bundle->moff;
  int64      *t64   = bundle->trace;
  int         tmax  = bundle->tmax;
  int         clen  = bundle->clen;

  uint8      *aseq  = bundle->forseq + off;

  int         i, p, x, c, f, t, nv, b, e;
  uint16      kmer, hmer;
  int        *antis;  // 0x10000
  uint16     *index;  // 0x08000
  uint16     *count;  // 0x10001
  Seed       *post, *hits;
  int         npairs, nidx;

  (void) spec;
  (void) work;

  if (len < 16) return;

  antis = (int *) bundle->block;
  index = (uint16 *) (antis + 0x10000);
  count = index + 0x08000;
  post  = (Seed *) bundle->seeds;

#ifdef PROLOG
  printf("\nPANEL %d-%d\n",off,off+len);
  fflush(stdout);
#endif

  //  Scan the valid 8-mers of SEQ (those not containing a masked base); i = start of 8-mer

#define SCAN_KMERS(SEQ,BODY)              \
  { kmer = 0;                             \
    nv   = 0;                             \
    for (t = 0; t < len; t++)             \
      { c = SEQ[t];                       \
        if (c >= 4)                       \
          { nv = 0; continue; }           \
        kmer = (uint16) ((kmer << 2) | c);\
        if (++nv < 8) continue;           \
        i = t-7;                          \
        BODY                              \
      }                                   \
  }

  for (i = 0; i <= 0x10000; i++)   //  Init counters
    count[i] = 0;
  for (i = 0; i < 0x10000; i++)
    antis[i] = 0;

  SCAN_KMERS(aseq, { count[kmer] += 1; })       //  count # of each 8-mer

  p = 0;                                        //  turn counts into ptrs
  for (i = 0; i < 0x10000; i++)
    { x = count[i];
      count[i] = p;
      p += x;
    }
  nidx = p;

  SCAN_KMERS(aseq, { index[count[kmer]++] = i; })     //  positions sorted by 8-mer

  for (i = 0xffff; i > 0; i--)      //  reset ptrs: bucket k is index[count[k],count[k+1])
    count[i] = count[i-1];
  count[0] = 0;
  count[0x10000] = nidx;

  npairs = 0;                       //  collect inverted pairs at least TIR_MIN apart
  SCAN_KMERS(aseq,
    { hmer = comph[kmer&0xff] | compl[kmer>>8];
      b = count[hmer];
      e = count[hmer+1];
      if (e - b > MAX_KMER_OCC)
        continue;
      for (f = e-1; f >= b; f--)
        { x = index[f];
          if (x < i+TIR_MIN)
            break;
          if (npairs >= bundle->ssize)
            { int64 ssnew = (int64) (1.2*npairs) + 0x8000;
              bundle->seeds = realloc(bundle->seeds,ssnew*2*sizeof(Seed));
              if (bundle->seeds == NULL)
                { fprintf(stderr,"%s: Not enough memory\n",Prog_Name);
                  exit (1);
                }
              bundle->ssize = ssnew;
              post = (Seed *) bundle->seeds;
            }
          post[npairs].ibeg = i;
          post[npairs].anti = i+x;
          npairs += 1;
        }
    })

#undef SCAN_KMERS

  if (npairs == 0) return;


  //  Counting sort of the seeds on band = anti >> BAND_SHIFT.  post is in ibeg order, so the
  //    seeds of band k, hits[antis[k],antis[k+1]), are in ibeg order too.

  for (i = 0; i <= NBAND; i++)
    antis[i] = 0;
  for (i = 0; i < npairs; i++)
    antis[(post[i].anti >> BAND_SHIFT) + 1] += 1;
  for (i = 1; i <= NBAND; i++)
    antis[i] += antis[i-1];

  hits = post + npairs;
  { int *fill = antis + (NBAND+1);   //  fill ptrs (antis has 0x10000 ints, NBAND << 0x8000)

    for (i = 0; i < NBAND; i++)
      fill[i] = antis[i];
    for (i = 0; i < npairs; i++)
      { x = post[i].anti >> BAND_SHIFT;
        hits[fill[x]++] = post[i];
      }
  }

#ifdef SHOW_SEEDS
  for (i = 0; i < npairs; i++)
    printf("   %5d : %5d\n",hits[i].anti,hits[i].ibeg);
  fflush(stdout);
#endif

  //  Window w = bands w and w+1 (2^(BAND_SHIFT+1) anti-diagonals), so a TIR whose seeds
  //    drift across a band boundary is still seen whole in one window.  The seeds of a window
  //    are merged in ibeg order and cut into runs wherever consecutive seeds are more than
  //    RUN_GAP apart.  A run is kept if it covers >= MIN_COVER bases and has a seed in band w
  //    (a run wholly in band w+1 is found again in window w+1).

  { int    nrun;
    Run   *runs = bundle->runs;
    int    w, b0, e0, b1, e1, q;
    int    rbeg, rend, rcov, rmin, rmax, rlow, rn, last, rfst;
    int64  rsum;
    Seed  *sd;
    int    low, hgh, anti, wide, imid, amid;
    int    abpos, aepos, bbpos, bepos;
    Path  *path;

    nrun = 0;

#define CLOSE_RUN                                                           \
    { if (rn >= MIN_SEEDS && rlow && rcov >= MIN_COVER)                     \
        { if (nrun >= bundle->rmax)                                         \
            { bundle->rmax = (int64) (1.2*nrun) + 0x1000;                   \
              runs = bundle->runs = realloc(runs,bundle->rmax*sizeof(Run)); \
              if (runs == NULL)                                             \
                { fprintf(stderr,"%s: Not enough memory\n",Prog_Name);      \
                  exit (1);                                                 \
                }                                                           \
            }                                                               \
          runs[nrun].cover = rcov;                                          \
          runs[nrun].ibeg  = rbeg;                                          \
          runs[nrun].iend  = rend;                                          \
          runs[nrun].amin  = rmin;                                          \
          runs[nrun].amax  = rmax;                                          \
          runs[nrun].amean = (int) ((rsum + rn/2) / rn);                    \
          runs[nrun].afirst = rfst;                                         \
          nrun += 1;                                                        \
        }                                                                   \
      rn = 0;                                                               \
    }

    for (w = 0; w < NBAND; w++)
      { b0 = antis[w];
        e0 = antis[w+1];
        if (b0 == e0)
          continue;
        if (w+1 < NBAND)
          { b1 = antis[w+1];
            e1 = antis[w+2];
          }
        else
          b1 = e1 = 0;

        rn = 0;
        rbeg = rend = rcov = rmin = rmax = rlow = rfst = 0;
        rsum = 0;
        last = -0x10000;
        while (b0 < e0 || b1 < e1)                     //  merge the two bands on ibeg
          { if (b1 >= e1 || (b0 < e0 && hits[b0].ibeg <= hits[b1].ibeg))
              { sd = hits + (b0++);
                q  = 1;
              }
            else
              { sd = hits + (b1++);
                q  = 0;
              }
            i = sd->ibeg;
            if (rn > 0 && i - last > RUN_GAP)
              CLOSE_RUN
            if (rn == 0)
              { rbeg = i;
                rcov = 0;
                rmin = rmax = rfst = sd->anti;
                rsum = 0;
                rlow = 0;
                last = i-8;
              }
            rcov += (i-last >= 8) ? 8 : i-last;
            rend  = i;
            rsum += sd->anti;
            if (sd->anti < rmin) rmin = sd->anti;
            if (sd->anti > rmax) rmax = sd->anti;
            rlow |= q;
            rn   += 1;
            last  = i;
          }
        CLOSE_RUN
      }

#undef CLOSE_RUN

    qsort(runs,nrun,sizeof(Run),RSORT);

    //  One alignment per run, in order of decreasing coverage, from the run's first seed.
    //    (Starting mid-run fails for short arms: when both extensions from the start point
    //    are shorter than DUB_TRIM (~22bp) Local_Alignment collapses the alignment to a point.)

    for (f = 0; f < nrun; f++)
      { imid = runs[f].ibeg;
        amid = runs[f].afirst;
        x    = amid - imid;
        if (x < imid + 8 || x >= len)
          continue;
        if (aseq[imid] >= 4 || aseq[x] >= 4)
          continue;                                //  masked by an earlier TIR

        //  Seed at the first seed's diagonal, with the band widened by the spread of the
        //    run's diagonals.  (Passing the spread as a diagonal range [low,hgh] to
        //    Local_Alignment instead hangs on some inputs.)

        low  = 2*off + amid + 8 - clen;            //  diag = (off+i) - (clen-8-(off+x))
        hgh  = low;
        anti = (clen - 8) + imid - x;
        wide = (int) ((runs[f].iend - runs[f].ibeg)*0.2) + INDEL_TOL
             + (runs[f].amax - runs[f].amin);

#ifdef SHOW_SEARCH
        printf("  run: cover=%d i=[%d,%d] anti=[%d,%d] mean %d\n",runs[f].cover,
               off+runs[f].ibeg,off+runs[f].iend,runs[f].amin,runs[f].amax,amid);
        fflush(stdout);
#endif

        align_tir(bundle,off+(runs[f].amean+8)/2,low,hgh,anti,wide);

        path = align->path;

        //  TIR arms in forward contig coordinates: left = [abpos,aepos), right = [bbpos,bepos)

        abpos = path->abpos;
        aepos = path->aepos;
        bbpos = clen - path->bepos;
        bepos = clen - path->bbpos;

        if ((aepos-abpos) + (bepos-bbpos) < 2*MINARM || bbpos - aepos < MINGAP)
          continue;

        bundle->nhits += 1;

        if (MAKE_ALN)
          { if (over->path.tlen > tmax)
              { tmax = bundle->tmax = (int) (1.2*over->path.tlen) + 1000;
                t64  = bundle->trace = (int64 *) realloc(t64,sizeof(int64)*tmax);
                if (t64 == NULL)
                  { fprintf(stderr,"%s: Out of memory growing trace buffer\n",Prog_Name);
                    exit (1);
                  }
              }
            Write_Aln_Overlap(ofile,over);
            Compress_TraceTo8(over,0);
            Write_Aln_Trace(ofile,over->path.trace,over->path.tlen,t64,0);
          }

        if (MAKE_ANO)
          { char  mstring[40];
            int   mlen;
            int64 plist[2];

            oneInt(mfile,0) = mscf;            //  whole element, scaffold coordinates
            oneInt(mfile,1) = abpos + moff;
            oneInt(mfile,2) = bepos + moff;
            oneWriteLine(mfile,'M',0,NULL);
            mlen = sprintf(mstring,"%d:%d",aepos-abpos,bepos-bbpos);   //  arm lengths
            oneWriteLine(mfile,'L',mlen,mstring);
            oneInt(mfile,0) = (100.*path->diffs) / (aepos-abpos);
            oneWriteLine(mfile,'X',0,NULL);
            if (PARSE)                         //  arm boundaries, relative to element start
              { plist[0] = aepos - abpos;
                plist[1] = bbpos - abpos;
                oneWriteLine(mfile,'P',2,plist);
              }
          }

#ifdef SHOW_ALIGNMENTS
        printf("\nTIR: diag=[%d,%d] anti=%d wide=%d\n",low,hgh,anti,wide);
        printf("  left  arm: [%d..%d)\n",abpos,aepos);
        printf("  right arm: [%d..%d)\n",bbpos,bepos);
        if (MAKE_ALN)
          Decompress_TraceTo16(over);
        Compute_Trace_PTS(align,work,TSPACE,GREEDIEST,-1,-2);
        Print_Reference(stdout,align,work,8,100,10,0,10,0);
        fflush(stdout);
#endif

        mask_interval(bundle,abpos,aepos);
        mask_interval(bundle,bbpos,bepos);
      }
  }
}


/*******************************************************************************************
 *
 *  THREADS: ONE PER CONTIG
 *
 ********************************************************************************************/

static pthread_mutex_t TMUTEX;
static pthread_cond_t  TCOND;

//  Tstack[0..Tavail-1] is a stack of available threads at any moment.
//  It is always manipulated inside the mutex TMUTEX

static int *Tstack;
static int  Tavail;

//  Thread to process a contig of a GDB.  Set up the forward and reverse complement of the
//    contig as the A- and B-sequences of the alignment, then process the contig in 32Kbp
//    panels stepped by TIR_MAX.

static void *compress_thread(void *args)
{ S_Bundle *bundle = (S_Bundle *) args;
  uint8    *forseq = bundle->forseq;
  uint8    *revseq = bundle->revseq;
  GDB      *gdb    = bundle->gdb;
  int       ctg, clen;
  int       p, q;

  ctg = bundle->over->aread;

  clen = gdb->contigs[ctg].clen;

  if (clen < 8)                  //  Too short to hold an 8-mer: nothing to scan
    goto release;
  Get_Contig(gdb,ctg,NUMERIC,(char *) forseq);

  q = clen-1;
  for (p = 0; p < clen; p++)
    revseq[p] = 3-forseq[q--];
  forseq[-1] = forseq[clen] = 4;
  revseq[-1] = revseq[clen] = 4;

#ifdef PROLOG
  printf("CONTIG %d\n",ctg+1);
#endif

  bundle->clen = clen;
  bundle->align->aseq = (char *) forseq;
  bundle->align->bseq = (char *) revseq;
  bundle->align->alen = bundle->align->blen = clen;
  bundle->over->bread = ctg;

  bundle->mscf = gdb->contigs[ctg].scaf;
  bundle->moff = gdb->contigs[ctg].sbeg;

  if (clen <= 0x8000)
    spectrum_block(bundle,0,clen);
  else
    for (p = 0; p < clen; p += TIR_MAX)
      { if (p+0x8000 >= clen)
          { spectrum_block(bundle,p,clen-p);
            break;
          }
        else
          spectrum_block(bundle,p,0x8000);
      }

release:
  pthread_mutex_lock(&TMUTEX);   //  Put this thread back on the avail stack
    Tstack[Tavail++] = bundle->tid;
  pthread_mutex_unlock(&TMUTEX);

  pthread_cond_signal(&TCOND);   //  Signal a thread is available

  return (NULL);
}


/*******************************************************************************************
 *
 *  MAIN
 *
 ********************************************************************************************/

int main(int argc, char *argv[])
{ FILE     **units;
  char      *spath;
  GDB       _gdb, *gdb = &_gdb;
  char      *TRGT_PATH;
  OneFile   *Ofile = NULL;
  OneFile   *Mfile = NULL;
  OneSchema *anoSchema = NULL;

  (void) Print_Seq;
  (void) emer;

  //   Process command line

  { int   i, j, k;
    int   flags[128];
    char *eptr;

    ARG_INIT("FasTIR")

    NTHREADS  = 8;
    TRGT_PATH = NULL;

    j = 1;
    for (i = 1; i < argc; i++)
      if (argv[i][0] == '-')
        switch (argv[i][1])
        { default:
            ARG_FLAGS("vamp")
            break;
          case 'o':
            TRGT_PATH = argv[i]+2;
            break;
          case 'T':
            ARG_NON_NEGATIVE(NTHREADS,"number of threads to use");
            break;
        }
      else
        argv[j++] = argv[i];
    argc = j;

    VERBOSE  = flags['v'];
    MAKE_ALN = flags['a'];
    MAKE_ANO = flags['m'];
    PARSE    = flags['p'];

    if (argc != 2)
      { fprintf(stderr,"Usage: %s %s\n",Prog_Name,Usage);
        fprintf(stderr,"\n");
        fprintf(stderr,"           <fa_extn> = (.fa|.fna|.fasta)[.gz]\n");
        fprintf(stderr,"           <1_extn>  = any valid 1-code sequence file type\n");
        fprintf(stderr,"\n");
        fprintf(stderr,"      -v: Verbose mode, output statistics as proceed.\n");
        fprintf(stderr,"      -a: Make a .1aln of all the hits found.\n");
        fprintf(stderr,"      -m: Make a .1ano mask of the hits found.\n");
        fprintf(stderr,"      -p: Add the arm boundaries of each hit as a P-line.\n");
        fprintf(stderr,"\n");
        fprintf(stderr,"      -o: Root path of .1aln/.1ano file (default root path of input).\n");
        fprintf(stderr,"      -T: Number of threads to use.\n");
        exit (1);
      }

    if (NTHREADS < 1)
      NTHREADS = 1;
    if (! (MAKE_ALN || MAKE_ANO))
      { fprintf(stderr,"%s: Must set at least one of -a or -m options\n",Prog_Name);
        exit (1);
      }
    if (PARSE && !MAKE_ANO)
      { fprintf(stderr,"%s: Must set -m if -p is set\n",Prog_Name);
        exit (1);
      }
  }

  //  Get GDB or make a temporary if a fasta

  { char *cpath, *APATH, *AROOT;
    int   ftype;

    ftype = Get_GDB_Paths(argv[1],NULL,&spath,&cpath,0);

    free(cpath);

    if (MAKE_ANO && ftype != IS_GDB)
      { fprintf(stderr,"%s: The source must be a GDB when masking (-m) is on\n",Prog_Name);
        exit (1);
      }

    units = Get_GDB(gdb,spath,".",NTHREADS,NULL);

    //  Get target root path (strip a .1aln or .1ano suffix if given)

    if (TRGT_PATH == NULL)
      { AROOT = strdup(Catenate(Root(spath,NULL),".tir","",""));
        APATH = PathTo(spath);
      }
    else
      { int tlen = strlen(TRGT_PATH);

        if (tlen > 5 && strcasecmp(TRGT_PATH+(tlen-5),".1ano") == 0)
          AROOT = Root(TRGT_PATH,".1ano");
        else
          AROOT = Root(TRGT_PATH,".1aln");
        APATH = PathTo(TRGT_PATH);
      }

    cpath = getcwd(NULL,0);

    //  Open output files

    if (MAKE_ALN)
      { Ofile = open_Aln_Write(Catenate(APATH,"/",AROOT,".1aln"),NTHREADS,Prog_Name,VERSION,
                               Command_Line,TSPACE,spath,NULL,cpath);
        Write_Skeleton(Ofile,gdb);
      }

    if (MAKE_ANO)
      { anoSchema = make_ANO_Schema();
        Mfile = oneFileOpenWriteNew(Catenate(APATH,"/",AROOT,".1ano"),anoSchema,"ano",1,NTHREADS);
        oneAddProvenance(Mfile,Prog_Name,VERSION,Command_Line);
        oneAddReference(Mfile,gdb->srcpath,1);
        Write_Skeleton(Mfile,gdb);
      }

    free(cpath);
    free(AROOT);
    free(APATH);
  }

  if (VERBOSE)
    { fprintf(stderr,"\n  Database loaded, begin scan of %d contigs\n\n",gdb->ncontig);
      fflush(stderr);
    }

  StartTime();

  //  Establish reverse-complement mapping tables

  { int i, i1, i2, i3, i4;

	  i = 0;
    for (i1 = 3; i1 >= 0; i1 -= 1)
     for (i2 = 12; i2 >= 0; i2 -= 4)
      for (i3 = 48; i3 >= 0; i3 -= 16)
       for (i4 = 192; i4 >= 0; i4 -= 64)
         { compl[i] =  i4 | i3 | i2 | i1;
           comph[i] = (compl[i] << 8);
           i += 1;
         }
  }

  { int       i, tid;
    int       done, launch;
    int64     nhits;
    pthread_t threads[NTHREADS];
    S_Bundle  parm[NTHREADS];
    int       tstack[NTHREADS];

    for (i = 0; i < NTHREADS; i++)
      { parm[i].tid   = i;
        parm[i].ofile = MAKE_ALN ? Ofile + i : NULL;
        parm[i].mfile = MAKE_ANO ? Mfile + i : NULL;
        parm[i].gdb   = &parm[i]._gdb;
        parm[i]._gdb  = _gdb;
        parm[i]._gdb.seqs = units[i];
        parm[i].work  = New_Work_Data();
        if (i == 0)
          parm[i].spec = New_Align_Spec(.7,TSPACE,gdb->freq,0);
        else
          parm[i].spec = parm[i-1].spec;
        parm[i].over  = &parm[i]._over;
        parm[i].align = &parm[i]._align;
        parm[i].align->path  = &(parm[i]._over.path);
        parm[i].align->flags = COMP_FLAG;      //  bseq is the reverse complement
        parm[i].over->flags  = COMP_FLAG;
        parm[i].tmax   = 10000;
        parm[i].trace  = malloc(sizeof(int64)*10000);
        parm[i].nhits  = 0;

        parm[i].block  = malloc(8*0x10000);    //  512KB (448KB+2 used)
        parm[i].ssize  = 0x10000;              //  initial # of seeds
        parm[i].seeds  = malloc(2*sizeof(Seed)*0x10000);
        parm[i].rmax   = 0x4000;
        parm[i].runs   = malloc(sizeof(Run)*0x4000);

        parm[i].forseq = ((uint8 *) malloc(gdb->maxctg + 4)) + 1;
        parm[i].revseq = ((uint8 *) malloc(gdb->maxctg + 4)) + 1;

        if (parm[i].block == NULL || parm[i].seeds == NULL || parm[i].runs == NULL || parm[i].trace == NULL
                 || parm[i].forseq == (uint8 *) 1 || parm[i].revseq == (uint8 *) 1)
          { fprintf(stderr,"%s: Not enough memory\n",Prog_Name);
            exit (1);
          }
      }

    Tstack = tstack;
    for (i = 0; i < NTHREADS; i++)
      Tstack[i] = i;
    Tavail = NTHREADS;

    pthread_mutex_init(&TMUTEX,NULL);
    pthread_cond_init(&TCOND,NULL);

    done   = -NTHREADS;
    launch = 0;
    for (i = 0; i < gdb->ncontig; i++)
      { pthread_mutex_lock(&TMUTEX);

        if (Tavail <= 0)                       //  all threads are busy, wait
          pthread_cond_wait(&TCOND,&TMUTEX);

        tid = Tstack[--Tavail];                //  thread tid is available

        pthread_mutex_unlock(&TMUTEX);

        done   += 1;
        launch += 1;

        // Launching job for contig i on thread tid

        parm[tid].over->aread = i;

        if (VERBOSE)
          { if (done >= 0)
              fprintf(stderr,"\r  Launched %3d  Finished %3d",launch,done);
            else
              fprintf(stderr,"\r  Launched %3d  Finished   0",launch);
            fflush(stderr);
          }

        pthread_create(threads+tid,NULL,compress_thread,parm+tid);
        pthread_detach(threads[tid]);
      }

    pthread_mutex_lock(&TMUTEX);   //  Wait for all the jobs to complete
    while (Tavail < NTHREADS)
      { pthread_cond_wait(&TCOND,&TMUTEX);
        done += 1;
        if (VERBOSE)
          { fprintf(stderr,"\r  Launched %3d  Finished %3d",gdb->ncontig,done);
            fflush(stderr);
          }
      }
    pthread_mutex_unlock(&TMUTEX);

    nhits = 0;
    for (i = 0; i < NTHREADS; i++)
      nhits += parm[i].nhits;

    if (VERBOSE)
      { fprintf(stderr,"\n\n  Found %lld TIRs\n\n",nhits);
        fflush(stderr);
      }

    for (i = 0; i < NTHREADS; i++)
      { free(parm[i].revseq-1);
        free(parm[i].forseq-1);
        free(parm[i].seeds);
        free(parm[i].runs);
        free(parm[i].block);
        free(parm[i].trace);
        if (i == 0)
          Free_Align_Spec(parm[i].spec);
        else
          fclose(units[i]);
        Free_Work_Data(parm[i].work);
      }

    if (MAKE_ANO)
      { oneFileClose(Mfile);
        oneSchemaDestroy(anoSchema);
      }
    if (MAKE_ALN)
      oneFileClose(Ofile);

    if (NTHREADS > 1)
      free(units);
    Close_GDB(gdb);

    if (VERBOSE)
      { TimeTo(stderr,0,1);
        TimeTo(stderr,1,0);
      }

    free(spath);

    Catenate(NULL,NULL,NULL,NULL);
    Numbered_Suffix(NULL,0,NULL);
    free(Prog_Name);

    exit (0);
  }
}
