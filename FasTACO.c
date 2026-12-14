/*******************************************************************************************
 *
 *  FasTACO: Tandem compression and decompression.
 *
 *  Compression (default): iteratively collapse satellitic repeats of an assembly, using
 *    the same diagonal-hits detector as FasTAN, and record every collapse in a .1taco file
 *    from which the original assembly can be rebuilt exactly.
 *
 *  Decompression (-d[<level>]): read a .1taco file and output the assembly as it was after
 *    <level> iterations (0 = the original), as FASTA (default), N-filled FASTA (-n), or
 *    BED of the retained (-b) or removed (-m) intervals.
 *
 *  Author:   Chenxi Zhou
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
#include "align.h"
#include "TACO.h"

#undef   PROLOG
#undef   SORT1
#undef   SORT2
#undef   SHOW_SEEDS
#undef   SHOW_SEARCH
#undef   SHOW_ALIGNMENTS

#define DIAG_MAX        30000
#define DIAG_MIN            2
#define BLOCK_OVERLAP  0x6000
#define DIRTY_HALF     0x4000   //  a block within +/- this of a collapse point is rescanned

#define TSPACE     100
#define VERSION  "0.9"
#define FASTA_WRAP  60

static char *Usage[] =
  { "[-v] [-T(8)] [-z[<iter>]] [-o<target>] <source:path>[<fa_extn>|<1_extn>|.1gdb]",
    "[-v] -d[<level>] [-b|-m|-n] [-o<file>] <source:path>[.1taco]",
    "[-v] -s [-o<file>] <source:path>[.1taco]"
  };

static int NTHREADS;
static int VERBOSE;
static int MAX_ITER;   //  compression stops after this many iterations (0 = until converged)


/*******************************************************************************************
 *
 *  DIAGONAL HITS DETECTOR
 *
 ********************************************************************************************/

  //  A collapse found by the detector, in the coordinates of the current (partially
  //    compressed) contig: [beg,end) is the array, the first unit bases of which are kept.

typedef struct
  { int64 beg;
    int64 end;
    int64 unit;
  } Hit;

  //  Thread bundle

typedef struct
   { int         tid;
     GDB        _gdb, *gdb;

     Work_Data  *work;     //  alignment machinery
     Align_Spec *spec;
     Overlap     _over, *over;
     Alignment   _align, *align;

     uint8      *buffer;   //  current compressed contig (numeric), scanned by the detector

     void       *block;    //  memory block for diagonal analyzer

     int         tmax;     //  i64 trace vector
     int64      *trace;

     int         nhit;     //  hits of the current iteration
     int         hmax;
     Hit        *hits;

     int         kmax;     //  retained segments of the original contig (double buffered)
     TACO_SEG   *kept[2];

     int         dmax;     //  dirty windows for the next iteration
     TACO_SEG   *dirty;

     int64       ndrop;    //  # of overlapping hits discarded (diagnostic)

     TACO_CONTIG *out;     //  events for the contig being processed
   } S_Bundle;

static inline void push_hit(S_Bundle *bundle, int64 beg, int64 end, int64 unit)
{ if (bundle->nhit >= bundle->hmax)
    { bundle->hmax = 1.4*bundle->hmax + 256;
      bundle->hits = (Hit *) Realloc(bundle->hits,sizeof(Hit)*bundle->hmax,"Hit list");
    }
  bundle->hits[bundle->nhit].beg  = beg;
  bundle->hits[bundle->nhit].end  = end;
  bundle->hits[bundle->nhit].unit = unit;
  bundle->nhit += 1;
}

  //  Return average diagonal of trace points + the 2 end points

static int ave_tp_diag(Path *path)
{ int     tlen;
  uint16 *trace;
  int64   ave;
  int     ab, bb;
  int     i;

  tlen  = path->tlen-2;
  trace = path->trace;

  ab = path->abpos;
  bb = path->bbpos;
  ave = ab-bb;
  ab = (ab/TSPACE)*TSPACE;
  for (i = 1; i < tlen; i += 2)
    { ab = ab + TSPACE;
      bb = bb + trace[i];
      ave += (ab-bb); 
    }
  ave += path->aepos - path->bepos;
  return ((int) ((ave/(tlen/2+2.))+.5));
}

typedef struct
  { uint16  diag;
    uint16  ibeg;
  } Seed;

typedef struct
  { uint16 diag;
    uint16 count;
  } Chord;

static int CSORT(const void *l, const void *r)
{ Chord *x = (Chord *) l;
  Chord *y = (Chord *) r;

  return (y->count - x->count);
}

static int spectrum_block(uint8 *seq, int off, int len, S_Bundle *bundle)
{ Alignment  *align = bundle->align;
  Overlap    *over  = bundle->over;
  Align_Spec *spec  = bundle->spec;
  Work_Data  *work  = bundle->work;
  int64      *t64   = bundle->trace;
  int         tmax  = bundle->tmax;

  int     i, p, x, c;
  int     d, e, f;
  uint16  kmer;
  uint16 *index;  // 0x08000
  uint16 *count;  // 0x10000
  uint16 *diags;  // DIAG_MAX < 0x08000
  Seed   *post;   // 0x08000
  Seed   *hits;   // 0x08000
  uint8  *s7;
  int     l7;
  double  freq[4];

  if (len < 8) return 0;

  count = (uint16 *) bundle->block;
  index = count + 0x10000;
  diags = index + 0x08000; 
  post  = (Seed *) (diags +  0x08000);
  hits  = post + 0x08000;

  (void) off;

#ifdef PROLOG
  printf("\nPANEL %d-%d\n",off,off+0x8000);
  fflush(stdout);
#endif

  for (i = 0; i < 0x10000; i++)   //  Init counters
    count[i] = 0;

  s7 = seq+7;
  l7 = len-7;

  { int    fqi[4];
    uint16 u;

    for (i = 0; i < 4; i++)
      fqi[i] = 0;

    kmer = seq[0];                 //  count # of each 8-mer
    fqi[kmer] = 1;
    for (i = 1; i < 7; i++)
      { u = seq[i];
        kmer = (kmer << 2) | u;
        fqi[u] += 1;
      }
    for (i = 0; i < l7; i++)
      { u = s7[i];
        kmer = (kmer << 2) | u;
        count[kmer] += 1;
        fqi[u] += 1;
      }

    for (i = 0; i < 4; i++)
      freq[i] = (1.*fqi[i]) / len;
  }

  p = 0;                         //  turn counts into ptrs
  for (i = 0; i < 0x10000; i++)
    { x = count[i];
      count[i] = p;
      p += x;
    }

  kmer = seq[0];                 //  place positions in index in order of 8-mer
  for (i = 1; i < 7; i++)
    kmer = (kmer << 2) | seq[i];
  for (i = 0; i < l7; i++)
    { kmer = (kmer << 2) | s7[i];
      index[count[kmer]++] = i;
    }
  index[l7] = 0;

  index[0] |= 0x8000;           //  mark bucket ends and reset count
  for (i = 0; i < 0xffff; i++)
    { index[count[i]] |= 0x8000;
      count[i] = 0;
    }
  count[0xffff] = 0;

#ifdef SORT1
  for (i = 0; i < l7; i++)
    { f = index[i];
      p = index[i] & 0x7fff;
      printf("%c %5d: ",p==f?' ':'+',p);
      Print_Seq(seq+p,8);
      printf("\n");
    }
#endif

  e = index[0] & 0x7fff;
  for (i = 1; i < l7; i++)     //  count ibeg's of all same-kmer adjacent position pairs
    { f = index[i];            //    that are within diag < DIAG_MAX (8Kbp)
      if (f < 0x8000)
        { d = f-e;
          if (d < DIAG_MAX)
            count[e] += 1;
          e = f;
        }
      else
        e = f & 0x7fff;
    }

  p = 0;                          //  turn counts into ptrs
  for (i = 0; i < 0x08000; i++)
    { x = count[i];
      count[i] = p;
      p += x;
    }

  for (i = 0; i < DIAG_MAX; i++)  //  init diagonal tube counters
    diags[i] = 0;

  e = index[0] & 0x7fff;
  for (i = 1; i < l7; i++)       //   place seed pairs in post sorted on ibeg using count
    { f = index[i];              //     ptrs.  Also count diagonal tubes for next sort.
      if (f < 0x8000)
        { d = f-e;
          if (d < DIAG_MAX)
            { c = count[e]++;
              post[c].ibeg = e;
              post[c].diag = d;
              diags[d] += 1;
            }
          e = f;
        }
      else
        e = f & 0x7fff;
    }

  p = 0;                        //  turn diag counts into sort ptrs
  for (i = 0; i < DIAG_MAX; i++)
    { x = diags[i];
      diags[i] = p;
      p += x;
    }

#ifdef SORT2
  printf("Sorted on Anti\n");
  for (c = 0; c < p; c++)
    printf(" %5d %5d\n",post[c].diag,post[c].ibeg); 
#endif

  for (i = 0; i < p; i++)       //  place ibeg/diag pairs in hits in order of diag then ibeg
    { c = post[i].diag;
      hits[diags[c]++] = post[i];
    }

#ifdef SHOW_SEEDS
  p = 0;
  for (i = 1; i < DIAG_MAX; i++)
    { f = diags[i];
      if (p >= e)
        continue;
      printf("Diagonal %d : %d\n",i,f);
      for ( ; p < f; p++)
        { d = hits[p].diag;
          e = hits[p].ibeg;
          printf("   %4d : %5d  ",d,e);
          Print_Seq(seq+e,8);
          printf("\n");
        }
    }
#endif

  { int   ncnt;
    int   outhit, end, beg;
    Chord *hist = (Chord *) post;
    int   unit, wide, anti, last;
    Path *path;

    ncnt = 0;
    p = diags[DIAG_MIN-1];
    for (i = DIAG_MIN; i < DIAG_MAX; i++)
      { f = diags[i];
        if (f-p > 1 && f-p > (i>>6))
          { hist[ncnt].count = f-p;
            hist[ncnt].diag  = i;
            ncnt += 1;
          }
        p = f;
      }

    for (i = 0; i < 0x10000; i++)   //  Init counters for model subroutine
      count[i] = 0;

    qsort(hist,ncnt,sizeof(Chord),CSORT);

#ifdef SHOW_SEARCH
    printf("Histo: %d\n",ncnt);
    for (i = 0; i < ncnt && i < 100; i++)
      printf(" %4d: %5d\n",hist[i].diag,hist[i].count);
#endif

    outhit = 0;
    for (i = 0; i < ncnt; i++)
      { d = hist[i].diag;

        last = -1;
#ifdef SHOW_SEARCH
        printf(" %4d: %5d\n",d,diags[d]-diags[d-1]);
#endif
        for (x = diags[d-1]+1; x < diags[d]; x++)
          { p = hits[x].ibeg;
#ifdef SHOW_SEARCH
            printf("  p = %d (%d %d) %d\n",p,last,hits[x-1].ibeg,off);
            fflush(stdout);
#endif
            if (p < last || p - hits[x-1].ibeg > d || seq[p] >= 4 || seq[p+7] >= 4)
              continue;

            wide = .2*d;
            if (wide < 1)
              wide = 1;
            anti = 2*(off + p) + d;
            Local_Alignment(align,work,spec,d,d,anti,wide,wide);

            path = align->path;
#ifdef SHOW_SEARCH
            printf("    %d (%d)  %d-%d-%d\n",path->aepos-path->bbpos,2*d,d-wide,d,d+wide);
            printf(" Hit spans %d-%d (unit = %d)\n",path->bbpos,path->aepos,unit);
            fflush(stdout);
#endif

            end = path->aepos - off;
            beg = path->bbpos - off;

            if (beg > p || end <= p)
              continue;
            if (end > last)
              last = end;
            if (end-beg < 1.95*d)
              continue;

            //  A near tandem (a gap between the copies) cannot be collapsed: mask it exactly
            //    as FasTAN does, so that the remaining hits are the same, but record nothing

            if (path->bepos < path->abpos)
              { for (f = path->abpos-off; f < end; f++)
                  seq[f] = 4;
                for (f = beg; f < path->bepos-off; f++)
                  seq[f] = 4;
                if (path->aepos > outhit)
                  outhit = path->aepos;
                continue;
              }

            unit = ave_tp_diag(path);

            if (over->path.tlen > tmax)
              { tmax = bundle->tmax = 1.2*over->path.tlen + 1000;
                t64  = bundle->trace = realloc(t64,sizeof(int64)*tmax);
              }

#ifdef SHOW_ALIGNMENTS
#ifndef SHOW_SEARCH
            if (last < 0)
              printf(" %4d: %5d\n",d,diags[d]-diags[d-1]);
            printf("\n");
            fflush(stdout);
#endif
            printf(" Hit spans %d-%d (unit = %d)\n",path->bbpos,path->aepos,unit);
            Print_Reference(stdout,align,work,8,100,10,0,10,0);
            fflush(stdout);
#endif

            push_hit(bundle, beg+off, end+off, unit);
 
#ifdef SHOW_ALIGNMENTS
            if (path->bepos < path->abpos)
              { printf("  Near Tandem len = %d gap = %d\n",
                       path->aepos-path->bbpos,path->abpos-path->bepos);
                fflush(stdout);
              }
#endif
            for (f = beg; f < end; f++)
              seq[f] = 4;

            if (path->aepos > outhit)
              outhit = path->aepos;
          }
      }

    return (outhit);
  }
}


/*******************************************************************************************
 *
 *  THREADS: ONE PER CONTIG
 *
 ********************************************************************************************/

static pthread_mutex_t TMUTEX;
static pthread_cond_t  TCOND;

//  Tstack[0..Tavail-1] is a stack of available threads at any moment
//  It is always manipulated inside the mutex TMUTEX

static int *Tstack;
static int  Tavail;

static int HSORT(const void *l, const void *r)
{ Hit *x = (Hit *) l;
  Hit *y = (Hit *) r;

  return ((x->beg > y->beg) - (x->beg < y->beg));
}

static void grow_kept(S_Bundle *bundle, int n)
{ if (n > bundle->kmax)
    { bundle->kmax    = 1.4*n + 64;
      bundle->kept[0] = Realloc(bundle->kept[0],sizeof(TACO_SEG)*bundle->kmax,"Kept segments");
      bundle->kept[1] = Realloc(bundle->kept[1],sizeof(TACO_SEG)*bundle->kmax,"Kept segments");
    }
}

  //  Scan buffer[0,clen).  If dirty != NULL only blocks overlapping a dirty window are
  //    scanned.  Same block-advance logic as FasTAN: 32Kbp blocks overlapping by 8Kbp,
  //    except that a block begins at the end of a satellite that overran the previous one.

static void scan_contig(S_Bundle *bundle, int clen, TACO_SEG *dirty, int ndirty)
{ uint8 *buffer = bundle->buffer;
  int    p, last, ci;

  if (clen <= 0x8000)
    { spectrum_block(buffer,0,clen,bundle);
      return;
    }

  ci = 0;
  for (p = 0; p+7 < clen; p += BLOCK_OVERLAP)
    { if (dirty != NULL)
        { while (ci < ndirty && dirty[ci].end <= p)
            ci += 1;
          if (ci >= ndirty || dirty[ci].beg >= p+0x8000)
            continue;
        }
      if (p+0x8000 >= clen)
        { spectrum_block(buffer+p,p,clen-p,bundle);
          break;
        }
      last = spectrum_block(buffer+p,p,0x8000,bundle);
      if (last >= p+BLOCK_OVERLAP)
        p = last-BLOCK_OVERLAP;
    }
}

  //  Fold one iteration's hits (sorted, disjoint, current coordinates) into the contig:
  //    translate each hit's removed part [beg+unit,end) to original coordinates and append
  //    it as an event of iteration iter, remove those spans from the retained segments,
  //    and compute the dirty windows (in the next iteration's coordinates).
  //    Returns the number of dirty windows.

static int fold_iteration(S_Bundle *bundle, int iter, int *pnk)
{ TACO_CONTIG *tc   = bundle->out;
  Hit         *hits = bundle->hits;
  int          nhit = bundle->nhit;
  TACO_SEG    *K, *N;
  int          nk, nn, ki, j, e0;
  int64        pre, cum, cp;

  nk = *pnk;
  K  = bundle->kept[0];

  //  Translate: a two-pointer walk, as hit positions only increase

  if (tc->nevent + nhit > tc->emax)
    { tc->emax   = 1.4*(tc->nevent + nhit) + 64;
      tc->events = Realloc(tc->events,sizeof(TACO_EVENT)*tc->emax,"Event list");
    }
  e0  = tc->nevent;
  ki  = 0;
  pre = 0;
  for (j = 0; j < nhit; j++)
    { int64 x, ob, oe;

      x = hits[j].beg + hits[j].unit;
      while (pre + (K[ki].end-K[ki].beg) <= x)
        { pre += K[ki].end-K[ki].beg;
          ki  += 1;
        }
      ob = K[ki].beg + (x-pre);

      x = hits[j].end - 1;
      while (pre + (K[ki].end-K[ki].beg) <= x)
        { pre += K[ki].end-K[ki].beg;
          ki  += 1;
        }
      oe = K[ki].beg + (x-pre) + 1;

      tc->events[tc->nevent].beg  = ob;
      tc->events[tc->nevent].end  = oe;
      tc->events[tc->nevent].iter = iter;
      tc->events[tc->nevent].unit = hits[j].unit;
      tc->events[tc->nevent].dlen = 0;
      tc->nevent += 1;
    }

  //  Subtract the new spans from the retained segments

  grow_kept(bundle,nk+nhit+1);
  K  = bundle->kept[0];
  N  = bundle->kept[1];
  nn = 0;
  j  = e0;
  for (ki = 0; ki < nk; ki++)
    { int64 b = K[ki].beg;
      int64 e = K[ki].end;

      while (j < tc->nevent && tc->events[j].beg < e)
        { TACO_EVENT *ev = tc->events + j;

          if (ev->end <= b)
            { j += 1;
              continue;
            }
          if (ev->beg > b)
            { N[nn].beg = b;
              N[nn].end = ev->beg;
              nn += 1;
            }
          if (ev->end < e)
            { b  = ev->end;
              j += 1;
            }
          else
            { b = e;
              break;
            }
        }
      if (b < e)
        { N[nn].beg = b;
          N[nn].end = e;
          nn += 1;
        }
    }
  bundle->kept[0] = N;
  bundle->kept[1] = K;
  *pnk = nn;

  //  Dirty windows around each collapse point, in next-iteration coordinates
  //    (collapse points are increasing, so the windows come out sorted)

  if (nhit > bundle->dmax)
    { bundle->dmax  = 1.4*nhit + 16;
      bundle->dirty = Realloc(bundle->dirty,sizeof(TACO_SEG)*bundle->dmax,"Dirty windows");
    }
  nn  = 0;
  cum = 0;
  for (j = 0; j < nhit; j++)
    { cp = hits[j].beg + hits[j].unit - cum;
      if (nn > 0 && cp - DIRTY_HALF <= bundle->dirty[nn-1].end)
        bundle->dirty[nn-1].end = cp + DIRTY_HALF;
      else
        { bundle->dirty[nn].beg = cp - DIRTY_HALF;
          bundle->dirty[nn].end = cp + DIRTY_HALF;
          nn += 1;
        }
      cum += hits[j].end - hits[j].beg - hits[j].unit;
    }

  return (nn);
}

static void *compress_thread(void *args)
{ S_Bundle    *bundle = (S_Bundle *) args;
  uint8       *buffer = bundle->buffer;
  GDB         *gdb    = bundle->gdb;
  TACO_CONTIG *tc     = bundle->out;
  TACO_SEG    *K;
  int          i, j, n, nk, ndirty, iter;
  int64        clen, len;

  i = bundle->over->aread;

  Get_Contig(gdb,i,NUMERIC,(char *) buffer);
  clen = gdb->contigs[i].clen;

#ifdef PROLOG
  printf("CONTIG %d\n",i+1);
#endif

  tc->contig = i;
  tc->clen   = clen;
  tc->niter  = 0;
  tc->nevent = 0;

  if (clen < 8)                  //  Too short to hold an 8-mer: nothing to scan
    goto release;

  grow_kept(bundle,1);
  bundle->kept[0][0].beg = 0;
  bundle->kept[0][0].end = clen;
  nk     = 1;
  ndirty = 0;

  bundle->over->bread = i;

  for (iter = 1; MAX_ITER <= 0 || iter <= MAX_ITER; iter++)
    { bundle->align->aseq = bundle->align->bseq = (char *) buffer;
      bundle->align->alen = bundle->align->blen = clen;

      bundle->nhit = 0;
      if (iter == 1)
        scan_contig(bundle,clen,NULL,0);
      else
        scan_contig(bundle,clen,bundle->dirty,ndirty);
      if (bundle->nhit == 0)
        break;

      //  Hits come in diagonal-count order: sort on position, then keep a disjoint set
      //    so that every consumer of the events sees the same geometry

      qsort(bundle->hits,bundle->nhit,sizeof(Hit),HSORT);
      n = 0;
      for (j = 0; j < bundle->nhit; j++)
        { Hit *h = bundle->hits + j;

          if (h->end - h->beg - h->unit <= 0 || h->unit <= 0 || h->end > clen
                                             || (n > 0 && h->beg < bundle->hits[n-1].end))
            { bundle->ndrop += 1;
              continue;
            }
          bundle->hits[n++] = *h;
        }
      bundle->nhit = n;
      if (n == 0)
        break;

      tc->niter = iter;
      ndirty    = fold_iteration(bundle,iter,&nk);

      //  Rebuild the compressed contig: reload the original (the detector masked the hits)
      //    and compact the retained segments in place (they are sorted, so dst <= src)

      Get_Contig(gdb,i,NUMERIC,(char *) buffer);
      K   = bundle->kept[0];
      len = 0;
      for (j = 0; j < nk; j++)
        { if (K[j].beg != len)
            memmove(buffer+len,buffer+K[j].beg,K[j].end-K[j].beg);
          len += K[j].end-K[j].beg;
        }
      buffer[len] = 4;
      clen = len;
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
 *  COMPRESSION
 *
 ********************************************************************************************/

static void taco_compress(char *source, char *TRGT_PATH)
{ FILE       **units;
  char        *spath;
  GDB         _gdb, *gdb = &_gdb;
  OneFile     *Cfile;
  OneSchema   *tacoSchema;
  TACO_CONTIG *recs;
  char        *tpath;

  //  Get GDB or make a temporary if a fasta

  { char *cpath, *APATH, *AROOT;

    Get_GDB_Paths(source,NULL,&spath,&cpath,0);
    free(cpath);

    units = Get_GDB(gdb,spath,".",NTHREADS,NULL);

    if (TRGT_PATH == NULL)
      { AROOT = Root(spath,NULL);
        APATH = PathTo(spath);
      }
    else
      { AROOT = Root(TRGT_PATH,".1taco");      //  strips .1taco if present
        APATH = PathTo(TRGT_PATH);
      }
    tpath = Strdup(Catenate(APATH,"/",AROOT,".1taco"),"Allocating target path");
    free(AROOT);
    free(APATH);
  }

  if (VERBOSE)
    { fprintf(stderr,"\n  Database loaded, begin scan of %d contigs\n\n",gdb->ncontig);
      fflush(stderr);
    }

  StartTime();

  recs = (TACO_CONTIG *) Malloc(sizeof(TACO_CONTIG)*gdb->ncontig,"Allocating contig records");
  bzero(recs,sizeof(TACO_CONTIG)*gdb->ncontig);

  //  Scan all contigs in parallel, one contig per thread

  { int       i, tid;
    int       busy, launch;
    pthread_t threads[NTHREADS];
    S_Bundle  parm[NTHREADS];
    int       tstack[NTHREADS];
    int64     ndrop;

    for (i = 0; i < NTHREADS; i++)
      { bzero(parm+i,sizeof(S_Bundle));
        parm[i].tid   = i;

        parm[i].gdb  = &parm[i]._gdb;
        parm[i]._gdb = _gdb;
        parm[i]._gdb.seqs = units[i];

        parm[i].work  = New_Work_Data();
        if (i == 0)
          parm[i].spec = New_Align_Spec(.7,TSPACE,gdb->freq,0);
        else
          parm[i].spec = parm[i-1].spec;
        parm[i].over  = &parm[i]._over;
        parm[i].align = &parm[i]._align;
        parm[i].align->path  = &(parm[i]._over.path);
        parm[i].align->flags = 0;
        parm[i].over->flags  = 0;
        parm[i].block  = Malloc(9*0x10000,"Allocating detector block");
        parm[i].buffer = ((uint8 *) Malloc(gdb->maxctg + 4,"Allocating contig buffer")) + 1;
        parm[i].tmax   = 10000;
        parm[i].trace  = Malloc(sizeof(int64)*10000,"Allocating trace vector");
      }

    Tstack = tstack;
    for (i = 0; i < NTHREADS; i++)
      Tstack[i] = i;
    Tavail = NTHREADS;

    pthread_mutex_init(&TMUTEX,NULL);
    pthread_cond_init(&TCOND,NULL);

    launch = 0;
    for (i = 0; i < gdb->ncontig; i++)
      { pthread_mutex_lock(&TMUTEX);

        while (Tavail <= 0)                    //  all threads are busy, wait
          pthread_cond_wait(&TCOND,&TMUTEX);

        tid  = Tstack[--Tavail];               //  thread tid is available
        busy = NTHREADS - Tavail;

        pthread_mutex_unlock(&TMUTEX);

        launch += 1;

        parm[tid].over->aread = i;
        parm[tid].out = recs + i;

        if (VERBOSE)
          { fprintf(stderr,"\r  Launched %3d  Finished %3d",launch,launch-busy);
            fflush(stderr);
          }

        pthread_create(threads+tid,NULL,compress_thread,parm+tid);
        pthread_detach(threads[tid]);
      }

    pthread_mutex_lock(&TMUTEX);   //  Wait for all the jobs to complete
    while (Tavail < NTHREADS)
      { pthread_cond_wait(&TCOND,&TMUTEX);
        if (VERBOSE)
          { fprintf(stderr,"\r  Launched %3d  Finished %3d",gdb->ncontig,
                           gdb->ncontig-(NTHREADS-Tavail));
            fflush(stderr);
          }
      }
    pthread_mutex_unlock(&TMUTEX);

    if (VERBOSE)
      { fprintf(stderr,"\n");
        fflush(stderr);
      }

    ndrop = 0;
    for (i = 0; i < NTHREADS; i++)
      { ndrop += parm[i].ndrop;
        free(parm[i].trace);
        free(parm[i].buffer-1);
        free(parm[i].block);
        free(parm[i].hits);
        free(parm[i].kept[0]);
        free(parm[i].kept[1]);
        free(parm[i].dirty);
        if (i == 0)
          Free_Align_Spec(parm[i].spec);
        else
          fclose(units[i]);
        Free_Work_Data(parm[i].work);
      }

    if (VERBOSE && ndrop > 0)
      fprintf(stderr,"  %lld overlapping hits discarded\n",(long long) ndrop);
  }

  //  Write the .1taco file: skeleton, then one record per contig in GDB order

  { char        *cpath, *seq;
    TACO_CONTIG  w;
    int64        removed, total;
    int          c, nevents, maxiter;

    tacoSchema = make_TACO_Schema();
    Cfile = oneFileOpenWriteNew(tpath,tacoSchema,"taco",1,1);
    if (Cfile == NULL)
      { fprintf(stderr,"%s: Cannot open %s for writing\n",Prog_Name,tpath);
        exit (1);
      }
    oneAddProvenance(Cfile,Prog_Name,VERSION,Command_Line);
    oneAddReference(Cfile,spath,1);
    cpath = getcwd(NULL,0);
    if (cpath != NULL)
      oneAddReference(Cfile,cpath,2);
    free(cpath);

    Write_Skeleton(Cfile,gdb);

    seq = New_Contig_Buffer(gdb);
    Init_TACO_Contig(&w);
    removed = total = 0;
    nevents = maxiter = 0;
    for (c = 0; c < gdb->ncontig; c++)
      { Get_Contig(gdb,c,LOWER_CASE,seq);

        w.contig = c;
        w.clen   = gdb->contigs[c].clen;
        w.niter  = recs[c].niter;
        w.nevent = recs[c].nevent;
        w.emax   = recs[c].emax;
        w.events = recs[c].events;       //  borrowed; scratch buffers of w are reused

        Write_TACO_Contig(Cfile,&w,seq);

        removed += w.dtot;
        total   += w.clen;
        nevents += w.nevent;
        if (w.niter > maxiter)
          maxiter = w.niter;

        free(recs[c].events);
        w.events = NULL;
        w.emax   = 0;
      }
    Free_TACO_Contig(&w);
    free(seq-1);

    oneFileClose(Cfile);
    oneSchemaDestroy(tacoSchema);

    if (VERBOSE)
      { fprintf(stderr,"  %d collapses in at most %d iterations removed %lld of %lld bases (%.1f%%)\n",
                       nevents,maxiter,(long long) removed,(long long) total,
                       total > 0 ? (100.*removed)/total : 0.);
        fprintf(stderr,"  Wrote %s\n",tpath);
      }
  }

  free(recs);
  if (NTHREADS > 1)
    free(units);
  Close_GDB(gdb);
  free(spath);
  free(tpath);

  if (VERBOSE)
    { TimeTo(stderr,0,1);
      TimeTo(stderr,1,0);
    }
}


/*******************************************************************************************
 *
 *  DECOMPRESSION
 *
 ********************************************************************************************/

#define OUT_FASTA  0
#define OUT_NFILL  1
#define OUT_KEPT   2   //  BED of retained intervals
#define OUT_MASK   3   //  BED of removed intervals
#define OUT_SUMMARY 4  //  per-level table

static FILE *Out;

static char Upper[128];

  //  Line-wrapped FASTA writer

static int Fcol;

static void fasta_head(char *head)
{ if (*head == '>')         //  some GDBs keep the '>' of the FASTA header
    head += 1;
  fprintf(Out,">%s\n",head);
  Fcol = 0;
}

static void fasta_put(char *s, int64 n, int fill)
{ int64 k;

  while (n > 0)
    { k = FASTA_WRAP - Fcol;
      if (k > n)
        k = n;
      if (fill)
        { int64 m;
          for (m = 0; m < k; m++)
            putc('N',Out);
        }
      else
        { int64 m;
          for (m = 0; m < k; m++)
            putc(Upper[(int) s[m]],Out);
          s += k;
        }
      n    -= k;
      Fcol += k;
      if (Fcol == FASTA_WRAP)
        { putc('\n',Out);
          Fcol = 0;
        }
    }
}

static void fasta_tail()
{ if (Fcol > 0)
    putc('\n',Out);
}

static void print_name(char *head)
{ char *e;

  if (*head == '>')
    head += 1;
  for (e = head; *e != '\0' && !isspace(*e); e++)
    ;
  fwrite(head,1,e-head,Out);
}

static void taco_decompress(char *source, int level, int mode, char *opath)
{ OneSchema  *tacoSchema;
  OneFile    *of;
  GDB         _skel, *skel = &_skel;
  TACO_CONTIG tc;
  TACO_SEG   *rem;
  char       *path, *buf;
  int         s, c, nrem, k, maxiter;
  int64       nremoved, ntotal;

  { int i;
    for (i = 0; i < 128; i++)
      Upper[i] = toupper(i);
  }

  //  The source must be a .1taco file; the extension may be omitted

  { int   sl = strlen(source);
    char *slash, *dot;

    if (sl >= 6 && strcmp(source+(sl-6),".1taco") == 0)
      path = Strdup(source,"Allocating path");
    else
      { slash = rindex(source,'/');
        dot   = rindex(slash == NULL ? source : slash,'.');
        if (dot != NULL && dot != source && dot[-1] != '/' && access(source,F_OK) == 0)
          { fprintf(stderr,"%s: Decompression (-d/-s) needs a .1taco file, not %s\n",
                           Prog_Name,source);
            exit (1);
          }
        path = Strdup(Catenate(source,"","",".1taco"),"Allocating path");
      }
    if (access(path,F_OK) != 0)
      { fprintf(stderr,"%s: Cannot find .1taco file %s\n",Prog_Name,path);
        exit (1);
      }
  }

  tacoSchema = make_TACO_Schema();
  of = Open_TACO_Read(path,tacoSchema,skel);
  if (of == NULL)
    exit (1);

  //  The number of levels is only known from the file: find it when it is needed

  maxiter = -1;
  if (level < 0 || mode == OUT_SUMMARY || VERBOSE)
    { maxiter = Taco_Max_Iter(of,skel);
      if (maxiter < 0)                       //  not indexable: one sequential pass, reopen
        { oneFileClose(of);
          Close_GDB(skel);
          of = Open_TACO_Read(path,tacoSchema,skel);
          if (of == NULL)
            exit (1);
          Init_TACO_Contig(&tc);
          maxiter = 0;
          while (Read_TACO_Contig(of,skel,&tc))
            if (tc.niter > maxiter)
              maxiter = tc.niter;
          Free_TACO_Contig(&tc);
          oneFileClose(of);
          Close_GDB(skel);
          of = Open_TACO_Read(path,tacoSchema,skel);
          if (of == NULL)
            exit (1);
        }
      if (level < 0)                         //  -1 = fully compressed, -2 = one less, ...
        { level = maxiter + 1 + level;
          if (level < 0)
            level = 0;
        }
    }
  oneSchemaDestroy(tacoSchema);

  if (opath == NULL)
    Out = stdout;
  else
    { Out = fopen(opath,"w");
      if (Out == NULL)
        { fprintf(stderr,"%s: Cannot open %s for writing\n",Prog_Name,opath);
          exit (1);
        }
    }

  StartTime();

  buf = (char *) Malloc(skel->maxctg+1,"Allocating contig buffer");
  Init_TACO_Contig(&tc);
  nremoved = ntotal = 0;

  if (mode == OUT_SUMMARY)
    { int64 *ncoll, *nrmv, *nchg;
      int    t, i;

      ncoll = (int64 *) Malloc(sizeof(int64)*3*(maxiter+1),"Allocating summary");
      nrmv  = ncoll + (maxiter+1);
      nchg  = nrmv  + (maxiter+1);
      bzero(ncoll,sizeof(int64)*3*(maxiter+1));

      while (Read_TACO_Contig(of,skel,&tc))
        { int64 last = 0;

          ntotal += tc.clen;
          for (i = 0; i < tc.nevent; i++)
            ncoll[tc.events[i].iter] += 1;
          for (t = 1; t <= maxiter; t++)
            { if (t <= tc.niter)
                { nrem = Taco_Removed(&tc,t,&rem);
                  last = 0;
                  for (k = 0; k < nrem; k++)
                    last += rem[k].end - rem[k].beg;
                  nchg[t] += 1;
                }
              nrmv[t] += last;
            }
        }

      fprintf(Out,"# %s: %d scaffolds, %d contigs, %lld contig bases, %d iterations\n",
                  path,skel->nscaff,skel->ncontig,(long long) ntotal,maxiter);
      fprintf(Out,"# level  from_end  collapses  contigs_changing  bases_removed  pct_removed\n");
      fprintf(Out,"  %5d  %8d  %9d  %16d  %13d  %11.2f\n",0,-(maxiter+1),0,0,0,0.);
      for (t = 1; t <= maxiter; t++)
        fprintf(Out,"  %5d  %8d  %9lld  %16lld  %13lld  %11.2f\n",t,t-(maxiter+1),
                    (long long) ncoll[t],(long long) nchg[t],(long long) nrmv[t],
                    ntotal > 0 ? (100.*nrmv[t])/ntotal : 0.);
      free(ncoll);
    }

  else
  for (s = 0; s < skel->nscaff; s++)
    { GDB_SCAFFOLD *scf  = skel->scaffolds + s;
      char         *head = skel->headers + scf->hoff;
      int64         spos = 0;      //  end of the last scaffold interval emitted (BED modes)

      if (mode <= OUT_NFILL)
        fasta_head(head);

      for (c = scf->fctg; c < scf->ectg; c++)
        { GDB_CONTIG *ctg = skel->contigs + c;

          if (!Read_TACO_Contig(of,skel,&tc) || tc.contig != c)
            { fprintf(stderr,"%s: Missing or out-of-order record for contig %d in %s\n",
                             Prog_Name,c+1,path);
              exit (1);
            }

          nrem = Taco_Removed(&tc,level,&rem);
          for (k = 0; k < nrem; k++)
            nremoved += rem[k].end - rem[k].beg;
          ntotal += ctg->clen;

          if (mode == OUT_MASK)
            for (k = 0; k < nrem; k++)
              { print_name(head);
                fprintf(Out,"\t%lld\t%lld\n",(long long) (ctg->sbeg + rem[k].beg),
                                        (long long) (ctg->sbeg + rem[k].end));
              }

          else if (mode == OUT_KEPT)
            for (k = 0; k < nrem; k++)
              { if (ctg->sbeg + rem[k].beg > spos)
                  { print_name(head);
                    fprintf(Out,"\t%lld\t%lld\n",(long long) spos,(long long) (ctg->sbeg + rem[k].beg));
                  }
                spos = ctg->sbeg + rem[k].end;
              }

          else
            { int64 p;

              fasta_put(NULL,ctg->sbeg - spos,1);        //  gap before the contig

              if (mode == OUT_FASTA && (level < 0 || level >= tc.niter))
                fasta_put(tc.res,tc.rlen,0);             //  fully compressed: the residual
              else
                { Taco_Restore(&tc,buf);
                  p = 0;
                  for (k = 0; k < nrem; k++)
                    { fasta_put(buf+p,rem[k].beg-p,0);
                      if (mode == OUT_NFILL)
                        fasta_put(NULL,rem[k].end-rem[k].beg,1);
                      p = rem[k].end;
                    }
                  fasta_put(buf+p,ctg->clen-p,0);
                }
              spos = ctg->sbeg + ctg->clen;
            }
        }

      if (mode == OUT_KEPT)
        { if (scf->slen > spos)
            { print_name(head);
              fprintf(Out,"\t%lld\t%lld\n",(long long) spos,(long long) scf->slen);
            }
        }
      else if (mode <= OUT_NFILL)
        { fasta_put(NULL,scf->slen - spos,1);            //  trailing gap
          fasta_tail();
        }
    }

  if (mode != OUT_SUMMARY && Read_TACO_Contig(of,skel,&tc))
    { fprintf(stderr,"%s: More contig records than the skeleton has contigs in %s\n",
                     Prog_Name,path);
      exit (1);
    }

  if (VERBOSE && mode != OUT_SUMMARY)
    { fprintf(stderr,"\n  Level %d of %d: %lld of %lld contig bases removed (%.1f%%)\n",
                     level,maxiter,(long long) nremoved,(long long) ntotal,
                     ntotal > 0 ? (100.*nremoved)/ntotal : 0.);
      TimeTo(stderr,0,1);
      TimeTo(stderr,1,0);
    }

  if (Out != stdout)
    fclose(Out);
  Free_TACO_Contig(&tc);
  free(buf);
  oneFileClose(of);
  Close_GDB(skel);
  free(path);
}


/*******************************************************************************************
 *
 *  MAIN
 *
 ********************************************************************************************/

int main(int argc, char *argv[])
{ char *TRGT_PATH;
  int   DECOMP, LEVEL, MODE;

  //   Process command line

  { int   i, j, k;
    int   flags[128];
    char *eptr;

    ARG_INIT("FasTACO")

    NTHREADS  = 8;
    TRGT_PATH = NULL;
    DECOMP    = 0;
    LEVEL     = 0;
    MAX_ITER  = 0;
    { int zset = 0;

    j = 1;
    for (i = 1; i < argc; i++)
      if (argv[i][0] == '-')
        switch (argv[i][1])
        { default:
            ARG_FLAGS("vbmns")
            break;
          case 'd':
            DECOMP = 1;
            if (argv[i][2] == '\0')
              LEVEL = 0;
            else
              { LEVEL = strtol(argv[i]+2,&eptr,10);     //  negative = counted from the end
                if (*eptr != '\0')
                  { fprintf(stderr,"%s: -d '%s' argument is not an integer\n",
                                   Prog_Name,argv[i]+2);
                    exit (1);
                  }
              }
            break;
          case 'z':
            zset = 1;
            if (argv[i][2] == '\0')
              MAX_ITER = 0;
            else
              { ARG_NON_NEGATIVE(MAX_ITER,"number of iterations"); }
            break;
          case 'o':
            TRGT_PATH = argv[i]+2;
            break;
          case 'T':
            ARG_POSITIVE(NTHREADS,"number of threads to use");
            break;
        }
      else
        argv[j++] = argv[i];
    argc = j;

    VERBOSE = flags['v'];

    MODE = OUT_FASTA;
    if (flags['n'])
      MODE = OUT_NFILL;
    if (flags['b'])
      MODE = OUT_KEPT;
    if (flags['m'])
      MODE = OUT_MASK;
    if (flags['s'])
      { MODE   = OUT_SUMMARY;
        DECOMP = 1;
      }

    if (argc == 2 && DECOMP && zset)
      { fprintf(stderr,"%s: -z only applies when compressing\n",Prog_Name);
        exit (1);
      }
    }
    if (argc == 2 && !DECOMP && (flags['b'] || flags['m'] || flags['n']))
      { fprintf(stderr,"%s: -b, -m and -n only apply when decompressing (-d)\n",Prog_Name);
        exit (1);
      }
    if (argc == 2 && flags['s'] + flags['n'] + (flags['b'] || flags['m']) > 1)
      { fprintf(stderr,"%s: only one of -s, -n, or -b/-m can be given\n",Prog_Name);
        exit (1);
      }

    if (argc != 2)
      { fprintf(stderr,"Usage: %s %s\n",Prog_Name,Usage[0]);
        fprintf(stderr,"       %s %s\n",Prog_Name,Usage[1]);
        fprintf(stderr,"       %s %s\n",Prog_Name,Usage[2]);
        fprintf(stderr,"\n");
        fprintf(stderr,"           <fa_extn> = (.fa|.fna|.fasta)[.gz]\n");
        fprintf(stderr,"           <1_extn>  = any valid 1-code sequence file type\n");
        fprintf(stderr,"\n");
        fprintf(stderr,"      -v: Verbose mode, output statistics as proceed.\n");
        fprintf(stderr,"      -o: Compression: root path of the .1taco file\n");
        fprintf(stderr,"            (default root path of the input).\n");
        fprintf(stderr,"          Decompression: output file (default stdout).\n");
        fprintf(stderr,"\n");
        fprintf(stderr,"  Compression (default):\n");
        fprintf(stderr,"      -T: Number of threads to use.\n");
        fprintf(stderr,"      -z: Stop after <iter> iterations (default 0 = until no more\n");
        fprintf(stderr,"          collapses are found).  -z1 collapses exactly the tandem\n");
        fprintf(stderr,"          arrays FasTAN reports, except near tandems.\n");
        fprintf(stderr,"\n");
        fprintf(stderr,"  Decompression:\n");
        fprintf(stderr,"      -d: Output the assembly after <level> iterations (default 0 =\n");
        fprintf(stderr,"          the original).  Negative levels count from the end: -1 is\n");
        fprintf(stderr,"          the fully compressed assembly, -2 one iteration less, ...\n");
        fprintf(stderr,"          FASTA unless one of:\n");
        fprintf(stderr,"      -n:   FASTA at full length with the removed bases as N's.\n");
        fprintf(stderr,"      -b:   BED of the retained intervals (original coordinates).\n");
        fprintf(stderr,"      -m:   BED of the removed intervals (original coordinates).\n");
        fprintf(stderr,"      -s:   Summary table of the levels in the file (implies -d).\n");
        fprintf(stderr,"\n");
        exit (1);
      }
  }

  if (DECOMP)
    taco_decompress(argv[1],LEVEL,MODE,TRGT_PATH);
  else
    taco_compress(argv[1],TRGT_PATH);

  Catenate(NULL,NULL,NULL,NULL);
  Numbered_Suffix(NULL,0,NULL);
  free(Prog_Name);

  exit (0);
}
