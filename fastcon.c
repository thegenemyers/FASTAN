/*******************************************************************************************
 *
 *  fastcon: consensus of a set of sequences, e.g. the units of a partitioned tandem repeat.
 *
 *  The program consed.c turned into a subroutine:
 *
 *     char *consed(int nseq, uint8 **seqs, int64 *len, char *dot)
 *
 *  The i'th of the nseq sequences starts at seqs[i] and has length len[i],
 *  and each base is coded 0-3 for acgt (any other value is taken as a).  The result is a
 *  NUL-terminated string over 'acgt' that the caller must free.  NULL is returned if no
 *  sequence has positive length or memory runs out.
 *  If dot is not NULL, then consed also writes the variant graph of each
 *  panel to the GraphViz file <dot>.<panel #>.dot, as consed's -G option did (prefix and
 *  suffix vertices trimmed in the join with neighboring panels are blue, the consensus path
 *  black, and alternative edges red or green).  No graph is written for a panel that has
 *  only one sequence, nor when only one sequence is given or survives alignment.
 *
 *  The method is that of consed: every sequence is aligned to a reference and cut into panels
 *  of ~TOPTIMAL bases at the alignment's trace points; the consensus of each panel, widened
 *  by OVERLAP bases on each side, is computed by Consensus() in multi.c; and successive
 *  panel consensi are joined at the point where their overlapping ends agree (Split).
 *
 *  Differences from consed.c:
 *    - no file input or printed output; the variant vector (-V) option is gone, so dyno.c
 *      is not needed, and the .dot graph (-G) option is the dot argument.
 *    - zero-length sequences are ignored, and a sequence that cannot be aligned end-to-end
 *      to the reference is left out of the consensus (consed.c exited)
 *    - the reference is the longest sequence no longer than 1.25 times the median length
 *      (consed.c used the first).  A long reference keeps the panel pieces of the other
 *      sequences within multi.c's limit, and the cap keeps a sequence that is really two
 *      merged units from becoming the reference.
 *    - multi.c keeps its working storage in static variables, so calls are serialized with
 *      a mutex: consed may be called from several threads, but only one runs at a time
 *
 *  Author:   Gene Myers (consed.c), adapted into a subroutine Dec 2026
 *
 ********************************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <strings.h>
#include <pthread.h>

#include "gene_core.h"
#include "align.h"
#include "multi.h"
#include "fastcon.h"

#undef  DEBUG_SPLIT
#undef  SHOW_ALIGNMENTS
#undef  SHOW_PANELS

//  Regulators

#define TOPTIMAL 100   //  Target tile size, actual guaranteed to be >= .5*TOPTIMAL and < TOPTIMAL

#define OVERLAP 10     //  Amount of overlap between tiles (in bps);
#define DOUBLAP 20     //  Amount of overlap between tiles (in bps);

#define PANEL_MAX 250  //  Longest panel piece (incl. overlaps) multi.c can take (its MAXLEN)
#define CONS_MAX  (4*PANEL_MAX)   //  Generous bound on the length of a panel consensus

#define MAXWIDE     7  //  Width of Band for DP in Split
#define BAD_OVERLAP 1  //  more than this # of diffs in the overlap of the tips is a failure

static char Letter[5] = { 'a', 'c', 'g', 't', '-' };

#ifdef SHOW_PANELS

static void Print_Seq(char *seq, int len)
{ int i;

  for (i = 0; i < len; i++)
    printf("%c",Letter[(int) (seq[i])]);
}

#endif


/*******************************************************************************************
 *
 *  Find (approximate) overlap between tile ends left and rght (both DOUBLAP long)
 *    and return split in lhang/rhang (lhang+rhang = DOUBLAP)
 *
 ********************************************************************************************/

static int Split(char *left, char *rght, int *lhang, int *rhang)
{ int   _W[(2*MAXWIDE+1)*(DOUBLAP+2)], *W[DOUBLAP+2];
  int   _L[(2*MAXWIDE+3)*(DOUBLAP+2)], *L[DOUBLAP+2];
  char *a, *b;
  int   score;

  { int d;

    W[0] = _W + MAXWIDE;
    L[0] = _L + (MAXWIDE+1);
    for (d = 1; d <= DOUBLAP+1; d++)
      { W[d] = W[d-1] + (2*MAXWIDE+1);
        L[d] = L[d-1] + (2*MAXWIDE+3);
      }
  }

  //  If the left and right overhangs agree over 2*OVERLAP bases then done

  if (memcmp(left,rght,DOUBLAP) == 0)
    { *lhang = *rhang = OVERLAP;
#ifdef DEBUG_SPLIT
      printf("  Exact\n");
#endif
      return (0);
    }

  //  Compute d-waves between left and right starting at (0,0)

  { int   edag, bdag, rc, lc;
    int  *F, *O, *M;
    int   d, k, h, l;
    int   x, c, v;

    rc = rght[DOUBLAP];
    left[DOUBLAP] = 4;
    rght[DOUBLAP] = 4;

    edag = DOUBLAP+1;
    a = left;
    F = L[0];
    F[0] = -1;
    for (d = 0; edag > DOUBLAP; d++)
      { h = d;
        if (h > MAXWIDE)
          h = MAXWIDE;
         v = F[-(h+1)] = F[h+1] = -2;
#ifdef DEBUG_SPLIT
        printf(" %2d:",d);
#endif
        for (k = -h; k <= h; k++)
          { x = F[k]+1;
            if (F[k+1] > x)
              x = F[k+1];
            if (v > x)
              x = v;
            b = rght - k;
            while (1)
              { c = a[x];
                if (c == 4)
                  { if (abs(k) < abs(edag))
                      edag = k;
                    break;
                  }
                if (c != b[x])
                  { if (b[x] == 4)
                      { if (abs(k) < abs(edag))
                          edag = k;
                      }
                    break;
                  }
                x += 1;
              }
            v = F[k]+1;
            F[k] = x;
#ifdef DEBUG_SPLIT
            printf(" %2d",x);
#endif
          }
#ifdef DEBUG_SPLIT
        printf("\n");
        fflush(stdout);
#endif
      }
#ifdef DEBUG_SPLIT
    printf("  Diagonal A = %d, Score A = %d\n",edag,d-1);
#endif
    rght[DOUBLAP] = rc;

    lc = left[-1];
    rght[-1] = 4;
    left[-1] = 4;

    //  Find best alignment in band +/- MAXWIDE where initial final indels don't count

    bdag = edag+DOUBLAP+1;
    a = left;
    if (edag < 0)
      L[0][edag] = DOUBLAP+edag;
    else
      L[0][edag] = DOUBLAP;
    W[0][edag] = 0;
    for (d = 0; bdag > edag+DOUBLAP; d++)
      { F = L[d+1];
        M = W[d+1];
        O = L[d];

        h = edag+d;
        if (h > MAXWIDE)
          h = MAXWIDE;
        l = edag-d;
        if (l < -MAXWIDE)
          l = -MAXWIDE;
        v = O[l-1] = O[h+1] = DOUBLAP+1;
#ifdef DEBUG_SPLIT
        printf(" %2d:",d);
#endif
        for (k = h; k >= l; k--)
          { x = O[k]-1;
            M[k] = 0;
            if (O[k-1] < x)
              { x = O[k-1];
                M[k] = -1;
              }
            if (O[k+1]-1 < x)
              { x = O[k+1]-1;
                M[k] = 1;
              }
            b = rght - k;
            while (1)
              { c = a[x];
                if (c == 4)
                  { if (abs(k-edag) < abs(bdag-edag))
                      bdag = k;
                    break;
                  }
                if (c != b[x])
                  { if (b[x] == 4)
                      { if (abs(k-edag) < abs(bdag-edag))
                          bdag = k;
                      }
                    break;
                  }
                x -= 1;
              }
            F[k] = x;
#ifdef DEBUG_SPLIT
            printf(" %2d(%2d)",x,M[k]);
#endif
          }
        F[l-1] = F[h+1] = DOUBLAP+1;
#ifdef DEBUG_SPLIT
        printf("\n");
        fflush(stdout);
#endif
      }
#ifdef DEBUG_SPLIT
    printf("  Diagonal B = %d, Score B = %d\n",bdag,d-1);
#endif
    left[-1] = lc;

    score = d-1;

#ifdef DEBUG_SPLIT
    printf("  Path:");
    fflush(stdout);
#endif
    c = 1;
    x = MAXWIDE+1;
    k = bdag;
    while (d >= 0)
      {
#ifdef DEBUG_SPLIT
        printf("  %d:%d:%d",d,L[d][k],k);
        fflush(stdout);
#endif
        if (c && 2*(L[d][k]+1) - k > DOUBLAP)
          { *lhang = (DOUBLAP-x)/2;
            *rhang = ((DOUBLAP-x)+1)/2;
#ifdef DEBUG_SPLIT
            printf(" *%d*",x);
#endif
            c = 0;
          }
        x = k;
        k += W[d][k];
        d -= 1;
      }
#ifdef DEBUG_SPLIT
    printf("\n");
    fflush(stdout);
#endif

    return (score > BAD_OVERLAP);
  }
}


/*******************************************************************************************
 *
 *  consed: the former main routine of consed.c
 *
 ********************************************************************************************/

static pthread_mutex_t Consed_Lock = PTHREAD_MUTEX_INITIALIZER;   //  multi.c is not reentrant

static char *ascii_copy(char *seq, int len)
{ char *s;
  int   i;

  s = (char *) malloc(len+1);
  if (s == NULL)
    return (NULL);
  for (i = 0; i < len; i++)
    s[i] = Letter[(int) seq[i]];
  s[len] = '\0';
  return (s);
}

static int cmp64(const void *a, const void *b)
{ int64 x = *((int64 *) a);
  int64 y = *((int64 *) b);

  return (x < y ? -1 : x > y);
}

  //  Write the variant graph of panel pan to <dot>.<pan>.dot

static void dot_panel(char *dot, int pan, Alt_Graph *graph, int pfx, int sfx)
{ char *name;

  if (dot == NULL || graph == NULL)
    return;
  name = (char *) malloc(strlen(dot)+20);
  if (name == NULL)
    return;
  sprintf(name,"%s.%d",dot,pan);
  Print_Alt_Graph(graph,name,pfx,sfx);
  free(name);
}

char *consed(int nin, uint8 **seqs, int64 *len_in, char *dot)
{ char  *result;
  int    nseq;

  char **seq;
  int   *len;
  char  *val;
  int    nchr;

  char  *cons;
  int    conlen;
  int    tspace;
  int    npan;
  int    ref;

  Alignment  *align;
  Path       *path;
  uint16    **trace;
  char      **span;
  int        *lpan;

  if (nin <= 0)
    return (NULL);

  //  Count the sequences of positive length and the space needed for them

  { int   n, m;
    uint8 *s;

    m    = 0;
    nchr = 1;
    for (n = 0; n < nin; n++)
      if (len_in[n] > 0)
        { nchr += len_in[n] + 2*OVERLAP+1;
          m    += 1;
        }
    if (m == 0)
      return (NULL);

    //  A single sequence is its own consensus

    if (m == 1)
      { for (n = 0; len_in[n] <= 0; n++)
          ;
        result = (char *) malloc(len_in[n]+1);
        if (result == NULL)
          return (NULL);
        s = seqs[n];
        for (m = 0; m < len_in[n]; m++)
          result[m] = Letter[s[m] > 3 ? 0 : s[m]];
        result[m] = '\0';
        return (result);
      }

    nseq = m;
  }

  //  Allocate data structures now knowing size of problem

  seq   = (char **) malloc(sizeof(char *)*(nseq+1));
  val   = (char *) malloc(nchr+1);
  len   = (int *) malloc(sizeof(int)*nseq);
  align = (Alignment *) malloc(sizeof(Alignment)*nseq);
  path  = (Path *) malloc(sizeof(Path)*nseq);
  trace = (uint16 **) malloc(sizeof(uint16 *)*nseq);
  span  = (char **) malloc(sizeof(char *)*nseq);
  lpan  = (int *) malloc(sizeof(int)*nseq);
  if (seq == NULL || val == NULL || len == NULL || align == NULL || path == NULL ||
      trace == NULL || span == NULL || lpan == NULL)
    { free(lpan); free(span); free(trace); free(path);
      free(align); free(len); free(val); free(seq);
      return (NULL);
    }

  bzero(val,nchr);

  //  Choose the reference: the longest sequence no longer than 1.25 x the median length

  { int64 *l, med, best;
    int    n, k;

    l = (int64 *) malloc(sizeof(int64)*nseq);
    if (l == NULL)
      { free(lpan); free(span); free(trace); free(path);
        free(align); free(len); free(val); free(seq);
        return (NULL);
      }
    for (n = k = 0; n < nin; n++)
      if (len_in[n] > 0)
        l[k++] = len_in[n];
    qsort(l,k,sizeof(int64),cmp64);
    med = l[k/2];
    free(l);

    ref  = -1;
    best = -1;
    for (n = 0; n < nin; n++)
      if (len_in[n] > 0 && len_in[n] <= 1.25*med && len_in[n] > best)
        { best = len_in[n];
          ref  = n;
        }
  }

  //  Copy in the sequences, the reference first, each with OVERLAP bases of padding and a
  //    4 (boundary) on either side, exactly as consed.c laid out the lines of its input file

  { int    n, i, k;
    uint8 *s, c;

    nchr = 0;
    nseq = 0;
    val[nchr++] = 4;
    for (k = -1; k < nin; k++)
      { n = (k < 0 ? ref : k);
        if (k >= 0 && n == ref)
          continue;
        if (len_in[n] <= 0)
          continue;
        nchr += OVERLAP;
        val[nchr-1] = 4;
        seq[nseq] = val + nchr;
        s = seqs[n];
        for (i = 0; i < len_in[n]; i++)
          { c = s[i];
            val[nchr++] = (c > 3 ? 0 : c);
          }
        len[nseq] = (val+nchr) - seq[nseq];
        val[nchr] = 4;
        nchr += OVERLAP;
        val[nchr++] = 4;
        nseq += 1;
      }
    seq[nseq] = val + nchr;
  }

  pthread_mutex_lock(&Consed_Lock);

  //  Determine desired number of panels

  npan   = (len[0]-1)/TOPTIMAL+1;
  tspace = (len[0]-1)/npan+1;

  //  Break into panels based on alignment with 1st sequence.  A sequence whose alignment
  //    with the reference is not end-to-end even when forced is left out of the consensus.

  { float       freq[4] = { .25, .25, .25, .25 };
    Align_Spec *spec;
    Work_Data  *work;
    int         n, u, m;
    int16      *t;

    spec = New_Align_Spec(.7,tspace,freq,1);
    work = New_Work_Data();

    m = 1;
    for (n = 1; n < nseq; n++)
      { align[n].aseq = seq[0];
        align[n].bseq = seq[n];
        align[n].alen = len[0];
        align[n].blen = len[n];
        align[n].flags = 0;
        align[n].path = path+n;

        Local_Alignment(align+n,work,spec,0,0,0,-1,-1);

        u = path[n].tlen;
        if (u != 2*npan)
          { path[n].abpos = 0;
            path[n].bbpos = 0;
            path[n].aepos = len[0];
            path[n].bepos = len[n];
            Compute_Alignment(align+n,work,DIFF_TRACE,tspace);
            u = path[n].tlen;
            if (u != 2*npan)
              continue;                  //  cannot align end-to-end: leave it out
          }

        //  every panel piece of sequence n plus its overlaps must fit within multi.c's
        //    limit, else leave it out (e.g. a large indel w.r.t. the reference)

        { int k;

          for (k = 1; k < u; k += 2)
            if (((uint16 *) path[n].trace)[k] + DOUBLAP > PANEL_MAX)
              break;
          if (k < u)
            continue;
        }

        t = malloc(sizeof(uint16)*u);
        if (t == NULL)
          continue;
        memmove(t,path[n].trace,sizeof(uint16)*u);

        Compute_Trace_PTS(align+n,work,tspace,GREEDIEST,1,0);
#ifdef SHOW_ALIGNMENTS
        Print_Reference(stdout,align+n,work,4,100,10,0,4);
#endif

        path[n].tlen  = u;
        path[n].trace = t;

        //  keep sequence n as the m'th

        if (m < n)
          { seq[m]  = seq[n];
            len[m]  = len[n];
            path[m] = path[n];
            align[m] = align[n];
            align[m].path = path+m;
          }
        m += 1;
      }

    Free_Work_Data(work);
    Free_Align_Spec(spec);

    nseq = m;
    for (n = 0; n < nseq; n++)
      seq[n][-1] = seq[n][len[n]] = 0;
  }

  //  Every other sequence was left out: the reference is the consensus

  if (nseq == 1)
    { result = ascii_copy(seq[0],len[0]);
      goto finish;
    }

  //  Solve each panel consensus problem by expanding the tile OVERLAP bp on each
  //    end, trim the bits corresponding to the expansion by first understanding
  //    how to ends overlaps, and then concatenate the trimmed bits as the answer.

  cons = (char *) malloc(npan*CONS_MAX+1);   //  each panel adds < CONS_MAX
  if (cons == NULL)
    { result = NULL;
      goto finish;
    }

  { int        n, j;
    int        lcut, rcut, ccut;
    char       _buf1[CONS_MAX+1], *buf1 = _buf1+1;
    char       _buf2[CONS_MAX+1], *buf2 = _buf2+1;
    char      *cbit, *lbit;
    int        clen, llen;
    int        k;
    Alt_Graph *cgraph, *lgraph;

    span[0] = seq[0] - OVERLAP;
    lpan[0] = tspace + DOUBLAP;
    nchr = lpan[0];
    for (n = 1; n < nseq; n++)
      { trace[n] = (uint16 *) path[n].trace;
        span[n] = seq[n] - OVERLAP;
        lpan[n] = trace[n][1] + DOUBLAP;
        nchr += lpan[n];
      }

    lbit = buf1;
    llen = Consensus(nseq,nchr,span,lpan,lbit,&lgraph);
    lcut = OVERLAP;
    rcut = OVERLAP;

#ifdef SHOW_PANELS
    printf("Panel  0: %d seqs %d chars\n",nseq,nchr);
#endif

    conlen = 0;
    for (j = 2; j < path[1].tlen; j += 2)

      { span[0] += tspace;
        if (j+2 >= path[1].tlen)
          lpan[0] = (len[0] - tspace*(j/2)) + DOUBLAP;
        nchr = lpan[0];
        for (n = 1; n < nseq; n++)
          { span[n] += lpan[n] - DOUBLAP;
            lpan[n] = trace[n][j+1] + DOUBLAP;
            nchr += lpan[n];
          }

        cbit = (lbit == buf1 ? buf2 : buf1);
        clen = Consensus(nseq,nchr,span,lpan,cbit,&cgraph);
        if (Split(lbit+(llen - DOUBLAP),cbit,&rcut,&ccut))
          {
#ifdef SHOW_PANELS
            printf("Warning: tile overlaps did not align well\n");
#endif
          }

#ifdef SHOW_PANELS
        printf("  ");
        Print_Seq(lbit,lcut);
        printf(" | ");
        Print_Seq(lbit+lcut,llen-(lcut+rcut));
        printf(" | ");
        Print_Seq(lbit+(llen-rcut),rcut);
        printf("\n");
#endif

        dot_panel(dot,j/2-1,lgraph,lcut,rcut);

        k = llen-(lcut+rcut);
        if (k > 0)
          { memcpy(cons+conlen,lbit+lcut,k);
            conlen += k;
          }

        lbit = cbit;
        llen = clen;
        lcut = ccut;
        lgraph = cgraph;

#ifdef SHOW_PANELS
        printf("Panel %2d: %d seqs %d chars\n",j/2,nseq,nchr);
#endif
      }

#ifdef SHOW_PANELS
    printf("  ");
    Print_Seq(lbit,lcut);
    printf(" | ");
    Print_Seq(lbit+lcut,llen-(lcut+OVERLAP));
    printf(" | ");
    Print_Seq(lbit+(llen-OVERLAP),OVERLAP);
    printf("\n");
#endif

    dot_panel(dot,j/2-1,lgraph,lcut,OVERLAP);

    k = llen-(lcut+OVERLAP);
    if (k > 0)
      { memcpy(cons+conlen,lbit+lcut,k);
        conlen += k;
      }
  }

  result = ascii_copy(cons,conlen);
  free(cons);

  //  Free all data structures

finish:
  pthread_mutex_unlock(&Consed_Lock);

  { int n;

    for (n = 1; n < nseq; n++)
      free(path[n].trace);
  }

  free(lpan);
  free(span);
  free(trace);
  free(path);
  free(align);
  free(len);
  free(val);
  free(seq);

  return (result);
}


/*******************************************************************************************
 *
 *  Test driver (cc -DTEST_FASTCON): reads one sequence per line, as consed did, and
 *    prints the consensus 80 columns to a line.  -G<root> writes the panel graphs to
 *    <root>.<panel #>.dot.
 *
 ********************************************************************************************/

#ifdef TEST_FASTCON

int main(int argc, char **argv)
{ FILE  *input;
  uint8 *seqs, **sarr;
  int64 *len;
  int64  nchr, tot;
  int    nseq, c, n;
  char  *cons, *dot;

  dot = NULL;
  if (argc == 3 && strncmp(argv[1],"-G",2) == 0 && argv[1][2] != '\0')
    { dot   = argv[1]+2;
      argv += 1;
      argc -= 1;
    }
  if (argc != 2)
    { fprintf(stderr,"Usage: %s [-G<root>] <seq-file>   (one sequence per line)\n",argv[0]);
      exit (1);
    }
  input = fopen(argv[1],"r");
  if (input == NULL)
    { fprintf(stderr,"%s: Cannot open %s\n",argv[0],argv[1]);
      exit (1);
    }

  nchr = nseq = 0;
  while ((c = fgetc(input)) != EOF)
    if (c == '\n')
      nseq += 1;
    else
      nchr += 1;

  seqs = (uint8 *) malloc(nchr+1);
  len  = (int64 *) malloc(sizeof(int64)*(nseq+1));

  rewind(input);
  tot = 0;
  n   = 0;
  len[0] = 0;
  while ((c = fgetc(input)) != EOF)
    if (c == '\n')
      len[++n] = 0;
    else
      { switch (c)
        { case 'c': case 'C': seqs[tot++] = 1; break;
          case 'g': case 'G': seqs[tot++] = 2; break;
          case 't': case 'T': seqs[tot++] = 3; break;
          default:            seqs[tot++] = 0; break;
        }
        len[n] += 1;
      }
  fclose(input);

  sarr = (uint8 **) malloc(sizeof(uint8 *)*(nseq+1));
  tot  = 0;
  for (n = 0; n < nseq; n++)
    { sarr[n] = seqs + tot;
      tot    += len[n];
    }

  cons = consed(nseq,sarr,len,dot,NULL);
  if (cons == NULL)
    { fprintf(stderr,"%s: No consensus\n",argv[0]);
      exit (1);
    }
  { int clen = strlen(cons);

    for (n = 0; n < clen; n += 80)
      printf("%.80s\n",cons+n);
  }

  free(cons);
  free(sarr);
  free(len);
  free(seqs);
  exit (0);
}

#endif
