/*******************************************************************************************
 *
 *  DeBruijn graph approach to consensus.  Given all sequence tiles ~ TRACE_SPACING bp long
 *     that cover a give trace-point interval of an A-read in an overlap pile, find the consensus.
 *     Basic idea is to pick an arbitrary tile as the reference and then align all other tiles
 *     to it to get a rough idea of where in a positionally partitioned deBruijn graph each
 *     k-mer lies (k = anywhere from 2 to 6 depending on coverage depth).  Only the best
 *     2*TRACE_SPACING edges are kept and edges out of a given node with the same label are
 *     collapsed together.  The heaviest tour is the answer, but the graph itself is interesting
 *     as it gives alternative paths that are enriched for phase differences amongst the tiles
 *     due to repeats or haplotypes.
 *
 *  Author :  Gene Myers
 *  First:  June 1, 2017
 *
 ********************************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>

#include "gene_core.h"
#include "multi.h"

#define IGNORE_KMER    //  Design decisions that can be recovered
#undef  MER_LISTS
#undef  FORWARD_FOLD

#ifdef IGNORE_KMER

static int Kmer_Range[24] =           //  K-mers to use for problems of sizes 1-23
  { 2, 2, 2, 2, 2, 2, 2, 2, 2, 3, 3,
       3, 3, 3, 3, 4, 4, 4, 4, 5, 5,
       5, 5, 5,
  };

static int Kmer_Power[24] =
  { 15,  15,  15,  15,  15,  15,  15,  15,  15,  63,  63,
         63,  63,  63,  63, 255, 255, 255, 255, 1023, 1023,
        1023, 1023, 1023,
  };

#endif

#undef VERBOSE          //  Verbose Flags
#undef GRAPH_VIZ
#undef SHOW_GRAPH
#undef SHOW_HISTOGRAM

#undef SHOW_ALIGNMENT   //  Debug Flags
#undef SHOW_RAIL
#undef SHOW_CLASS
#undef SHOW_TRIM
#undef SHOW_FOLDING
#undef SHOW_STITCH

#define MAXLEN       250  //  Essential Constants
#define THRESH_COUNT 300

static int VERTEX_MIN;
static int EDGE_MIN;

typedef struct
  { int   next;
    int   seq;   //  seq,pos location of a particular k-mer instance
    short pos;
    short label;
  } Patch;

typedef struct
  { int    code;     //  base-4 code
    int    post;     //  post is a link-list of instance locations
    int    wgt;
    int    rpos;
    int    slist;
    int    plist;
    int    map;
    int    bpos;
    int    opte;
  } Node;

typedef struct
  { int    slink;
    int    plink;
    int    pred;
    int    succ;
    int    wgt;
    int    label;
  } Edge;

typedef struct
  { int    min;
    int    max;
    int    cbeg;
    int    cend;
    int    dist;
  } Bundle;

typedef struct
  { int     kmer;
    int     powr;
    int     nseq;
    int     nmer;
    int     nedg;
    int     ncmp;
    int     cmax;
    Node   *nodes;
    Edge   *edge;
    Patch  *patch;
    Bundle *comps;
  } Graph;


/****************************************************************************************\
*                                                                                        *
*  DEBUG DISPLAYS                                                                        *
*                                                                                        *
\****************************************************************************************/

static int Letter[5] = { 'a', 'c', 'g', 't', '-' };

static void print_mer(Graph *G, int c)
{ int j;

  for (j = 2*G->kmer-2; j >= 0; j -= 2)
    printf("%c",Letter[(c>>j)&0x3]);
}

static void print_row(Graph *G, int b, int **amap)
{ Node  *nodes = G->nodes;
  Patch *patch = G->patch;

  Patch *p;
  int    n, c;

  print_mer(G,nodes[b].code);
  printf(" ");

  c  = -1;
  n  = -1;
  for (p = patch + nodes[b].post; p >= patch; p = patch + p->next)
    { c += 1;
      if (c == 10)
        { printf("\n%*s ",G->kmer,"");
          c = 0;
        }
      if (p->seq == n)
        printf("/");
      else
        printf(" ");
      printf(" %3d:%-3d",p->seq,p->pos);
      n = p->seq;
    }

  if (amap == NULL)
    { printf("%*s ",(9-c)*9,"");
      return;
    }
  printf("\n%*s ",G->kmer,"");

  c  = -1;
  n  = -1;
  for (p = patch + nodes[b].post; p >= patch; p = patch + p->next)
    { c += 1;
      if (c == 10)
        { printf("\n%*s ",G->kmer,"");
          c = 0;
        }
      if (p->seq == n)
        printf("/");
      else
        printf(" ");
      printf(" =%5.1f ",amap[p->seq][p->pos]/2.-1.);
      n = p->seq;
    }
  printf("%*s ",(9-c)*9,"");
}

static void print_graph(Graph *G, int **amap)
{ Node  *nodes = G->nodes;
  Edge  *edge  = G->edge;
  int    nmer  = G->nmer;

  int n, x, m;

  printf("\nGraph:\n");
  for (n = 0; n <= nmer; n++)
    { printf(" %3d: ",n);
      print_row(G,n,amap);
      printf(" %3d @ %5.1f\n",n,nodes[n].rpos/2.-1.);
      for (x = nodes[n].slist; x >= 0; x = edge[x].slink)
        { m = edge[x].succ;
          printf("       ");
          print_row(G,m,amap);
          printf(" -(%d)-> %3d @ %5.1f",edge[x].wgt,m,nodes[m].rpos/2.-1.);
          printf("\n");
        }
      printf("\n");
    }
}

static void print_dot(Graph *G, char *name, int trial, int opt)
{ static char nbuf[100];

  Node  *nodes = G->nodes;
  Edge  *edge  = G->edge;
  int    nmer  = G->nmer;
  int    cmax  = G->cmax;
  FILE  *output;

  int n, x, m, c;

  sprintf(nbuf,"%s.%d.dot",name,trial);
  output = fopen(nbuf,"w");
  fprintf(output,"digraph {\n");
  for (n = 0; n <= nmer; n++)
    if (nodes[n].plist >= 0 || nodes[n].slist >= 0)
      { if (nodes[n].rpos%2)
          fprintf(output," %d [label=\"%d(%.1f)\",color=\"red\"]\n",n,n,nodes[n].rpos/2.-1.);
        else
          fprintf(output," %d [label=\"%d(%.1f)\",color=\"black\"]\n",n,n,nodes[n].rpos/2.-1.);
      }
  for (n = 0; n < nmer; n++)
    { for (x = nodes[n].slist; x >= 0; x = edge[x].slink)
        { m = edge[x].succ;
          c = Letter[edge[x].label];
          fprintf(output,"  %d -> %d",n,m);
          fprintf(output,"[penwidth=%d,weight=%d,label=\" %d(%c)\"",
                         (10*edge[x].wgt)/cmax+1,(10*edge[x].wgt)/cmax+1,edge[x].wgt,c);
          if (opt && x != nodes[n].opte)
            fprintf(output,",color=\"red\"");
          fprintf(output,"]\n");
          fflush(output);
        }
    }
  fprintf(output,"}\n");
  fflush(output);
  fclose(output);
}

static void print_alt(Alt_Graph *G, char *name, int trial)
{ static char nbuf[100];

  short *ftx = G->ftx;
  short *ord = G->ord;
  Links *pre = G->pre;
  FILE  *output;

  int n, x, m, c;

  sprintf(nbuf,"%s.%d.dot",name,trial);
  output = fopen(nbuf,"w");
  fprintf(output,"digraph {\n");
  for (n = 0; n < G->nvtx; n++)
    fprintf(output," %d [label=\"%d(%d)\",color=\"black\"]\n",n,n,ord[n]);
  for (n = 0; n < G->nvtx; n++)
    { for (x = ftx[n]; x < ftx[n+1]; x++)
        { m = pre[x].vert;
          c = Letter[(int) pre[x].lett];
          fprintf(output,"  %d -> %d",n,m);
          fprintf(output,"[penwidth=8,label=\"  %c\"",c);
          if (pre[x].opt >= 0)
            fprintf(output,",color=\"red\"");
          fprintf(output,"]\n");
          fflush(output);
        }
    }
  fprintf(output,"}\n");
  fflush(output);
  fclose(output);
}

static void print_fancy(Graph *G, int **amap)
{ Node  *nodes = G->nodes;
  Edge  *edge  = G->edge;
  int    nmer  = G->nmer;

  int n, x, m, w;

  printf("\nFancy Graph:\n");
  for (n = 0; n <= nmer; n++)
    { if (nodes[n].slist < 0)
        continue;
      x = nodes[n].plist;
      if (x >= 0 && edge[x].plink < 0)
        { m = edge[x].pred;
          x = nodes[m].slist;
          if (x >= 0 && edge[x].slink < 0)
            continue;
        }
      print_row(G,n,amap);
      printf(" %3d [%.2f]\n",n,nodes[n].rpos/2.-1.);
      m = n;
      while (1)
        { x = nodes[m].slist;
          if (x < 0)
            break;
          m = edge[x].succ;
          print_row(G,m,amap);
          if (edge[x].slink >= 0)
            { printf("    -(%d)-> %3d [%.2f]\n",edge[x].wgt,m,nodes[m].rpos/2.-1.);
              for (x = edge[x].slink; x >= 0; x = edge[x].slink)
                { m = edge[x].succ;
                  print_row(G,m,amap);
                  printf("    -(%d)-> %3d [%.2f]\n",edge[x].wgt,m,nodes[m].rpos/2.-1.);
                }
              break;
            }
          w = edge[x].wgt;
          x = nodes[m].plist;
          if (x < 0 || edge[x].plink >= 0)
            { printf("    -(%d)-> %3d [%.2f]\n",w,m,nodes[m].rpos/2.-1.);
              break;
            }
          printf("  -(%d)-> %3d [%.2f] +\n",w,m,nodes[m].rpos/2.-1.);
        }
 
      printf("\n");
    }
}

static void display_align(int nseq, int *len, char **seq, int nrail,int **amap)
{ int i, n, x, p;
  int tlen;
  int width[nrail];
  int count[nrail];
  int length;

  for (i = 0; i < nrail; i++)
    width[i] = 1;
  for (n = 0; n < nseq; n++)
    { tlen = len[n];
      for (i = 0; i < nrail; i++)
        count[i] = 0;
      for (i = 0; i < tlen; i++)
        count[amap[n][i]] += 1;
      for (i = 0; i < nrail; i++)
        if (count[i] > width[i])
          width[i] = count[i];
    }
  x = width[0];
  width[0] = 0;
  for (i = 1; i < nrail; i++)
    { n = width[i]; 
      width[i] = x;
      x += n;
    }
  length = x;

  { int profile[length];

    for (p = 0; p < length; p++)
      profile[p] = 0;
    printf("\nAlignments\n\n");
    for (n = 0; n < nseq; n++)
      { p = 0; 
        tlen = len[n];
        printf("%3d: ",n);
        for (i = 0; i < tlen; i++)
          { x = width[amap[n][i]];
            while (p < x)
              { printf(" ");
                p += 1;
              }
            profile[p] += 1;
            if (amap[n][i]%2 == 0)
              printf("%c",Letter[(int) seq[n][i]]-32);
            else
              printf("%c",Letter[(int) seq[n][i]]);
            p += 1;
          }
        printf("\n");
      }
    printf("**: ");
    for (p = 0; p < length; p++)
      if (profile[p] < 10)
        printf("%1d",profile[p]);
      else
        printf("+");
    printf("\n");
  }
}


/****************************************************************************************\
*                                                                                        *
*  CUSTOMIZED ALIGNMENT (derived from align.c methods)                                   *
*                                                                                        *
\****************************************************************************************/

#undef  DEBUG_ALIGN        //  Show division points of Compute_Trace
#undef  DEBUG_SCRIPT       //  Show trace additions for Compute_Trace
#undef  DEBUG_AWAVE        //  Show F/R waves of Compute_Trace
#undef  SHOW_TRACE         //  Show full trace for Print_Alignment

/* Print an alignment to file between a and b given in trace (unpacked).
   Prefix gives the length of the initial prefix of a that is unaligned.  */

static int Print_Patch(FILE *file, char *aseq, char *bseq, int alen, int blen, int *trace, int tlen)
{ char  Abuf[2*MAXLEN+1];
  char  Bbuf[2*MAXLEN+1];
  char  Dbuf[2*MAXLEN+1];
  int   i, j, o;
  char *a, *b;
  char  mtag, dtag;
  int   match, diff;

  (void) blen;

#ifdef SHOW_TRACE
  fprintf(file,"\nTrace:\n");
  for (i = 0; i < tlen; i++)
    fprintf(file,"  %3d\n",trace[i]);
#endif

#define COLUMN(x,y)							\
{ int u, v;								\
  u = (x);								\
  v = (y);								\
  if (u == v)								\
    Dbuf[o] = mtag;							\
  else									\
    Dbuf[o] = dtag;							\
  Abuf[o] = Letter[u];							\
  Bbuf[o] = Letter[v];							\
  o += 1;								\
}

  a = aseq - 1;
  b = bseq - 1;
  o  = 0;
  i = j = 1;
  mtag  = '|';
  dtag  = '*';

  match = diff = 0;

  { int p, c;      /* Output columns of alignment til reach trace end */

    for (c = 0; c < tlen; c++)
      if ((p = trace[c]) < 0)
        { p = -p;
          while (i != p)
            { COLUMN(a[i],b[j])
              if (a[i] == b[j])
                match += 1;
              else
                diff += 1;
              i += 1;
              j += 1;
            }
          COLUMN(4,b[j])
          j += 1;
          diff += 1;
        }
      else
        { while (j != p)
            { COLUMN(a[i],b[j])
              if (a[i] == b[j])
                match += 1;
              else
                diff += 1;
              i += 1;
              j += 1;
            }
          COLUMN(a[i],4)
          i += 1;
          diff += 1;
        }
    p = alen;
    while (i <= p)
      { COLUMN(a[i],b[j])
        if (a[i] == b[j])
          match += 1;
        else
          diff += 1;
        i += 1;
        j += 1;
      }
  }

  /* Print remainder of buffered col.s */

  fprintf(file,"\n    ");
  fprintf(file," %.*s\n",o,Abuf);
  fprintf(file,"     %.*s\n",o,Dbuf);
  fprintf(file,"     %.*s",o,Bbuf);
  if (diff+match > 0)
    fprintf(file," %5.1f%%\n",(100.*diff)/alen);
  else
    fprintf(file,"\n");

  fflush(file);
  return (0);
}


/* Iterative O(np) algorithm for finding the alignment between two substrings (specified
     by a Path record).  The variation includes handling substitutions and guarantees
     to find left-most alignments so that low complexity runs are always aligned in
     the same way.
*/

#ifdef DEBUG_AWAVE

static void print_awave(int *V, int low, int hgh)
{ int k;

  printf("  [%6d,%6d]: ",low,hgh);
  for (k = low; k <= hgh; k++)
    printf(" %3d",V[k]);
  printf("\n");
  fflush(stdout);
}

#endif

typedef struct
  { int   *Stop;         //  Ongoing stack of alignment indels
    int  **PVF, **PHF;   //  List of waves for iterative np algorithms
  } Trace_Waves;

static int iter_np(char *A, int M, char *B, int N, Trace_Waves *wave, int mode, int *map)
{ int  **PVF = wave->PVF; 
  int  **PHF = wave->PHF;
  int    D;
  int    del = M-N;

  { int  *F0, *F1, *F2;
    int  *HF;
    int   low, hgh;

#ifdef DEBUG_ALIGN
    printf("\n    %d vs %d\n",M,N);
    printf("    A = ");
    for (D = 0; D < M; D++)
      printf("%c",A[D]);
    printf("\n");
    printf("    B = ");
    for (D = 0; D < N; D++)
      printf("%c",B[D]);
    printf("\n");
#endif

    if (del >= 0)
      { low = 0;
        hgh = del;
      }
    else
      { low = del;
        hgh = 0;
      }

    F1 = PVF[-2];
    F0 = PVF[-1];

    for (D = low-1; D <= hgh+1; D++)
      F1[D] = F0[D] = -2;
    F0[0] = -1;

    low += 1;
    hgh -= 1;

    for (D = 0; 1; D += 1)
      { int   k, i, j;
        int   am, ac, ap;
        char *a;

        F2 = F1;
        F1 = F0;
        F0 = PVF[D];
        HF = PHF[D];

        if ((D & 0x1) == 0)
          { low -= 1;
            hgh += 1;
          }
        F0[hgh+1] = F0[low-1] = -2;

#define FS_MOVE(mdir,pdir)			\
  ac = F1[k]+1;					\
  if (ac < am)					\
    if (ap < am)				\
      { HF[k] = mdir;				\
        j = am;					\
      }						\
    else					\
      { HF[k] = pdir;				\
        j = ap;					\
      }						\
  else						\
    if (ap < ac)				\
      { HF[k] = 0;				\
        j = ac;					\
      }						\
    else					\
      { HF[k] = pdir;				\
        j = ap;					\
      }						\
						\
  if (N < i)					\
    while (j < N && B[j] == a[j])		\
      j += 1;					\
  else						\
    while (j < i && B[j] == a[j])		\
      j += 1;					\
  F0[k] = j;

        j = -2;
        a = A + hgh;
        i = M - hgh;
        for (k = hgh; k > del; k--)
          { ap = j+1;
            am = F2[k-1];
            FS_MOVE(-1,4)
            a -= 1;
            i += 1;
          }

        j = -2;
        a = A + low;
        i = M - low;
        for (k = low; k < del; k++)
          { ap = F2[k+1]+1;
            am = j;
            FS_MOVE(2,1)
            a += 1;
            i -= 1;
          }

        ap = F0[del+1]+1;
        am = j;
        FS_MOVE(2,4)

#ifdef DEBUG_AWAVE
        print_awave(F0,low,hgh);
        print_awave(HF,low,hgh);
#endif

        if (F0[del] >= N)
          break;
      }
  }

  { int k, h, m, e, c;
    int i, j;

    PHF[0][0] = 3;

    c = N;
    k = del;
    e = PHF[D][k];
    PHF[D][k] = 3;

    if (mode > 0)   //  UPPERMOST

      while (e != 3)
        { h = k+e;
          if (e > 1)
            h -= 3;
          else if (e == 0)
            D -= 1;
          else
            D -= 2;

          if (h < k)       // => e = -1 or 2,  UPPERMOST
            { char *a;

              a = A + k;
              if (k < 0)
                m = -k;
              else
                m = 0;
              if (PVF[D][h] <= c)
                c = PVF[D][h]-1;
              while (c >= m && a[c] == B[c])
                c -= 1;
              if (e == -1)  //  => edge is 2, others are 1, and 0
                { if (c <= PVF[D+2][k+1])
                    { e = 4;
                      h = k+1;
                      D = D+2;
                    }
                  else if (c == PVF[D+1][k])
                    { e = 0;
                      h = k;
                      D = D+1;
                    }
                  else
                    PVF[D][h] = c+1;
                }
              else      //   => edge is 0, others are 1, and 2 (if k != del), 0 (otherwise)
                { if (k == del)
                    m = D;
                  else
                    m = D-2;
                  if (c <= PVF[m][k+1])
                    { if (k == del)
                        e = 4;
                      else
                        e = 1;
                      h = k+1;
                      D = m;
                    }
                  else if (c == PVF[D-1][k])
                    { e = 0;
                      h = k;
                      D = D-1;
                    }
                  else
                    PVF[D][h] = c+1;
                }
            }

          m = PHF[D][h];
          PHF[D][h] = e;
          e = m;
          k = h;
        }

    else if (mode < 0)  //  LOWERMOST

      while (e != 3)
        { h = k+e;
          if (e > 1)
            h -= 3;
          else if (e == 0)
            D -= 1;
          else
            D -= 2;

          if (h > k)       // => e = 1 or 4,   LOWERMOST
            { char *a;

              a = A + k;
              if (k < 0)
                m = -k;
              else
                m = 0;
              if (PVF[D][h] < c)
                c = PVF[D][h];
              while (c >= m && a[c] == B[c])
                c -= 1;
              if (e == 1)  //  => edge is 2, others are 1, and 0
                { if (c < PVF[D+2][k-1])
                    { e = 2;
                      h = k-1;
                      D = D+2;
                    }
                  else if (c == PVF[D+1][k])
                    { e = 0;
                      h = k;
                      D = D+1;
                    }
                  else
                    PVF[D][h] = c--;
                }
              else      //   => edge is 0, others are 1, and 2 (if k != del), 0 (otherwise)
                { if (k == del)
                    m = D;
                  else
                    m = D-2;
                  if (c < PVF[m][k-1])
                    { if (k == del)
                        e = 2;
                      else
                        e = -1;
                      h = k-1;
                      D = m;
                    }
                  else if (c == PVF[D-1][k])
                    { e = 0;
                      h = k;
                      D = D-1;
                    }
                  else
                    PVF[D][h] = c--;
                }
            }

          m = PHF[D][h];
          PHF[D][h] = e;
          e = m;
          k = h;
        }

    else //  mode == 0 => GREEDIEST

      while (e != 3)
        { h = k+e;
          if (e > 1)
            h -= 3;
          else if (e == 0)
            D -= 1;
          else
            D -= 2;
  
          m = PHF[D][h];
          PHF[D][h] = e;
          e = m;
          k = h;
        }
  
    i = j = 0;
    k = D = 0;
    e = PHF[D][k];
    while (e != 3)
      { h = k-e;
        c = PVF[D][k];
        if (e > 1)
          h += 3;
        else if (e == 0)
          D += 1;
        else
          D += 2;
#ifdef DEBUG_SCRIPT
        if (h > k)
          printf("     D %d(%d)\n",c+k,c);
        else if (h < k)
          printf("     I %d(%d)\n",c,c+k);
        else
          printf("     %d S %d\n",c+k,c);
#endif

        if (h > k)
          *wave->Stop++ = c+1;
        else if (h < k)
          *wave->Stop++ = -(c+k+1);

        while (j < c)
          map[j++] = (++i << 1);
        if (h > k)
          i += 1;
        else if (h < k)
          map[j++] = (i << 1) + 1;
        else
          map[j++] = (++i << 1);

        k = h;
        e = PHF[D][h];
      }
    while (j < N)
      map[j++] = (++i << 1);
  }

  return (D + abs(del));
}

/****************************************************************************************\
*                                                                                        *
*  COMPUTE_TRACE FLAVORS                                                                 *
*                                                                                        *
\****************************************************************************************/

int Compute_Rail(char *aseq, char *bseq, int M, int N, int *map, int show)
{ static int *PVF[MAXLEN+3];
  static int *PHF[MAXLEN+3];
  static int  Trace[MAXLEN];
  static Trace_Waves wave;
  static int *waves = NULL;

  int   D;

  if (M > MAXLEN || N > MAXLEN)
    { fprintf(stderr,"Core: sequence too long %d %d\n",M,N);
      exit (1);
    }

  if (waves == NULL)
    { int i, w;

      waves = Malloc((MAXLEN+3)*4*(MAXLEN+3)*sizeof(int),"Allocating work space");
      if (waves == NULL)
        exit (1);

      wave.PVF  = PVF+2;
      wave.PHF  = PHF+2;

      w = 2*MAXLEN+3;
      PVF[0] = waves + MAXLEN+1;
      for (i = 1; i <= MAXLEN+2; i++)
        PVF[i] = PVF[i-1] + w;
      PHF[0] = PVF[MAXLEN+2] + w;
      for (i = 1; i <= MAXLEN+2; i++)
        PHF[i] = PHF[i-1] + w;
    }

  wave.Stop = Trace;

  D = iter_np(aseq,M,bseq,N,&wave,0,map);
  if (show)
    Print_Patch(stdout, aseq, bseq, M, N, Trace, wave.Stop-Trace);

#ifdef DEBUG_SCRIPT
  Print_Patch(stdout, aseq, bseq, M, N, Trace, wave.Stop-Trace);

  { int i;

    for (i = 0; i < N; i++)
      printf(" %3d -> %5.1f\n",i,map[i]/2.-1.);
  }
#endif

  return (D);
}

/****************************************************************************************\
*                                                                                        *
*  EDGE COLLAPSING                                                                       *
*                                                                                        *
\****************************************************************************************/

static int ABORT;

static int forward(int v, Node *nodes, Edge *edge, int *mark, int *onstack)
{ int e, f, w;

  if (mark[v] > 3)
    return (0);
  if (mark[v] == 3)
    return (1);

  onstack[v] = 1;
  f = -1;
  for (e = nodes[v].slist; e >= 0; e = edge[e].slink)
    { w = edge[e].succ;
      if (onstack[w])
        { int g, h;

          ABORT = 1;
          if (f < 0)
            nodes[v].slist = edge[e].slink;
          else
            edge[f].slink = edge[e].slink;
          for (h = -1, g = nodes[w].plist; g >= 0; h = g, g = edge[g].plink)
            if (g == e)
              break;
          if (h < 0)
            nodes[w].plist = edge[e].plink;
          else
            edge[h].plink = edge[e].plink;
        }
      else 
        { if (nodes[v].post >= 0)
            { if (forward(w,nodes,edge,mark,onstack))
                mark[v] = 3;
            }
          f = e;
        }
    }
  onstack[v] = 0;

  if (nodes[v].post < 0)
    mark[v] = 3;
  return (mark[v] == 3);
}


static int sfold(int v, int s, Node *nodes, Edge *edge, int *mark)
{ int tnode, tedge;
  int p, e, g, h, j;

#ifdef SHOW_FOLDING
  printf("Successor merging:\n"); fflush(stdout);
#endif

  for (e = nodes[v].slist; e >= 0; e = edge[e].slink)
    if (edge[e].label == s && ! mark[edge[e].succ])
      break;
  tedge = e;
  tnode = edge[e].succ;

#ifdef SHOW_FOLDING
  printf("  Target %d->%d (%d)\n",v,tnode,nodes[tnode].rpos);
#endif

  g = e;
  for (e = edge[e].slink; e >= 0; e = edge[e].slink)
    if (edge[e].label == s && ! mark[edge[e].succ])
      { p = edge[e].succ;

#ifdef SHOW_FOLDING
        printf("  %d->%d (%d) %d\n",v,p,nodes[p].post,nodes[p].rpos); fflush(stdout);
#endif
        edge[g].slink = edge[e].slink;
        edge[tedge].wgt += edge[e].wgt;
        if (nodes[p].rpos > nodes[tnode].rpos)
          nodes[tnode].rpos = nodes[p].rpos;
        nodes[p].map = tnode;
        nodes[tnode].wgt += nodes[p].wgt;

        j = -1;
        for (h = nodes[p].plist; h >= 0; h = edge[h].plink)
          if (h == e)
            { if (j < 0)
                nodes[p].plist = edge[e].plink;
              else
                edge[j].plink = edge[e].plink;
            }
          else
            { edge[h].succ = tnode;
              j = h;
            }

         if (p != tnode)
           { if (j >= 0)
               { edge[j].plink = nodes[tnode].plist;
                 nodes[tnode].plist = nodes[p].plist;
                 nodes[p].plist = -1;
               } 

              j = -1;
              for (h = nodes[p].slist; h >= 0; h = edge[h].slink)
                { edge[h].pred = tnode;
                  j = h;
                }
              if (j >= 0)
                { edge[j].slink = nodes[tnode].slist;
                  nodes[tnode].slist = nodes[p].slist;
                  nodes[p].slist = -1;
                }
           }
      }
    else
      g = e;

  mark[tnode] = 1;
  return (tnode);
}

static int rfold(int v, int s, int cnum, int nmer, Node *nodes, Edge *edge)
{ int target;
  int edgex[cnum];
  int lowst[cnum];
  int fnum;

  target = -1;

  { int index[nmer];          //  Start matrix block
    int matrx[cnum][cnum];

    { int p, c, e, g, h, j;

#ifdef SHOW_FOLDING
      printf("Reverse fold test:\n");
#endif
      c = 0;
      for (e = nodes[v].plist; e >= 0; e = edge[e].plink)
        if (edge[e].label == s)
          { p = edge[e].pred;
#ifdef SHOW_FOLDING
            printf("  %d->%d (%d) %d\n",v,p,nodes[p].post,nodes[p].bpos);
#endif
            if (nodes[p].post >= 0)
              { nodes[p].post = -(nodes[p].post+1);
                edgex[c] = e;
                index[p] = c++;
                g = e;
              }

            //  If multi-edge to p (this is 2nd or > instance) then remove the edge
            //    and add its weight to the 1st instance.

            else
              { edge[g].plink = edge[e].plink;
                edge[edgex[index[p]]].wgt += edge[e].wgt;
                if (nodes[p].opte == e)
                  nodes[p].opte = edgex[index[p]];
                j = -1;
                for (h = nodes[p].slist; h >= 0; j = h, h = edge[h].slink)
                  if (h == e)
                    { if (j < 0)
                        nodes[p].slist = edge[e].slink;
                      else
                        edge[j].slink = edge[e].slink;
                    }
              }
          }
        else
          g = e;

      fnum = c;
      if (fnum == 1)
        { p = edge[edgex[0]].pred;
          nodes[p].post = -(nodes[p].post+1);
          return (-1);
        }
    }

    { int a, b;

      for (a = 0; a < fnum; a++)
        for (b = 0; b < fnum; b++)
          matrx[a][b] = 0;
    }
 
    { int queue[MAXLEN], qtop, min;
      int a, t, p, q, g;

      if (nodes[v].bpos < 0)
        min = -(nodes[v].bpos+1);
      else
        min = nodes[v].bpos;
      for (a = 0; a < fnum; a++)
        { qtop = 0;
          t = edge[edgex[a]].pred;
          for (g = nodes[t].slist; g >= 0; g = edge[g].slink)
            if (g != edgex[a])
              { q = edge[g].succ;
                if (nodes[q].post < 0)
                  matrx[index[t]][index[q]] = 1;
                if (nodes[q].bpos < min)
                  queue[qtop++] = q;
              }
          while (qtop > 0)
            { p = queue[--qtop];
              for (g = nodes[p].slist; g >= 0; g = edge[g].slink)
                { q = edge[g].succ;
                  if (nodes[q].post < 0)
                    matrx[index[t]][index[q]] = 1;
                  if (nodes[q].bpos < min)
                    queue[qtop++] = q;
                }
            }
        }
    }

    { int a, b, p, x;
      int bmax;

      bmax = -(nmer+2);
      for (a = 0; a < fnum; a++)
        { p = edge[edgex[a]].pred;
          if (nodes[p].post < 0)
            nodes[p].post = -(nodes[p].post+1);

          for (b = 0; b < fnum; b++)
            if (matrx[a][b])
              break;
          if (b < fnum)
            lowst[a] = 0;
          else
            { x = nodes[p].bpos;
              if (x >= 0 || x > bmax)
                { target = a;
                  bmax = x;
                }
              lowst[a] = 1;
            }
        }
    }
 
#ifdef SHOW_FOLDING
    { int a, b;

      printf("  Merge target = %d (%d)\n",target,edge[edgex[target]].pred);
      for (a = 0; a < fnum; a++)
        { printf("  ");
          for (b = 0; b < fnum; b++)
            printf(" %1d",matrx[a][b]);
          if (lowst[a])
            printf(" M");
          else
            printf(" E->%d",target);
          printf("\n");
        }
    }
#endif

  }    //  End matrix block

  if (target < 0)
    return (-1);

  { int a, s, p, q, e, f, g, h, j;

    e = edgex[target];
    s = edge[e].succ;
    p = edge[e].pred;
    for (a = 0; a < fnum; a++)
      { if (a == target)
          continue;
        if (lowst[a])
          {
            //  s.pred -= f

            g = -1;
            for (f = nodes[s].plist; f >= 0; g = f, f = edge[f].plink)
              if (f == edgex[a])
                break;
            if (g < 0)
              nodes[s].plist = edge[f].plink;
            else
              edge[g].plink = edge[f].plink;
            q = edge[f].pred;

            nodes[q].map = nodes[p].map;
            if (f == nodes[q].opte)
              nodes[p].opte = e;
            else if (nodes[q].opte >= 0)
              nodes[p].opte = nodes[q].opte;

            //  q.succ -= f, q.succ.pred = p

            j = -1;
            for (h = nodes[q].slist; h >= 0; h = edge[h].slink)
              if (h == f)
                { if (j < 0)
                    nodes[q].slist = edge[f].slink;
                  else
                    edge[j].slink = edge[f].slink;
                  edge[e].wgt += edge[f].wgt;
                }
              else
                { edge[h].pred = p;
                  j = h;
                }

            if (q != p)
              {
                //  p.succ += q.succ

                if (j >= 0)
                  { edge[j].slink = nodes[p].slist;
                    nodes[p].slist = nodes[q].slist;
                    nodes[q].slist = -1;
                  }
 
                //  q.pred.succ = p; p.pred += q.pred

                j = -1;
                for (h = nodes[q].plist; h >= 0; h = edge[h].plink)
                  { edge[h].succ = p;
                    j = h;
                  }
                if (j >= 0)
                  { edge[j].plink = nodes[p].plist;
                    nodes[p].plist = nodes[q].plist;
                    nodes[q].plist = -1;
                  }
              }
          }

        else
          {
            //  s.pred -= f

            g = -1;
            for (f = nodes[s].plist; f >= 0; g = f, f = edge[f].plink)
              if (f == edgex[a])
                break;
            if (g < 0)
              nodes[s].plist = edge[f].plink;
            else
              edge[g].plink = edge[f].plink;

            //  p.pred += f with label epsilon

            edge[e].wgt   += edge[f].wgt;
            edge[f].plink  = nodes[p].plist;
            nodes[p].plist = f;
            edge[f].succ   = p;
            edge[f].label  = 4;

            if (f == nodes[edge[f].pred].opte)
              nodes[p].opte = e;
          }
      }

    return (p);
  }
}

#ifdef FORWARD_FOLD

static int ffold(int v, int s, int cnum, int nmer, Node *nodes, Edge *edge)
{ int target;
  int edgex[cnum];
  int lowst[cnum];
  int max;
  int fnum;

  { int index[nmer];          //  Start matrix block
    int matrx[cnum][cnum];

    { int p, c, e, g, h, j;

#ifdef SHOW_FOLDING
      printf("Forward fold test:\n");
#endif
      max = v;
      c   = 0;
      for (e = nodes[v].slist; e >= 0; e = edge[e].slink)
        if (edge[e].label == s)
          { p = edge[e].succ;
#ifdef SHOW_FOLDING
            printf("  %d->%d (%d) %d\n",v,p,nodes[p].post,nodes[p].rpos);
#endif
            if (nodes[p].post >= 0)
              { nodes[p].post = -(nodes[p].post+1);
                edgex[c] = e;
                index[p] = c++;
                if (p > max)
                  max = p;
                g = e;
              }

            //  If multi-edge to p (this is 2nd or > instance) then remove the edge
            //    and add its weight to the 1st instance.

            else
              { edge[g].slink = edge[e].slink;
                edge[edgex[index[p]]].wgt += edge[e].wgt;
                j = -1;
                for (h = nodes[p].plist; h >= 0; j = h, h = edge[h].plink)
                  if (h == e)
                    { if (j < 0)
                        nodes[p].plist = edge[e].plink;
                      else
                        edge[j].plink = edge[e].plink;
                    }
                }
          }
        else
          g = e;

      fnum = c;
      if (fnum == 1)
        { p = edge[edgex[0]].succ;
          nodes[p].post = -(nodes[p].post+1);
          return (-1);
        }
    }

    { int a, b;

      for (a = 0; a < fnum; a++)
        for (b = 0; b < fnum; b++)
          matrx[a][b] = 0;
    }
 
    { int queue[MAXLEN], qtop;
      int a, t, p, q, g;

      while (max < nmer && nodes[max].map != max)
        max += 1;
      for (a = 0; a < fnum; a++)
        { qtop = 0;
          queue[qtop++] = t = edge[edgex[a]].succ;
          while (qtop > 0)
            { p = queue[--qtop];
              for (g = nodes[p].slist; g >= 0; g = edge[g].slink)
                { q = edge[g].succ;
                  if (nodes[q].post < 0)
                    matrx[index[q]][index[t]] = 1;
                  if (q < max)
                    queue[qtop++] = q;
                }
            }
        }
    }

    { int a, b, p;
      int rmin;

      rmin = INT32_MAX;
      for (a = 0; a < fnum; a++)
        { p = edge[edgex[a]].succ;
          if (nodes[p].post < 0)
            nodes[p].post = -(nodes[p].post+1);

          for (b = 0; b < fnum; b++)
            if (matrx[a][b])
              break;
          if (b < fnum)
            lowst[a] = 0;
          else
            { if (nodes[p].rpos < rmin)
                { target = a;
                  rmin = nodes[p].rpos;
                }
              lowst[a] = 1;
            }
        }
    }
 
#ifdef SHOW_FOLDING
    { int a, b;

      printf("  Merge target = %d (%d)\n",target,edge[edgex[target]].succ);
      for (a = 0; a < fnum; a++)
        { printf("  ");
          for (b = 0; b < fnum; b++)
            printf(" %1d",matrx[a][b]);
          if (lowst[a])
            printf(" M");
          else
            printf(" E->%d",target);
          printf("\n");
        }
    }
#endif

  }    //  End matrix block

  if (target < 0)
    return (-1);

  { int a, s, p, q, e, f, g, h, j;

    e = edgex[target];
    s = edge[e].pred;
    p = edge[e].succ;
    for (a = 0; a < fnum; a++)
      { if (a == target)
          continue;
        if (lowst[a])
          {
            //  s.succ -= f

            g = -1;
            for (f = nodes[s].slist; f >= 0; g = f, f = edge[f].slink)
              if (f == edgex[a])
                break;
            if (g < 0)
              nodes[s].slist = edge[f].slink;
            else
              edge[g].slink = edge[f].slink;
            q = edge[f].succ;

            nodes[q].map = nodes[p].map;

            //  q.pred -= f, q.pred.succ = p

            j = -1;
            for (h = nodes[q].plist; h >= 0; h = edge[h].plink)
              if (h == f)
                { if (j < 0)
                    nodes[q].plist = edge[f].plink;
                  else
                    edge[j].plink = edge[f].plink;
                  edge[e].wgt += edge[f].wgt;
                }
              else
                { edge[h].succ = p;
                  j = h;
                }

            if (q != p)
              {
                //  p.pred += q.pred

                if (j >= 0)
                  { edge[j].plink = nodes[p].plist;
                    nodes[p].plist = nodes[q].plist;
                    nodes[q].plist = -1;
                  }
 
                //  q.succ.pred = p; p.succ += q.succ

                j = -1;
                for (h = nodes[q].slist; h >= 0; h = edge[h].slink)
                  { edge[h].pred = p;
                    j = h;
                  }
                if (j >= 0)
                  { edge[j].slink = nodes[p].slist;
                    nodes[p].slist = nodes[q].slist;
                    nodes[q].slist = -1;
                  }
              }
          }

        else
          {
            //  s.succ -= f

            g = -1;
            for (f = nodes[s].slist; f >= 0; g = f, f = edge[f].slink)
              if (f == edgex[a])
                break;
            if (g < 0)
              nodes[s].slist = edge[f].slink;
            else
              edge[g].slink = edge[f].slink;

            //  p.succ += f with label epsilon

            edge[e].wgt   += edge[f].wgt;
            edge[f].slink  = nodes[p].slist;
            nodes[p].slist = f;
            edge[f].pred   = p;
            edge[f].label  = 4;
          }
      }

    return (p);
  }
}

#endif


/****************************************************************************************\
*                                                                                        *
*  CONSENSUS FINDER                                                                      *
*                                                                                        *
\****************************************************************************************/

static int above_rail(int *map, int rail, int len)
{ int k;

  k = rail/2;
  if (k >= len)
    k = len-1;
  while (k > 0 && map[k] > rail)
    k -= 1;
  while (k < len && map[k] < rail)
    k += 1;
  return (k);
}

static int below_rail(int *map, int rail, int len)
{ int k;

  k = rail/2;
  while (k < len && map[k] < rail)
    k += 1;
  if (k >= len)
    k = len-1;
  while (k > 0 && map[k] > rail)
    k -= 1;
  return (k);
}

int multi(int nseq, int nchr, int kmer, int powr, char *seq[], int len[], int rseq, int force,
          char *consensus, Alt_Graph **p_graph)
{ static int trial;
  static Alt_Graph Graph1, Graph2;
  static short    *Ftx = NULL;
  static Links    *Pre = NULL;
  static int       Last_Graph = 0;
  static int       Max_Alive = 0;
  static int       Max_Aedge = 0;

  static int64   Max_Work = 0;
  static Edge   *edge = NULL;
  static Patch  *patch;
  static int   **amap, *apos;

  (void) trial;

  { int64 bytes;

    bytes = (sizeof(int) + sizeof(Patch) + sizeof(Edge))*nchr + sizeof(int *)*nseq;
    if (bytes > Max_Work)
      { Max_Work = 1.1*bytes + 5000;
        edge = (Edge *) Realloc(edge,Max_Work,"Work Storage for Multi");
        if (edge == NULL)
          exit (1);
      }
    patch = (Patch *) (edge + nchr);
    apos  = (int *) (patch + nchr);
    amap  = (int **) (apos + nchr);
  }

  Graph _G, *G = &_G;
  int     map[powr+1];
  int     nrail, nmer, nedg, ncmp, cmax;
  int     clen;
  int     alive, aedge;

  static int     MaxNodes, MaxComps;
  static Node   *nodes = NULL;
  static Bundle *comps = NULL;

  Alt_Graph *graph;

  (void) print_graph;
  (void) print_fancy;
  (void) print_dot;
  (void) print_alt;
  (void) display_align;

  VERTEX_MIN = .05 * nseq;
  if (VERTEX_MIN < 2)
    VERTEX_MIN = 2;

#ifdef VERBOSE
    printf("\nThere are %d seqs of average length %d\n",nseq,nchr/nseq);
    fflush(stdout);
#endif

  //  Build the alignment rail against sequence REF_SEQ (may be more than 1, and not fixed)

  { int   n, q;
    int   tlen, rlen;
    char *ref;

    rlen = len[rseq];
    ref  = seq[rseq];

    q = 0;
    for (n = 0; n < nseq; n++)
      { tlen = len[n];
        amap[n] = apos + q;
#ifdef SHOW_ALIGNMENT
        printf("\nVersus Seq %d\n",n);
        Compute_Rail(ref,seq[n],rlen,tlen,apos+q,1);
#else
        Compute_Rail(ref,seq[n],rlen,tlen,apos+q,0);
#endif
        q += tlen;
      }

    nrail = 2*(rlen+1);

    // display_align(nseq,len,seq,nrail,amap);

#ifdef SHOW_RAIL
    { int j;

      printf("\nMap:\n");
      q = 1;
      for (j = 0; q; j++)
        { q = 0;
          for (n = 0; n < nseq; n++)
            if (j < len[n])
              { q = 1;
                printf(" %5.1f",amap[n][j]/2.-1.);
              }
            else
              printf("      ");
          printf("\n");
        }
      fflush(stdout);
    }
#endif
  }

  //  Build vertices of graph = one for each useful k-mer and its list of seq/pos occurrences

  { int   n, l, c, j, m, p, x;
    char *s;
    int  *a;
    int   pbuck[nrail];

    for (x = 0; x < nrail; x++)
      pbuck[x] = -1;
    for (c = 0; c <= powr; c++)
      map[c] = 0;

    nmer = 1;
    p = 0;
    for (n = 0; n < nseq; n++)
      { a = amap[n];
        s = seq[n];
        l = len[n];
        c = 0;
        for (j = 0; j < l; j++)
          { c = ((c << 2) | s[j]) & powr;
            x = a[j];
            patch[p].seq   = n; 
            patch[p].pos   = j; 
            patch[p].label = c;
            patch[p].next  = pbuck[x];
            pbuck[x]       = p++; 

            map[c] += 1;
            if (map[c] == VERTEX_MIN)
              nmer += 1;
          }
      }

#ifdef VERBOSE
    printf("\nThere are initially %d %d-mers that occur %d-or-more times\n",nmer,kmer,VERTEX_MIN);
    fflush(stdout);
#endif

    if (nmer > MaxNodes)
      { MaxNodes = 1.2*nmer + 500;
        nodes = (Node *) Realloc(nodes,sizeof(Node)*(MaxNodes+1),"Allocating DeBruijn nodes");
        if (nodes == NULL)
          exit (1);
      }

    nodes[0].code = 0;
    nodes[0].post = 0;
    nodes[0].rpos = 0;
    nodes[0].wgt  = nseq;

    m = 1;
    for (c = 0; c <= powr; c++)
      if (map[c] >= VERTEX_MIN)
        { nodes[m].code = c;
          nodes[m].post = -1;
          map[c] = m++;
        }
      else
        map[c] = -1;

    for (x = nrail-1; x >= 0; x--)
      { for (p = pbuck[x]; p >= 0; p = j)
          { m = map[patch[p].label];
            j = patch[p].next;
            if (m >= 0)
              { patch[p].next = nodes[m].post;
                nodes[m].post = p;
                patch[p].label = x;
              }
          }
      }
  }

  G->nseq  = nseq;
  G->nmer  = nmer;
  G->powr  = powr;
  G->kmer  = kmer;
  G->nodes = nodes;
  G->patch = patch;

  //  Split nodes based on the alignment rail

  { int n, xmer, omer;

    //  Prepass to determine splitting of each nmer

    xmer = 1;
    omer = 1;
    for (n = 1; n < nmer; n++)
      { Patch *p;
        int    c, x, m;

        m = xmer;
        c = 0;
        x = -2;
        for (p = patch + nodes[n].post; p >= patch; p = patch + p->next)
          { if (p->label == x)
              c += 1;
            else
              { if (c >= VERTEX_MIN)
                  xmer += 1;
                c = 1;
                x = p->label;
              }
          }
        if (c >= VERTEX_MIN)
          xmer += 1;
        if (xmer > m)
          nodes[omer++] = nodes[n];
      }

    if (xmer > MaxNodes)
      { MaxNodes = 1.2*xmer + 500;
        G->nodes = 
           nodes = (Node *) Realloc(nodes,sizeof(Node)*(MaxNodes+1),"Allocating DeBruijn nodes");
        if (nodes == NULL)
          exit (1);
      }

    //  Split nodes based on class labels and prepare to bucket sort on label

#ifdef SHOW_CLASS
    printf("\nSplit: tossed = %d new = %d\n\n",nmer-omer,xmer); fflush(stdout);
#endif

    { Node temp[xmer];
      int  nbuck[nrail];

      for (n = 0; n < nrail; n++)
        nbuck[n] = -1;

      xmer = omer;
      cmax = 0;
      for (n = 1; n < omer; n++)
        { Patch *p, *q, *r;
          int    c, x, first;

#ifdef SHOW_CLASS
          print_row(G,n,amap);
          printf(" %3d Original\n",n);
          fflush(stdout);
#endif

          first = 1;
          for (p = patch + nodes[n].post; p >= patch; p = q)
            { r = p;
              c = 1;
              x = p->label;
              for (q = patch + p->next; q >= patch && q->label == x; q = patch + q->next)
                { r = q;
                  c += 1;
                }
              if (c < VERTEX_MIN)
                continue;

              r->next = -1;
              if (first)
                { temp[n].post = p-patch;
                  temp[n].wgt  = c;
                  temp[n].code = nodes[n].code;
                  temp[n].rpos = x;
                  temp[n].slist = nbuck[x];
                  nbuck[x] = n;
#ifdef SHOW_CLASS
                  G->nodes = temp;
                  print_row(G,n,NULL);
                  printf(" [%d]\n",n);
                  fflush(stdout);
                  G->nodes = nodes;
#endif
                  first = 0;
                }
              else
                { temp[xmer].post = p-patch;
                  temp[xmer].wgt  = c;
                  temp[xmer].code = nodes[n].code;
                  temp[xmer].rpos = x;
                  temp[xmer].slist = nbuck[x];
                  nbuck[x] = xmer;
#ifdef SHOW_CLASS
                  G->nodes = temp;
                  print_row(G,xmer,NULL);
                  printf(" [%d]\n",xmer);
                  fflush(stdout);
                  G->nodes = nodes;
#endif
                  xmer += 1;
                }

              if (c > cmax)
                cmax = c;
            }
#ifdef SHOW_CLASS
          printf("\n");
#endif
        }

      //  Bucket sort on rail position

      xmer = 1;
      for (n = 0; n < nrail; n++)
        { int b;

          for (b = nbuck[n]; b >= 0; b = temp[b].slist)
            nodes[xmer++] = temp[b];
        }

      G->cmax = cmax;
      G->nmer = nmer = xmer;

      nodes[nmer].code = 0;         //  Start to add in terminal node
      nodes[nmer].post = 0;
      nodes[nmer].rpos = nrail;
      nodes[nmer].wgt  = nseq;

#ifdef VERBOSE
      printf("\nAfter splitting there are %d %d-mers\n",nmer,kmer);
      fflush(stdout);
#endif
    }
  }

  // Histogram edge weights and compute edge weight threshold

  static int64   Max_Temp = 0;
  static int    *TBlock = NULL;

  { int64 bytes;

    bytes = sizeof(int)*(nchr+3*nmer+cmax+2) + sizeof(int *)*(nseq+1);
    if (bytes > Max_Temp)
      { Max_Temp = 1.1*bytes + 5000;
        TBlock = (int *) Realloc(TBlock,Max_Temp,"Work Storage for Multi");
        if (TBlock == NULL)
          exit (1);
      }
  }

  { int  **list;
    int   *_list;
    int   *count;
    int   *hist;
    int   *edgep;
    int   *nomap;
    int    n, v, *s;
    Patch *p;
    int    sum;

    list  = (int **) TBlock;
    _list = (int *) (list + (nseq+1));
    count = _list + nchr;
    hist  = count + (nmer+1);
    edgep = hist + (cmax+1);
    nomap = edgep + nmer;

    list[0] = _list;
    for (n = 0; n < nseq; n++)
      { list[n+1] = list[n] + len[n];
        for (s = list[n]; s < list[n+1]; s++)
          *s = -1;
      }
    count[0] = 0;
    for (n = 1; n < nmer; n++)
      { for (p = patch+nodes[n].post; p >= patch; p = patch+p->next)
          list[p->seq][p->pos] = n;
        count[n] = 0;
      }

    for (v = 0; v <= cmax; v++)
      hist[v] = 0;

    nedg = 0;
    for (n = 1; n < nmer; n++)
      { for (p = patch+nodes[n].post; p >= patch; p = patch+p->next)
          { if (p->pos == 0)
              v = 0;
            else
              v = list[p->seq][p->pos-1];
            if (v == n)
              v = -1;
            p->label = v;
            if (v < 0)
              continue;
            count[v] += 1;
          }
        for (p = patch+nodes[n].post; p >= patch; p = patch+p->next)
          { v = p->label;
            if (v >= 0 && count[v] > 0)
              { hist[count[v]] += 1;
                count[v] = 0;
              }
          }
      }

    for (n = 0; n < nseq; n++)        //  Edges to terminal node
      { v = list[n][len[n]-1];
        if (v < 0)
          continue;
        count[v] += 1;
      }
    for (n = 0; n < nseq; n++)
      { v = list[n][len[n]-1];
        if (v >= 0 && count[v] > 0)
          { hist[count[v]] += 1;
            count[v] = 0;
          }
      }

    sum = 0;
    for (v = cmax; v >= 2; v--)
      { sum += hist[v];
        if (sum >= THRESH_COUNT)
          break;
      }
    if (v == 1)
      sum += hist[1];
    EDGE_MIN = v;

#ifdef SHOW_HISTOGRAM
    printf("\nHistogram of Edge Weights\n");
    for (v = cmax; v >= 2; v--)
      if (hist[v] > 0)
        break;
    if (v >= 1000)
      { for (n = (v/1000)*1000; n >= 1000; n -= 1000)
          { sum = 0;
            while (v >= n)
              sum += hist[v--];
            printf(" %4d: %8d\n",n,sum);
          }
      }
    if (v >= 100)
      { for (n = (v/100)*100; n >= 100; n -= 100)
          { sum = 0;
            while (v >= n)
              sum += hist[v--];
            printf(" %4d: %8d\n",n,sum);
          }
      }
    if (v >= 10)
      { for (n = (v/10)*10; n >= 10; n -= 10)
          { sum = 0;
            while (v >= n)
              sum += hist[v--];
            printf(" %4d: %8d\n",n,sum);
          }
      }
    for (; v >= 1; v--)
      printf(" %4d: %8d\n",v,hist[v]);
    fflush(stdout);
#endif

#ifdef VERBOSE
    printf("\nEdge threshold set at %d => %d edges\n",EDGE_MIN,sum);
    fflush(stdout);
#endif

  //  Build the edges of the successor graph, wgt of an edge = # of consecutive pairs
  //    between k-mer position lists

    for (n = 0; n <= nmer; n++)
      { count[n] = 0;
        nodes[n].slist = -1;
        nodes[n].plist = -1;
      }

    nedg = 0;
    for (n = 1; n < nmer; n++)
      { for (p = patch+nodes[n].post; p >= patch; p = patch+p->next)
          { v = p->label;
            if (v < 0)
              continue;
            count[v] += 1;
          }
        for (p = patch+nodes[n].post; p >= patch; p = patch+p->next)
          { v = p->label;
            if (v >= 0 && count[v] >= EDGE_MIN)
              { if (count[v] <= cmax)
                  { count[v] = cmax + 1;
                    edge[nedg].succ = n;
                    edge[nedg].pred = v;
                    edge[nedg].wgt  = 1;
                    edge[nedg].label = (nodes[n].code & 0x3);
                    edge[nedg].slink = nodes[v].slist;
                    nodes[v].slist = nedg; 
                    edge[nedg].plink = nodes[n].plist;
                    nodes[n].plist = nedg; 
                    edgep[v] = nedg++;
                  }
                else
                  edge[edgep[v]].wgt += 1;
              }
          }
        for (p = patch+nodes[n].post; p >= patch; p = patch+p->next)
          { v = p->label;
            if (v >= 0)
              count[v] = 0;
          }
      }

    for (n = 0; n < nseq; n++)        //  Edges to terminal node
      { v = list[n][len[n]-1];
        if (v < 0)
          continue;
        count[v] += 1;
      }
    for (n = 0; n < nseq; n++)
      { v = list[n][len[n]-1];
        if (v >= 0 && count[v] >= EDGE_MIN)
          { if (count[v] <= cmax)
              { count[v] = cmax + 1;
                edge[nedg].succ = nmer;
                edge[nedg].pred = v;
                edge[nedg].wgt  = 1;
                edge[nedg].label = 4;
                edge[nedg].slink = nodes[v].slist;
                nodes[v].slist = nedg; 
                edge[nedg].plink = nodes[nmer].plist;
                nodes[nmer].plist = nedg; 
                edgep[v] = nedg++;
              }
            else
              edge[edgep[v]].wgt += 1;
          }
      }

    //  Remove isolated vertices

    nomap[0] = 0;
    v = 1;
    for (n = 1; n < nmer; n++)
      if (nodes[n].plist >= 0 || nodes[n].slist >= 0)
        { nomap[n] = v;
          nodes[v++] = nodes[n];
        }
    nomap[nmer] = v;
    nodes[v] = nodes[nmer];
    nmer = v;

    for (n = 0; n < nedg; n++)
      { edge[n].succ = nomap[edge[n].succ];
        edge[n].pred = nomap[edge[n].pred];
      }

#ifdef VERBOSE
    printf("\nThere are %d edges above threshold and %d vertices adjacent to such edges\n",
           nedg,nmer);
    fflush(stdout);
#endif
  }

  G->nmer = nmer;
  G->edge = edge;
  G->nedg = nedg;

#ifdef GRAPH_VIZ
  print_dot(G,"initial",trial,0);
#endif

#ifdef SHOW_GRAPH
  printf("\nInitial predecessor graph\n");
  print_graph(G,NULL);
#endif

  //  Remerge all identical successor nodes up to a back-edge

  { int n, m, x, e;
    int seen[5];
    int queue[2*(nmer+1)];
    int mark[nmer+1];
    int qtop;

    qtop = 0;
    for (n = nmer-1; n >= 0; n--)
      { queue[qtop++] = n;
        mark[n] = 0;
      }

    for (n = 0; n <= nmer; n++)
      nodes[n].map = n;

    while (qtop > 0)
      { n = queue[--qtop];
        for (x = 0; x < 4; x++)
          seen[x] = 0;
        for (e = nodes[n].slist; e >= 0; e = edge[e].slink)
          if (!mark[edge[e].succ])
            seen[edge[e].label] += 1;
        for (x = 0; x < 4; x++)
          if (seen[x] >= 2)
            if ((m = sfold(n,x,nodes,edge,mark)) >= 0)
              queue[qtop++] = m;
      }
  }

#ifdef GRAPH_VIZ
  print_dot(G,"success",trial,0);
#endif

  //  Find the connected components and for each find all the terminal in/out vertices

  { int n, v, w, e, f, g, c;
    int mark[nmer+1];
    int queue[nmer+1], qtop;
    int elist[nmer+1], ecan;
    int onstack[nmer+1];

    int    xcmp;
    Bundle tcomp[nmer];
    int    max, min, high;
    int    ini, fin;
    int    ealt, vmax, vwgt;
    int    cbeg, cend, best;

    for (n = 0; n <= nmer; n++)
      mark[n] = 0;
    for (n = 0; n <= nmer; n++)
      onstack[n] = 0;

    ncmp = 0;

    for (n = 0; n <= nmer; n++)
      if (mark[n] == 0 && nodes[n].map == n)

        //  Traverse forward and record all endings in otque and the max rpos of said
        //    Mark all traversed vertices 1

        { qtop = 0;
          queue[qtop++] = n;
          mark[n] = 1;
          min = nodes[n].rpos;
          max = -1;
          fin = 0;
          ini = (n == 0);

          vmax = -1;
          vwgt = nodes[n].wgt;
          ealt = n;

          ecan = 0;
          while (qtop > 0)
            { v = queue[--qtop];
              c = 0;
              for (e = nodes[v].slist; e >= 0; e = edge[e].slink)
                { w = edge[e].succ;
                  if (mark[w] <= 1)
                    c += 1;
                  if (mark[w] == 0)
                    { queue[qtop++] = w;
                      mark[w] = 1;
                    }
                }
              if (c == 0)
                { elist[ecan++] = v;
                  if (nodes[v].rpos > max)
                    max = nodes[v].rpos;
                  if (v == nmer)
                    fin = 1;
                }
              if (nodes[v].rpos > vmax || (nodes[v].rpos == vmax && nodes[v].wgt > vwgt))
                { vmax = nodes[v].rpos;
                  vwgt = nodes[v].wgt;
                  ealt = v;
                }
            }

        //  Traverse backwards from the maximal, heaviest ending finding the heaviest beginning
        //    within 1 rail of the minimum n (the nmer's are in order of rpos).
        //    Mark traversed with 2.

          if (ecan == 0)
            cend = ealt;
          else if (fin)
            cend = nmer;
          else
            { best = -1;
              for (g = 0; g < ecan; g++)
                { v = elist[g];
                  if (nodes[v].rpos >= max-4 && nodes[v].wgt > best)
                    { best = nodes[v].wgt;
                      cend = v;
                    }
                }
            }

          qtop = 0;
          queue[qtop++] = cend;
          mark[cend] = 2;

          best = 0;
          while (qtop > 0)
            { v = queue[--qtop];
              c = 0;
              for (e = nodes[v].plist; e >= 0; e = edge[e].plink)
                { w = edge[e].pred;
                  if (mark[w] <= 2)
                    c += 1;
                  if (mark[w] < 2)
                    { queue[qtop++] = w;
                      mark[w] = 2;
                    }
                }
	      if (c == 0 && nodes[v].rpos <= min+4 && nodes[v].wgt > best)
                { best = nodes[v].wgt;
                  cbeg = v;
                }
            }
          if (best == 0)
            cbeg = n;
          else if (ini)
            cbeg = 0;
          min = nodes[cbeg].rpos;
          max = nodes[cend].rpos;

#ifdef SHOW_TRIM
          printf("\nComponent %d: %d -> %d :: %5.1f - %5.1f\n",ncmp,cbeg,cend,min/2.-1.,max/2.-1.);
          fflush(stdout);
#endif

          //  Now keep only those vertices in the component that are on a path from cbeg to cend;
          //    Mark such vertices with a 3.

          ABORT = 0;
          nodes[cend].post = -(nodes[cend].post+1);
          forward(cbeg,nodes,edge,mark,onstack);
          nodes[cend].post = -(nodes[cend].post+1);
          if (ABORT && !force)
             return (0);

          //  Clean up by traversing all vertices with marks 1, 2, or 3, returning
          //    marks of 1's and 2's to 0 and 3's to 4+ncmp.

          qtop = 0;
          queue[qtop++] = cbeg;
          mark[cbeg] = xcmp = 4+ncmp;
          while (qtop > 0)
            { v = queue[--qtop];
              for (e = nodes[v].slist; e >= 0; e = edge[e].slink)
                { w = edge[e].succ;
                  if (mark[w] < 4 && mark[w] > 0)
                    { queue[qtop++] = w;
                      if (mark[w] == 3)
                        mark[w] = xcmp;
                      else
                        { if (w == n)  // Start may not be smallest vertex
                            n -= 1;
                          mark[w] = 0;
                        }
                    }
                }
              for (e = nodes[v].plist; e >= 0; e = edge[e].plink)
                { w = edge[e].pred;
                  if (mark[w] < 4 && mark[w] > 0)
                    { queue[qtop++] = w;
                      if (mark[w] == 3)
                        mark[w] = xcmp;
                      else
                        { if (w == n)
                            n -= 1;
                          mark[w] = 0;
                        }
                    }
                }
            }

          //  Component may be out of order (start was not chosen in last component)

          for (v = ncmp; v > 0 && nodes[cbeg].rpos < nodes[tcomp[v-1].cbeg].rpos; v--)
            tcomp[v] = tcomp[v-1];

          tcomp[v].max   = max;
          tcomp[v].min   = min;
          tcomp[v].cbeg  = cbeg;
          tcomp[v].cend  = cend;
           
#ifdef SHOW_TRIM
          printf("After pruning %d:\n",v);
          w = tcomp[v].cbeg;
          printf("  %3d:%-5.1f ",w,nodes[w].rpos/2.-1.);
          print_mer(G,nodes[w].code);
          printf("\n");
          w = tcomp[v].cend;
          printf("  %3d:%-5.1f ",w,nodes[w].rpos/2.-1.);
          print_mer(G,nodes[w].code);
          printf("\n");
          fflush(stdout);
#endif

          ncmp += 1;
        }

    //  Trim away any components interior to another by marking all
    //    their vertices back to a 0

#ifdef SHOW_TRIM
    printf("\nEliminating components:");
#endif
    xcmp = 1;
    high = tcomp[0].max;
    for (n = 1; n < ncmp; n++)
      { if (tcomp[n].max <= high)
          { int x = 4+n;

            qtop = 0;
            queue[qtop++] = tcomp[n].cbeg;
            mark[tcomp[n].cbeg] = 0;
            while (qtop > 0)
              { v = queue[--qtop];
                for (e = nodes[v].slist; e >= 0; e = edge[e].slink)
                  { w = edge[e].succ;
                    if (mark[w] == x)
                      { queue[qtop++] = w;
                        mark[w] = 0;
                      }
                  }
                for (e = nodes[v].plist; e >= 0; e = edge[e].plink)
                  { w = edge[e].pred;
                    if (mark[w] == x)
                      { queue[qtop++] = w;
                        mark[w] = 0;
                      }
                  }
                nodes[v].slist = -1;
                nodes[v].plist = -1;
              }
#ifdef SHOW_TRIM
            printf(" %d",n);
#endif
            continue;
          }
        high = tcomp[n].max;
        tcomp[xcmp++] = tcomp[n];
      }
#ifdef SHOW_TRIM
    if (xcmp >= ncmp)
      printf(" none");
    printf("\n");
    fflush(stdout);
#endif

    //  Compress the graph and establish permanent component data structure

    for (n = 0; n <= nmer; n++)
      if (mark[n] >= 4)
        { f = -1;
          for (e = nodes[n].slist; e >= 0; e = edge[e].slink)
            if (mark[edge[e].succ] != mark[n])
              { if (f < 0)
                  nodes[n].slist = edge[e].slink;
                else
                  edge[f].slink = edge[e].slink;
              }
            else
              f = e;
          f = -1;
          for (e = nodes[n].plist; e >= 0; e = edge[e].plink)
            if (mark[edge[e].pred] != mark[n])
              { if (f < 0)
                  nodes[n].plist = edge[e].plink;
                else
                  edge[f].plink = edge[e].plink;
              }
            else
              f = e;
        }
      else if (nodes[n].map == n)
        nodes[n].map = -2;

    if (xcmp > MaxComps)
      { MaxComps = 1.2*xcmp + 50;
        comps = (Bundle *) Realloc(comps,sizeof(Bundle)*MaxComps,"Allocating component pool");
        if (comps == NULL)
          exit (1);
      }
    for (n = 0; n < xcmp; n++)
      comps[n] = tcomp[n];

#ifdef SHOW_TRIM
    for (n = 0; n < xcmp; n++)
      printf("Component %d: %d -> %d :: %5.1f - %5.1f\n",
             n,comps[n].cbeg,comps[n].cend,comps[n].min/2.-1.,comps[n].max/2.-1.);
    printf("\n");
#endif

    G->ncmp  = ncmp = xcmp;
    G->comps = comps;
  }

#ifdef SHOW_GRAPH
  printf("\nTrimmed graph\n");
  print_fancy(G,NULL);
#endif

#ifdef GRAPH_VIZ
  print_dot(G,"blue",trial,1);
#endif

  //  Now look for edge folds

  { int n, m, x, e, c;
    int seen[5];
    int queue[nmer+1], qtop;
    int outdeg[nmer+1];

    for (n = 0; n <= nmer; n++)
      nodes[n].bpos = nodes[n].opte = -1;

    for (c = 0; c < ncmp; c++)
      { int best, way;

        x = 0;
        n = comps[c].cbeg;
        while (nodes[n].slist >= 0)
          { nodes[n].bpos = x++;
            best = 0;
            for (e = nodes[n].slist; e >= 0; e = edge[e].slink)
              { m = edge[e].succ;
                if (edge[e].wgt > best || 
                    (edge[e].wgt == best && nodes[m].wgt > nodes[edge[way].succ].wgt))
                  { best = edge[e].wgt;
                    way  = e;
                  } 
              }
            nodes[n].opte = way;
            n = edge[way].succ;
          }
        nodes[n].bpos = x++;
      }

    qtop = 0;
    for (n = 0; n <= nmer; n++)
      { x = 0;
        for (e = nodes[n].slist; e >= 0; e = edge[e].slink)
          x += 1;
        outdeg[n] = x;
        if (x == 0)
          queue[qtop++] = n;
      }

    while (qtop > 0)
      { n = queue[--qtop];
        if (nodes[n].bpos < 0)
          { int best;

            best = nmer+1;
            for (e = nodes[n].slist; e >= 0; e = edge[e].slink)
              { m = edge[e].succ;
                x = nodes[m].bpos;
                if (x < 0)
                  x = -(x+1);
                if (x < best)
                  best = x;
              }
            nodes[n].bpos = -(best+1);
          }
        for (e = nodes[n].plist; e >= 0; e = edge[e].plink)
          { m = edge[e].pred;
            if (--outdeg[m] == 0)
              queue[qtop++] = m;
          }
      }

#ifdef GRAPH_VIZ
  print_dot(G,"trim",trial,1);
#endif

    qtop = 0;
    for (n = nmer; n >= 0; n--)
      queue[qtop++] = n;
    while (qtop > 0)
      { n = queue[--qtop];
        for (x = 0; x < 5; x++)
          seen[x] = 0;
        for (e = nodes[n].plist; e >= 0; e = edge[e].plink)
          seen[edge[e].label] += 1;
        for (x = 0; x < 5; x++)
          if (seen[x] >= 2)
            if ((m = rfold(n,x,seen[x],nmer,nodes,edge)) >= 0)
              queue[qtop++] = m;
      }

#ifdef FORWARD_FOLD

    qtop = 0;
    for (n = nmer; n >= 0; n--)
      queue[qtop++] = n;
    while (qtop > 0)
      { n = queue[--qtop];
        for (x = 0; x < 5; x++)
          seen[x] = 0;
        for (e = nodes[n].slist; e >= 0; e = edge[e].slink)
          seen[edge[e].label] += 1;
        for (x = 0; x < 5; x++)
          if (seen[x] >= 2)
            if ((m = ffold(n,x,seen[x],nmer,nodes,edge)) >= 0)
              queue[qtop++] = m;
      }

#endif
  }

  //  Turn vertex merge map into linked list of merged vertices where representitive
  //    vertex starts the list.

  if (p_graph != NULL)
    { int v, e;

      alive = 0;
      aedge = 0;
      for (v = 0; v <= nmer; v++)    //  Note representatives and give them an empty list
        if (nodes[v].map == v)
          { alive += 1;
            for (e = nodes[v].slist; e >= 0; e = edge[e].slink)
              aedge += 1;
          }
    }

#ifdef MER_LISTS

  { int v, w, e;
    int core[nmer+1]; 

    for (v = 0; v <= nmer; v++)   //  Compress map to a single hop
      if (nodes[v].map >= 0)
        { w = v;
          while (w >= 0 && nodes[w].map != w)
            w = nodes[w].map;
          nodes[v].map = w;
        }

    for (v = 0; v < ncmp; v++)
      { comps[v].cbeg = nodes[comps[v].cbeg].map;
        comps[v].cend = nodes[comps[v].cend].map;
      }

    alive = 0;
    aedge = 0;
    for (v = 0; v <= nmer; v++)    //  Note representatives and give them an empty list
      if (nodes[v].map == v)
        { core[v] = 0;
          nodes[v].map = -1;
          alive += 1;
          for (e = nodes[v].slist; e >= 0; e = edge[e].slink)
            aedge += 1;
        }
      else if (nodes[v].map < 0)
        core[v] = 0;
      else
        core[v] = 1;

    for (v = 0; v <= nmer; v++)   //  For the non-representatives, add them to their rep's list
      if (core[v])
        { w = nodes[v].map;
          nodes[v].map = nodes[w].map;
          nodes[w].map = v;
        }
  }

#endif

#ifdef GRAPH_VIZ
  print_dot(G,"fold",trial,1);
#endif

  { int c, v, e, f, t;
    int max, min;

    t = 0;
    max = 0;
    for (c = 0; c < ncmp; c++)
      { if (c != 0)
          { int s, a, b, d;

            max = nodes[v].rpos;
            min = nodes[comps[c].cbeg].rpos;
            if (min > max)
              { d = (min - max)/2;
#ifdef SHOW_STITCH
                printf(" Overlap %d = %d-%d/2 %d(%d)\n",d,min,max,c,comps[c].cbeg);
#endif
                for (s = 1; s < nseq; s++)
                  { a = above_rail(amap[s],min,len[s]);
                    b = below_rail(amap[s],max,len[s]);
#ifdef SHOW_STITCH
                    { int x;
                      printf("    %d: %d - %d = %d  '",s,a,b,a-b); 
                      for (x = b+1; x <= a; x++)
                        printf("%c",Letter[(int) seq[s][x]]);
                      printf("'\n");
                    }
#endif
                    d += (a-b);
                  }
                d /= nseq;

                comps[c].dist = (d-kmer);
                alive += (d-kmer)-1;
                aedge += d-kmer;
                for (b = 0; b < d-kmer; b++)
                  consensus[t++] = 0;
                if (d < kmer)
                  b = d;
                else
                  b = kmer;
#ifdef SHOW_STITCH
                printf(" Band %d: ",d);
#endif
                a = nodes[comps[c].cbeg].code;
                for (b--; b >= 0; b--)
                  { consensus[t++] = (a >> (b*2)) & 0x3;
#ifdef SHOW_STITCH
                    printf("%c",Letter[(int) consensus[t-1]]);
#endif
                  }
#ifdef SHOW_STITCH
                printf("\n");
#endif
              }
            else
              { comps[c].dist = 1;
                aedge += 1;
              }
          }
        for (v = comps[c].cbeg; nodes[v].slist >= 0; v = edge[f].succ)
          { int m;

            m = 0;
            for (e = nodes[v].slist; e >= 0; e = edge[e].slink)
              m += edge[e].wgt;
            if (m <= .1*nseq && !force)
              return (0);
            f = nodes[v].opte;
            if (nodes[v].rpos >= max)
              { if (edge[f].label < 4)
                  consensus[t++] = edge[f].label;
              }
          }
      }
    consensus[t] = 4;
    clen = t;
  }

  //  Compute the graph of alternatives

  if (p_graph != NULL)
    { int c, v, p, n, m, e;
      int queue[nmer+1], qtop;
      int indeg[nmer+1];
      int num[nmer+1];
      int nvar;

      short *ftx, *ord;
      Links *pre;
   
      if (alive > Max_Alive)
        { Max_Alive = 1.1*alive + 100;
          Ftx = realloc(Ftx,4*sizeof(short)*(Max_Alive+1));
        }
      if (aedge > Max_Aedge)
        { Max_Aedge = 1.1*aedge + 100;
          Pre = realloc(Pre,2*sizeof(Links)*Max_Aedge);
        }
      if (Last_Graph == 0)
        { Last_Graph = 1;
          graph = &Graph1;
          ftx   = Ftx;
          pre   = Pre;
        }
      else // Last_Graph = 1
        { Last_Graph = 0;
          graph = &Graph2;
          ftx   = Ftx + 2*(Max_Alive+1);
          pre   = Pre + Max_Aedge;
        }
      ord = ftx + (alive+1);

      //  Compute the topologically ordered predecessor graph

      for (n = 0; n <= nmer; n++)
        { c = 0;
          for (e = nodes[n].plist; e >= 0; e = edge[e].plink)
            c += 1;
          indeg[n] = c;
        }

      nvar = 0;
      v = 0;
      p = 0;
      for (c = 0; c < ncmp; c++)
        { if (c > 0)
            for (n = 0; n < comps[c].dist; n++)
              { pre[p].vert = v-1;
                pre[p].lett = 0;
                pre[p].wgt  = 0;
                ord[v] = ord[v-1];
                ftx[v++] = p++;
              }
          else
            { ord[0] = 0;
              ftx[v++] = p;
            }

          n = comps[c].cbeg;
          num[n] = v-1;
          qtop = 0;
          for (e = nodes[n].slist; e >= 0; e = edge[e].slink)
            { m = edge[e].succ;
              if (--indeg[m] == 0)
                queue[qtop++] = m;
            }
          while (qtop > 0)
            { n = queue[--qtop];
              num[n] = v;
              ftx[v] = p;
              for (e = nodes[n].slist; e >= 0; e = edge[e].slink)
                { m = edge[e].succ;
                  if (--indeg[m] == 0)
                    queue[qtop++] = m;
                }
              ord[v] = -1;
              for (e = nodes[n].plist; e >= 0; e = edge[e].plink)
                { pre[p].vert = num[edge[e].pred];
                  pre[p].lett = edge[e].label;
                  pre[p].wgt  = edge[e].wgt;
                  if (e == nodes[edge[e].pred].opte)
                    { pre[p].opt = -1;
                      ord[v] = ord[pre[p].vert] + (pre[p].lett != 4);
                      if (p > ftx[v])
                        { Links sw = pre[p];
                          pre[p] = pre[ftx[v]];
                          pre[ftx[v]] = sw;
                        }
                    }
                  else
                    pre[p].opt = 0;
                  p += 1;
                }
              if (ord[v] >= 0)
                { for (n = ftx[v]; n < p; n++)
                    if (pre[n].opt == 0)
                      pre[n].opt = nvar++;
                }
              else
                { for (n = ftx[v]; n < p; n++)
                    if (pre[n].opt == 0)
                      pre[n].opt = -1;
                }
              v += 1;
            }
        }
      ftx[v] = p;

      graph->nvtx = alive;
      graph->nvar = nvar;
      graph->ftx  = ftx;
      graph->pre  = pre;
      graph->ord  = ord;

      // print_alt(graph,"alt",trial);

      *p_graph = graph;
    }

  trial += 1;
  return (clen);
}

static int LEN_SORT(const void *l, const void *r)
{ int x = *((int *) l);
  int y = *((int *) r);

  return (x-y);
}

#ifdef IGNORE_KMER

int Consensus(int nseq, int nchr, char *seq[], int len[],
               char *consen, Alt_Graph **p_graph)
{ int kmer, powr;

#else

int Consensus(int nseq, int nchr, int kmer, int powr, char *seq[], int len[],
              char *consen, Alt_Graph **p_graph)

#endif

  int   ref;
  int   max, ave;
  int   trg, last, rep;
  int   i, best;
  int   alen;

#ifdef IGNORE_KMER
  if (nseq >= 24)
    { kmer = 6;
      powr = 4095;
    }
  else
    { kmer = Kmer_Range[nseq];
      powr = Kmer_Power[nseq];
    }
#endif

  if (nseq == 1)
    { memcpy(consen,seq[0],len[0]);
      if (p_graph != NULL)
        *p_graph = NULL;
      return (len[0]);
    }

  ave = 0;
  max = len[0];
  for (i = 0; i < nseq; i++)
    { ave += len[i];
      if (len[i] > max)
        max = len[i];
    }
  trg = (max + ave/nseq)/2;
  
  { int _srt[1000], *srt, j, x;

    if (nseq < 1000)
      srt = _srt;
    else
      { srt = Malloc(sizeof(int)*nseq,"Allocating median sort array");
        if (srt == NULL)
          exit (1);
      }
    if (nseq < 10)
      for (i = 0; i < nseq; i++)
        { x = len[i];
          for (j = i; j > 0 && srt[j-1] > x; j--)
            srt[j] = srt[j-1];
          srt[j] = x;
        }
    else
      { for (i = 0; i < nseq; i++)
          srt[i] = len[i];
        qsort(srt,nseq,sizeof(int),LEN_SORT);
      }
    if (trg < srt[nseq/2])
      trg = srt[nseq/2];
    if (nseq >= 1000)
      free(srt);
  }

  rep  = 0;
  last = -1;
  while (1)
    { best = 0;
      for (i = 0; i < nseq; i++)
        { if (len[i] <= trg && (len[i] < trg || i > last))
            if (len[i] > best) 
              { best = len[i];
                ref  = i;
              }
        }
      alen = multi(nseq,nchr,kmer,powr,seq,len,ref,best==0||rep==2,consen,p_graph);

      // printf("  Rep %3d : %3d(%3d) : %3d -> %3d\n",rep,ref,best,nseq,alen);

      if (alen != 0)
        return (alen);
      rep += 1;
      trg = len[ref];
      last = ref;
    }
}

void Print_Alt_Graph(Alt_Graph *graph, char *name, int pfx, int sfx)
{ char nbuf[strlen(name)+5];

  Links *pre = graph->pre;
  short *ord = graph->ord;
  short *ftx = graph->ftx;
  int   nvtx = graph->nvtx;
  FILE *output;

  int v, x, c;

  sprintf(nbuf,"%s.dot",name);
  output = fopen(nbuf,"w");
  if (output == NULL)
    { fprintf(stderr,"Print_Alt_Graph: Cannot open %s for writing\n",nbuf);
      return;
    }
  fprintf(output,"digraph {\n");

  sfx = ord[nvtx-1]-sfx;

  for (v = 0; v < nvtx; v++)
    { if (ord[v] >= 0)
        if (ord[v] <= pfx || ord[v] > sfx)
          // fprintf(output," %d [penwidth=3,label=\"%d\",color=\"blue2\"]\n",v,ord[v]);
          fprintf(output," %d [penwidth=3,label=\"%d\",color=\"blue2\"]\n",v,v);
        else
          // fprintf(output," %d [penwidth=3,label=\"%d\",color=\"black\"]\n",v,ord[v]);
          fprintf(output," %d [penwidth=3,label=\"%d\",color=\"black\"]\n",v,v);
      else
        fprintf(output," %d [penwidth=3,color=\"red\"]\n",v);
    }

  for (v = 0; v < nvtx; v++)
    for (x = ftx[v]; x < ftx[v+1]; x++)
      { c = Letter[pre[x].lett];
        fprintf(output,"  %d -> %d",v,pre[x].vert);
        if (pre[x].opt >= 0)
          fprintf(output,"[penwidth=4,weight=1,label=\" %c(%d):%d\",color=\"red\"",
                         c,pre[x].opt,pre[x].wgt);
        else if (pre[x].opt == -1)
          fprintf(output,"[penwidth=4,weight=10,label=\" %c:%d  \",color=\"black\"",c,pre[x].wgt);
        else
          fprintf(output,"[penwidth=4,weight=10,label=\" %c:%d  \",color=\"green4\"",c,pre[x].wgt);
        fprintf(output,"]\n");
        fflush(output);
      }
  fprintf(output,"}\n");
  fflush(output);
  fclose(output);
}

void Num_Variants(Alt_Graph *graph, int phng, int shng, int *padj, int *sadj)
{ Links *pre = graph->pre;
  short *ftx = graph->ftx;
  short *ord = graph->ord;
  int    len = graph->nvtx;

  int v, e, n;
  int pnix, snix;

  shng = ord[len-1] - shng;
  pnix = snix = 0;
  for (v = 0; v < len; v++)
    { n = ord[v];
      if (n >= 0 && n <= phng)
        { for (e = ftx[v]; e < ftx[v+1]; e++)
            if (pre[e].opt >= 0)
              pnix += 1;
        }
      else if (n > shng)
        { for (e = ftx[v]; e < ftx[v+1]; e++)
            if (pre[e].opt >= 0)
              snix += 1;
        }
    }
  *padj = pnix;
  *sadj = snix;
}
