#ifndef _MULTI
#define _MULTI

#define LARGE int

typedef struct
  { short vert;   //  pred/succ vertex on edge
    short lett;   //  letter labeling edge in [0,4] = acgt-
    LARGE wgt;    //  weight of edge as constructed (optional)
    short opt;    //  < 0, on opt path or not terminal variant
  } Links;        //  >= 0, is a terminal variant and allocation # in [0..nvar)

typedef struct
  { int    nvtx;  //  # of vertices
    int    nvar;  //  # of terminal variant edges
    short *ftx;   //  pre[e], e in [ftx[v],ftx[v+1]) are edges into v
    Links *pre;
    short *ord;   //  ord[v] = ordinal # of v on optimal path, -1 if not on path
  } Alt_Graph;

int Compute_Rail(char *aseq, char *bseq, int M, int N, int *map, int show);

int Consensus(int nseq, int nchr, char *seq[], int len[], char *consensus, Alt_Graph **p_graph);

void Print_Alt_Graph(Alt_Graph *graph, char *name, int pfx, int sfx);

void Num_Variants(Alt_Graph *graph, int phng, int shng, int *padj, int *sadj);

#endif // _MULTI
