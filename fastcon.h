#ifndef _FASTCON
#define _FASTCON

#include "gene_core.h"

  //  Consensus of nseq sequences, the i'th starting at seqs[i] and of length len[i], each
  //    base coded as 0-3 for acgt (e.g. the units of a partitioned tandem repeat).
  //    Returns a NUL-terminated string over 'acgt' that the caller must free, or NULL if
  //    there is no sequence of positive length or memory runs out.
  //    If dot is not NULL also writes the variant graph of each panel to
  //    <dot>.<panel #>.dot (GraphViz).

char *consed(int nseq, uint8 **seqs, int64 *len, char *dot);

#endif // _FASTCON
