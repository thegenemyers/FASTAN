/*******************************************************************************************
 *
 *  ONEcode .1taco module.  Routines to read, write and interpret the collapse records
 *    produced by FasTACO (tandem compression).
 *
 *  A .1taco file holds a GDB skeleton followed by one record per contig, in GDB order.
 *  Every collapse event is stored in ORIGINAL contig coordinates: [beg,end) is the span
 *  of the original contig that the event removed (the retained first unit is not part of
 *  it).  Spans of different events are either disjoint or nested (a later iteration can
 *  swallow the collapse point of an earlier one), so the bases removed by iterations 1..M
 *  are simply the union of the spans of the events with iteration <= M.
 *
 *  Each original base is stored exactly once: either in the D-line of the (unique) event
 *  that first removed it, or in the R-line holding the residual contig after the last
 *  iteration.
 *
 *  Author:   Chenxi Zhou
 *  Creation: May 2026
 *  Last Mod: November 2026  (original-coordinate events, per-contig records)
 *
 ********************************************************************************************/

#ifndef _TACO_DEFS

#define _TACO_DEFS

#include "gene_core.h"
#include "ONElib.h"
#include "GDB.h"

/*******************************************************************************************
 *
 *  TACO IN-CORE DATA STRUCTURES
 *
 ********************************************************************************************/

typedef struct
  { int64  beg;     //  [beg,end) span removed, in original contig coordinates
    int64  end;
    int    iter;    //  iteration (1-based) in which the collapse took place
    int    unit;    //  period of the collapsed array (the retained copy)
    int64  dlen;    //  # of bases this event owns (end-beg minus spans nested inside it)
  } TACO_EVENT;

typedef struct
  { int64  beg;
    int64  end;
  } TACO_SEG;

  //  One contig's record.  Buffers are owned by the record and are grown as needed, so a
  //    single record can be reused for every contig of a file.

typedef struct
  { int         contig;   //  0-based contig index in the GDB skeleton
    int64       clen;     //  original contig length (from the skeleton)
    int         niter;    //  # of iterations that produced events

    int         nevent;   //  events[0..nevent), sorted on (iter,beg)
    int         emax;
    TACO_EVENT *events;

    int64       dtot;     //  dna[0..dtot): owned bases of the events, in event order
    int64       dmax;
    char       *dna;

    int64       rlen;     //  res[0..rlen): residual contig after the last iteration
    int64       rmax;
    char       *res;

    int         smax;     //  scratch interval lists used by the sweep
    TACO_SEG   *sbuf[2];

    int         xmax;     //  result list of Taco_Removed (separate from the sweep's)
    TACO_SEG   *xbuf;
  } TACO_CONTIG;


/*******************************************************************************************
 *
 *  TACO ROUTINES
 *
 ********************************************************************************************/

OneSchema *make_TACO_Schema();   //  Make a .1taco schema

void Init_TACO_Contig(TACO_CONTIG *tc);
void Free_TACO_Contig(TACO_CONTIG *tc);

  //  Open the .1taco file path for reading, read its skeleton into gdb, and leave the file
  //    positioned on the first contig record.  Returns NULL on error.

OneFile *Open_TACO_Read(char *path, OneSchema *schema, GDB *gdb);

  //  Return the largest # of iterations of any contig, reading only the 'c' lines through the
  //    binary index, and leave the file positioned on the first contig record again.
  //    Returns -1 if the file cannot be indexed (e.g. ASCII); its position is then undefined.

int Taco_Max_Iter(OneFile *of, GDB *gdb);

  //  Read the next contig record into tc.  Returns 1 if a record was read, 0 at end of file.
  //    Bases in dna and res are lower-case acgt.

int Read_TACO_Contig(OneFile *of, GDB *gdb, TACO_CONTIG *tc);

  //  Write the record for contig tc->contig.  tc->events[0..nevent) must be set (sorted on
  //    (iter,beg)) together with tc->niter and tc->clen; seq holds the original contig in
  //    lower-case acgt.  The owned bases and the residual are extracted from seq.

void Write_TACO_Contig(OneFile *of, TACO_CONTIG *tc, char *seq);

  //  Sort events on (iter,beg) and compute every event's dlen.  Returns the total number
  //    of bases removed.

int64 Taco_Finish_Events(TACO_CONTIG *tc);

  //  Place in *segs the sorted, disjoint, maximal intervals removed by iterations 1..level
  //    (level < 0 or level >= niter means all iterations).  Returns their number.  The
  //    array is owned by tc and is valid until the next Taco_Removed or Read_TACO_Contig on tc
//    (Taco_Restore does not disturb it).

int Taco_Removed(TACO_CONTIG *tc, int level, TACO_SEG **segs);

  //  Rebuild the original contig (tc->clen bases) into buf from dna and res.

void Taco_Restore(TACO_CONTIG *tc, char *buf);

#endif   //  _TACO_DEFS
