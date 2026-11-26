/*******************************************************************************************
 *
 *  ONEcode .1taco module.  See TACO.h for the representation.
 *
 *  Author:   Chenxi Zhou
 *  Creation: May 2026
 *  Last Mod: November 2026
 *
 ********************************************************************************************/

#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <strings.h>

#include "gene_core.h"
#include "ONElib.h"
#include "GDB.h"
#include "TACO.h"

static char *tacoSchemaText =
  "1 3 def 1 0                    schema for 1taco files\n"
  ".\n"
  "P 4 taco\n"
  ".                              GDB skeleton\n"
  "O g 0                          groups scaffolds into a GDB skeleton\n"
  "G S                            collection of scaffolds constituting a GDB\n"
  "O S 1 6 STRING                 id for a scaffold\n"
  "D G 1 3 INT                    gap of given length\n"
  "D C 1 3 INT                    contig of given length\n"
  ".                              collapse records, one per contig in GDB order\n"
  "O c 2 3 INT 3 INT              contig index (1-based), # of iterations\n"
  "D E 4 3 INT 3 INT 3 INT 3 INT  event: iteration, beg, end (removed span, orig. contig coords), unit\n"
  "D D 1 3 DNA                    bases first removed by the preceding event\n"
  "D R 1 3 DNA                    residual contig after the last iteration\n"
;

OneSchema *make_TACO_Schema()
{ return (oneSchemaCreateFromText(tacoSchemaText)); }


/*******************************************************************************************
 *
 *  RECORD MEMORY
 *
 ********************************************************************************************/

void Init_TACO_Contig(TACO_CONTIG *tc)
{ bzero(tc,sizeof(TACO_CONTIG)); }

void Free_TACO_Contig(TACO_CONTIG *tc)
{ free(tc->events);
  free(tc->dna);
  free(tc->res);
  free(tc->sbuf[0]);
  free(tc->sbuf[1]);
  free(tc->xbuf);
  bzero(tc,sizeof(TACO_CONTIG));
}

static void grow_events(TACO_CONTIG *tc, int n)
{ if (n > tc->emax)
    { tc->emax   = 1.2*n + 64;
      tc->events = (TACO_EVENT *) Realloc(tc->events,sizeof(TACO_EVENT)*tc->emax,"TACO events");
    }
}

static char *grow_dna(char *buf, int64 *max, int64 n)
{ if (n+1 > *max)
    { *max = 1.2*n + 1024;
      buf  = (char *) Realloc(buf,*max,"TACO sequence");
    }
  return (buf);
}

static void grow_segs(TACO_CONTIG *tc, int n)
{ if (n > tc->smax)
    { tc->smax    = 1.2*n + 64;
      tc->sbuf[0] = (TACO_SEG *) Realloc(tc->sbuf[0],sizeof(TACO_SEG)*tc->smax,"TACO segments");
      tc->sbuf[1] = (TACO_SEG *) Realloc(tc->sbuf[1],sizeof(TACO_SEG)*tc->smax,"TACO segments");
    }
}


/*******************************************************************************************
 *
 *  THE SWEEP
 *
 *  Visit iterations in increasing order keeping rem = the sorted maximal intervals removed
 *  by earlier iterations.  The bases owned by an event of iteration t are its span minus
 *  rem; afterwards its span is merged into rem.  The bases never removed (the complement of
 *  the final rem) are the residual.  The same walk counts (dlen), extracts (compressor) or
 *  places (decompressor) the owned bases.
 *
 ********************************************************************************************/

#define SWEEP_COUNT    0
#define SWEEP_EXTRACT  1    //  seq -> dna, res
#define SWEEP_FILL     2    //  dna, res -> seq

static int ESORT(const void *l, const void *r)
{ TACO_EVENT *x = (TACO_EVENT *) l;
  TACO_EVENT *y = (TACO_EVENT *) r;

  if (x->iter != y->iter)
    return (x->iter - y->iter);
  return ((x->beg > y->beg) - (x->beg < y->beg));
}

static int SSORT(const void *l, const void *r)
{ TACO_SEG *x = (TACO_SEG *) l;
  TACO_SEG *y = (TACO_SEG *) r;

  return ((x->beg > y->beg) - (x->beg < y->beg));
}

  //  Move bases of [b,e) between seq and the cursor *ptr in dna

static inline void move_bases(int mode, char *seq, char *dna, int64 *ptr, int64 b, int64 e)
{ int64 n = e-b;

  if (n <= 0)
    return;
  if (mode == SWEEP_EXTRACT)
    memcpy(dna + *ptr, seq + b, n);
  else if (mode == SWEEP_FILL)
    memcpy(seq + b, dna + *ptr, n);
  *ptr += n;
}

static int64 sweep(TACO_CONTIG *tc, int mode, char *seq)
{ TACO_EVENT *ev   = tc->events;
  int         nev  = tc->nevent;
  TACO_SEG   *rem, *nxt, *tmp;
  int         nrem, nnxt;
  int64       dptr, rptr, pos;
  int         s, e, i, j, k;

  grow_segs(tc,nev+2);
  rem  = tc->sbuf[0];
  nxt  = tc->sbuf[1];
  nrem = 0;
  dptr = 0;

  for (s = 0; s < nev; s = e)
    { for (e = s+1; e < nev && ev[e].iter == ev[s].iter; e++)
        ;

      //  Owned bases of each event of this iteration = span minus rem

      j = 0;
      for (i = s; i < e; i++)
        { int64 b = ev[i].beg;
          int64 x = ev[i].end;
          int64 start = dptr;

          while (j < nrem && rem[j].end <= b)
            j += 1;
          pos = b;
          for (k = j; k < nrem && rem[k].beg < x; k++)
            { if (rem[k].beg > pos)
                move_bases(mode,seq,tc->dna,&dptr,pos,rem[k].beg);
              if (rem[k].end > pos)
                pos = rem[k].end;
            }
          if (x > pos)
            move_bases(mode,seq,tc->dna,&dptr,pos,x);
          if (mode == SWEEP_COUNT)
            ev[i].dlen = dptr - start;
        }

      //  rem = union(rem, spans of this iteration), kept sorted and maximal

      nnxt = 0;
      i = s;
      j = 0;
      while (i < e || j < nrem)
        { TACO_SEG cur;

          if (j >= nrem || (i < e && ev[i].beg < rem[j].beg))
            { cur.beg = ev[i].beg;
              cur.end = ev[i].end;
              i += 1;
            }
          else
            cur = rem[j++];
          if (nnxt > 0 && cur.beg <= nxt[nnxt-1].end)
            { if (cur.end > nxt[nnxt-1].end)
                nxt[nnxt-1].end = cur.end;
            }
          else
            nxt[nnxt++] = cur;
        }

      tmp = rem; rem = nxt; nxt = tmp;
      nrem = nnxt;
    }

  //  Residual = complement of rem

  if (mode != SWEEP_COUNT)
    { rptr = 0;
      pos  = 0;
      for (k = 0; k < nrem; k++)
        { move_bases(mode,seq,tc->res,&rptr,pos,rem[k].beg);
          pos = rem[k].end;
        }
      move_bases(mode,seq,tc->res,&rptr,pos,tc->clen);
      tc->rlen = rptr;
    }

  return (dptr);
}

int64 Taco_Finish_Events(TACO_CONTIG *tc)
{ qsort(tc->events,tc->nevent,sizeof(TACO_EVENT),ESORT);
  return (sweep(tc,SWEEP_COUNT,NULL));
}

void Taco_Restore(TACO_CONTIG *tc, char *buf)
{ sweep(tc,SWEEP_FILL,buf); }

int Taco_Removed(TACO_CONTIG *tc, int level, TACO_SEG **segs)
{ TACO_SEG *out;
  int       i, n;

  if (level < 0 || level > tc->niter)
    level = tc->niter;

  if (tc->nevent+2 > tc->xmax)
    { tc->xmax = 1.2*(tc->nevent+2) + 64;
      tc->xbuf = (TACO_SEG *) Realloc(tc->xbuf,sizeof(TACO_SEG)*tc->xmax,"TACO segments");
    }
  out = tc->xbuf;

  n = 0;
  for (i = 0; i < tc->nevent && tc->events[i].iter <= level; i++)
    { out[n].beg = tc->events[i].beg;
      out[n].end = tc->events[i].end;
      n += 1;
    }
  qsort(out,n,sizeof(TACO_SEG),SSORT);

  if (n > 0)
    { int m = 0;
      for (i = 1; i < n; i++)
        if (out[i].beg <= out[m].end)
          { if (out[i].end > out[m].end)
              out[m].end = out[i].end;
          }
        else
          out[++m] = out[i];
      n = m+1;
    }

  *segs = out;
  return (n);
}


/*******************************************************************************************
 *
 *  FILE I/O
 *
 ********************************************************************************************/

OneFile *Open_TACO_Read(char *path, OneSchema *schema, GDB *gdb)
{ OneFile *of;

  of = oneFileOpenRead(path,schema,"taco",1);
  if (of == NULL)
    { EPRINTF("Cannot open %s as a .1taco file",path);
      EXIT(NULL);
    }
  if (oneReadLine(of) != 'g')
    { EPRINTF("%s does not start with a GDB skeleton",path);
      oneFileClose(of);
      EXIT(NULL);
    }
  if (Read_Skeleton(of,path,gdb))
    { oneFileClose(of);
      EXIT(NULL);
    }
  return (of);     //  positioned on the first 'c' line (or at end of file)
}

int Taco_Max_Iter(OneFile *of, GDB *gdb)
{ int64 k;
  int   m;

  if (gdb->ncontig <= 0)
    return (0);
  m = 0;
  for (k = 1; k <= gdb->ncontig; k++)
    { if (!oneGoto(of,'c',k) || oneReadLine(of) != 'c')
        return (-1);
      if (oneInt(of,1) > m)
        m = oneInt(of,1);
    }
  if (!oneGoto(of,'c',1) || oneReadLine(of) != 'c')
    return (-1);
  return (m);
}

int Read_TACO_Contig(OneFile *of, GDB *gdb, TACO_CONTIG *tc)
{ int64 dtot, total;
  char  t;

  if (of->lineType != 'c')
    return (0);

  tc->contig = oneInt(of,0) - 1;
  tc->niter  = oneInt(of,1);
  if (tc->contig < 0 || tc->contig >= gdb->ncontig)
    { fprintf(stderr,"%s: Contig index %d out of range at line %lld\n",
                     Prog_Name,tc->contig+1,(long long) of->line);
      exit (1);
    }
  tc->clen   = gdb->contigs[tc->contig].clen;
  tc->nevent = 0;
  tc->rlen   = -1;
  dtot       = 0;

  while ((t = oneReadLine(of)) != 0 && t != 'c')
    switch (t)
    { case 'E':
        grow_events(tc,tc->nevent+1);
        tc->events[tc->nevent].iter = oneInt(of,0);
        tc->events[tc->nevent].beg  = oneInt(of,1);
        tc->events[tc->nevent].end  = oneInt(of,2);
        tc->events[tc->nevent].unit = oneInt(of,3);
        tc->events[tc->nevent].dlen = -1;
        tc->nevent += 1;
        break;
      case 'D':
        { int64 len = oneLen(of);
          tc->dna = grow_dna(tc->dna,&tc->dmax,dtot+len);
          memcpy(tc->dna+dtot,oneDNAchar(of),len);
          dtot += len;
          if (tc->nevent > 0)
            tc->events[tc->nevent-1].dlen = len;
          break;
        }
      case 'R':
        tc->rlen = oneLen(of);
        tc->res  = grow_dna(tc->res,&tc->rmax,tc->rlen);
        memcpy(tc->res,oneDNAchar(of),tc->rlen);
        break;
      default:
        break;
    }
  tc->dtot = dtot;

  //  Consistency check: stored lengths must agree with the event geometry

  { int i;
    int64 *want = (int64 *) Malloc(sizeof(int64)*(tc->nevent+1),"TACO check");

    for (i = 0; i < tc->nevent; i++)
      want[i] = tc->events[i].dlen;
    total = sweep(tc,SWEEP_COUNT,NULL);
    for (i = 0; i < tc->nevent; i++)
      if (want[i] != tc->events[i].dlen)
        break;
    free(want);
    if (i < tc->nevent || total != dtot || tc->rlen != tc->clen - total)
      { fprintf(stderr,"%s: Inconsistent .1taco record for contig %d\n",Prog_Name,tc->contig+1);
        exit (1);
      }
  }

  return (1);
}

void Write_TACO_Contig(OneFile *of, TACO_CONTIG *tc, char *seq)
{ int64 total, dptr;
  int   i;

  total   = sweep(tc,SWEEP_COUNT,NULL);
  tc->dna = grow_dna(tc->dna,&tc->dmax,total);
  tc->res = grow_dna(tc->res,&tc->rmax,tc->clen - total);
  tc->dtot = sweep(tc,SWEEP_EXTRACT,seq);

  oneInt(of,0) = tc->contig+1;
  oneInt(of,1) = tc->niter;
  oneWriteLine(of,'c',0,NULL);

  dptr = 0;
  for (i = 0; i < tc->nevent; i++)
    { TACO_EVENT *ev = tc->events + i;

      oneInt(of,0) = ev->iter;
      oneInt(of,1) = ev->beg;
      oneInt(of,2) = ev->end;
      oneInt(of,3) = ev->unit;
      oneWriteLine(of,'E',0,NULL);
      oneWriteLine(of,'D',ev->dlen,tc->dna+dptr);
      dptr += ev->dlen;
    }

  oneWriteLine(of,'R',tc->rlen,tc->res);
}
