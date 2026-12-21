/*******************************************************************************************
 *
 *  Search an assembly for satellitic repeats
 *
 *  Author:   Gene Myers
 *  Creation: Jan 2024
 *  Last Mod: July 2025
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

#define  PROLOG
#undef   DEBUG_TABLES
#undef   DEBUG_EXTEND_RIGHT
#undef   DEBUG_EXTEND_LEFT
#undef   DEBUG_FIND
#define  TEXT_REPORT

#undef  DUST_SCAN
#undef  DUST_TRIM
#undef DUST_INTERVALS

#define  MIN_SPAN 8

#define TSPACE     100
#define VERSION  "0.5"
#define MBUF_LEN   200  //  Must be even

static char *Usage = "[-v] [-T(8)] [-o<target>] <source:path>[<fa_extn>|<1_extn>|.1gdb]";

static int NTHREADS;
static int VERBOSE;
static int LEN_THRESH;

static char dna[4] = { 'a', 'c', 'g', 't' };

static void Print_Seq(uint8 *seq, int len)
{ int j;

  for (j = 0; j < len; j++)
    printf("%c",dna[seq[j]]);
}

/*******************************************************************************************
 *
 *  DIAGONAL HITS DETECTOR
 *
 ********************************************************************************************/

  //  Thread bundle

typedef struct
   { int         tid;
     int         contig;
     GDB        _gdb, *gdb;
     uint8      *buffer;

     OneFile    *mfile;

     char       *mstr;
     int         mscf;
     int64       moff;
   } S_Bundle;


/*******************************************************************************************
 *
 *  LOW COMPLEXITY INTERVALS
 *
 ********************************************************************************************/

//  Last interval at or above 128 is [right-64,right]
//  Find the first peak at or after the start of the largest
//    suffix interval whose score density is < 2, where
//    scoring starts at right-64 (i.e. the 3-mers add weight
//    proportional to the # of identical 3-mers to the left of it).

static int trim_right(uint8 *seq, int right)
{ int    i, t, score;
  int    count[64], plot[63];

  bzero(count,sizeof(int)*64);
  seq  += right-62;

#ifdef DUST_TRIM
  printf("Forward: %c%c\n",dna[seq[-2]],dna[seq[-1]]);
#endif

  score = 0;
  t = (seq[-2] << 2) | seq[-1];
  for (i = 0; i < 62; i++)
    { t = ((t << 2) | seq[i]) & 0x3f;
      plot[i] = score;
      score += (count[t]++);
#ifdef DUST_TRIM
      printf("%5d: %c: %5d %f6.3 %2d\n",i,dna[seq[i]],score,score/(i+3.),count[t]-1);
#endif
    }
  plot[62] = score;

  for (i = 1; i < 62; i++)
    {
#ifdef DUST_TRIM
      printf("%5d: %4d ? %4d\n",i,score-plot[i],2*(64-i));
#endif
      if (score-plot[i] < 2*(64-i))
        break;
    }
  while (i < 62 && plot[i+1]*(i+2) >= plot[i]*(i+3))
    i += 1;

#ifdef DUST_TRIM
  printf("New = %d\n",i);
#endif
  return ((right-62) + i);
}

//  First interval at or above 128 is [left,left+top] where top may have been trimmed
//    by "trim_right" to be less than left+64 if the total interval <64bp.
//    Pick the boundary in the symmetric way to trim_right.

static int trim_left(uint8 *seq, int left, int len)
{ int    i, t, score;
  int    count[64], plot[63];

  bzero(count,sizeof(int)*64);
  seq  += left;

#ifdef DUST_TRIM
  printf("Reverse: %c%c\n",dna[seq[len-1]],dna[seq[len-2]]);
#endif

  score = 0;
  t = (seq[len-1] << 2) | seq[len-2];
  for (i = len-3; i >= 0; i--)
    { t = ((t << 2) | seq[i]) & 0x3f;
      score += (count[t]++);
      plot[i] = score;
#ifdef DUST_TRIM
      printf("%5d: %c: %5d %f6.3 %2d\n",i,dna[seq[i]],score,(1.*score)/(len-i),count[t]-1);
#endif
    }

  for (i = len-3; i > 0; i--)
    {
#ifdef DUST_TRIM
      printf("%5d: %4d ? %4d\n",i,score-plot[i],2*(i+2));
#endif
      if (score-plot[i] < 2*(i+2))
        break;
    }
  while (i > 0 && plot[i-1]*(len-i) >= plot[i]*(len-i+1))
    i -= 1;

#ifdef DUST_TRIM
  printf("New = %d\n",i);
#endif
  return (left+i);
}
  
static void micro_contig(uint8 *seq, int len, S_Bundle *bundle)
{ OneFile    *mfile   = bundle->mfile;
  int         mscf    = bundle->mscf;
  int64       moff    = bundle->moff;

  //  Find consecutive intervals with dust score >= 128 over a windoe of length
  //    64 (has 62 3-mers).  That is their length normalized score ration is >= 2.
  //    queue is a cricular queue that keeps the 3-mer at its last position module 64,
  //    so that exiting 3-mers do not need to be recalculated.

  if (len >= 64)
    { int    i, t, score;
      int    count[64], queue[64];
      int    left, right;

      score = 0;
      bzero(count,sizeof(int)*64);

      //  Score of first 64bp

      t = (seq[0] << 2) | seq[1];
      for (i = 2; i < 64; i++)
        { t = ((t << 2) | seq[i]) & 0x3f;
          score += (count[t]++);
          queue[i] = t;
#ifdef DUST_SCAN
          printf("%5d: %c: %5d (%03x)\n",i,dna[seq[i]],score,t);
#endif
        }

      //  Incrementally compute score of each position thereafter.

      right = -1;
      for (i = 64; i < len; i++)
        { if (score >= 128)
            { if (i-64 > right)
                { if (right > 0)
                    { right = trim_right(seq,right);
                      left  = trim_left(seq,left,right<left+64?right-left:64);
                      oneInt(mfile,0) = mscf;
                      oneInt(mfile,1) = left + moff;
                      oneInt(mfile,2) = right + moff;
                      oneWriteLine(mfile,'M',0,NULL);
                      oneWriteLine(mfile,'L',2,"LC");
#ifdef DUST_INTERVALS
                      printf("LC interval: %d,%d\n",left,right);
#endif
                    }
                  left = i-64;
                }
              right = i;
            }
          score -= (--count[queue[(i+2)&0x3f]]);   
          t = ((t << 2) | seq[i]) & 0x3f;
          score += (count[t]++);
#ifdef DUST_SCAN
          printf("%5d: %c: %5d (%03x/%03x)\n",i,dna[seq[i]],score,t,queue[(i+2)&0x3f]);
#endif
          queue[i&0x3f] = t;
        }
      if (score >= 128)
        { if (len-64 > right)
            { if (right > 0)
                { right = trim_right(seq,right);
                  left  = trim_left(seq,left,right<left+64?right-left:64);
                  oneInt(mfile,0) = mscf;
                  oneInt(mfile,1) = left + moff;
                  oneInt(mfile,2) = right + moff;
                  oneWriteLine(mfile,'M',0,NULL);
                  oneWriteLine(mfile,'L',2,"LC");
#ifdef DUST_INTERVALS
                  printf("LC interval: %d,%d\n",left,right);
#endif
                }
              left = len-64;
            }
          right = trim_right(seq,len);
          left  = trim_left(seq,left,right<left+64?right-left:64);
          printf("LC interval: %d,%d\n",left,right);
	}
      else if (right > 0)
        { right = trim_right(seq,right);
          left  = trim_left(seq,left,right<left+64?right-left:64);
          oneInt(mfile,0) = mscf;
          oneInt(mfile,1) = left + moff;
          oneInt(mfile,2) = right + moff;
          oneWriteLine(mfile,'M',0,NULL);
          oneWriteLine(mfile,'L',2,"LC");
#ifdef DUST_INTERVALS
          printf("LC interval: %d,%d\n",left,right);
#endif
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

//  Thread to process a contig of a GDB.  Set up thread's personal data structures and
//    then process the contig in 32Kbp blocks overlaping by 8Kbp.  The one exception to
//    this is if a very long satellite whose alignment extends beyond the current 32Kbp
//    block, in which case the next block begins at the end of this alignment.

static void *compress_thread(void *args)
{ S_Bundle *bundle = (S_Bundle *) args;
  uint8    *buffer = bundle->buffer;
  GDB      *gdb    = bundle->gdb;
  int       i, k, clen;
 
  i = bundle->contig;

  Get_Contig(gdb,i,NUMERIC,(char *) buffer);
#ifdef PROLOG
  printf("CONTIG %d\n",i+1);
#endif

  clen = gdb->contigs[i].clen;
  for (k = clen; k < clen+32; k++)
    buffer[k] = 0;

  micro_contig(buffer,clen,bundle);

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
  OneFile   *Mfile;
  char      *TRGT_PATH;
  OneSchema *anoSchema;

  (void) Print_Seq;

  //   Process command line

  { int   i, j, k;
    int   flags[128];
    char *eptr;

    ARG_INIT("FastLC")

    NTHREADS    = 8;
    LEN_THRESH  = 15;
    TRGT_PATH   = NULL;

    j = 1;
    for (i = 1; i < argc; i++)
      if (argv[i][0] == '-')
        switch (argv[i][1])
        { default:
            ARG_FLAGS("v")
            break;
          case 'l':
            ARG_NON_NEGATIVE(LEN_THRESH,"minimum length to report");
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

    VERBOSE   = flags['v'];

    if (argc != 2)
      { fprintf(stderr,"Usage: %s %s\n",Prog_Name,Usage);
        fprintf(stderr,"\n");
        fprintf(stderr,"           <fa_extn> = (.fa|.fna|.fasta)[.gz]\n");
        fprintf(stderr,"           <1_extn>  = any valid 1-code sequence file type\n");
        fprintf(stderr,"      -v: Verbose mode, output statistics as proceed.\n");
        fprintf(stderr,"\n");
        fprintf(stderr,"      -o: Root path of .1aln/.1ano file (default root path of input).\n");
        fprintf(stderr,"      -T: Number of threads to use.\n");
        exit (1);
      }
  }

  //  Get GDB or make a temporary if a fasta

  { char *cpath, *APATH, *AROOT;

    Get_GDB_Paths(argv[1],NULL,&spath,&cpath,0);

    free(cpath);

    units = Get_GDB(gdb,spath,".",NTHREADS,NULL);

    //  Get target root path

    if (TRGT_PATH == NULL)
      { AROOT = strdup(Catenate(Root(spath,NULL),".lc","",""));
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

    anoSchema = make_ANO_Schema();
    Mfile = oneFileOpenWriteNew(Catenate(APATH,"/",AROOT,".1ano"),anoSchema,"ano",1,NTHREADS);

    oneAddProvenance(Mfile,Prog_Name,VERSION,Command_Line);
    oneAddReference(Mfile,gdb->srcpath,1);

    Write_Skeleton(Mfile,gdb);

    free(cpath);
    free(AROOT);
    free(APATH);
  }

  if (VERBOSE)
    { fprintf(stderr,"\n  Database loaded, begin scan of %d contigs\n\n",gdb->ncontig);
      fflush(stderr);
    }

  StartTime();

  { int       i, tid;
    int       done, launch;
    pthread_t threads[NTHREADS];
    S_Bundle  parm[NTHREADS];
    int       tstack[NTHREADS];

    for (i = 0; i < NTHREADS; i++)
      { parm[i].tid   = i;
        parm[i].gdb   = &parm[i]._gdb;
        parm[i]._gdb  = _gdb;
        parm[i]._gdb.seqs = units[i];
        parm[i].buffer  = ((uint8 *) malloc(gdb->maxctg + 35)) + 1;
        parm[i].mfile   = Mfile + i;

        if (parm[i].buffer == NULL)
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

        parm[tid].contig = i;

        if (VERBOSE)
          { if (done >= 0)
              fprintf(stderr,"\r  Launched %3d  Finished %3d",launch,done);
            else
              fprintf(stderr,"\r  Launched %3d  Finished   0",launch);
            fflush(stdout);
          }

        pthread_create(threads+tid,NULL,compress_thread,parm+tid);
        pthread_detach(threads[tid]);
      }

#ifndef DEBUG_THREADS
    pthread_mutex_lock(&TMUTEX);   //  Wait for all the jobs to complete
    while (Tavail < NTHREADS)
      { pthread_cond_wait(&TCOND,&TMUTEX);
        done += 1;
        if (VERBOSE)
          { fprintf(stderr,"\r  Launched %3d  Finished %3d",gdb->ncontig,done);
            fflush(stdout);
          }
      }
    pthread_mutex_unlock(&TMUTEX);
#endif

   if (VERBOSE)
     { fprintf(stderr,"\n");
       fflush(stderr);
     }

    for (i = 0; i < NTHREADS; i++)
      free(parm[i].buffer-1);

    oneFileClose(Mfile);
    oneSchemaDestroy(anoSchema);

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
