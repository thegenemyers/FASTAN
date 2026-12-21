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

#define TSPACE     100
#define VERSION  "0.5"
#define MBUF_LEN   200  //  Must be even

static char *Usage = "[-v] [-T(8)] [-l(15)] [-o<target>] <source:path>[<fa_extn>|<1_extn>|.1gdb]";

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

#define  MIN_SPAN 12


/*******************************************************************************************
 *
 *  EXTENSION BASED ON LEVENSHTEIN
 *
 ********************************************************************************************/

#define  ID_MIN  .875
#define  ID_REG  14  //  ceiling(ID_MIN * 16)

static int GoodX[0x10000];
static int GoodR[0x10000];

static void suffix_positive(int val, int total, int good)
{ if (total == 16)
    GoodX[val] = 1;
  else
    { suffix_positive((0x1<<total)|val,total+1,good+1);
      if (good > ID_MIN*(total+1))
        suffix_positive(val,total+1,good);
    }
}

static void good_region(int val, int bits, int good)
{ if (good < ID_REG)
    { if ((16-bits)+good >= ID_REG)
        { val <<= 1;
          bits += 1;
          good_region(val,bits,good);
          good_region(val+1,bits,good+1);
        }
    }
  else
    { int i;

      val <<= (16-bits);
      for (i = (1<<(16-bits)) - 1; i >= 0; i--)
        GoodR[val+i] = 1;
    }
}

static void Compute_Terminators()
{ int i;

  for (i = 0; i < 0x10000; i++)
    GoodX[i] = GoodR[i] = 0;

  suffix_positive(0,0,0);

  good_region(0,0,0);

#ifdef DEBUG_TABLES
  for (i = 0xffff; i >= 0; i--)
    printf(" %04x: %d %d\n",i,GoodR[i],GoodX[i]);
#endif
}

static int extend_right(uint8 * seq, int slen, uint8 *unit, int ulen, int same)
{ int low, hgh, diff;
  int d, j;
  int y, z;
  int b, c;
  int a, mx;
  int stillgood, reached;
  int bestend, bestdif;

  int    _F[10001], *F = _F+5000;
  uint16 _B[10001], *B = _B+5000;

  z = 0;
  j = 0;
  while (z < slen)
    { if (seq[z] != unit[j])
        break;
      z += 1;
      j += 1;
      if (j >= ulen)
        j = 0;
    }
  F[0] = z;
  B[0] = 0xffff;
  bestend  = z;
  bestdif  = 0;
  stillgood = 1;
#ifdef DEBUG_EXTEND_RIGHT
  printf("Wave  0: %4d\n         %4x\n         %4d\n",F[0],B[0],GoodX[B[0]]);
#endif

  reached = 0;
  low = hgh = 0;
  for (diff = 1; stillgood; diff++)
    { low -= 1;
      hgh += 1;
      y = F[low-1] = F[hgh+1] = F[low] = F[hgh] = -1;
      c = 0;
      mx = 0;
      stillgood = 0;
      for (d = low; d <= hgh; d++)
        { z = y;
          y = F[d];
          b = c;
          c = B[d];
          if (z < y)
            { z = y;
              b = c;
            }
          if (z < F[d+1])
            { z = F[d+1];
              b = B[d+1];
            }
          else
            z += 1;
          b <<= 1;
          j = (z-d) % ulen;
          while (z < slen)
            { if (seq[z] != unit[j])
                break;
              z += 1;
              j += 1;
              b = (b<<1) | 1;
              if (j >= ulen)
                j = 0;
            }
          F[d] = z;
          B[d] = b;
          a = (z<<1)-d;
          if (a > mx)
            mx = a;
          if (GoodR[B[d]])
            { stillgood = 1;
              if (GoodX[B[d]] && z > bestend)
                { bestend = z;
                  bestdif = diff;
                }
            }
          if (z >= slen)
            reached = 1;
        }

#ifdef DEBUG_EXTEND_RIGHT
      printf("Wave %2d-%2d:",low,hgh);
      for (d = low; d <= hgh; d++)
        printf(" %4d",F[d]);
      printf("     <%d>\n           ",mx);
      for (d = low; d <= hgh; d++)
        printf(" %04x",B[d]);
      printf("\n           ");
      a = b = 0;
      for (d = low; d <= hgh; d++)
        { a |= GoodX[B[d]];
          b |= GoodR[B[d]];
          printf("  %1d %1d",GoodR[B[d]],GoodX[B[d]]);
        }
      printf("                         %c %c\n",b?'R':' ',a?'X':' ');
      fflush(stdout);
#endif

      while ((F[low]<<1)-low < mx-20)
        low += 1;
      while ((F[hgh]<<1)-hgh < mx-20)
        hgh -= 1;

      if (reached)
        { if (same)
            { bestend = slen; 
              bestdif = diff;
            }
          break;
        }
    }

#ifdef DEBUG_FIND
  printf("Best = %d Diff = %d\n",bestend,bestdif);
#else
  (void) bestdif;
#endif
  return (bestend);
}

static int extend_left(uint8 * seq, int slen, uint8 *unit, int ulen)
{ int low, hgh, diff;
  int d, j;
  int y, z;
  int b, c;
  int a, mx;
  int stillgood, reached;
  int bestend, bestdif;

  int    _F[10001], *F = _F+5000;
  uint16 _B[10001], *B = _B+5000;

  seq  -= 1;
  unit -= 1;

  z = slen;
  j = ulen;
  while (z > 0)
    { if (seq[z] != unit[j])
        break;
      z -= 1;
      j -= 1;
      if (j <= 0)
        j = ulen;
    }
  F[0] = z;
  B[0] = 0xffff;
  bestend  = z;
  bestdif  = 0;
  stillgood = 1;
#ifdef DEBUG_EXTEND_LEFT
  printf("Wave  0: %4d\n         %4x\n         %4d\n",F[0],B[0],GoodX[B[0]]);
#endif

  reached = 0;
  low = hgh = 0;
  for (diff = 1; stillgood; diff++)
    { low -= 1;
      hgh += 1;
      y = F[low-1] = F[hgh+1] = F[low] = F[hgh] = slen+1;
      c = 0;
      mx = (slen<<1);
      stillgood = 0;
      for (d = hgh; d >= low; d--)
        { z = y;
          y = F[d];
          b = c;
          c = B[d];
          if (z > y)
            { z = y;
              b = c;
            }
          if (z > F[d-1])
            { z = F[d-1];
              b = B[d-1];
            }
          else
            z -= 1;
          b <<= 1;
          j = (z-d) % ulen;
          if (j <= 0)
            j = ulen;
          while (z > 0)
            { if (seq[z] != unit[j])
                break;
              z -= 1;
              j -= 1;
              b = (b<<1) | 1;
              if (j <= 0)
                j = ulen;
            }
          F[d] = z;
          B[d] = b;
          a = (z<<1)-d;
          if (a < mx)
            mx = a;
          if (GoodR[B[d]])
            { stillgood = 1;
              if (GoodX[B[d]] && z < bestend)
                { bestend = z;
                  bestdif = diff;
                }
            }
          if (z <= 0)
            reached = 1;
        }

#ifdef DEBUG_EXTEND_LEFT
      printf("Wave %2d-%2d:",low,hgh);
      for (d = low; d <= hgh; d++)
        printf(" %4d",F[d]);
      printf("     <%d>\n           ",mx);
      for (d = low; d <= hgh; d++)
        printf(" %04x",B[d]);
      printf("\n           ");
      a = b = 0;
      for (d = low; d <= hgh; d++)
        { a |= GoodX[B[d]];
          b |= GoodR[B[d]];
          printf("  %1d %1d",GoodX[B[d]],GoodR[B[d]]);
        }
      printf("                         %c %c\n",b?'R':' ',a?'X':' ');
      fflush(stdout);
#endif

      while ((F[low]<<1)-low > mx+20)
        low += 1;
      while ((F[hgh]<<1)-hgh > mx+20)
        hgh -= 1;

      if (reached)
        break;
    }

#ifdef DEBUG_FIND
  printf("Best = %d Diff = %d\n",slen-bestend,bestdif);
#else
  (void) bestdif;
#endif
  return (slen-bestend);
}


/*******************************************************************************************
 *
 *  EXTENSION BASED ON INDEL TWICE AS EXPENSIVE AS SUBSTITION, ENTIRE PATH MUST SCORE
 *    POSITIVELY.
 *
 ********************************************************************************************/

#define FUSE_ID   .25   //  To fuse score <= .25 * extension length

#define MATCH     0x3    //  scores +1    //  Allows 2 subs or 1del per 8bp
#define MIS_MATCH 0x2    //  scores -9
#define INDEL     0x1    //  socres -9

#define MAT_SCORE 2
#define MIS_SCORE -7
#define IND_SCORE -14

static int GoodX2[0x10000];
static int GoodR2[0x10000];

static void good_region2(int val, int bits, int score)
{ if (score < bits-16)
    return;
  else if (bits >= 16)
    GoodR2[val] = 1;
  else
    { val <<= 2;
      bits += 2;
      good_region2(val|INDEL,bits,score+IND_SCORE);
      good_region2(val|MIS_MATCH,bits,score+MIS_SCORE);
      good_region2(val|MATCH,bits,score+MAT_SCORE);
    }
}

static void suffix_positive2(int val, int bits, int score)
{ uint16 digt;

  if (score < 0)
    return;
  if (bits >= 16)
    GoodX2[val] = 1;
  else
    { digt = (0x1u << bits);
      bits += 2;
      suffix_positive2(val|digt*INDEL,bits,score+IND_SCORE);
      suffix_positive2(val|digt*MIS_MATCH,bits,score+MIS_SCORE);
      suffix_positive2(val|digt*MATCH,bits,score+MAT_SCORE);
    }
}

static void Compute_Terminators2()
{ int i;

  for (i = 0; i < 0x10000; i++)
    GoodR2[i] = GoodX2[i] = 0;

  good_region2(0,0,0);

  suffix_positive2(0,0,0);

#ifdef DEBUG_TABLES
  for (i = 0xffff; i >= 0; i--)
    printf(" %04x: %d %d\n",i,GoodR2[i],GoodX2[i]);
#endif
}

static int extend_right2(uint8 * seq, int slen, uint8 *unit, int ulen, int same, int *bestdif)
{ int low, hgh;
  int diff;
  int d, j;
  int y, z;
  uint16 b, c;
  int a, mx;
  int more;
  int bestend;

  int    _F1[10001], _F2[10001];
  uint16 _B1[10001], _B2[10001];

  int    *F0, *F1, *F2;
  uint16 *B0, *B1, *B2;

  F1 = _F1+5000;
  F2 = _F2+5000;
  B1 = _B1+5000;
  B2 = _B2+5000;

  more = 1;

  z = 0;
  j = 0;
  while (z < slen)
    { if (seq[z] != unit[j])
        break;
      z += 1;
      j += 1;
      if (j >= ulen)
        j = 0;
    }
  F2[0] = z;
  B2[0] = b = 0xffffu;
  bestend = z;
  *bestdif = 0;
#ifdef DEBUG_EXTEND_RIGHT
  printf("\nEXTEND RIGHT:\n");
  printf("Wave  0: 0-0:   %4d\n                %04x\n            %6d %1d\n",
         F2[0],B2[0],GoodR2[B2[0]],GoodX2[B2[0]]);
#endif

  z += 1;
  j = z % ulen;
  b = (b << 2) | MIS_MATCH;
  while (z < slen)
    { if (seq[z] != unit[j])
        break;
      z += 1;
      j += 1;
      b = (b<<2) | MATCH;
      if (j >= ulen)
        j = 0;
    }
  F1[0] = z;
  B1[0] = b;
  if (GoodX2[b])
    { bestend = z;
      *bestdif = 1;
    }
#ifdef DEBUG_EXTEND_RIGHT
  printf("Wave  1: 0-0:   %4d\n                %04x\n            %6d %1d\n",
         F1[0],B1[0],GoodR2[B1[0]],GoodX2[B1[0]]);
#endif

  if (z >= slen)
    more = 0;

  low = hgh = 0;
  for (diff = 2; more; diff++)
    { F0 = F2;
      B0 = B2;
      if ((diff&0x1) == 0)
        { low -= 1;
          hgh += 1;
          F2[low-1] = F2[low] = F2[hgh] = F2[hgh+1] = -2;
          F1[low-1] = F1[low] = F1[hgh] = F1[hgh+1] = -2;
        }
      y = -2;
      c = 0;
      mx = 0;
      for (d = low; d <= hgh; d++)
        { b = (c << 2) | INDEL;
          z = y;
          c = (B1[d] << 2) | MIS_MATCH;
          y = F1[d];
          if (z <= y)
            { z = y;
              b = c;
            }
          c = (B2[d+1] << 2) | INDEL;
          y = F2[d+1];
          if (z+1 < y)
            { z = F2[d+1];
              b = c;
            }
          else
            z += 1;
          if (z >= 0)
            { j = (z-d) % ulen;
              while (z < slen && GoodR2[b])
                { if (seq[z] != unit[j])
                    break;
                  b = (b<<2) | MATCH;
                  z += 1;
                  j += 1;
                  if (j >= ulen)
                    j = 0;
                }
              y = F2[d];
              c = B2[d];
              if (GoodR2[b])
                { if (GoodX2[b] && z > bestend)
                    { bestend = z;
                      *bestdif = diff;
                    }
                  F0[d] = z;
                  B0[d] = b;
                  a = (z<<1)-d;
                  if (a > mx)
                    mx = a;
                  if (z >= slen)
                    { a = diff+2*(((ulen+j)-same)%ulen);
                      if (same >= 0 && a <= FUSE_ID*slen)
                        { bestend = slen+1;
                          *bestdif = a;
                        }
                      more = 0;
                    }
                }
              else
                { F0[d] = -2;
                  B0[d] = 0x0;
                }
            }
          else
            { F0[d] = -2;
              B0[d] = 0x0;
            }
        }

      if (mx == 0)
        break;

#ifdef DEBUG_EXTEND_RIGHT
      printf("Wave %2d: %2d-%2d:",diff,low,hgh);
      for (d = low; d <= hgh; d++)
        if (F0[d] < 0)
          printf("    *");
        else
          printf(" %4d",F0[d]);
      printf("     <%d>\n               ",mx);
      for (d = low; d <= hgh; d++)
        if (F0[d] < 0)
          printf("     ");
        else
          printf(" %04x",B0[d]);
      printf("\n               ");
      a = b = 0;
      for (d = low; d <= hgh; d++)
        { a |= GoodX2[B0[d]];
          b |= GoodR2[B0[d]];
          if (F0[d] < 0)
            printf("     ");
          else
            printf("  %1d %1d",GoodR2[B0[d]],GoodX2[B0[d]]);
        }
      printf("                         %c %c\n",b?'R':' ',a?'X':' ');
      fflush(stdout);
#endif

      if ((diff&0x1) == 0)
        { while ((F0[low]<<1)-low < mx-20)
            low += 1;
          while ((F0[hgh]<<1)-hgh < mx-20)
            hgh -= 1;
        }

      F2 = F1;
      F1 = F0;
      B2 = B1;
      B1 = B0;
    }

#ifdef DEBUG_FIND
  printf("Rght = %d Diff = %d\n",bestend,*bestdif);
#endif
  return (bestend);
}

static int extend_left2(uint8 * seq, int slen, uint8 *unit, int ulen, int *bestdif)
{ int low, hgh;
  int diff;
  int uoff, amax;
  int d, j;
  int y, z;
  uint16 b, c;
  int a, mx;
  int more;
  int bestend;

  int    _F1[10001], _F2[10001];
  uint16 _B1[10001], _B2[10001];

  int    *F0, *F1, *F2;
  uint16 *B0, *B1, *B2;

  F1 = _F1+5000;
  F2 = _F2+5000;
  B1 = _B1+5000;
  B2 = _B2+5000;

  seq  -= 1;
  unit -= 1;
  uoff = ulen - (slen%ulen);
  amax = 2*slen;

  more = 1;

  z = slen;
  j = ulen;
  while (z > 0)
    { if (seq[z] != unit[j])
        break;
      z -= 1;
      j -= 1;
      if (j <= 0)
        j = ulen;
    }
  F2[0] = z;
  B2[0] = b = 0xffffu;
  bestend = z;
  *bestdif = 0;
#ifdef DEBUG_EXTEND_LEFT
  printf("\nEXTEND LEFT:\n");
  printf("Wave  0: 0-0:   %4d\n                %04x\n            %6d %1d\n",
         F2[0],B2[0],GoodR2[B2[0]],GoodX2[B2[0]]);
#endif

  z -= 1;
  j = (z+uoff) % ulen;
  if (j <= 0)
    j = ulen;
  b = (b << 2) | MIS_MATCH;
  while (z > 0)
    { if (seq[z] != unit[j])
        break;
      z -= 1;
      j -= 1;
      b = (b<<2) | MATCH;
      if (j <= 0)
        j = ulen;
    }
  F1[0] = z;
  B1[0] = b;
  if (GoodX2[b])
    { bestend = z;
      *bestdif = 1;
    }
#ifdef DEBUG_EXTEND_LEFT
  printf("Wave  1: 0-0:   %4d\n                %04x\n            %6d %1d\n",
         F1[0],B1[0],GoodR2[B1[0]],GoodX2[B1[0]]);
#endif

  if (z <= 0)
    more = 0;

  low = hgh = 0;
  for (diff = 2; more; diff++)
    { F0 = F2;
      B0 = B2;
      if ((diff&0x1) == 0)
        { low -= 1;
          hgh += 1;
          F2[low-1] = F2[low] = F2[hgh] = F2[hgh+1] = slen+2;
          F1[low-1] = F1[low] = F1[hgh] = F1[hgh+1] = slen+2;
        }
      y = slen+2;
      c = 0;
      mx = amax;
      for (d = hgh; d >= low; d--)
        { b = (c << 2) | INDEL;
          z = y;
          c = (B1[d] << 2) | MIS_MATCH;
          y = F1[d];
          if (z >= y)
            { z = y;
              b = c;
            }
          c = (B2[d-1] << 2) | INDEL;
          y = F2[d-1];
          if (z-1 > y)
            { z = F2[d-1];
              b = c;
            }
          else
            z -= 1;
          if (z <= slen)
            { j = ((z-d)+uoff) % ulen;
              if (j <= 0)
                j = ulen;
              while (z > 0 && GoodR2[b])
                { if (seq[z] != unit[j])
                    break;
                  b = (b<<2) | MATCH;
                  z -= 1;
                  j -= 1;
                  if (j <= 0)
                    j = ulen;
                }
              y = F2[d];
              c = B2[d];
              if (GoodR2[b])
                { if (GoodX2[b] && z < bestend)
                    { bestend = z;
                      *bestdif = diff;
                    }
                  F0[d] = z;
                  B0[d] = b;
                  a = (z<<1)-d;
                  if (a < mx)
                    mx = a;
                  if (z <= 0)
                    more = 0;
                }
              else
                { F0[d] = slen+2;
                  B0[d] = 0x0;
                }
            }
          else
            { F0[d] = slen+2;
              B0[d] = 0x0;
            }
        }

      if (mx == amax)
        break;

#ifdef DEBUG_EXTEND_LEFT
      printf("Wave %2d: %2d-%2d:",diff,low,hgh);
      for (d = low; d <= hgh; d++)
        if (F0[d] > slen)
          printf("    *");
        else
          printf(" %4d",F0[d]);
      printf("     <%d>\n               ",mx);
      for (d = low; d <= hgh; d++)
        if (F0[d] > slen)
          printf("     ");
        else
          printf(" %04x",B0[d]);
      printf("\n               ");
      a = b = 0;
      for (d = low; d <= hgh; d++)
        { a |= GoodX2[B0[d]];
          b |= GoodR2[B0[d]];
          if (F0[d] > slen)
            printf("     ");
          else
            printf("  %1d %1d",GoodR2[B0[d]],GoodX2[B0[d]]);
        }
      printf("                         %c %c\n",b?'R':' ',a?'X':' ');
      fflush(stdout);
#endif

      if ((diff&0x1) == 0)
        { while ((F0[low]<<1)-low > mx+20)
            low += 1;
          while ((F0[hgh]<<1)-hgh > mx+20)
            hgh -= 1;
        }

      F2 = F1;
      F1 = F0;
      B2 = B1;
      B1 = B0;
    }

#ifdef DEBUG_FIND
  printf("Left = %d Diff = %d\n",slen-bestend,*bestdif);
#endif
  return (slen-bestend);
}
  
static void micro_contig(uint8 *seq, int len, S_Bundle *bundle)
{ OneFile    *mfile   = bundle->mfile;
  int         mscf    = bundle->mscf;
  int64       moff    = bundle->moff;

  uint8 *s31;
  int lastr, lastl, lasth, lastd;
  int bumpr, bumpl, diff;
  int same, hit;
  int i, j, k;
  int u, v;
  uint8 unit[6];
  uint8 lastu[6];
  int64 w, m, span_mask;

  w = 0;
  for (i = 0; i < 31; i++)
    w = (w << 2) | seq[i];
  lastr = 0;
  s31 = seq+31;
  span_mask = (0xffffffffffffffffll << (64-2*MIN_SPAN));
  for (i = 0; i < len-MIN_SPAN; i++)
    { hit = 0;
      w = (w << 2) | s31[i];
      m = span_mask;
      for (k = 1; k <= 5; k++)
        { m <<= 2;
          if (((w ^ (w << (2*k))) & m) == 0)
            { for (j = i+MIN_SPAN; j < len; j += 1)
                if (seq[j] != seq[j-k])
                  break;
              j = i + ((j-i)/k)*k;
              if (j-i >= MIN_SPAN)
                { hit = k;
                  break;
                }
            }
        }
      if (hit > 0)
        { for (u = 0; u < hit; u++)
            unit[u] = seq[i+u];
          same = -1;
          if (lastr > 0)
            { if (hit == lasth && hit > 1)
                { for (u = 0; u < hit; u++)
                    { for (v = 0; v < hit; v++) 
                        if (unit[v] != lastu[(v+u)%hit])
                          break;
                      if (v >= hit)
                        break;
                    }
                  if (u < hit)
                    same = u;
                }
#ifdef DEBUG_FIND
              Print_Seq(seq+lastl,lastr-lastl);
              printf(".");
              fflush(stdout);
#endif
            }
#ifdef DEBUG_FIND
          if (i-lastr > 80)
            { Print_Seq(seq+lastr,35);
              printf("...(%d)...",i-lastr);
              Print_Seq(seq+(i-35),35);
            }
          else
            Print_Seq(seq+lastr,i-lastr);
          printf(".");
          Print_Seq(seq+i,j-i);
          if (same >= 0)
            printf(" Same = %d",same);
          printf(" %d\n",hit);
          fflush(stdout);
#endif
          bumpr = 0;
          if (lastr > 0 && lasth > 1)
            bumpr = extend_right2(seq+lastr,i-lastr,lastu,lasth,same,&diff);
          if (lastr+bumpr > i)
            { lastr = j; 
#ifdef DEBUG_FIND
              printf("\nFuse\n\n");
              fflush(stdout);
#endif
              for (u = 0; u < hit; u++)
                lastu[u] = unit[u];
              lastd += diff;
            }
          else
            { bumpl = 0;
              diff  = 0;
              if (hit > 1)
                bumpl = extend_left2(seq+lastr,i-lastr,unit,hit,&diff);
              if (i-bumpl < lastr+bumpr)
                { // if (same >= 0)
                    // printf("WEIRD\n");
                  // printf("OUCH %d\n",(lastr+bumpr)-(i-bumpl));
                  i = lastr+bumpr;
                }
              lastr += bumpr;
              if (lastr > 0 && lastr-lastl >= LEN_THRESH)
                { for (u = 0; u < lasth; u++)
                    lastu[u] = dna[lastu[u]];
                  lastu[lasth] = '\0';
                  oneInt(mfile,0) = mscf;
                  oneInt(mfile,1) = lastl + moff;
                  oneInt(mfile,2) = lastr + moff;
                  oneWriteLine(mfile,'M',0,NULL);
                  oneWriteLine(mfile,'L',lasth,lastu);
                  oneInt(mfile,0) = (100*((lastr-lastl)-lastd))/(lastr-lastl);
                  oneWriteLine(mfile,'X',0,NULL);

#ifdef TEXT_REPORT
                  printf("\nReport %d-%d (%s)^%d.%d @ %d\n   Seq: ",lastl,lastr,lastu,(lastr-lastl)/lasth,(lastr-lastl)%lasth,lastd);
                  Print_Seq(seq+lastl,lastr-lastl);
                  printf("\n");
                  fflush(stdout);
#endif
                }
              lastl = i-bumpl;
              lastr = j;
              lasth = hit;
              for (u = 0; u < hit; u++)
                lastu[u] = unit[u];
              lastd = diff;
            }
          i = j-1;
          w = 0;
          for (k = j; k < j+31; k++)
            w = (w << 2) | seq[k];
        }
    }
  if (lastr > 0)
    { if (lasth > 1)
        lastr += extend_right2(seq+lastr,len-lastr,lastu,lasth,-1,&diff);
      if (lastr-lastl >= LEN_THRESH)
        { for (u = 0; u < lasth; u++)
            lastu[u] = dna[lastu[u]];
          lastu[lasth] = '\0';
          oneInt(mfile,0) = mscf;
          oneInt(mfile,1) = lastl + moff;
          oneInt(mfile,2) = lastr + moff;
          oneWriteLine(mfile,'M',0,NULL);
          oneWriteLine(mfile,'L',lasth,lastu);
          oneInt(mfile,0) = (100*((lastr-lastl)-lastd))/(lastr-lastl);
          oneWriteLine(mfile,'X',0,NULL);

#ifdef TEXT_REPORT
          printf("\nReport %d-%d (%s)^%d.%d @ %d\n   Seq: ",lastl,lastr,lastu,(lastr-lastl)/lasth,(lastr-lastl)%lasth,lastd);
          Print_Seq(seq+lastl,lastr-lastl);
          printf("\n");
          fflush(stdout);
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

    ARG_INIT("FastMICRO")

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
        fprintf(stderr,"\n");
        fprintf(stderr,"      -v: Verbose mode, output statistics as proceed.\n");
        fprintf(stderr,"      -l: Minimum micro-sat length to report.\n");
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
      { AROOT = strdup(Catenate(Root(spath,NULL),".mic","",""));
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

    (void) Compute_Terminators;   // Make sure compiler doesn't complain about unused version
    (void) extend_right;
    (void) extend_left;

    (void) Compute_Terminators2;
    (void) extend_right2;
    (void) extend_left2;

    Compute_Terminators2();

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
