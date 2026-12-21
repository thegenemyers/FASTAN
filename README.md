# FasTAN: A Fast Tandem Repeat Finder  

[![install with bioconda](https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg?style=flat)](https://bioconda.github.io/recipes/fastan/README.html)
[![Anaconda-Server Badge](https://anaconda.org/bioconda/fastan/badges/version.svg)](https://anaconda.org/bioconda/fastan)
[![Anaconda-Server Badge](https://anaconda.org/bioconda/fastan/badges/downloads.svg)](https://anaconda.org/bioconda/fastan)

<font size ="4">**_Author:  Gene Myers_**<br>
**_First:   Sept 30, 2025_**<br>
**_Release v0.92: December 21, 2026_**<br>

- [FasTAN](#FasTAN) 
- [FastLTR](#FastLTR)
- [FasTIR](#FasTIR)
- [FastMICRO](#FastMICRO)
- [FastLC](#FastLC)
- [FasTACO](#FasTACO)

## Overview

**FasTAN** is a tandem array finder under development.
The capabilities of such a utlity can be partitioned into 3 parts:
(a) detection of intervals of the subject sequence that contain a tandem array with
an estimate of the unit size,
(b) partitioning of a detected interval into individual subunits, and
(c) reporting a model of the units composing a specific array.
The current version of FasTAN can perform (a) and (b) and (c) for tandems
with units over 5bp and at least 4 full copies.  Currently, separate program
**FastMICRO** and **FastLC** find microsats over period 5 or less, and low
complexity regions, respectively.  In a future version all 3 programs will
be combined to provide a penultimate view of the tandem repeat landscape of
a genome.

FasTAN is part of the "Fast" series of tools developed primarily by EWM.
As such its outputs are ONE files describing alignments (files with extension .1aln)
or annotations (files with extension .1ano) and a number of useful utilities for
manipulating these are in the [FASTGA](https://www.github.com/thegenemyers/FASTGA)
repo which we strongly suggest you also install
for this reason.  In addition there is a QT-based viewer
[ALNVIEW](https://www.github.com/thegenemyers/ALNVIEW) that allows you to
visualize and peruse the alignments in a .1aln file.

A .1ano file is our version of a BED-file and there are utilites in the FASTGA repo
(ANOtoBED and BEDtoANO) that allow you to convert between the two.  However, .1ano
files can also contain additional information not contemplated by the BED format,
such as the partitioning of a TA-interval into units and the display of a model of
a unit.  For those of you that are not C-programmers and/or do not want to directly
work with ONE files, you can convert a binary ONE file into an easy to parse ASCII
version with ONEview (which is also in the FASTGA repo).

<a name="FasTAN"></a>

## FasTAN Reference

```
Usage: FasTAN [-vampc] [-T(8)] [-o<target>] <source:path>[<fa_extn>|<1_extn>|.1gdb]

           <fa_extn> = (.fa|.fna|.fasta)[.gz]
           <1_extn>  = any valid 1-code sequence file type

      -v: Verbose mode, output statistics as proceed.
      -a: Make a .1aln of all the hits found.
      -m: Make a .1ano mask of the hits found.
      -p: Parse hits into units (for .1ano file)
      -c: Compute a consensus unit (for .1ano file)

      -o: Root path of .1aln/.1ano file (default root path of input).
      -T: Number of threads to use.
```

FasTAN takes a FASTA, a ONE sequence, or a 1GDB file as input.
With the -a option set it produces a .1aln file of the "first-wave" alignments
of the tandem arrays it finds.  The first wave alignment is that sequence alignment
that aligns consequtive units to each other and as such its level of similarity is
an indicator of the level of similarity/conservation between the units of the array.
With the -m option set it produces a .1ano file of the intervals containining
the detected tandem arrays along with an estimate of the average unit size and
the average identity of the alignment.
If the -p option is set, then the -m option must also be set, and the .1ano file
also contains a P-line that describes the partitioning of the TA interval into
units.
If the -c option is set, then the -m option must also be set, and the .1ano file
will also contain a L-line label that is the estimated consensus sequence for the
tandem's unit.  This later is currently only produced for tandems with units of 6
or more base pairs and 4 or more complete copies thereof.

By default 8 threads are used and the output file names are the root name of the
input with a .tan.1aln or .tan.1ano suffix as per the options.  You can direct the output
to a particular root path with the -o option, and control the number of threads
with the -T option.

<a name="FastLTR"></a>

## FastLTR Reference

```
Usage: FastLTR [-vamp] [-T(8)] [-o<target>] <source:path>[<fa_extn>|<1_extn>|.1gdb]

      -v: Verbose mode, output statistics as proceed.
      -a: Make a .1aln of all the hits found.
      -m: Make a .1ano mask of the hits found.
      -p: Add the inner LTR boundaries of each hit as a P-line.

      -o: Root path of .1aln/.1ano file (default root path of input).
      -T: Number of threads to use.
```

FastLTR finds pairs of direct repeats 3-20Kbp apart, such as the long terminal repeats of
LTR retrotransposons.  With -m each element is an interval labelled with its two LTR lengths
(-p adds the inner LTR boundaries); the source must then be a 1GDB.  The default output
names are the root name of the input with a .ltr.1aln or .ltr.1ano suffix.

<a name="FasTIR"></a>

## FasTIR Reference

```
Usage: FasTIR [-vamp] [-T(8)] [-o<target>] <source:path>[<fa_extn>|<1_extn>|.1gdb]

      -v: Verbose mode, output statistics as proceed.
      -a: Make a .1aln of all the hits found.
      -m: Make a .1ano mask of the hits found.
      -p: Add the arm boundaries of each hit as a P-line.

      -o: Root path of .1aln/.1ano file (default root path of input).
      -T: Number of threads to use.
```

FasTIR finds terminal inverted repeats (two reverse-complementary arms separated by an
interior of at least 50bp, as at the ends of DNA transposons).  With -m each element is an
interval labelled with its two arm lengths (-p adds the inner arm boundaries); the source must
then be a 1GDB.  Elements up to ~16Kbp are always found. The default output
names are the root name of the input with a .tir.1aln or .tir.1ano suffix.

<a name="FastMICRO"></a>

## FastMICRO Reference

```
Usage: FastMICRO [-v] [-T(8)] [-l(15)] [-o<target>] <source:path>[<fa_extn>|<1_extn>|.1gdb]

      -v: Verbose mode, output statistics as proceed.
      -l: Minimum micro-sat length to report.

      -o: Root path of .1aln/.1ano file (default root path of input).
      -T: Number of threads to use.
```

FastMICRO finds high-identity (> 90%) micro satellite repeats (unit <= 5bp).  -l gives the minimum
span of the micro-sats to report.  The default output name is the root name of the input with
a .mic.1ano suffix.

<a name="FastLC"></a>

## FastLC Reference

```
Usage: FastLC [-v] [-T(8)] [-o<target>] <source:path>[<fa_extn>|<1_extn>|.1gdb]

      -v: Verbose mode, output statistics as proceed.

      -o: Root path of .1aln/.1ano file (default root path of input).
      -T: Number of threads to use.
```

FastLC finds low complexity regions using a DUST-based scoring scheme.  
The default output name is the root name of the input with
a .lc.1ano suffix.

<a name="FasTACO"></a>

## FasTACO Reference

```
Usage: FasTACO [-v] [-T(8)] [-z[<iter>]] [-o<target>] <source:path>[<fa_extn>|<1_extn>|.1gdb]
       FasTACO [-v] -d[<level>] [-b|-m|-n] [-o<file>] <source:path>[.1taco]
       FasTACO [-v] -s [-o<file>] <source:path>[.1taco]

      -v: Verbose mode, output statistics as proceed.
      -o: Compression: root path of the .1taco file
            (default root path of the input).
          Decompression: output file (default stdout).

  Compression (default):
      -T: Number of threads to use.
      -z: Stop after <iter> iterations (default 0 = until no more
          collapses are found).  -z1 collapses exactly the tandem
          arrays FasTAN reports, except near tandems.

  Decompression:
      -d: Output the assembly after <level> iterations (default 0 =
          the original).  Negative levels count from the end: -1 is
          the fully compressed assembly, -2 one iteration less, ...
          FASTA unless one of:
      -n:   FASTA at full length with the removed bases as N's.
      -b:   BED of the retained intervals (original coordinates).
      -m:   BED of the removed intervals (original coordinates).
      -s:   Summary table of the levels in the file (implies -d).
```

FasTACO compresses an assembly by collapsing each tandem array to a
single copy of its unit, and can restore the assembly exactly.  It uses the same detector as
FasTAN.  Collapsing an array can bring the flanks of a larger satellite together, so FasTACO
iterates: after each round it rescans the neighbourhood of every collapse point, until no new
arrays are found or the limit set by -z is reached.  With -z1 the arrays collapsed are exactly
those FasTAN reports, except near tandems (two copies separated by a spacer), which are never
collapsed.

Compression takes a FASTA, a ONE sequence, or a 1GDB file and writes a .1taco file whose
name is the root of the input (or the -o root).  The .1taco file holds the GDB skeleton of the
input and, for each contig, every collapse in original contig coordinates together with the
bases it removed and the residual (fully compressed) contig.  Every base of the input is stored
exactly once, so the file is roughly the size of the 2-bit sequence of the input.

Decompression (-d) reads a .1taco file and writes the assembly as it was after <level>
iterations: -d or -d0 gives the original assembly, -d-1 the fully compressed one.
Because each contig converges after its own number of iterations, a level beyond a contig's
last iteration simply gives its final state.  The output is FASTA unless -n (full-length FASTA
with the removed bases replaced by N's), -b (BED of the intervals retained at that level), or
-m (BED of the intervals removed by that level) is given; BED coordinates are always those of
the original assembly.  -s prints a table with, for each level, the number of collapses, the
number of contigs still changing, and the bases removed so far, and is the quickest way to
see how many levels a file has and which of them matter.  Output goes to the standard output
unless a file is given with -o.
