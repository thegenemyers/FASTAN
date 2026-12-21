DEST_DIR = ~/bin

CFLAGS = -O3 -Wall -Wextra -Wno-unused-result -fno-strict-aliasing

CC = gcc

ALL = FasTAN FastLTR FasTIR FasTACO FastMICRO FastLC

all: $(ALL)

GDB.c: gene_core.c gene_core.h
GDB.h: gene_core.h

FasTAN: FasTAN.c alncode.c alncode.h ANO.c ANO.h GDB.c GDB.h ONElib.c ONElib.h align.c align.h multi.c multi.h fastcon.c fastcon.h
	$(CC) $(CFLAGS) -o FasTAN FasTAN.c alncode.c fastcon.c multi.c align.c ANO.c GDB.c gene_core.c ONElib.c -lm -lz -lpthread

FastLTR: FastLTR.c alncode.c alncode.h ANO.c ANO.h GDB.c GDB.h ONElib.c ONElib.h align.c align.h
	$(CC) $(CFLAGS) -o FastLTR FastLTR.c alncode.c align.c ANO.c GDB.c gene_core.c ONElib.c -lm -lz -lpthread

FasTIR: FasTIR.c alncode.c alncode.h ANO.c ANO.h GDB.c GDB.h ONElib.c ONElib.h align.c align.h
	$(CC) $(CFLAGS) -o FasTIR FasTIR.c alncode.c align.c ANO.c GDB.c gene_core.c ONElib.c -lm -lz -lpthread

FasTACO: FasTACO.c TACO.c TACO.h GDB.c GDB.h ONElib.c ONElib.h align.c align.h
	$(CC) $(CFLAGS) -o FasTACO FasTACO.c TACO.c align.c GDB.c gene_core.c ANO.c ONElib.c -lm -lz -lpthread

FastMICRO: FastMICRO.c ANO.c ANO.h GDB.c GDB.h ONElib.c ONElib.h align.c align.h
	$(CC) $(CFLAGS) -o FastMICRO FastMICRO.c align.c GDB.c gene_core.c ANO.c ONElib.c -lm -lz -lpthread

FastLC: FastLC.c ANO.c ANO.h GDB.c GDB.h ONElib.c ONElib.h align.c align.h
	$(CC) $(CFLAGS) -o FastLC FastLC.c align.c GDB.c gene_core.c ANO.c ONElib.c -lm -lz -lpthread

clean:
	rm -f $(ALL)
	rm -fr *.dSYM
	rm -f FasTAN.tar.gz

install:
	cp $(ALL) $(DEST_DIR)

package:
	make clean
	tar -zcf FasTAN.tar.gz LICENSE README.md Makefile *.h *.c
