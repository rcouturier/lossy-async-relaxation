# Usage: make MPI_DIR=/usr SZ_DIR=$HOME/SZ
MPI_DIR ?= /usr
SZ_DIR  ?= $(HOME)/SZ
CC      = $(MPI_DIR)/bin/mpicc
CFLAGS  = -I$(SZ_DIR)/sz/include -O2
LINKS   = -L$(SZ_DIR)/sz/.libs -lSZ $(SZ_DIR)/zlib/.libs/libzlib.so $(SZ_DIR)/zstd/.libs/libzstd.so -lm
OBJS    = main.o cluster.o solver-api.o functions.o analyze.o

%.o: %.c
	$(CC) -c -o $@ $< $(CFLAGS)

main: $(OBJS)
	$(CC) -o $@ $^ $(LINKS)

clean:
	rm -f main *.o
