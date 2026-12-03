# Usage: make SIMGRID_DIR=$HOME/simgrid-3.35-inst SZ_DIR=$HOME/SZ
SIMGRID_DIR ?= $(HOME)/simgrid-3.35-inst
SZ_DIR      ?= $(HOME)/SZ
CC     = $(SIMGRID_DIR)/bin/smpicc -O2 -g
CFLAGS = -I$(SZ_DIR)/sz/include
LINKS  = -L$(SZ_DIR)/sz/.libs -lSZ $(SZ_DIR)/zlib/.libs/libzlib.so $(SZ_DIR)/zstd/.libs/libzstd.so -lm
OBJS   = main.o cluster.o solver-api.o functions.o analyze.o

%.o: %.c
	$(CC) -c -o $@ $< $(CFLAGS)

main: $(OBJS)
	$(CC) -o $@ $^ $(LINKS)

clean:
	rm -f main *.o
