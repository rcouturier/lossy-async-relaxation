#!/bin/bash
set -x
sudo-g5k apt-get install -y -qq cmake ninja-build libboost-dev libboost-context-dev libboost-stacktrace-dev >/dev/null 2>&1
B=/tmp/sgbuild; rm -rf $B; mkdir -p $B; cd $B
tar xzf ~/simgrid-3.35.tar.gz
mkdir build; cd build
cmake -G Ninja ../simgrid-3.35 -DCMAKE_INSTALL_PREFIX=$HOME/simgrid-3.35-inst -DCMAKE_BUILD_TYPE=Release -Denable_smpi=ON -Denable_python=OFF -Denable_documentation=OFF -Denable_model-checking=OFF -Denable_lto=OFF -Denable_fortran=OFF > cmake.log 2>&1 || { tail cmake.log; exit 1; }
ninja -j$(nproc) > build.log 2>&1 || { grep error build.log | sort -u | head; cmake . -DCMAKE_CXX_FLAGS="-include boost/core/demangle.hpp" >/dev/null; ninja -j$(nproc) > build.log 2>&1 || { grep error build.log | head; exit 1; }; }
ninja install > install.log 2>&1 || { tail install.log; exit 1; }
cd ~/simgrid-rerun
cat > Makefile <<'MK'
CC=$(HOME)/simgrid-3.35-inst/bin/smpicc -O2 -g
SZ_DIR=$(HOME)/SZ
CFLAGS= -I$(SZ_DIR)/sz/include
LINKS = -L$(SZ_DIR)/sz/.libs -lSZ $(SZ_DIR)/zlib/.libs/libzlib.so $(SZ_DIR)/zstd/.libs/libzstd.so -lm
OBJS =  main.o cluster.o solver-api.o functions.o analyze.o
%.o: %.c
	$(CC) -c -o $@ $< $(CFLAGS)
main: $(OBJS)
	$(CC) -o $@ $^ $(LINKS)
MK
make clean >/dev/null 2>&1; make 2>&1 | grep -i error
ls -la main && ~/simgrid-3.35-inst/bin/smpirun --version | head -1
echo BUILD_OK
