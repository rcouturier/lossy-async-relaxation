#!/bin/bash
# Precision PageRank graphe non uniforme : derive depuis la solution de reference, 200 iterations, 32 processus.
export LD_LIBRARY_PATH=$HOME/ajeter/SZ/sz/.libs:$HOME/ajeter/SZ/zlib/.libs:$HOME/ajeter/SZ/zstd/.libs
export OMPI_PRTERUN=/usr/lib64/openmpi/bin/prterun
N=${N:-1000000}; NP=${NP:-32}; OUT=${OUT:-./prvalid_$N}; mkdir -p $OUT
MPIRUN="mpirun --oversubscribe -np $NP"
COMMON="n$N halo2000 graph1 tol1e-14 nmax${NMAX:-200} init$OUT/ref.bin szcheck1"
for cfg in "nosz async0" "nosz async1" "tau1e-4 async0" "tau1e-4 async1" "tau1e-3 async0" "tau1e-3 async1" "tau1e-2 async0" "tau1e-2 async1"; do
  set -- $cfg; tag=drift_$1_$2
  if [ $1 = nosz ]; then szargs="sz0"; else szargs="sz1 szmode0 szerr${1#tau}"; fi
  $MPIRUN ./pagerank $COMMON $2 $szargs dump$OUT/$tag.bin > $OUT/$tag.log 2>&1
  echo "== $tag : $(grep Iterations $OUT/$tag.log) ; $(grep 'SZ : .*ratio' $OUT/$tag.log | sed 's/.*ratio/ratio/') ; $(grep 'actual' $OUT/$tag.log | sed 's/.*= /actual err = /')"
  python3 pr_compare.py $OUT/ref.bin $OUT/$tag.bin | tail -2
done
