#!/bin/bash
# Precision numerique de PageRank sur le graphe non uniforme (Table 9), en local, 32 processus.
export LD_LIBRARY_PATH=$HOME/ajeter/SZ/sz/.libs:$HOME/ajeter/SZ/zlib/.libs:$HOME/ajeter/SZ/zstd/.libs
export OMPI_PRTERUN=/usr/lib64/openmpi/bin/prterun
N=${N:-1000000}; NP=${NP:-32}; OUT=${OUT:-./prvalid_$N}; mkdir -p $OUT
MPIRUN="mpirun --oversubscribe -np $NP"
COMMON="n$N halo2000 graph1 nmax500000"
if [ ! -f $OUT/ref.bin ]; then
  $MPIRUN ./pagerank $COMMON tol1e-13 async0 sz0 dump$OUT/ref.bin > $OUT/ref.log 2>&1
fi
grep 'Graph\|Iterations\|Erreur' $OUT/ref.log
for tau in 1e-4 1e-3 1e-2; do
  for mode in 0 1; do
    tag=tau${tau}_async$mode
    $MPIRUN ./pagerank $COMMON tol1e-6 async$mode sz1 szmode0 szerr$tau dump$OUT/$tag.bin > $OUT/$tag.log 2>&1
    echo "== $tag : $(grep 'Iterations' $OUT/$tag.log) ; $(grep 'SZ : .*ratio' $OUT/$tag.log | sed 's/.*ratio/ratio/')"
    python3 pr_compare.py $OUT/ref.bin $OUT/$tag.bin | tail -2
  done
done
# sans compression, pour l'erreur due au seul critere d'arret 1e-6
for mode in 0 1; do
  tag=nosz_async$mode
  $MPIRUN ./pagerank $COMMON tol1e-6 async$mode sz0 dump$OUT/$tag.bin > $OUT/$tag.log 2>&1
  echo "== $tag : $(grep 'Iterations' $OUT/$tag.log)"; python3 pr_compare.py $OUT/ref.bin $OUT/$tag.bin | tail -2
done
