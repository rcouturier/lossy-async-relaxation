#!/bin/bash
# Validation numerique de la borne (Table 5) : diffusion 150^3, 4 sous-domaines (2x2), en local.
# 1) reference synchrone sans compression, critere 1e-12 ; 2) runs compresses demarres de la reference.
export LD_LIBRARY_PATH=$HOME/ajeter/SZ/sz/.libs:$HOME/ajeter/SZ/zlib/.libs:$HOME/ajeter/SZ/zstd/.libs
export OMPI_PRTERUN=/usr/lib64/openmpi/bin/prterun
SIZE=${SIZE:-150}; NP=${NP:-4}; OUT=${OUT:-./valid_$SIZE}; mkdir -p $OUT
MPIRUN="mpirun --oversubscribe -np $NP"
if [ ! -f $OUT/ref_0.bin ]; then
  $MPIRUN ./main size$SIZE async0 sz0 slide1 tol_abs1e-12 nmax200000 dump$OUT/ref > $OUT/ref.log 2>&1
fi
grep 'final residual\|relaxations : total\|elapsed' $OUT/ref.log
for eps in 1e-5 1e-7 1e-9 1e-11; do
  for mode in 0 1; do
    tag=eps${eps}_async$mode
    $MPIRUN ./main size$SIZE async$mode sz1 prec_sz_abs$eps checksz1 slide1 tol_abs1e-14 nmax${NMAX:-3000} init$OUT/ref dump$OUT/$tag > $OUT/$tag.log 2>&1
    echo "== $tag : $(grep "SZ : .*ratio" $OUT/$tag.log | sed "s/.*ratio/ratio/") ; $(grep "actual compression" $OUT/$tag.log | sed "s/.*= /actual err = /") ; $(python3 compare_dumps.py $OUT/ref $OUT/$tag)"
  done
done
