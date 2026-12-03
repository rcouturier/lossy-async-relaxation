#!/bin/bash
# Campagne finale Tables 2-3 : toutes les configurations, meme noeud, au plus 10 simulations simultanees
cd ~/simgrid-rerun
export LD_LIBRARY_PATH=$HOME/SZ/sz/.libs:$HOME/SZ/zlib/.libs:$HOME/SZ/zstd/.libs:$HOME/simgrid-3.35-inst/lib
export R=~/simgrid-rerun/results_final; mkdir -p $R
export S2="$HOME/simgrid-3.35-inst/bin/smpirun -np 4 -platform heterogeneous_grid.xml --cfg=smpi/async-small-thresh:64000 --cfg=smpi/display-timing:1 --cfg=smpi/host-speed:1e9f --cfg=smpi/simulate-computation:1"
export S3="$HOME/simgrid-3.35-inst/bin/smpirun -np 8 -platform heterogeneous_grid8.xml --cfg=smpi/display-timing:1 --cfg=smpi/host-speed:1e9f --cfg=smpi/async-small-thresh:64000 --cfg=smpi/simulate-computation:1"
one(){ tag=$1; plat=$2; shift 2; if [ $plat = 2 ]; then S=$S2; else S=$S3; fi; ( echo "$S ./main $*"; date; timeout 14400 $S ./main "$@"; echo rc=$?; date ) > $R/$tag.txt 2>&1; }
export -f one
{
for r in 1 2 3; do
 echo t3_async_sz0_r$r 3 size190 async1 sz0 stop0 tol_abs5e-4 slide1 prec_sz_abs1e-10
 for p in 1e-10 1e-15; do echo t3_async_sz${p}_r$r 3 size190 async1 sz1 stop0 tol_abs5e-4 slide1 prec_sz_abs$p; done
done
echo t3_sync_sz0_sendrecv 3 size190 async0 sz0 stop0 tol_abs1e-2 slide1 prec_sz_abs1e-10
echo t3_sync_sz0_nb 3 size190 async0 sz0 stop0 tol_abs1e-2 slide1 prec_sz_abs1e-10 syncnb1
for p in 1e-10 1e-15; do echo t3_sync_sz$p 3 size190 async0 sz1 stop0 tol_abs1e-2 slide1 prec_sz_abs$p; done
for r in 1 2 3; do
 echo t2_async_sz0_r$r 2 size150 async1 sz0 stop0 tol_abs5e-4 slide1 prec_sz_abs1e-10
 for p in 1e-7 1e-10 1e-15; do echo t2_async_sz${p}_r$r 2 size150 async1 sz1 stop0 tol_abs5e-4 slide1 prec_sz_abs$p; done
done
echo t2_sync_sz0_sendrecv 2 size150 async0 sz0 stop0 tol_abs1e-2 slide1 prec_sz_abs1e-10
echo t2_sync_sz0_nb 2 size150 async0 sz0 stop0 tol_abs1e-2 slide1 prec_sz_abs1e-10 syncnb1
for p in 1e-7 1e-10 1e-15; do echo t2_sync_sz$p 2 size150 async0 sz1 stop0 tol_abs1e-2 slide1 prec_sz_abs$p; done
} | xargs -P 10 -L 1 bash -c "one \"\$@\"" _
echo === done
