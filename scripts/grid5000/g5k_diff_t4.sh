#!/bin/bash
# Table 4 (diffusion 300^3, 16 noeuds, 4 par site : Lyon, Lille, Luxembourg, Sophia), 10 Mbit/s + 20 ms (03/12/2026)
# Synchrone sans compression avec echanges simultanes (syncnb1), comme la Table 1 ; asynchrone compresse avec Issend (defaut).
# Criteres de la Table 4 : 0.3 (synchrone), 0.01 (asynchrone) ; SZ 1e-15.
# Usage (sur le premier noeud) : ./g5k_diff_t4.sh n1 ... n16
set -u
NODES=("$@")
cd ~/test-arret-sz2-rev2
SZ_DIR="$HOME/SZ"; export LD_LIBRARY_PATH="${SZ_DIR}/sz/.libs:${SZ_DIR}/zlib/.libs:${SZ_DIR}/zstd/.libs"
: > machines_t4; for h in "${NODES[@]}"; do echo "$h slots=1" >> machines_t4; done
MPIRUN="/usr/bin/mpirun -np 16 --hostfile machines_t4 --map-by node --mca plm_rsh_agent ssh --mca pml ob1 --mca btl self,sm,tcp --mca btl_tcp_if_include br0 --mca oob_tcp_if_include br0 -x LD_LIBRARY_PATH"
R=~/test-arret-sz2-rev2/results_t4; mkdir -p $R
reset_tc()   { for h in "${NODES[@]}"; do ssh -o BatchMode=yes $h "sudo tc qdisc del dev br0 root 2>/dev/null"; done; }
set_network(){ for h in "${NODES[@]}"; do ssh -o BatchMode=yes $h "sudo tc qdisc replace dev br0 root netem delay $2 rate $1"; done; }
run() { local tag=$1; local limit=$2; shift 2; echo "[$(date +%T)] $tag"
  timeout $limit $MPIRUN ./main "$@" > $R/$tag.txt 2>&1; [ $? -eq 124 ] && { echo "   KILLED"; mv $R/$tag.txt $R/${tag}_killed.txt; }
  grep -a -h "elapsed time\|final residual\|relaxations : total" $R/$tag.txt 2>/dev/null | tr "\n" " " | cut -c1-200; echo; }
set_network 10mbit 20ms
run t4_sync_sz0_nb_rep1      18000 size300 async0 sz0 syncnb1 slide1 tol_abs3e-1
run t4_sync_sz1e-15_rep1     14400 size300 async0 sz1 prec_sz_abs1e-15 slide1 tol_abs3e-1
for rep in 1 2 3; do
  run t4_async_sz0_rep$rep      7200 size300 async1 sz0 slide1 tol_abs1e-2
  run t4_async_sz1e-15_rep$rep  7200 size300 async1 sz1 prec_sz_abs1e-15 slide1 tol_abs1e-2
done
run t4_sync_sz0_nb_rep2      18000 size300 async0 sz0 syncnb1 slide1 tol_abs3e-1
run t4_sync_sz1e-15_rep2     14400 size300 async0 sz1 prec_sz_abs1e-15 slide1 tol_abs3e-1
reset_tc; echo "=== done $(date)"
