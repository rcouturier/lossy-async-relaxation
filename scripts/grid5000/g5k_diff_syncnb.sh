#!/bin/bash
# Diffusion 150^3, 4 sites, 10 Mbit/s + 20 ms (01/12/2026) : synchrone SANS compression avec les memes
# echanges non bloquants simultanes que la version compressee (option syncnb1), pour separer l'effet
# de la compression de celui du schema de communication (l'ancien code faisait 4 MPI_Sendrecv successifs).
# Usage (sur le premier noeud) : ./g5k_diff_syncnb.sh n1 n2 n3 n4
set -u
NODES=("$@")
cd ~/test-arret-sz2-rev2
SZ_DIR="$HOME/SZ"; export LD_LIBRARY_PATH="${SZ_DIR}/sz/.libs:${SZ_DIR}/zlib/.libs:${SZ_DIR}/zstd/.libs"
printf "%s slots=1\n%s slots=1\n%s slots=1\n%s slots=1\n" "$@" > machines_diff
MPIRUN="/usr/bin/mpirun -np 4 --hostfile machines_diff --map-by node --mca plm_rsh_agent ssh --mca pml ob1 --mca btl self,sm,tcp --mca btl_tcp_if_include br0 --mca oob_tcp_if_include br0 -x LD_LIBRARY_PATH"
R=~/test-arret-sz2-rev2/results_rev3_diff; mkdir -p $R
reset_tc()   { for h in "${NODES[@]}"; do ssh -o BatchMode=yes $h "sudo tc qdisc del dev br0 root 2>/dev/null"; done; }
set_network(){ for h in "${NODES[@]}"; do ssh -o BatchMode=yes $h "sudo tc qdisc replace dev br0 root netem delay $2 rate $1"; done; }
run() { local tag=$1; local limit=$2; shift 2; echo "[$(date +%T)] $tag"
  timeout $limit $MPIRUN ./main "$@" > $R/$tag.txt 2>&1; [ $? -eq 124 ] && { echo "   KILLED"; mv $R/$tag.txt $R/${tag}_killed.txt; }
  grep -a -h 'elapsed time\|final residual\|relaxations : total' $R/$tag.txt 2>/dev/null | tr '\n' ' ' | cut -c1-200; echo; }
set_network 10mbit 20ms
for rep in 1 2 3; do
  run n10m_async0sz0_syncnb_rep$rep 7200 size150 async0 sz0 syncnb1 slide1 tol_abs1e-2
done
# une execution de la version compressee pour verifier que le materiel donne les memes temps qu'en octobre
run n10m_async0sz1e-15_check 3600 size150 async0 sz1 prec_sz_abs1e-15 slide1 tol_abs1e-2
reset_tc; echo "=== done $(date)"
