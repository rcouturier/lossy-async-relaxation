#!/bin/bash
# Second emulated-network diffusion campaign (after the MPI_Issend fix of the asynchronous compressed sends).
# Usage: ./g5k_diff_net2.sh node_rennes node_toulouse node_luxembourg node_sophia   (run ON the Rennes node)
set -u
NODES=("$@")
cd ~/test-arret-sz2-rev2
SZ_DIR="$HOME/SZ"
export LD_LIBRARY_PATH="${SZ_DIR}/sz/.libs:${SZ_DIR}/zlib/.libs:${SZ_DIR}/zstd/.libs"
printf "%s slots=1\n%s slots=1\n%s slots=1\n%s slots=1\n" "$@" > machines_diff
MPIRUN="/usr/bin/mpirun -np 4 --hostfile machines_diff --map-by node --mca plm_rsh_agent ssh \
  --mca pml ob1 --mca btl self,sm,tcp --mca btl_tcp_if_include br0 --mca oob_tcp_if_include br0 -x LD_LIBRARY_PATH"
R=~/test-arret-sz2-rev2/results_rev2_diffnet; mkdir -p $R
reset_tc()   { for h in "${NODES[@]}"; do ssh -o BatchMode=yes $h "sudo tc qdisc del dev br0 root 2>/dev/null"; done; }
set_network(){ for h in "${NODES[@]}"; do ssh -o BatchMode=yes $h "sudo tc qdisc replace dev br0 root netem delay $2 rate $1 && sudo tc qdisc show dev br0 | cut -c1-60"; done; }
run() { local tag=$1; shift; echo "[$(date +%T)] $tag"; $MPIRUN ./main "$@" > $R/$tag.txt 2>&1
  grep -a -h 'elapsed time\|final residual\|relaxations : total\|SZ : .*ratio\|local update' $R/$tag.txt | tr '\n' ' ' | cut -c1-300; echo; }
# wait for the synchronous run of the previous campaign to finish
while pgrep -f "main size150" > /dev/null; do sleep 30; done
echo "=== network 10mbit 20ms (ssend)"; set_network 10mbit 20ms
run n10m_async1sz1e-15_ssend_rep1   size150 async1 sz1 prec_sz_abs1e-15 ssend1 slide1 tol_abs1e-2
run n10m_async1sz0_rep2             size150 async1 sz0 slide1 tol_abs1e-2
run n10m_async1sz1e-15_ssend_rep2   size150 async1 sz1 prec_sz_abs1e-15 ssend1 slide1 tol_abs1e-2
run n10m_async0sz1e-15_rep2         size150 async0 sz1 prec_sz_abs1e-15 slide1 tol_abs1e-2
run n10m_async1sz0_rep3             size150 async1 sz0 slide1 tol_abs1e-2
run n10m_async1sz1e-15_ssend_rep3   size150 async1 sz1 prec_sz_abs1e-15 ssend1 slide1 tol_abs1e-2
run n10m_async0sz1e-15_rep3         size150 async0 sz1 prec_sz_abs1e-15 slide1 tol_abs1e-2
run n10m_async0sz0_rep2             size150 async0 sz0 slide1 tol_abs1e-2
echo "=== network 2mbit 40ms"; set_network 2mbit 40ms
run n2m_async1sz0_rep1              size150 async1 sz0 slide1 tol_abs1e-2
run n2m_async1sz1e-15_ssend_rep1    size150 async1 sz1 prec_sz_abs1e-15 ssend1 slide1 tol_abs1e-2
run n2m_async1sz0_rep2              size150 async1 sz0 slide1 tol_abs1e-2
run n2m_async1sz1e-15_ssend_rep2    size150 async1 sz1 prec_sz_abs1e-15 ssend1 slide1 tol_abs1e-2
run n2m_async0sz1e-15_rep1          size150 async0 sz1 prec_sz_abs1e-15 slide1 tol_abs1e-2
run n2m_async0sz0_rep1              size150 async0 sz0 slide1 tol_abs1e-2
reset_tc
echo "=== done $(date)"
