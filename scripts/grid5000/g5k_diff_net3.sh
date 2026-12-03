#!/bin/bash
# Third emulated-network diffusion campaign: asynchronous threshold lowered to 5e-3 (synchronous 1e-2).
# Usage: ./g5k_diff_net3.sh node_rennes node_toulouse node_luxembourg node_sophia   (run ON the Rennes node)
set -u
NODES=("$@")
cd ~/test-arret-sz2-rev2
SZ_DIR="$HOME/SZ"
export LD_LIBRARY_PATH="${SZ_DIR}/sz/.libs:${SZ_DIR}/zlib/.libs:${SZ_DIR}/zstd/.libs"
printf "%s slots=1\n%s slots=1\n%s slots=1\n%s slots=1\n" "$@" > machines_diff
MPIRUN="/usr/bin/mpirun -np 4 --hostfile machines_diff --map-by node --mca plm_rsh_agent ssh \
  --mca pml ob1 --mca btl self,sm,tcp --mca btl_tcp_if_include br0 --mca oob_tcp_if_include br0 -x LD_LIBRARY_PATH"
R=~/test-arret-sz2-rev2/results_rev2_diffnet3; mkdir -p $R
reset_tc()   { for h in "${NODES[@]}"; do ssh -o BatchMode=yes $h "sudo tc qdisc del dev br0 root 2>/dev/null"; done; }
set_network(){ for h in "${NODES[@]}"; do ssh -o BatchMode=yes $h "sudo tc qdisc replace dev br0 root netem delay $2 rate $1 && sudo tc qdisc show dev br0 | cut -c1-60"; done; }
# run with a time limit (seconds) : a run exceeding it is killed and marked
run() { local tag=$1; local limit=$2; shift 2; echo "[$(date +%T)] $tag"
  timeout $limit $MPIRUN ./main "$@" > $R/$tag.txt 2>&1; local rc=$?
  if [ $rc -eq 124 ]; then echo "   KILLED after $limit s"; mv $R/$tag.txt $R/${tag}_killed.txt; sleep 10; fi
  grep -a -h 'elapsed time\|final residual\|relaxations : total\|SZ : .*ratio' $R/$tag.txt 2>/dev/null | tr '\n' ' ' | cut -c1-200; echo; }
echo "=== network 10mbit 20ms"; set_network 10mbit 20ms
for rep in 1 2 3; do
  run n10m_async1sz0_tol5e-3_rep$rep        2400 size150 async1 sz0 slide1 tol_abs5e-3
  run n10m_async1sz1e-15_ssend_tol5e-3_rep$rep 2400 size150 async1 sz1 prec_sz_abs1e-15 ssend1 slide1 tol_abs5e-3
done
run n10m_async0sz1e-15_rep3   3600 size150 async0 sz1 prec_sz_abs1e-15 slide1 tol_abs1e-2
echo "=== network 2mbit 40ms"; set_network 2mbit 40ms
for rep in 1 2; do
  run n2m_async1sz0_tol5e-3_rep$rep         3600 size150 async1 sz0 slide1 tol_abs5e-3
  run n2m_async1sz1e-15_ssend_tol5e-3_rep$rep 3600 size150 async1 sz1 prec_sz_abs1e-15 ssend1 slide1 tol_abs5e-3
done
run n2m_async0sz1e-15_rep1    7200 size150 async0 sz1 prec_sz_abs1e-15 slide1 tol_abs1e-2
echo "=== network 10mbit 20ms (second synchronous run)"; set_network 10mbit 20ms
run n10m_async0sz0_rep2       8000 size150 async0 sz0 slide1 tol_abs1e-2
reset_tc
echo "=== done $(date)"
