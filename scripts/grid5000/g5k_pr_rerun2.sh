#!/bin/bash
# Relance PageRank n°2 (01/12/2026, correctif ST_REST) : critere d'arret RELATIF a la taille des rangs, tol = 1e-6/M
# (l'ancien tol1e-6 absolu etait du meme ordre que les rangs 1/M : arret premature de l'asynchrone).
# Usage (sur le premier noeud) : ./g5k_pr_rerun.sh <noeud_A> <noeud_B>
set -u
NODE_A=$1; NODE_B=$2
cd ~/test-arret-sz2-rev2
SZ_DIR="$HOME/SZ"; export LD_LIBRARY_PATH="${SZ_DIR}/sz/.libs:${SZ_DIR}/zlib/.libs:${SZ_DIR}/zstd/.libs"
printf "%s slots=16\n%s slots=16\n" $NODE_A $NODE_B > machines_rev4
MPIRUN="/usr/bin/mpirun -np 32 --hostfile machines_rev4 --map-by node --mca plm_rsh_agent ssh --mca pml ob1 --mca btl self,sm,tcp --mca btl_tcp_if_include br0 --mca oob_tcp_if_include br0 -x LD_LIBRARY_PATH"
R=~/test-arret-sz2-rev2/results_rev4_pr; mkdir -p $R
set_network(){ sudo tc qdisc replace dev br0 root netem delay $2 rate $1; ssh $NODE_B "sudo tc qdisc replace dev br0 root netem delay $2 rate $1"; }
reset_tc(){ sudo tc qdisc del dev br0 root 2>/dev/null; ssh $NODE_B "sudo tc qdisc del dev br0 root 2>/dev/null"; }
run() { local tag=$1; shift; echo "[$(date +%T)] $tag"; timeout 1800 $MPIRUN ./pagerank "$@" > $R/$tag.txt 2>&1
  grep -h 'Temps ecoule\|Iterations' $R/$tag.txt | tr '\n' ' '; echo; }
tolof(){ case $1 in 100000) echo 1e-11;; 1000000) echo 1e-12;; 10000000) echo 1e-13;; esac; }
CFGS=("async0 sz0" "async0 sz1 szmode0 szerr1e-4" "async1 sz0 ssend1" "async1 sz1 szmode0 szerr1e-4 ssend1")
# 1) anneau : 4 reseaux x 4 versions ; 3 reps pour M=1e6, 1 rep pour 1e5 et 1e7 ; vecteur ecrit pour la rep 1
for net in "50mbit 10ms" "10mbit 20ms" "5mbit 30ms" "2mbit 40ms"; do
  set_network $net; N=$(echo $net | tr -d ' ')
  for cfg in "${CFGS[@]}"; do C=$(echo $cfg | tr -d ' ')
    for M in 1000000 100000 10000000; do
      nrep=1; [ $M = 1000000 ] && nrep=3
      for rep in $(seq 1 $nrep); do
        D=""; [ $rep = 1 ] && D="dump$R/pr_ring_n${M}_${N}_${C}.bin"
        run pr_ring_n${M}_${N}_${C}_rep$rep n$M halo2000 tol$(tolof $M) nmax500000 graph0 $cfg $D
      done
    done
  done
done
# 2) graphe non uniforme, 10 Mbit/s + 20 ms : sync/async x (sans SZ, beta 1e-4, 1e-3, 1e-2), 3 reps
set_network 10mbit 20ms
for rep in 1 2 3; do
  for a in "async0" "async1 ssend1"; do
    for z in "sz0" "sz1 szmode0 szerr1e-4" "sz1 szmode0 szerr1e-3" "sz1 szmode0 szerr1e-2"; do
      C=$(echo "$a $z" | tr -d ' '); D=""; [ $rep = 1 ] && D="dump$R/pr_graph1_n1000000_${C}.bin"
      run pr_graph1_n1000000_${C}_rep$rep n1000000 halo2000 tol1e-12 nmax500000 graph1 $a $z $D
    done
  done
done
reset_tc; echo "=== done $(date)"
