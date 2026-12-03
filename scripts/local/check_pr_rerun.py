#!/usr/bin/env python3
"""Verifie l'exactitude des vecteurs ecrits par g5k_pr_rerun.sh : check_pr_rerun.py <dossier> <ref_graph1.bin>
anneau : comparaison avec 1/M ; graphe non uniforme : comparaison avec la reference (tol 1e-13)."""
import sys, glob, os, numpy as np
d, ref = sys.argv[1], np.fromfile(sys.argv[2])
for f in sorted(glob.glob(os.path.join(d, '*.bin'))):
    x = np.fromfile(f); r = np.full(x.size, 1.0 / x.size) if '_ring_' in f else ref
    print(f"{os.path.basename(f):70s} l1 rel {np.abs(x-r).sum()/r.sum():.2e}  max rel {(np.abs(x-r)/r).max():.2e}")
