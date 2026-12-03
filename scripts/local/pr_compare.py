#!/usr/bin/env python3
"""Compare a PageRank vector with a reference:  pr_compare.py <ref.bin> <run.bin> [top]
   prints the l1 relative error, the max pointwise relative error, the number of top-k
   nodes that differ and the number of positions changed in the top-k ranking."""
import sys, numpy as np

ref = np.fromfile(sys.argv[1], dtype=np.float64)
run = np.fromfile(sys.argv[2], dtype=np.float64)
top = int(sys.argv[3]) if len(sys.argv) > 3 else 100
assert ref.size == run.size
l1 = np.abs(run - ref).sum() / np.abs(ref).sum()
rel = (np.abs(run - ref) / np.abs(ref)).max()
oref = np.argsort(-ref, kind='stable')[:top]
orun = np.argsort(-run, kind='stable')[:top]
set_diff = top - len(set(oref) & set(orun))
pos_diff = int((oref != orun).sum())
print(f"N={ref.size}  sum(ref)={ref.sum():.6f}  max/min ref = {ref.max():.3e}/{ref.min():.3e}")
print(f"l1 relative error = {l1:.3e}   max pointwise relative error = {rel:.3e}")
print(f"top-{top}: {set_diff} nodes differ, {pos_diff} positions changed")
