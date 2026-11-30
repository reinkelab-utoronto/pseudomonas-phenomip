#!/usr/bin/env python3
"""Permutation null for the whole experiment (10 traits x 2 models = 20 genome scans).

In every permutation the phenotypes are shuffled across strains. One shuffle is applied to all 10 traits, so the
correlation between traits is kept, and every shuffled data set is mapped under both models, so the correlation
between the LOCO and inbred scans is kept too. For each of the 20 scans the largest -log10(p) is stored.

The scans are done with lmm_fast.py, a numpy re-implementation of the two GCTA analyses (check it against GCTA
with validate_against_gcta.py). A shuffled inbred scan on which GCTA would stop with "fastGWA-REML can't converge"
gives no result and is stored as 0.

Usage: 03_permutations.py <first permutation> <number>     e.g.  03_permutations.py 0 2350
Each permutation has its own seed, so the run can be split into chunks (0 1000, then 1000 1350, ...)."""
import os, sys, time, numpy as np
from common import *
from lmm_fast import chi2_to_log10p
first, n_perm = int(sys.argv[1]), int(sys.argv[2])
os.makedirs(PERM_DIR, exist_ok=True)
g, loco, inb, Y = load_all()
maxlp = np.zeros((n_perm, len(TRAITS), 2))                 # [permutation, trait, model (0 = loco, 1 = inbred)]
inbred_test = np.empty((n_perm, len(TRAITS)), dtype="U6")  # MLM, LR (GCTA's linear-regression fallback) or FAILED
t0 = time.time()
for i in range(n_perm):
    perm = np.random.default_rng([SEED, 0, first + i]).permutation(g.n)
    Yp = Y[perm]
    for j in range(len(TRAITS)):
        c1, _ = loco.scan(Yp[:, j])
        c2, f = inb.scan(Yp[:, j])
        maxlp[i, j, 0] = chi2_to_log10p(np.nanmax(c1))
        if f["model_used"] != "FAILED": maxlp[i, j, 1] = chi2_to_log10p(np.nanmax(c2))
        inbred_test[i, j] = f["model_used"]
np.savez(f"{PERM_DIR}/perm_{first:06d}_{n_perm}.npz", maxlp=maxlp, inbred_test=inbred_test, first=first, traits=TRAITS)
print(f"permutations {first}..{first + n_perm - 1} done in {time.time() - t0:.0f}s")
