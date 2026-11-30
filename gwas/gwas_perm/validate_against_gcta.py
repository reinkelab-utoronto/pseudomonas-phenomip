#!/usr/bin/env python3
"""Optional check: the numpy scans used for the permutations (lmm_fast.py) against GCTA itself.
  1. all observed scans, marker by marker
  2. N shuffled data sets mapped with both (default 5; each needs 20 GCTA runs)
Usage: GCTA=gcta64 python3 validate_against_gcta.py [N]"""
import os, subprocess, sys, shutil, tempfile, numpy as np, pandas as pd
from common import *
from lmm_fast import chi2_to_log10p
GCTA = os.environ.get("GCTA", "gcta64"); N = int(sys.argv[1]) if len(sys.argv) > 1 else 5
g, loco, inb, Y = load_all(); worst = {"loco": 0.0, "inbred": 0.0}
for j, t in enumerate(TRAITS):
    a = -np.log10(pd.read_csv(f"{GCTA_OUT}/{t}_loco.gwa", sep="\t").p.to_numpy()); b = -np.log10(pd.read_csv(f"{GCTA_OUT}/{t}_inbred.gwa", sep="\t").P.to_numpy())
    nuc = g.chr != 7                                           # nuclear markers (GCTA's start values make the 28 mitochondrial markers path-dependent)
    c1, _ = loco.scan(Y[:, j]); c2, _ = inb.scan(Y[:, j])
    worst["loco"] = max(worst["loco"], np.nanmax(np.abs(chi2_to_log10p(c1) - a)[nuc])); worst["inbred"] = max(worst["inbred"], np.nanmax(np.abs(chi2_to_log10p(c2) - b)[nuc]))
print(f"observed scans: largest difference in -log10(p) at any nuclear marker: LOCO {worst['loco']:.1e}, inbred {worst['inbred']:.1e}")
tmp = tempfile.mkdtemp(dir="."); diffs, same = [], []
for i in range(N):
    Yp = Y[np.random.default_rng([SEED, 9, i]).permutation(g.n)]
    for j, t in enumerate(TRAITS):
        pd.DataFrame({0: g.strains, 1: g.strains, 2: Yp[:, j]}).to_csv(f"{tmp}/p.tsv", sep="\t", header=False, index=False)
        for model in MODELS:
            if model == "loco":
                cmd = [GCTA, "--mlma-loco", "--grm", "grm/loco", "--bfile", "geno/gwa", "--out", f"{tmp}/o", "--pheno", f"{tmp}/p.tsv", "--thread-num", "1"]; out, col = f"{tmp}/o.loco.mlma", "p"
                chi2, used = loco.scan(Yp[:, j])[0], "MLM"
            else:
                cmd = [GCTA, "--fastGWA-mlm-exact", "--grm-sparse", "grm/sparse", "--bfile", "geno/gwa", "--out", f"{tmp}/o", "--pheno", f"{tmp}/p.tsv", "--thread-num", "1"]; out, col = f"{tmp}/o.fastGWA", "P"
                chi2, f = inb.scan(Yp[:, j]); used = f["model_used"]
            if os.path.exists(out): os.remove(out)
            r = subprocess.run(cmd, capture_output=True, text=True)
            if not os.path.exists(out): same.append(used == "FAILED"); continue
            gused = "LR" if "linear regression analysis" in r.stdout else "MLM"; same.append(used == gused)
            diffs.append(abs(np.nanmax(chi2_to_log10p(chi2)) - (-np.log10(pd.read_csv(out, sep="\t")[col].min()))))
shutil.rmtree(tmp)
print(f"{N} shuffled data sets ({len(same)} scans): largest difference in a scan's top -log10(p) {max(diffs):.1e}; same outcome as GCTA (mixed model / linear regression / no result) in {sum(same)} of {len(same)}")
