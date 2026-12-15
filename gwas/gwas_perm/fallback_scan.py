#!/usr/bin/env python3
"""Write a GCTA-format .gwa for one trait and model using the pipeline's own scan engine.

Used when GCTA itself crashes on a trait: the GCTA 1.94.1 build on some clusters segfaults in
its linear-regression fallback (the path GCTA takes when the genetic variance is not significant).
lmm_fast.py reproduces both of GCTA's models, including that same fallback, and
validate_against_gcta.py checks it against GCTA on every trait where GCTA does run.

Reads only the one trait it is given, so it can be called from inside 02_run_gcta.sh's loop,
before the remaining trait files have been written.

Usage: python fallback_scan.py <trait> <loco|inbred>
"""
import sys, numpy as np, pandas as pd
from common import GCTA_OUT, TRAIT_DIR, GENOTYPE_MATRIX
from lmm_fast import Geno, LocoModel, InbredModel, chi2_to_log10p

trait, model = sys.argv[1], sys.argv[2]
g = Geno("geno/gwa", GENOTYPE_MATRIX)
y = (pd.read_csv(f"{TRAIT_DIR}/{trait}.tsv", sep="\t", header=None, index_col=0)[2]
     .reindex(g.strains).to_numpy())
assert not np.isnan(y).any(), f"{trait}: missing values for some mapped strains"

chi2, fit = (LocoModel(g).scan(y) if model == "loco" else InbredModel(g, "grm/sparse").scan(y))
p = np.power(10.0, -chi2_to_log10p(chi2))
nan = np.full(g.m, np.nan)

# GCTA's Freq column is the allele frequency. Geno.p is already that frequency
# (mean dosage / 2, lmm_fast.py line 36), so it is written as it stands: g.p * 2.0
# wrote the mean dosage instead, and 04_analyze.py's min(AF1, 1 - AF1) then turned
# a true MAF of 0.50 into 0.00, 0.363 into 0.274 and 0.059 into 0.118.
pd.DataFrame({"Chr": g.chr, "SNP": g.snp, "bp": g.bp, "A1": nan, "A2": nan,
              "Freq": g.p, "b": nan, "se": nan, "p": p}
             ).to_csv(f"{GCTA_OUT}/{trait}_{model}.gwa", sep="\t", index=False, na_rep="NA")
print(f"  {trait} {model}: written by fallback_scan.py (model {fit.get('model_used', '?')})")
