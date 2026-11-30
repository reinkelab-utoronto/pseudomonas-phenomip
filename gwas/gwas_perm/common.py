"""Shared settings and loaders. Every path can be overridden with an environment variable."""
import glob, os, numpy as np, pandas as pd
from lmm_fast import Geno, LocoModel, InbredModel

GENOTYPE_MATRIX = os.environ.get("GENOTYPE_MATRIX", "../pseudomonas-phenomip/gwas/M114_genotype_matrix.tsv")
TRAIT_DIR = os.environ.get("TRAIT_DIR", "traits")            # written by 02_run_gcta.sh (FID IID value, no header)
GCTA_OUT = os.environ.get("GCTA_OUT", "gcta_out")
PERM_DIR = os.environ.get("PERM_DIR", "perm")
RESULTS_DIR = os.environ.get("RESULTS_DIR", "results")
FIG_DIR = os.environ.get("FIG_DIR", "figures")
# CaeNDR's "independent tests" for these strains (from the NemaScan report); sets the single-scan threshold.
INDEPENDENT_TESTS = float(os.environ.get("INDEPENDENT_TESTS", "11332"))
ALPHA = 0.05
SEED = 20261120

TRAITS = ["PA_avg_auc_zscore", "PA_avg_slope_zscore", "PV_avg_auc_zscore", "PV_avg_slope_zscore",
          "M395_avg_auc_zscore", "M395_avg_slope_zscore", "M114_avg_auc_zscore", "M114_avg_slope_zscore",
          "M117_avg_auc_zscore", "M117_avg_slope_zscore"]
MODELS = ["loco", "inbred"]
SCAN_KEYS = [(t, m) for t in TRAITS for m in MODELS]
SHORT = {"PA": "PA14", "PV": "BIGb446", "M395": "MYb395", "M114": "MYb114", "M117": "MYb117"}

def short(trait):
    cond, kind = trait.split("_avg_")
    return f"{SHORT.get(cond, cond)} {'AUC' if kind.startswith('auc') else 'slope'}"

def thresholds():
    """(single-scan threshold, Bonferroni threshold for all scans), as -log10(p)."""
    t_scan = -np.log10(ALPHA / INDEPENDENT_TESTS)
    return t_scan, t_scan + np.log10(len(SCAN_KEYS))

def load_all():
    """Genotypes, the two models, and the phenotype matrix (strains x traits)."""
    g = Geno("geno/gwa", GENOTYPE_MATRIX)
    Y = np.column_stack([pd.read_csv(f"{TRAIT_DIR}/{t}.tsv", sep="\t", header=None, index_col=0)[2]
                         .reindex(g.strains).to_numpy() for t in TRAITS])
    assert not np.isnan(Y).any(), "every mapped strain needs a value for every trait"
    return g, LocoModel(g), InbredModel(g, "grm/sparse"), Y

def load_perm_maxima():
    """Genome-wide maximum -log10(p) of every permuted scan: array (permutations, n_scans), columns as SCAN_KEYS."""
    fs = sorted(glob.glob(f"{PERM_DIR}/perm_*.npz"))
    assert fs, f"no permutation files in {PERM_DIR}/ - run 03_permutations.py first"
    M = np.concatenate([np.load(f)["maxlp"] for f in fs])
    M[~np.isfinite(M)] = 0.0
    return M.reshape(len(M), -1)
