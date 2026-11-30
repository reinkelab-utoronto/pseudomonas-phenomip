#!/usr/bin/env python3
"""Significance of the 20 scans: single-scan threshold, Bonferroni across scans, permutation p-values, QTL intervals.

Decision rule used in the paper: a QTL is reported when its peak passes
  the experiment-wide permutation test across all 20 scans (p < 0.05). The Bonferroni columns are
  kept in the output for reference but do not decide anything.

Permutation p-values
  per scan         share of permutations in which that scan's largest -log10(p) is >= the observed one
  experiment-wide  single-step min-P (Westfall & Young): every scan is first put on its own permutation p-value
                   scale, then the smallest p-value over the 20 scans of each permutation is compared with the
                   observed p-value. This keeps a scan with a wide null from dominating the family.
"""
import os, re, subprocess, sys, json, numpy as np, pandas as pd
from scipy import stats
from common import *
from lmm_fast import NUM_CHROM
AGG = os.environ.get("NEMASCAN_AGGREGATE", "../nemascan-nf/modules/local/aggregate_mappings/resources/usr/bin/aggregate_mappings.py")
os.makedirs(RESULTS_DIR, exist_ok=True)
T_SCAN, T_EXP = thresholds(); NS = len(SCAN_KEYS)

def load_scan(trait, model):
    d = pd.read_csv(f"{GCTA_OUT}/{trait}_{model}.gwa", sep="\t"); d.columns = [c.upper() for c in d.columns]
    d = d.rename(columns={"BP": "POS", "B": "BETA", "FREQ": "AF1"})
    d["CHROM"] = d.CHR.map(NUM_CHROM); d["marker"] = d.CHROM + ":" + d.POS.astype(str)
    d["log10p"] = -np.log10(d.P); d["chi2"] = (d.BETA / d.SE) ** 2
    return d
scans = {k: load_scan(*k) for k in SCAN_KEYS}
n_strains = len(pd.read_csv("geno/gwa.fam", sep=r"\s+", header=None))
obs = np.array([scans[k].log10p.max() for k in SCAN_KEYS])

# ---- permutation p-values
M = load_perm_maxima(); B = len(M)
p_scan = ((M >= obs).sum(axis=0) + 1) / (B + 1)
ranks = np.column_stack([(B - stats.rankdata(M[:, s], method="min") + 1) / B for s in range(NS)])   # each permuted scan on its own p scale
minp = ranks.min(axis=1)
p_exp = np.array([((minp <= p).sum() + 1) / (B + 1) for p in p_scan])
thr_scan = np.quantile(M, 1 - ALPHA, axis=0)                           # per-scan 5% threshold
thr_exp = np.array([np.quantile(M[:, s], 1 - np.quantile(minp, ALPHA)) for s in range(NS)])   # per-scan threshold giving 5% experiment-wide
false_pos_rate = float((M.max(axis=1) >= T_SCAN).mean())               # P(>=1 scan crosses the single-scan threshold | no signal)

# ---- one row per scan
rows = []
for i, (t, m) in enumerate(SCAN_KEYS):
    d = scans[(t, m)]; pk = d.loc[d.log10p.idxmax()]
    test, h2, h2p = "mixed model", np.nan, np.nan
    if m == "inbred":
        # GCTA writes its own .log; .stdout is only present where the shell captured it.
        log_path = next((f"{GCTA_OUT}/{t}_inbred{ext}" for ext in (".log", ".stdout")
                         if os.path.exists(f"{GCTA_OUT}/{t}_inbred{ext}")), None)
        log = open(log_path).read() if log_path else ""
        hit = re.search(r"Heritability = ([\d.eE+-]+) \(Pval = ([\d.eE+-]+)\)", log)
        if hit: h2, h2p = map(float, hit.groups())
        if "linear regression analysis" in log: test = "LINEAR REGRESSION (GCTA fallback, no relatedness correction)"
        # scans GCTA could not run on this system (see fallback_scan.py)
        if os.path.exists(f"{GCTA_OUT}/{t}_inbred.from_fallback"):
            test += " [computed by fallback_scan.py: GCTA crashed on this scan]"
    r = dict(trait=t, label=short(t), model=m, test_actually_run=test, fastGWA_h2=h2, fastGWA_h2_pval=h2p,
             lambda_GC=float(np.median(d.chi2) / stats.chi2.ppf(0.5, 1)), peak_marker=pk.marker, peak_maf=float(min(pk.AF1, 1 - pk.AF1)),
             peak_log10p=float(pk.log10p), passes_single_scan_threshold=bool(pk.log10p >= T_SCAN), passes_bonferroni_all_scans=bool(pk.log10p >= T_EXP),
             perm_per_scan_p=float(p_scan[i]), perm_experiment_wide_p=float(p_exp[i]),
             perm_per_scan_5pct_threshold=float(thr_scan[i]), perm_experiment_wide_5pct_threshold=float(thr_exp[i]))
    # Decision rule (agreed with AWR): experiment-wide permutation test across all 20 scans only;
    # the Bonferroni columns are kept for reference but no longer decide anything.
    r["reported_as_QTL"] = bool(r["perm_experiment_wide_p"] < ALPHA)
    if "LINEAR" in test:                                                # exact t reference for the same regression
        r["peak_log10p_t_test"] = float(-(stats.t.logsf(abs(pk.BETA / pk.SE), n_strains - 2) + np.log(2)) / np.log(10))
    rows.append(r)
summ = pd.DataFrame(rows); summ.to_csv(f"{RESULTS_DIR}/scan_summary.tsv", sep="\t", index=False)

# ---- QTL intervals with NemaScan's own caller
with open(f"{RESULTS_DIR}/chrom_numbering.txt", "w") as f:
    f.write("chromosome\tchrom_number\n" + "".join(f"{c}\t{k}\n" for k, c in sorted(NUM_CHROM.items())))
def call_qtl(trait, model, threshold):
    """NemaScan's interval caller. It exits non-zero when no marker passes the threshold, and on
    scans written by fallback_scan.py (which has no effect size or standard error to report), so
    a failure here means 'no interval', not an error."""
    out = f"{RESULTS_DIR}/tmp_qtl.tsv"
    r = subprocess.run([sys.executable, AGG, f"{GCTA_OUT}/{trait}_{model}.gwa", "--snp_grouping", "1000", "--CI_size", "150", "--method", model, "--trait", trait,
                        "--chromosome_names", f"{RESULTS_DIR}/chrom_numbering.txt", "--output", out, "--significance_threshold", str(threshold)], capture_output=True, text=True)
    if r.returncode != 0 or not os.path.exists(out):
        if os.path.exists(f"{GCTA_OUT}/{trait}_inbred.from_fallback") and model == "inbred":
            print(f"  no interval for {trait} {model} (scan from fallback_scan.py)")
        return pd.DataFrame()
    q = pd.read_csv(out, sep="\t"); os.remove(out); return q
calls = []
# Intervals at each scan's experiment-wide permutation threshold (the reported calls), plus the
# single-scan and Bonferroni thresholds for reference.
for i, k in enumerate(SCAN_KEYS):
    q = call_qtl(*k, thr_exp[i])
    if len(q): q.insert(0, "threshold", "permutation_experiment_wide"); q.insert(1, "threshold_value", thr_exp[i]); calls.append(q)
for name, thr in (("single_scan", T_SCAN), (f"bonferroni_{NS}_scans", T_EXP)):
    for k in SCAN_KEYS:
        q = call_qtl(*k, thr)
        if len(q): q.insert(0, "threshold", name); q.insert(1, "threshold_value", thr); calls.append(q)
qtl = pd.concat(calls, ignore_index=True) if calls else pd.DataFrame()
qtl.to_csv(f"{RESULTS_DIR}/qtl_calls.tsv", sep="\t", index=False)
pd.DataFrame([("single_scan", T_SCAN, f"0.05 / {INDEPENDENT_TESTS:.0f} independent tests (CaeNDR)"), (f"bonferroni_{NS}_scans", T_EXP, f"single-scan threshold x {NS} scans")],
             columns=["threshold", "neg_log10_p", "definition"]).to_csv(f"{RESULTS_DIR}/thresholds.tsv", sep="\t", index=False)
json.dump(dict(n_strains=n_strains, n_markers=len(scans[SCAN_KEYS[0]]), n_scans=NS, n_permutations=B, single_scan_threshold=T_SCAN, bonferroni_threshold=T_EXP,
               prob_any_scan_crosses_single_scan_threshold_under_null=false_pos_rate), open(f"{RESULTS_DIR}/key_numbers.json", "w"), indent=1)

pd.set_option("display.width", 250); pd.set_option("display.max_columns", 30); pd.set_option("display.float_format", lambda v: f"{v:.4g}")
print(f"{n_strains} strains, {NS} scans, {B} permutations")
print(f"single-scan threshold {T_SCAN:.3f}; Bonferroni for {NS} scans {T_EXP:.3f}")
print(f"with no signal, at least one scan crosses the single-scan threshold in {false_pos_rate:.0%} of permutations\n")
print(summ[["label", "model", "peak_marker", "peak_log10p", "lambda_GC", "passes_single_scan_threshold", "passes_bonferroni_all_scans", "perm_per_scan_p", "perm_experiment_wide_p", "reported_as_QTL"]]
      .rename(columns={"passes_single_scan_threshold": "single", "passes_bonferroni_all_scans": "bonf", "perm_experiment_wide_p": "perm_expt_p", "reported_as_QTL": "QTL"}).to_string(index=False))
print("\nQTL intervals:"); print(qtl.to_string(index=False) if len(qtl) else "none")
