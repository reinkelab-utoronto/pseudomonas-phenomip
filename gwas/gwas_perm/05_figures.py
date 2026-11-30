#!/usr/bin/env python3
"""Figures: (1) concise main figure, (2) Manhattan plots of all 20 scans.

Main figure   A  strongest association of every scan against both thresholds
              B  Manhattan plot of the top scan (BSA intervals drawn above it when that scan is MYb114)
              C  phenotype by genotype at the peak marker
              D  where the observed peak sits among the permuted scans
"""
import os, numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from common import *
from lmm_fast import NUM_CHROM

os.makedirs(FIG_DIR, exist_ok=True)
plt.rcParams.update({"font.size": 7, "axes.titlesize": 8, "axes.labelsize": 7.5, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
                     "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6})
T_SCAN, T_EXP = thresholds(); NS = len(SCAN_KEYS)
C_LOCO, C_SIG, C_SUG, GREY1, GREY2 = "#1b6ca8", "#c0392b", "#e08e1a", "#9aa3ab", "#5c6770"
CHROMS = ["I", "II", "III", "IV", "V", "X"]
# BSA intervals for MYb114 (Table 2), drawn above the Manhattan plot when the focal scan is a MYb114 trait
BSA = {"M114": [("JU2610", "I", 11222013, 14141901), ("JU2610", "IV", 12232201, 17493090), ("JU2610", "X", 5089, 17718863),
                ("ED3005", "IV", 2011000, 5807660), ("ED3005", "IV", 10199143, 10576130)]}
BSA_COL = {"JU2610": "#2e7d5b", "ED3005": "#7fb89c"}

def load_scan(t, m):
    x = pd.read_csv(f"{GCTA_OUT}/{t}_{m}.gwa", sep="\t"); x.columns = [c.upper() for c in x.columns]
    x = x.rename(columns={"BP": "POS"}); x["CHROM"] = x.CHR.map(NUM_CHROM); x["lp"] = -np.log10(x.P)
    return x[x.CHROM.isin(CHROMS)].reset_index(drop=True)
S = {k: load_scan(*k) for k in SCAN_KEYS}
summ = pd.read_csv(f"{RESULTS_DIR}/scan_summary.tsv", sep="\t").set_index(["trait", "model"])
clen = S[SCAN_KEYS[0]].groupby("CHROM").POS.max().reindex(CHROMS); GAP = 2.5e6
off = {c: float(sum(clen[k] + GAP for k in CHROMS[:i])) for i, c in enumerate(CHROMS)}
gx1 = lambda c, p: (p + off[c]) / 1e6

def manhattan(ax, d, size=2.2, label_chrom=True):
    x = (d.POS.to_numpy() + d.CHROM.map(off).to_numpy()) / 1e6; lp = d.lp.to_numpy()
    idx = d.CHROM.map({c: i for i, c in enumerate(CHROMS)}).to_numpy()
    col = np.where(idx % 2 == 0, GREY1, GREY2).astype(object); col[lp >= T_SCAN] = C_SUG; col[lp >= T_EXP] = C_SIG; hi = lp >= T_SCAN
    ax.scatter(x[~hi], lp[~hi], s=size, c=list(col[~hi]), linewidths=0, rasterized=True, zorder=2)
    ax.scatter(x[hi], lp[hi], s=size * 4.5, c=list(col[hi]), linewidths=0, zorder=3)
    ax.axhline(T_SCAN, color="k", lw=0.6, ls=(0, (4, 3)), zorder=1); ax.axhline(T_EXP, color=C_SIG, lw=0.7, zorder=1)
    ax.set_xlim(-1, gx1("X", clen["X"]) + 1)
    if label_chrom: ax.set_xticks([gx1(c, clen[c] / 2) for c in CHROMS]); ax.set_xticklabels(CHROMS); ax.tick_params(axis="x", length=0)
    else: ax.set_xticks([])

# ================================================================================================ main figure
focus = summ.peak_log10p.idxmax()                                   # (trait, model) of the strongest scan
cond = focus[0].split("_avg_")[0]
second = "M117_avg_auc_zscore" if focus[0] == "M114_avg_auc_zscore" else ("M114_avg_auc_zscore" if focus[0] == "M117_avg_auc_zscore" else None)
d = S[focus]; pk = d.loc[d.lp.idxmax()]; pk_col = C_SIG if pk.lp >= T_EXP else C_SUG
fig = plt.figure(figsize=(7.2, 5.6))
gs = fig.add_gridspec(2, 3, width_ratios=[1.15, 1.0, 1.0], height_ratios=[1.12, 1.0], wspace=0.55, hspace=0.5, left=0.115, right=0.975, top=0.93, bottom=0.085)
# ---- A
ax = fig.add_subplot(gs[:, 0]); ys = np.arange(len(TRAITS))[::-1]
for y, t in zip(ys, TRAITS):
    a, b = summ.loc[(t, "loco"), "peak_log10p"], summ.loc[(t, "inbred"), "peak_log10p"]
    ax.plot([a, b], [y, y], color="#cfd4d8", lw=1.2, zorder=1)
    for v, m in ((a, "loco"), (b, "inbred")):
        col = C_SIG if v >= T_EXP else (C_SUG if v >= T_SCAN else (C_LOCO if m == "loco" else "white"))
        ax.scatter(v, y, s=26, marker="o" if m == "loco" else "s", facecolor=col, edgecolor=C_LOCO if (m == "loco" and v < T_SCAN) else ("#555" if v < T_SCAN else col), linewidths=0.8, zorder=3)
        if v >= T_SCAN:
            star = "*" if "LINEAR" in summ.loc[(t, m), "test_actually_run"] else ""
            ax.annotate(summ.loc[(t, m), "peak_marker"] + star, (v, y), xytext=(0, 6), textcoords="offset points", ha="center", fontsize=5.6, color=col)
for k in range(1, len(TRAITS) // 2): ax.axhline(2 * k - 0.5, color="#eeeeee", lw=0.6, zorder=0)
ax.axvline(T_SCAN, color="k", lw=0.6, ls=(0, (4, 3))); ax.axvline(T_EXP, color=C_SIG, lw=0.7)
ax.text(T_SCAN, 1.008, f"one scan\n({T_SCAN:.2f})", transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=5.8, linespacing=1.0)
ax.text(T_EXP, 1.008, f"all {NS} scans\n({T_EXP:.2f})", transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=5.8, color=C_SIG, linespacing=1.0)
ax.set_yticks(ys); ax.set_yticklabels([short(t) for t in TRAITS]); ax.set_ylim(-0.7, len(TRAITS) - 0.3); ax.set_xlim(2.8, max(7.2, summ.peak_log10p.max() + 0.5))
ax.set_xlabel("strongest association in scan, $-\\log_{10}p$")
ax.legend(handles=[Line2D([], [], marker="o", ls="", mfc=C_LOCO, mec=C_LOCO, ms=4.5, label="LOCO"), Line2D([], [], marker="s", ls="", mfc="white", mec="#555", ms=4.5, label="inbred")],
          loc="lower right", frameon=False, fontsize=6, handletextpad=0.2, borderaxespad=0.1)
ax.text(-0.42, 1.03, "A", transform=ax.transAxes, fontweight="bold", fontsize=8)
# ---- B
ax = fig.add_subplot(gs[0, 1:]); manhattan(ax, d, size=3); top = max(d.lp.max(), T_EXP) + 0.35
if cond in BSA:
    for name, c, s0, e0 in BSA[cond]:
        yb = top + (0.55 if name == "JU2610" else 0.15); ax.plot([gx1(c, s0), gx1(c, e0)], [yb, yb], color=BSA_COL[name], lw=2.6, solid_capstyle="butt")
    ax.text(0.80, 1.035, "BSA intervals:", transform=ax.transAxes, ha="right", fontsize=5.8)
    ax.text(0.81, 1.035, "JU2610", transform=ax.transAxes, fontsize=5.8, color=BSA_COL["JU2610"], fontweight="bold"); ax.text(0.905, 1.035, "ED3005", transform=ax.transAxes, fontsize=5.8, color="#5d9a7c", fontweight="bold")
ax.annotate(f"{pk.CHROM}:{pk.POS / 1e6:.2f} Mb", (gx1(pk.CHROM, pk.POS), pk.lp), xytext=(-7, -7), textcoords="offset points", ha="right", va="center", fontsize=6, color=pk_col)
ax.set_ylim(0, top + 0.85); ax.set_ylabel("$-\\log_{10}p$"); ax.set_xlabel("chromosome", labelpad=1)
ax.text(-0.09, 1.045, "B", transform=ax.transAxes, fontweight="bold", fontsize=8); ax.set_title(f"{short(focus[0])} z-score, {focus[1].upper() if focus[1] == 'loco' else focus[1]} model", fontsize=7.5, loc="left", x=0.02)
# ---- C
gm = pd.read_csv(GENOTYPE_MATRIX, sep="\t"); strains = pd.read_csv("geno/gwa.fam", sep=r"\s+", header=None)[0].tolist()
alt = gm[(gm.CHROM == pk.CHROM) & (gm.POS == pk.POS)].iloc[0][strains].astype(float) > 0
ax = fig.add_subplot(gs[1, 1]); rng = np.random.default_rng(1); xt, xl = [], []
for k, t in enumerate([focus[0]] + ([second] if second else [])):
    y = pd.read_csv(f"{TRAIT_DIR}/{t}.tsv", sep="\t", header=None, index_col=0)[2].reindex(strains)
    for j, (mask, lab, col) in enumerate(((~alt, "REF", "#5c6770"), (alt, "ALT", C_LOCO))):
        x0 = k * 2.6 + j; v = y[mask.to_numpy()].to_numpy()
        ax.scatter(x0 + rng.uniform(-0.2, 0.2, len(v)), v, s=5, color=col, alpha=0.6, linewidths=0, zorder=2)
        q1, q2, q3 = np.percentile(v, [25, 50, 75]); ax.plot([x0 - 0.3, x0 + 0.3], [q2, q2], color="k", lw=1.2, zorder=3); ax.plot([x0, x0], [q1, q3], color="k", lw=0.7, zorder=3)
        xt.append(x0); xl.append(f"{lab}\n{len(v)}")
    ax.text(k * 2.6 + 0.5, 1.03, short(t), transform=ax.get_xaxis_transform(), ha="center", fontsize=6.5)
ax.axhline(0, color="#dddddd", lw=0.6, zorder=0); ax.set_xticks(xt); ax.set_xticklabels(xl); ax.set_ylabel("fitness z-score")
ax.set_xlabel(f"genotype at {pk.CHROM}:{pk.POS:,} (n strains)", labelpad=2); ax.text(-0.3, 1.2, "C", transform=ax.transAxes, fontweight="bold", fontsize=8)
# ---- D
M = load_perm_maxima()[:, SCAN_KEYS.index(focus)]
ax = fig.add_subplot(gs[1, 2]); ax.hist(M, bins=np.linspace(2.5, max(8.5, pk.lp + 0.6), 44), density=True, color=GREY1, histtype="stepfilled", alpha=0.8)
ax.axvline(pk.lp, color=pk_col, lw=1.2); ax.text(pk.lp + 0.1, 0.97, "observed", transform=ax.get_xaxis_transform(), rotation=90, ha="left", va="top", fontsize=5.8, color=pk_col)
ax.set_xlabel("top $-\\log_{10}p$ in permuted scans", labelpad=2); ax.set_ylabel("density"); ax.set_yticks([])
ax.text(0.0, 1.03, f"{len(M):,} permutations", transform=ax.transAxes, fontsize=5.8); ax.text(-0.12, 1.2, "D", transform=ax.transAxes, fontweight="bold", fontsize=8)
for ext in ("png", "pdf"): fig.savefig(f"{FIG_DIR}/fig_main_concise.{ext}", dpi=300)
plt.close(fig)

# ================================================================================================ all scans
fig, axes = plt.subplots(len(TRAITS), 2, figsize=(7.2, 1.02 * len(TRAITS)), sharex=True, sharey=True, squeeze=False)
ymax = max(max(v.lp.max() for v in S.values()), T_EXP) + 0.5
for r, t in enumerate(TRAITS):
    for c, m in enumerate(MODELS):
        ax = axes[r, c]; manhattan(ax, S[(t, m)], size=1.4, label_chrom=(r == len(TRAITS) - 1)); ax.set_ylim(0, ymax)
        lr = "LINEAR" in summ.loc[(t, m), "test_actually_run"]
        ax.text(0.01, 0.9, short(t) + ("  (GCTA fell back to linear regression)" if lr else ""), transform=ax.transAxes, fontsize=6.2, va="top", fontweight="bold" if c == 0 else "normal")
        if r == 0: ax.set_title("LOCO model" if m == "loco" else "inbred model")
fig.supylabel("$-\\log_{10}p$", fontsize=8, x=0.02); fig.supxlabel("chromosome", fontsize=8, y=0.015)
fig.legend(handles=[Line2D([], [], color="k", lw=0.6, ls=(0, (4, 3)), label=f"single-scan threshold ({T_SCAN:.2f})"), Line2D([], [], color=C_SIG, lw=0.8, label=f"corrected for {NS} scans ({T_EXP:.2f})")],
           loc="upper center", ncol=2, frameon=False, fontsize=7, bbox_to_anchor=(0.5, 0.995))
fig.subplots_adjust(left=0.075, right=0.99, top=0.955, bottom=0.05, hspace=0.12, wspace=0.04)
for ext in ("png", "pdf"): fig.savefig(f"{FIG_DIR}/figS_manhattan_all_scans.{ext}", dpi=250)
print(f"wrote {FIG_DIR}/fig_main_concise.png and {FIG_DIR}/figS_manhattan_all_scans.png (focal scan: {short(focus[0])}, {focus[1]})")
