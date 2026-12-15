#!/usr/bin/env python3
"""Halve the Freq column of the .gwa files written by the old fallback_scan.py.

fallback_scan.py used to write "Freq": g.p * 2.0, but Geno.p is already the allele
frequency (mean dosage / 2, lmm_fast.py line 36), so those files hold the mean
dosage. 04_analyze.py then reports peak_maf = min(Freq, 1 - Freq), which turned a
true MAF of 0.500 into 0.000, 0.363 into 0.274 and 0.059 into 0.118.

Only the scans GCTA could not run are affected (marked by a .from_fallback file);
GCTA writes Freq correctly for every other scan. Freq is used nowhere else in the
pipeline, so this plus a rerun of 04_analyze.py is enough - no remapping needed.

Safe to run twice: a file whose Freq is already a frequency (max <= 0.5) is skipped.

Run from gwas/gwas_perm:   python fix_fallback_freq.py
Then:                      python 04_analyze.py
"""
import glob, os, csv

fixed = skipped = 0
for marker in sorted(glob.glob("gcta_out/*.from_fallback")):
    gwa = marker[: -len(".from_fallback")] + ".gwa"
    if not os.path.exists(gwa):
        print(f"  missing, skipped: {gwa}")
        continue

    with open(gwa) as fh:
        rdr = csv.DictReader(fh, delimiter="\t")
        cols, rows = rdr.fieldnames, list(rdr)

    vals = [float(r["Freq"]) for r in rows if r["Freq"] not in ("NA", "")]
    if not vals or max(vals) <= 0.5 + 1e-9:
        print(f"  already a frequency, skipped: {os.path.basename(gwa)}")
        skipped += 1
        continue

    for r in rows:
        if r["Freq"] not in ("NA", ""):
            r["Freq"] = repr(float(r["Freq"]) / 2.0)

    tmp = gwa + ".tmp"
    with open(tmp, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    os.replace(tmp, gwa)
    print(f"  halved Freq in {os.path.basename(gwa)} ({len(rows):,} markers)")
    fixed += 1

print(f"\n{fixed} file(s) corrected, {skipped} already correct.")
if fixed:
    print("Now rerun:  python 04_analyze.py")
