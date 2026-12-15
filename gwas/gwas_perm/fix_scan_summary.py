#!/usr/bin/env python3
"""Correct peak_maf and the fallback wording in results/scan_summary.tsv.

The old fallback_scan.py wrote the mean dosage into the .gwa Freq column instead of
the allele frequency, so 04_analyze.py reported peak_maf = min(Freq, 1 - Freq) of a
number that can exceed 1: a true MAF of 0.500 came out as 0.000, 0.363 as 0.274 and
0.059 as 0.118. Only the three scans GCTA could not run are affected.

Run fix_fallback_freq.py first: this reads the corrected peak_maf straight out of
the .gwa files rather than trying to invert the old value.

Everything else is left exactly as the mapping produced it - qtl_calls.tsv,
thresholds.tsv and key_numbers.json are not touched, and nothing is re-run, so the
intervals and permutation p-values are unchanged.

Run from gwas/gwas_perm:   python fix_scan_summary.py
"""
import csv, os, shutil

PATH = "results/scan_summary.tsv"
OLD = "GCTA crashed on this scan"
NEW = "the GCTA build segfaulted on this scan"

if not os.path.exists(PATH):
    raise SystemExit(f"Not found: {PATH}. Run this from gwas/gwas_perm.")

with open(PATH) as fh:
    rdr = csv.DictReader(fh, delimiter="\t")
    cols, rows = rdr.fieldnames, list(rdr)

shutil.copy(PATH, PATH + ".bak")
n_maf = n_txt = 0
for r in rows:
    if "fallback_scan.py" not in r.get("test_actually_run", ""):
        continue

    gwa = f"gcta_out/{r['trait']}_{r['model']}.gwa"
    if not os.path.exists(gwa):
        print(f"  {gwa} not found; peak_maf left as it was")
    else:
        with open(gwa) as fh:
            g = list(csv.DictReader(fh, delimiter="\t"))
        want = r["peak_marker"].split(":")[-1]          # peak_marker is CHROM:BP
        hit = [x for x in g if x["bp"] == want]
        if len(hit) != 1:
            print(f"  {r['trait']} {r['model']}: peak bp {want} not found in {gwa}; left as it was")
        else:
            f1 = float(hit[0]["Freq"])
            if f1 > 0.5 + 1e-9:
                raise SystemExit(f"{gwa} still holds dosages (Freq {f1:.3f} > 0.5). "
                                 "Run fix_fallback_freq.py first.")
            true = min(f1, 1.0 - f1)
            print(f"  {r['trait']:34s} {r['model']:7s} peak_maf {float(r['peak_maf']):.4f} -> {true:.4f}")
            r["peak_maf"] = repr(true)
            n_maf += 1

    if OLD in r["test_actually_run"]:
        r["test_actually_run"] = r["test_actually_run"].replace(OLD, NEW)
        n_txt += 1

with open(PATH, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
    w.writeheader(); w.writerows(rows)

print(f"\n{n_maf} peak_maf value(s) corrected, {n_txt} note(s) reworded.")
print(f"Previous file kept as {PATH}.bak")
