#!/usr/bin/env python3
"""Rebuild the PLINK fileset that NemaScan mapped, from the genotype matrix in the repo.

NemaScan (commit 2593ae0) builds its PLINK bed from the LD-pruned VCF, i.e. from exactly the
markers in genotype_matrix.tsv, with chromosomes renumbered I..V,X,MtDNA -> 1..7.
"""
import sys, numpy as np, pandas as pd
gm_path, out = sys.argv[1], sys.argv[2]
gm = pd.read_csv(gm_path, sep="\t")
strains = list(gm.columns[4:])
chrom_num = {"I":1,"II":2,"III":3,"IV":4,"V":5,"X":6,"MtDNA":7}
G = gm[strains].to_numpy(dtype=float)
# NemaScan's VCF filter keeps only sites with no missing calls, so the few "NA" cells in the
# matrix are heterozygous calls (0/1 -> NA in make_genotype_matrix); here: 11 cells, all MtDNA.
het = np.isnan(G)
print(f"heterozygous (NA) cells: {het.sum()} in {het.any(axis=1).sum()} markers, chromosomes {sorted(set(gm.CHROM[het.any(axis=1)]))}")
assert set(np.unique(G[~het])) <= {-1, 1}
print(f"{G.shape[0]} markers x {G.shape[1]} strains; chromosomes: {gm.CHROM.value_counts().to_dict()}")
# .map
with open(out + ".map", "w") as f:
    for c, p in zip(gm.CHROM, gm.POS):
        f.write(f"{chrom_num[c]}\t{chrom_num[c]}:{p}\t0\t{p}\n")
# .ped  (homozygous inbred lines: -1 = REF/REF, 1 = ALT/ALT)
ref, alt = gm.REF.to_numpy(), gm.ALT.to_numpy()
with open(out + ".ped", "w") as f:
    for j, s in enumerate(strains):
        a1 = np.where(G[:, j] == 1, alt, ref)            # het -> REF ALT
        a2 = np.where((G[:, j] == 1) | het[:, j], alt, ref)
        f.write(f"{s} {s} 0 0 0 -9 " + " ".join(f"{x} {y}" for x, y in zip(a1, a2)) + "\n")
gm[["CHROM","POS","REF","ALT"]].to_csv(out + ".markers.tsv", sep="\t", index=False)
