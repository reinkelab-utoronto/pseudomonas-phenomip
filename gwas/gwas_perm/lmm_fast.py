"""Fast numpy re-implementation of the two GCTA analyses NemaScan runs. Used ONLY for permutations.

  * loco   : gcta64 --mlma-loco          REML (Vg, Ve) per left-out chromosome, then for every marker
                                         chi2 = (x'V^-1 r)^2 / (x'V^-1 x),  r = y - GLS mean
  * inbred : gcta64 --fastGWA-mlm-exact  fastGWA-REML grid search for Vg on the sparse inbred GRM with
                                         Vg + Ve fixed at the phenotypic variance; same chi2 as above.
                                         If Vg is not significant (Wald p > 0.05) GCTA silently switches to
                                         ordinary linear regression (residual variance on n-2 df, p-value
                                         from chi-square(1)); that fallback is reproduced here too.

Observed-data results in this analysis always come from GCTA itself. This module is validated against
GCTA (04_validate_fast_lmm.py) and is then used to map thousands of permuted phenotypes quickly.
"""
import numpy as np, pandas as pd
from scipy import stats, optimize

CHROM_NUM = {"I": 1, "II": 2, "III": 3, "IV": 4, "V": 5, "X": 6, "MtDNA": 7}
NUM_CHROM = {v: k for k, v in CHROM_NUM.items()}


class Geno:
    def __init__(self, bfile_prefix, genotype_matrix_tsv):
        bim = pd.read_csv(bfile_prefix + ".bim", sep="\t", header=None, names=["chr", "snp", "cm", "bp", "a1", "a2"])
        fam = pd.read_csv(bfile_prefix + ".fam", sep=r"\s+", header=None)
        gm = pd.read_csv(genotype_matrix_tsv, sep="\t")
        gm.index = [f"{CHROM_NUM[c]}:{p}" for c, p in zip(gm.CHROM, gm.POS)]
        gm = gm.loc[bim.snp]                                       # same marker order as the PLINK files
        self.strains = list(fam[0])
        G = gm[self.strains].to_numpy(dtype=float)                 # -1 REF/REF, 1 ALT/ALT, NaN het
        alt_count = np.where(np.isnan(G), 1.0, G + 1.0)            # copies of ALT
        a1_is_alt = (bim.a1.to_numpy() == gm.ALT.to_numpy())
        assert np.all(a1_is_alt | (bim.a1.to_numpy() == gm.REF.to_numpy()))
        self.X = np.where(a1_is_alt[:, None], alt_count, 2.0 - alt_count)   # copies of A1 (markers x strains)
        self.chr, self.bp, self.snp = bim.chr.to_numpy(), bim.bp.to_numpy(), bim.snp.to_numpy()
        self.m, self.n = self.X.shape
        self.p = self.X.mean(axis=1) / 2.0
        self.Xc = self.X - 2.0 * self.p[:, None]                   # centred genotypes
        self.chroms = sorted(set(self.chr))


def reml_h2(eta2, lam):
    """Profile REML over h2 = Vg/(Vg+Ve) for y ~ N(mu 1, Vg A + Ve I).
    eta2: squared projections of y on the eigenvectors of S A S (S removes the mean); lam: its eigenvalues."""
    q = len(lam)
    def nll_vec(h):
        d = np.multiply.outer(h, lam) + (1.0 - h)[:, None]
        return 0.5 * (q * np.log((eta2 / d).sum(axis=1)) + np.log(d).sum(axis=1))
    grid = np.linspace(1e-6, 1 - 1e-6, 401)
    vals = nll_vec(grid)
    k = int(np.argmin(vals))
    lo, hi = grid[max(k - 1, 0)], grid[min(k + 1, len(grid) - 1)]
    res = optimize.minimize_scalar(lambda h: nll_vec(np.array([h]))[0], bounds=(lo, hi), method="bounded",
                                   options={"xatol": 1e-10})
    h = res.x if res.fun <= vals[k] else grid[k]
    d = h * lam + (1.0 - h)
    s2 = np.sum(eta2 / d) / q
    return h * s2, (1.0 - h) * s2


def _ai_step(vg, ve, lam, yU, oU):
    """One average-information REML update (as in GCTA) at (vg, ve), in the eigenbasis of A."""
    d = vg * lam + ve
    xvx = np.sum(oU ** 2 / d)
    PU = lambda v: v / d - oU / d * (np.sum(oU * v / d) / xvx)
    Py = PU(yU)
    APy = lam * Py
    trPA = np.sum(lam / d) - np.sum(lam * oU ** 2 / d ** 2) / xvx
    trP = np.sum(1.0 / d) - np.sum(oU ** 2 / d ** 2) / xvx
    dL = -0.5 * np.array([trPA - APy @ Py, trP - Py @ Py])
    PAPy, PPy = PU(APy), PU(Py)
    AI = 0.5 * np.array([[APy @ PAPy, APy @ PPy], [APy @ PPy, Py @ PPy]])
    return np.linalg.solve(AI, dL)


def gcta_constrained_fixed_point(vg_at_zero, vp, lam, yU, oU):
    """GCTA's AI-REML when a variance component hits zero.

    GCTA resets the negative component to 1e-6*Vp and subtracts the overshoot from the other one
    (gcta::constrain_varcmp), so its iterations settle where the AI update leaves Vg+Ve unchanged - not at the
    constrained REML optimum. In that case the free component ends up a few percent away from the optimum,
    which changes the test statistics slightly; reproduced here so that permuted scans match GCTA."""
    tiny = 1e-6 * vp
    def f(v):
        step = _ai_step(tiny, v, lam, yU, oU) if vg_at_zero else _ai_step(v, tiny, lam, yU, oU)
        return step[0] + step[1]
    grid = vp * np.geomspace(0.3, 6.0, 60)
    vals = np.array([f(v) for v in grid])
    sign_change = np.where(np.sign(vals[:-1]) != np.sign(vals[1:]))[0]
    if len(sign_change) == 0:
        free = vp
    else:                                                           # root closest to Vp
        k = sign_change[np.argmin(np.abs(np.log(grid[sign_change] / vp)))]
        free = optimize.brentq(f, grid[k], grid[k + 1], xtol=1e-10 * vp)
    return (tiny, free) if vg_at_zero else (free, tiny)


def _mean_free_eigen(A):
    n = A.shape[0]
    S = np.eye(n) - 1.0 / n
    lam, U = np.linalg.eigh(S @ A @ S)
    keep = np.argsort(lam)[1:]                                     # drop the direction of the mean
    return lam[keep], U[:, keep]


class LocoModel:
    """gcta64 --mlma-loco."""
    def __init__(self, g: Geno):
        self.g = g
        W = g.Xc / np.sqrt(2.0 * g.p * (1.0 - g.p))[:, None]
        per_chr = {c: (W[g.chr == c].T @ W[g.chr == c], int((g.chr == c).sum())) for c in g.chroms}
        self.A_all = sum(v[0] for v in per_chr.values()) / sum(v[1] for v in per_chr.values())
        self.parts = {}
        for c in g.chroms:
            A = sum(per_chr[k][0] for k in g.chroms if k != c) / sum(per_chr[k][1] for k in g.chroms if k != c)
            lam, U = _mean_free_eigen(A)
            lamA, UA = np.linalg.eigh(A)
            idx = np.where(g.chr == c)[0]
            XU = g.Xc[idx] @ UA                                    # genotypes rotated once
            self.parts[c] = dict(lam=lam, U=U, lamA=lamA, UA=UA, idx=idx, XU=XU, XU2=XU ** 2,
                                 oneU=UA.T @ np.ones(g.n))

    def scan(self, y):
        chi2 = np.empty(self.g.m)
        vc = {}
        vp = np.var(y, ddof=1)
        for c, pt in self.parts.items():
            yU = pt["UA"].T @ y
            vg, ve = reml_h2((pt["U"].T @ y) ** 2, pt["lam"])
            if vg < 1e-5 * vp or ve < 1e-5 * vp:                    # REML optimum on the boundary
                vg, ve = gcta_constrained_fixed_point(vg < ve, vp, pt["lamA"], yU, pt["oneU"])
            vc[c] = (vg, ve)
            d = vg * pt["lamA"] + ve
            mu = np.sum(pt["oneU"] * yU / d) / np.sum(pt["oneU"] ** 2 / d)      # GLS mean
            rU = (yU - mu * pt["oneU"]) / d
            chi2[pt["idx"]] = (pt["XU"] @ rU) ** 2 / (pt["XU2"] @ (1.0 / d))
        return chi2, vc


class InbredModel:
    """gcta64 --fastGWA-mlm-exact --grm-sparse (with GCTA's linear-regression fallback)."""
    def __init__(self, g: Geno, sparse_grm_prefix):
        self.g = g
        ids = pd.read_csv(sparse_grm_prefix + ".grm.id", sep=r"\s+", header=None)[0].tolist()
        assert ids == g.strains
        sp = pd.read_csv(sparse_grm_prefix + ".grm.sp", sep=r"\s+", header=None)
        A = np.zeros((g.n, g.n))
        A[sp[0].to_numpy(), sp[1].to_numpy()] = sp[2].to_numpy()
        A[sp[1].to_numpy(), sp[0].to_numpy()] = sp[2].to_numpy()
        self.A = A
        self.lamA, self.UA = np.linalg.eigh(A)
        self.oneU = self.UA.T @ np.ones(g.n)
        self.XU = g.Xc @ self.UA
        self.XU2 = self.XU ** 2
        self.xx = np.einsum("ij,ij->i", g.Xc, g.Xc)

    def fit(self, y):
        n = self.g.n
        yc = y - y.mean()
        vp = yc @ yc / (n - 1)
        yU, oU = self.UA.T @ yc, self.oneU
        def logl(vg):                                              # REML logL, vectorised over a grid of Vg
            d = np.multiply.outer(vg, self.lamA) + (vp - vg)[:, None]
            ok = (d > 0).all(axis=1)
            d = np.where(d > 0, d, 1.0)
            xvx = (oU ** 2 / d).sum(axis=1)
            ypy = (yU ** 2 / d).sum(axis=1) - (yU * oU / d).sum(axis=1) ** 2 / xvx
            return np.where(ok, -0.5 * (np.log(d).sum(axis=1) + np.log(xvx) + ypy), -np.inf)
        lo, hi = 0.0, 2.0 * vp                                      # fastGWA-REML: iterative grid search
        for _ in range(40):
            grid = np.linspace(lo, hi, 126)
            best = grid[int(np.argmax(logl(grid)))]
            step = grid[1] - grid[0]
            lo, hi = max(best - step, 0.0), best + step
            if step < 1e-11 * max(vp, 1e-300):
                break
        vg, ve = best, vp - best
        d = vg * self.lamA + ve
        # Wald test of Vg from the average-information matrix (reproduces GCTA's "Heritability ... Pval")
        se, pval = np.nan, 1.0
        if np.all(d > 0):
            xvx = np.sum(oU ** 2 / d)
            PyU = yU / d - oU / d * (np.sum(yU * oU / d) / xvx)     # U'Py
            def PU(vU):                                             # U'P U applied to a rotated vector
                return vU / d - oU / d * (np.sum(oU * vU / d) / xvx)
            APyU = self.lamA * PyU
            PAPyU, PPyU = PU(APyU), PU(PyU)
            AI = 0.5 * np.array([[APyU @ PAPyU, APyU @ PPyU], [APyU @ PPyU, PyU @ PPyU]])
            try:
                cov = np.linalg.inv(AI)
                if cov[0, 0] > 0:
                    se = np.sqrt(cov[0, 0]); pval = 2 * stats.norm.sf(abs(vg / se))
            except np.linalg.LinAlgError:
                pass
        return dict(vg=vg, ve=ve, vp=vp, se=se, p=pval, d=d, yU=yU, yc=yc)

    def scan(self, y, force=None):
        n = self.g.n
        f = self.fit(y)
        if f["ve"] <= 0:                                            # GCTA: "Error: fastGWA-REML can't converge" -> no output for this scan
            f["model_used"] = "FAILED"
            return np.full(self.g.m, np.nan), f
        use_lr = (not np.isfinite(f["p"])) or (f["p"] > 0.05)
        if force is not None:
            use_lr = (force == "LR")
        if use_lr:                                                  # GCTA fallback: OLS, chi-square(1) p-value
            xy = self.g.Xc @ f["yc"]
            b = xy / self.xx
            s2 = (f["yc"] @ f["yc"] - b * xy) / (n - 2)
            chi2 = b ** 2 * self.xx / s2
        else:
            chi2 = (self.XU @ (f["yU"] / f["d"])) ** 2 / (self.XU2 @ (1.0 / f["d"]))
        f["model_used"] = "LR" if use_lr else "MLM"
        return chi2, f


def chi2_to_log10p(chi2):
    return -stats.chi2.logsf(chi2, 1) / np.log(10)
