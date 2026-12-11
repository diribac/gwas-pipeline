"""
Sorghum GWAS pipeline in Python
---------------------------------------------------------------------------
The same pipeline as R/gwas_analysis.R, step by step:
  1. read genotypes & phenotypes
  2. SNP and sample quality control (QC)
  3. population structure (PCA) and kinship (VanRaden)
  4. association tests: naive GLM, GLM + PCs (Q), mixed model (Q + K, LOCO)
  5. significance thresholds, genomic inflation, QQ & Manhattan plots
  6. candidate regions around significant SNPs
Data : data/*.csv (SIMULATED, made by python/simulate_gwas_data.py)

Run from the project folder:   python python/gwas_analysis.py
Packages: numpy, pandas, scipy, matplotlib
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import minimize_scalar

Path("results").mkdir(exist_ok=True)
Path("figures").mkdir(exist_ok=True)

MAX_SAMPLE_MISSING = 0.20   # drop accessions missing >20% of SNPs
MIN_CALL_RATE = 0.90        # drop SNPs called in <90% of accessions
MIN_MAF = 0.05              # drop rare SNPs
N_PCS = 3                   # principal components used as covariates
ALPHA = 0.05

# ---------------------------------------------------------------------------
# 1. Read data
# ---------------------------------------------------------------------------
geno = pd.read_csv("data/genotypes.csv")
pheno = pd.read_csv("data/phenotypes.csv")
snp_map = geno[["snp_id", "chr", "pos"]]
X = geno.iloc[:, 3:].T.to_numpy(dtype=float)   # accessions in rows, SNPs in columns
acc = np.array(geno.columns[3:])
print(f"Raw data: {X.shape[0]} accessions x {X.shape[1]} SNPs")

# ---------------------------------------------------------------------------
# 2. Quality control
# ---------------------------------------------------------------------------
qc = [("raw", *X.shape)]

keep = np.isnan(X).mean(axis=1) <= MAX_SAMPLE_MISSING         # 2a. sample missingness
X, acc = X[keep], acc[keep]
qc.append(("sample missingness", *X.shape))

print("Heterozygous calls set to missing:", int(np.sum(X == 1)))  # 2b. inbreds: het -> NA
X[X == 1] = np.nan

keep = (~np.isnan(X)).mean(axis=0) >= MIN_CALL_RATE           # 2c. SNP call rate
X, snp_map = X[:, keep], snp_map[keep]
qc.append(("SNP call rate", *X.shape))

p = np.nanmean(X, axis=0) / 2                                  # 2d. minor allele frequency
keep = np.minimum(p, 1 - p) >= MIN_MAF
X, snp_map = X[:, keep], snp_map[keep].reset_index(drop=True)
qc.append(("minor allele frequency", *X.shape))

qc = pd.DataFrame(qc, columns=["step", "accessions", "snps"])
print(qc.to_string(index=False))
qc.to_csv("results/py_qc_summary.csv", index=False)

col_mean = np.nanmean(X, axis=0)                               # 2e. mean imputation
X = np.where(np.isnan(X), col_mean, X)

pheno = pheno.set_index("accession").loc[acc].reset_index()
y = pheno["anthracnose_score"].to_numpy()
n, m = X.shape

# ---------------------------------------------------------------------------
# 3. Population structure and kinship
# ---------------------------------------------------------------------------
Xs = (X - X.mean(0)) / X.std(0, ddof=1)
Uu, s, _ = np.linalg.svd(Xs, full_matrices=False)
pcs = Uu[:, :N_PCS] * s[:N_PCS]
var_exp = 100 * s**2 / np.sum(s**2)
print("Variance explained by PC1-PC3: " + ", ".join(f"{v:.1f}%" for v in var_exp[:3]))


def vanraden(M):
    """VanRaden (2008) genomic relationship matrix."""
    p = M.mean(0) / 2
    Z = M - 2 * p
    return Z @ Z.T / (2 * np.sum(p * (1 - p)))


# ---------------------------------------------------------------------------
# 4. Association tests
# ---------------------------------------------------------------------------
def scan_snps(y, S, C):
    """Test every SNP (column of S) in y = C + SNP + error, all at once."""
    Q, _ = np.linalg.qr(C)
    ry = y - Q @ (Q.T @ y)
    RS = S - Q @ (Q.T @ S)
    ss = np.sum(RS**2, axis=0)
    beta = RS.T @ ry / ss
    df = len(y) - C.shape[1] - 1
    rss = ry @ ry - beta**2 * ss
    se = np.sqrt(rss / df / ss)
    return pd.DataFrame({"beta": beta, "se": se,
                         "p": 2 * stats.t.sf(np.abs(beta / se), df)})


def reml_delta(y, C, U, lam):
    """REML estimate of delta = sigma2_e / sigma2_g (EMMA approach)."""
    yt, Ct = U.T @ y, U.T @ C
    nk = len(y) - C.shape[1]

    def neg_loglik(log_delta):
        w = 1 / (lam + np.exp(log_delta))
        CtW = Ct * w[:, None]
        A = CtW.T @ Ct
        r = yt - Ct @ np.linalg.solve(A, CtW.T @ yt)
        return 0.5 * (nk * np.log(np.sum(w * r**2) / nk) - np.sum(np.log(w))
                      + np.linalg.slogdet(A)[1])

    grid = np.arange(-5, 5.0001, 0.05) * np.log(10)    # coarse search, then refine
    best = grid[np.argmin([neg_loglik(g) for g in grid])]
    opt = minimize_scalar(neg_loglik, bounds=(best - 0.1, best + 0.1),
                          method="bounded", options={"xatol": 1e-6})
    return np.exp(opt.x)


def mlm_loco(y, X, C):
    """Mixed model with leave-one-chromosome-out kinship (EMMAX / P3D)."""
    res = pd.DataFrame(index=range(X.shape[1]), columns=["beta", "se", "p"], dtype=float)
    deltas = []
    for c in range(1, 11):
        on_c = (snp_map["chr"] == c).to_numpy()
        lam, U = np.linalg.eigh(vanraden(X[:, ~on_c]))
        lam = np.maximum(lam, 0)
        delta = reml_delta(y, C, U, lam)
        deltas.append(delta)
        w_half = 1 / np.sqrt(lam + delta)
        rot = lambda A: (U.T @ A) * (w_half[:, None] if A.ndim == 2 else w_half)
        res.loc[on_c, :] = scan_snps(rot(y), rot(X[:, on_c]), rot(C)).to_numpy()
    return res, np.array(deltas)


C_q = np.column_stack([np.ones(n), pcs])
mlm, deltas = mlm_loco(y, X, C_q)
models = {
    "GLM (naive)": scan_snps(y, X, np.ones((n, 1))),
    "GLM + PCs (Q)": scan_snps(y, X, C_q),
    "MLM (Q + K, LOCO)": mlm,
}
print(f"Mixed model: SNP-based heritability (average over LOCO fits) = {np.mean(1 / (1 + deltas)):.2f}")

# ---------------------------------------------------------------------------
# 5. Thresholds, inflation, plots
# ---------------------------------------------------------------------------
def bh_fdr(p):
    """Benjamini-Hochberg adjusted p-values (same as R's p.adjust 'BH')."""
    order = np.argsort(p)[::-1]
    ranked = p[order] * len(p) / np.arange(len(p), 0, -1)
    adj = np.minimum.accumulate(ranked)
    out = np.empty_like(adj)
    out[order] = np.minimum(adj, 1)
    return out


bonf = ALPHA / m
lam_gc = {k: np.median(stats.chi2.isf(r["p"], 1)) / stats.chi2.ppf(0.5, 1) for k, r in models.items()}
summary = pd.DataFrame({
    "model": list(models),
    "genomic_inflation_lambda": [round(lam_gc[k], 3) for k in models],
    "n_significant_bonferroni": [int((r["p"] < bonf).sum()) for r in models.values()],
    "n_significant_fdr5": [int((bh_fdr(r["p"].to_numpy()) < ALPHA).sum()) for r in models.values()],
})
print(f"\nBonferroni threshold: p < {bonf:.2e}  (-log10 p > {-np.log10(bonf):.2f})")
print(summary.to_string(index=False))
summary.to_csv("results/py_model_comparison.csv", index=False)

mlm_out = pd.concat([snp_map, mlm], axis=1)
mlm_out["fdr"] = bh_fdr(mlm["p"].to_numpy())
mlm_out.to_csv("results/py_gwas_mlm_all_snps.csv", index=False)
truth = pd.read_csv("data/simulation_truth.csv")

# 5a. PCA plot
fig, ax = plt.subplots(figsize=(6, 4.5))
for sp, d in pd.DataFrame({"PC1": pcs[:, 0], "PC2": pcs[:, 1], "sp": pheno["subpopulation"]}).groupby("sp"):
    ax.scatter(d["PC1"], d["PC2"], s=15, alpha=0.8, label=sp)
ax.set(xlabel=f"PC1 ({var_exp[0]:.1f}%)", ylabel=f"PC2 ({var_exp[1]:.1f}%)", title="Population structure")
ax.legend(frameon=False)
fig.tight_layout(); fig.savefig("figures/py_pca.png", dpi=150); plt.close(fig)

# 5b. QQ plots
fig, axes = plt.subplots(1, 3, figsize=(12, 4), sharey=True)
for ax, (k, r) in zip(axes, models.items()):
    pv = np.sort(r["p"].to_numpy())
    exp_ = -np.log10((np.arange(1, len(pv) + 1) - 0.5) / len(pv))
    ax.scatter(exp_, -np.log10(pv), s=4, color="black")
    ax.plot([0, exp_.max()], [0, exp_.max()], color="red")
    ax.set(title=f"{k}  (lambda = {lam_gc[k]:.2f})", xlabel="Expected -log10(p)")
axes[0].set_ylabel("Observed -log10(p)")
fig.tight_layout(); fig.savefig("figures/py_qq_plots.png", dpi=150); plt.close(fig)

# 5c. Manhattan plots: naive GLM vs MLM
chr_len = snp_map.groupby("chr")["pos"].max()
offset = pd.Series(np.concatenate([[0], np.cumsum(chr_len.to_numpy())[:-1]]), index=chr_len.index)
bp = snp_map["pos"] + snp_map["chr"].map(offset)
fig, axes = plt.subplots(2, 1, figsize=(11, 7), sharex=True, sharey=True)
for ax, k in zip(axes, ["GLM (naive)", "MLM (Q + K, LOCO)"]):
    colours = np.where(snp_map["chr"] % 2 == 0, "#92C5DE", "#2166AC")
    ax.scatter(bp, -np.log10(models[k]["p"]), s=5, c=colours)
    ax.axhline(-np.log10(bonf), color="red")
    for _, t in truth.iterrows():
        ax.axvline(t["pos"] + offset[t["chr"]], color="darkgreen", ls="--", lw=1)
    ax.set(title=k, ylabel="-log10(p)")
mids = snp_map.assign(bp=bp).groupby("chr")["bp"].agg(lambda v: (v.min() + v.max()) / 2)
axes[1].set_xticks(mids.to_numpy(), mids.index)
axes[1].set_xlabel("Chromosome")
fig.suptitle("Manhattan plots: anthracnose severity\n"
             "Red line = Bonferroni threshold; green dashes = true simulated QTL")
fig.tight_layout(); fig.savefig("figures/py_manhattan.png", dpi=150); plt.close(fig)

# ---------------------------------------------------------------------------
# 6. Candidate regions (MLM, Bonferroni-significant SNPs)
# ---------------------------------------------------------------------------
sig = mlm_out[mlm_out["p"] < bonf].sort_values(["chr", "pos"])
if len(sig):
    new_group = (sig["pos"].diff() > 1e6) | (sig["chr"].diff() != 0)
    sig = sig.assign(group=new_group.cumsum())
    rows = []
    for _, d in sig.groupby("group"):
        lead = d.loc[d["p"].idxmin()]
        start, end = max(d["pos"].min() - 250_000, 1), d["pos"].max() + 250_000
        rows.append({"chr": lead["chr"], "start": start, "end": end, "n_sig_snps": len(d),
                     "lead_snp": lead["snp_id"], "lead_pos": lead["pos"],
                     "lead_p": float(f"{lead['p']:.3g}"), "lead_effect": round(lead["beta"], 3),
                     "contains_true_qtl": bool(((truth["chr"] == lead["chr"]) &
                                                truth["pos"].between(start, end)).any())})
    regions = pd.DataFrame(rows)
    print("\nCandidate regions (MLM):\n", regions.to_string(index=False))
    regions.to_csv("results/py_candidate_regions.csv", index=False)

print("\nDone. Tables are in results/ and figures are in figures/.")
