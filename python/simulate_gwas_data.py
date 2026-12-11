"""
Simulate a sorghum GWAS diversity panel.

- 300 inbred accessions from 3 subpopulations (population structure)
- 10 chromosomes of roughly sorghum size, 500 SNPs each (5,000 SNPs)
- Haplotype blocks, so linkage disequilibrium decays with physical distance
- A few realistic data problems for the QC step to catch:
  heterozygous calls, missing data, poorly called SNPs, rare SNPs, poor-quality samples
- An anthracnose severity score controlled by 3 QTL + many small-effect genes
  + a subpopulation effect (the confounding that makes naive GWAS fail)

All data are SIMULATED for teaching. The true QTL are saved in
data/simulation_truth.csv so you can check what the GWAS recovers.

Run from the project folder:  python python/simulate_gwas_data.py
"""
from pathlib import Path

import numpy as np
import pandas as pd

rng = np.random.default_rng(20261210)
Path("data").mkdir(exist_ok=True)

# ---- Panel and genome --------------------------------------------------------
subpop_sizes = {"SubpopA": 120, "SubpopB": 100, "SubpopC": 80}
n = sum(subpop_sizes.values())
subpop = np.repeat(list(subpop_sizes), list(subpop_sizes.values()))
accessions = [f"ACC{i:03d}" for i in range(1, n + 1)]

chrom_len_mb = [80.9, 77.7, 74.4, 68.0, 71.9, 61.3, 65.5, 62.7, 59.4, 61.2]  # ~sorghum
snps_per_chr = 500
Fst = 0.15          # differentiation among subpopulations
block_mb = 1.0      # average haplotype block length (sets how far LD extends)

chrom, pos = [], []
for c, L in enumerate(chrom_len_mb, start=1):
    p = np.sort(rng.choice(int(L * 1e6), snps_per_chr, replace=False)) + 1
    chrom += [c] * snps_per_chr
    pos += list(p)
chrom, pos = np.array(chrom), np.array(pos)
m = len(pos)
snp_id = [f"S{c}_{p}" for c, p in zip(chrom, pos)]

# ---- Genotypes: inbred lines are homozygous (0 or 2 copies of the alt allele) --
# The genome is split into haplotype blocks. Inside a block only a few haplotypes
# exist (3-6), so nearby SNPs are in strong LD; recombination between blocks
# breaks LD down with distance. Subpopulations differ in how common each
# haplotype is (population structure).
G = np.zeros((n, m))
for c in range(1, 11):
    idx = np.where(chrom == c)[0]
    L = chrom_len_mb[c - 1] * 1e6
    bounds = np.sort(rng.uniform(0, L, rng.poisson(L / (block_mb * 1e6))))
    block = np.searchsorted(bounds, pos[idx])
    for b in np.unique(block):
        snps = idx[block == b]
        H = rng.integers(3, 7)                          # haplotypes in this block
        alleles = np.zeros((H, len(snps)))
        for j in range(len(snps)):                      # which haplotypes carry the alt allele
            k = rng.integers(1, H)
            alleles[rng.choice(H, k, replace=False), j] = 2
        f_global = rng.dirichlet(np.ones(H))
        for sp in subpop_sizes:
            rows = np.where(subpop == sp)[0]
            f_sub = rng.dirichlet(f_global * (1 - Fst) / Fst + 1e-3)
            hap = rng.choice(H, len(rows), p=f_sub)
            G[np.ix_(rows, snps)] = alleles[hap]

# A little "mutation" noise so LD is strong but not perfect
flip = rng.random(G.shape) < 0.01
G[flip] = 2 - G[flip]

# ---- Phenotype -------------------------------------------------------------------
# Choose 3 causal SNPs with common alleles on different chromosomes
maf_all = np.minimum(G.mean(0) / 2, 1 - G.mean(0) / 2)
qtl = []
for c, var_share in [(2, 0.12), (6, 0.07), (9, 0.04)]:
    cand = np.where((chrom == c) & (maf_all > 0.25))[0]
    j = rng.choice(cand[50:-50])  # away from chromosome ends
    qtl.append((j, var_share))

def scaled(x, share):
    x = (x - x.mean()) / x.std()
    return x * np.sqrt(share)

y = np.zeros(n)
truth = []
for j, share in qtl:
    y += scaled(G[:, j], share)
    truth.append({"snp_id": snp_id[j], "chr": chrom[j], "pos": pos[j],
                  "variance_explained": share, "maf": round(maf_all[j], 3)})

# Polygenic background: 400 small-effect SNPs
poly = rng.choice(m, 400, replace=False)
y += scaled(G[:, poly] @ rng.standard_normal(400), 0.30)

# Subpopulation effect (e.g. different adaptation), correlated with structure
sub_eff = {"SubpopA": 0.0, "SubpopB": 1.0, "SubpopC": -0.8}
y += scaled(np.array([sub_eff[s] for s in subpop]), 0.12)

# Residual (environment + error)
y += rng.standard_normal(n) * np.sqrt(1 - 0.12 - 0.07 - 0.04 - 0.30 - 0.12)

# Put on a 1-9-like severity scale (accession means, so not whole numbers)
y = np.clip(4.5 + 1.3 * (y - y.mean()) / y.std(), 1, 9).round(2)

# ---- Add realistic data problems for QC -------------------------------------------
Gobs = G.copy()
het = rng.random(G.shape) < 0.01                 # 1% heterozygous calls
Gobs[het] = 1
Gobs[rng.random(G.shape) < 0.02] = np.nan        # 2% random missing calls
qtl_idx = {j for j, _ in qtl}
bad_snps = rng.choice([j for j in range(m) if j not in qtl_idx], 120, replace=False)
for j in bad_snps:                               # poorly called SNPs (15-40% missing)
    Gobs[rng.random(n) < rng.uniform(0.15, 0.40), j] = np.nan
bad_acc = rng.choice(n, 4, replace=False)
for i in bad_acc:                                # poor DNA samples (30% missing)
    Gobs[i, rng.random(m) < 0.30] = np.nan

# ---- Write files ---------------------------------------------------------------------
geno = pd.DataFrame(Gobs.T.astype("float"), columns=accessions)
geno = geno.astype("Int64")                      # integers with blank for missing
geno.insert(0, "pos", pos)
geno.insert(0, "chr", chrom)
geno.insert(0, "snp_id", snp_id)
geno.to_csv("data/genotypes.csv", index=False)

pd.DataFrame({"accession": accessions, "subpopulation": subpop,
              "anthracnose_score": y}).to_csv("data/phenotypes.csv", index=False)
pd.DataFrame(truth).to_csv("data/simulation_truth.csv", index=False)

print(f"Wrote data/genotypes.csv ({m} SNPs x {n} accessions), "
      f"data/phenotypes.csv, data/simulation_truth.csv")
print(pd.DataFrame(truth))
