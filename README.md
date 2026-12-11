# Sorghum GWAS Pipeline (R & Python)

[![Run GWAS pipeline](https://github.com/diribac/gwas-pipeline/actions/workflows/run-pipeline.yml/badge.svg)](https://github.com/diribac/gwas-pipeline/actions/workflows/run-pipeline.yml)

A complete, reproducible **genome-wide association study (GWAS)** workflow for an inbred crop diversity panel, written in both **R** and **Python**. It goes from raw SNP calls to candidate regions, and shows *why* the choice of model matters.

> **Note:** the data are **simulated**, with three known QTL hidden in the genome, so every step can be checked against the truth. No real breeding-program data are used.

---

## 🧬 The pipeline

```
raw genotypes ─► QC ─► PCA + kinship ─► GLM / GLM+PCs / MLM (LOCO) ─► thresholds ─► Manhattan & QQ ─► candidate regions
```

1. **Quality control**: remove poor-quality accessions (>20% missing), set heterozygous calls to missing (inbred lines), remove SNPs with call rate <90% or MAF <5%, then mean-impute the remaining missing calls.
2. **Population structure and kinship**: PCA, plus the VanRaden (2008) genomic relationship matrix.
3. **Three association models**, compared side by side:
   - **GLM (naive)**: `y = SNP + e`
   - **GLM + PCs (Q model)**: `y = PCs + SNP + e`
   - **MLM (Q + K)**: `y = PCs + SNP + g + e`, with `g ~ N(0, σ²g K)`. Variance components are estimated once by REML (EMMA/EMMAX approach) with **leave-one-chromosome-out (LOCO)** kinship.
4. **Significance**: Bonferroni and Benjamini-Hochberg FDR thresholds, plus the genomic inflation factor (λ).
5. **Candidate regions**: significant SNPs within 1 Mb are merged into regions (±250 kb), each with a lead SNP.

## 🌾 The simulated panel

| | |
|---|---|
| Accessions | 300 inbred lines in 3 subpopulations (F<sub>ST</sub> ≈ 0.15) |
| Genome | 10 chromosomes of roughly sorghum size, 5,000 SNPs, haplotype-block LD |
| Trait | Anthracnose severity (accession means, 1–9 scale) |
| True genetic architecture | 3 QTL (chr 2: 12%, chr 6: 7%, chr 9: 4% of variance) + 400 small-effect loci + a subpopulation effect |
| Built-in data problems | 1% heterozygous calls, 2% random missing data, 120 poorly called SNPs, 4 low-quality samples |

## 📊 Results

**Quality control**

| Step | Accessions | SNPs |
|---|---|---|
| Raw | 300 | 5,000 |
| Sample missingness | 296 | 5,000 |
| SNP call rate | 296 | 4,880 |
| Minor allele frequency | 296 | 4,280 |

**Model comparison** (Bonferroni threshold p < 1.17 × 10⁻⁵)

| Model | Genomic inflation λ | Significant SNPs (Bonferroni) | Significant SNPs (FDR 5%) |
|---|---|---|---|
| GLM (naive) | **5.36** | 241 | 1,168 |
| GLM + PCs (Q) | 1.19 | 7 | 17 |
| **MLM (Q + K, LOCO)** | 1.25 | 8 | 21 |

**Candidate regions (MLM)**

| Chr | Region (Mb) | Significant SNPs | Lead SNP | p-value | Contains true QTL? |
|---|---|---|---|---|---|
| 2 | 47.11–48.77 | 3 | S2_48516949 | 2.3 × 10⁻¹³ | ✅ (lead SNP *is* the causal SNP) |
| 6 | 37.77–39.59 | 5 | S6_38486324 | 1.8 × 10⁻⁶ | ✅ (causal SNP 0.46 Mb from lead) |

![Manhattan plots](figures/R_manhattan.png)
![QQ plots](figures/R_qq_plots.png)
![PCA](figures/R_pca.png)

**What the results show**

- **The naive GLM is badly misleading.** Because the trait differs between subpopulations, any SNP whose allele frequency differs between subpopulations looks "associated". That gives λ = 5.4 and hundreds of false hits.
- **Correcting for structure and relatedness fixes this.** The mixed model recovers the two larger QTL, and every significant SNP falls inside a true QTL region.
- **Small QTL can be missed.** The chromosome 9 QTL (4% of variance) peaks just below the Bonferroni line. With 296 accessions there isn't enough power for it, which is a realistic limitation.
- **λ slightly above 1 in the mixed model** is expected for a polygenic trait (400 small-effect loci), not a sign of residual confounding.

## ▶️ How to run

```bash
pip install -r requirements.txt
python python/simulate_gwas_data.py      # creates data/ (already included in this repository)
python python/gwas_analysis.py           # Python pipeline  -> results/py_*, figures/py_*
Rscript R/gwas_analysis.R                # R pipeline       -> results/R_*,  figures/R_*
python python/check_r_vs_python.py       # confirms both give the same answers
```

R needs only `ggplot2` (`install.packages("ggplot2")`). Run everything from the main project folder.

### ⚙️ Automated with GitHub Actions

Every change to the code triggers [`.github/workflows/run-pipeline.yml`](.github/workflows/run-pipeline.yml). On GitHub's servers it simulates the data, runs both pipelines, checks that R and Python agree, and commits the updated `data/`, `results/` and `figures/` back to the repository. The badge at the top shows whether the latest run passed.

## 📁 Repository structure

```
gwas-pipeline/
├── .github/workflows/run-pipeline.yml   # automation
├── R/gwas_analysis.R                    # full pipeline in R
├── python/
│   ├── gwas_analysis.py                 # full pipeline in Python
│   ├── simulate_gwas_data.py            # how the panel was simulated
│   └── check_r_vs_python.py             # consistency check
├── data/                                # genotypes, phenotypes, simulation truth
├── results/                             # QC, model comparison, GWAS results, candidate regions
└── figures/                             # Manhattan, QQ and PCA plots
```

## 🧠 Notes for learners

- **Q vs K:** PCs (Q) capture broad ancestry. The kinship matrix (K) also captures fine-scale relatedness and the polygenic background.
- **Why LOCO?** If the kinship matrix includes the chromosome being tested, it partly "contains" the QTL and absorbs its signal (proximal contamination). Building K without that chromosome restored the chromosome 6 QTL in this dataset.
- **Bonferroni vs FDR:** Bonferroni controls the chance of *any* false positive, so it is strict. FDR controls the *proportion* of false positives among hits, so it is more powerful for follow-up studies.
- **Using real data:** convert a VCF or HapMap file to a 0/1/2 matrix in the same layout as `data/genotypes.csv` (for example with TASSEL or vcftools), use phenotype BLUEs or BLUPs as the trait, and look up genes in the candidate regions using the sorghum reference genome annotation.

## 👤 Author

**Diriba Chere**, Plant Breeder & Quantitative Geneticist, Kansas State University
[GitHub profile](https://github.com/diribac) · [Google Scholar](https://scholar.google.com/citations?user=E4BavlcAAAAJ&hl=en) · [ORCID](https://orcid.org/0000-0002-3040-284X)
