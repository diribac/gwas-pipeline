# =============================================================================
# Sorghum GWAS pipeline in R
# -----------------------------------------------------------------------------
# Steps : 1. read genotypes & phenotypes
#         2. SNP and sample quality control (QC)
#         3. population structure (PCA) and kinship (VanRaden)
#         4. association tests: naive GLM, GLM + PCs (Q), mixed model (Q + K)
#         5. significance thresholds, genomic inflation, QQ & Manhattan plots
#         6. candidate regions around significant SNPs
# Data  : data/*.csv (SIMULATED, made by python/simulate_gwas_data.py)
#
# Run from the project folder:   Rscript R/gwas_analysis.R
# Packages: ggplot2
# =============================================================================

library(ggplot2)
dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
theme_set(theme_bw(base_size = 12))

# QC settings (typical for an inbred crop diversity panel)
MAX_SAMPLE_MISSING <- 0.20   # drop accessions missing >20% of SNPs
MIN_CALL_RATE      <- 0.90   # drop SNPs called in <90% of accessions
MIN_MAF            <- 0.05   # drop rare SNPs (too little power, unstable tests)
N_PCS              <- 3      # principal components used as covariates
ALPHA              <- 0.05

# -----------------------------------------------------------------------------
# 1. Read data
# -----------------------------------------------------------------------------
geno  <- read.csv("data/genotypes.csv", check.names = FALSE)
pheno <- read.csv("data/phenotypes.csv")
map   <- geno[, c("snp_id", "chr", "pos")]
X     <- t(as.matrix(geno[, -(1:3)]))          # accessions in rows, SNPs in columns
colnames(X) <- map$snp_id
cat("Raw data:", nrow(X), "accessions x", ncol(X), "SNPs\n")

# -----------------------------------------------------------------------------
# 2. Quality control
# -----------------------------------------------------------------------------
qc <- data.frame(step = "raw", accessions = nrow(X), snps = ncol(X))

# 2a. Accessions with too much missing data (poor DNA or failed library)
keep_acc <- rowMeans(is.na(X)) <= MAX_SAMPLE_MISSING
X <- X[keep_acc, ]
qc <- rbind(qc, data.frame(step = "sample missingness", accessions = nrow(X), snps = ncol(X)))

# 2b. Inbred lines should be homozygous: treat heterozygous calls as missing
n_het <- sum(X == 1, na.rm = TRUE)
X[X == 1 & !is.na(X)] <- NA
cat("Heterozygous calls set to missing:", n_het, "\n")

# 2c. SNP call rate
X <- X[, colMeans(!is.na(X)) >= MIN_CALL_RATE]
qc <- rbind(qc, data.frame(step = "SNP call rate", accessions = nrow(X), snps = ncol(X)))

# 2d. Minor allele frequency
p   <- colMeans(X, na.rm = TRUE) / 2
maf <- pmin(p, 1 - p)
X   <- X[, maf >= MIN_MAF]
qc  <- rbind(qc, data.frame(step = "minor allele frequency", accessions = nrow(X), snps = ncol(X)))
print(qc, row.names = FALSE)
write.csv(qc, "results/R_qc_summary.csv", row.names = FALSE)

# 2e. Impute remaining missing calls with the SNP mean (simple and common)
for (j in which(colSums(is.na(X)) > 0)) X[is.na(X[, j]), j] <- mean(X[, j], na.rm = TRUE)

map <- map[match(colnames(X), map$snp_id), ]
pheno <- pheno[match(rownames(X), pheno$accession), ]
y <- pheno$anthracnose_score
n <- nrow(X); m <- ncol(X)

# -----------------------------------------------------------------------------
# 3. Population structure and kinship
# -----------------------------------------------------------------------------
pca <- prcomp(X, center = TRUE, scale. = TRUE)
pcs <- pca$x[, 1:N_PCS]
var_exp <- 100 * pca$sdev^2 / sum(pca$sdev^2)
cat(sprintf("Variance explained by PC1-PC3: %.1f%%, %.1f%%, %.1f%%\n",
            var_exp[1], var_exp[2], var_exp[3]))

# VanRaden (2008) genomic relationship matrix
vanraden <- function(M) {
  p <- colMeans(M) / 2
  Z <- sweep(M, 2, 2 * p)
  tcrossprod(Z) / (2 * sum(p * (1 - p)))
}
K <- vanraden(X)

# -----------------------------------------------------------------------------
# 4. Association tests
# -----------------------------------------------------------------------------
# One fast function for all three models. For each SNP it fits
#   y = covariates + SNP effect + error
# after optionally "rotating" the data so the mixed model becomes ordinary
# least squares (the EMMAX / P3D approach: variance components estimated once).
scan_snps <- function(y, S, C) {
  Q   <- qr.Q(qr(C))
  ry  <- y - Q %*% crossprod(Q, y)
  RS  <- S - Q %*% crossprod(Q, S)
  ss  <- colSums(RS^2)
  beta <- as.vector(crossprod(RS, ry)) / ss
  df  <- length(y) - ncol(C) - 1
  rss <- sum(ry^2) - beta^2 * ss
  se  <- sqrt(rss / df / ss)
  data.frame(beta = beta, se = se, p = 2 * pt(-abs(beta / se), df))
}

# Mixed model y = covariates + SNP + g + e, with var(g) = sigma2_g * K.
# delta = sigma2_e / sigma2_g is estimated once by REML (EMMA approach), using the
# eigen-decomposition of K so each likelihood evaluation is fast.
reml_delta <- function(y, C, U, lambda) {
  yt <- crossprod(U, y); Ct <- crossprod(U, C)
  nk <- length(y) - ncol(C)
  loglik <- function(log_delta) {
    w   <- 1 / (lambda + exp(log_delta))
    CtW <- Ct * w
    A   <- crossprod(CtW, Ct)
    r   <- yt - Ct %*% solve(A, crossprod(CtW, yt))
    -0.5 * (nk * log(sum(w * r^2) / nk) - sum(log(w)) + as.numeric(determinant(A)$modulus))
  }
  grid <- seq(-5, 5, by = 0.05) * log(10)               # coarse search, then refine
  best <- grid[which.max(sapply(grid, loglik))]
  exp(optimize(loglik, best + c(-0.1, 0.1), maximum = TRUE)$maximum)
}

# LOCO (leave-one-chromosome-out): SNPs on chromosome c are tested with a kinship
# matrix built from the other 9 chromosomes. Otherwise K partly "contains" the
# QTL being tested and absorbs its signal (proximal contamination).
C_q <- cbind(1, pcs)                       # covariates for the Q + K model
mlm_loco <- function(y, X, C) {
  res <- data.frame(beta = numeric(ncol(X)), se = NA_real_, p = NA_real_)
  deltas <- numeric(10)
  for (c in 1:10) {
    on_c <- map$chr == c
    eig  <- eigen(vanraden(X[, !on_c]), symmetric = TRUE)
    U <- eig$vectors; lambda <- pmax(eig$values, 0)
    deltas[c] <- reml_delta(y, C, U, lambda)
    w_half <- 1 / sqrt(lambda + deltas[c])
    rot <- function(A) crossprod(U, A) * w_half
    res[on_c, ] <- scan_snps(rot(y), rot(X[, on_c, drop = FALSE]), rot(C))
  }
  attr(res, "delta") <- deltas
  res
}

models <- list(
  "GLM (naive)"         = scan_snps(y, X, matrix(1, n, 1)),
  "GLM + PCs (Q)"       = scan_snps(y, X, cbind(1, pcs)),
  "MLM (Q + K, LOCO)"   = mlm_loco(y, X, C_q)
)
h2_snp <- mean(1 / (1 + attr(models[[3]], "delta")))
cat(sprintf("Mixed model: SNP-based heritability (average over LOCO fits) = %.2f\n", h2_snp))

# -----------------------------------------------------------------------------
# 5. Thresholds, inflation, plots
# -----------------------------------------------------------------------------
bonf <- ALPHA / m
lambda_gc <- sapply(models, function(r) median(qchisq(r$p, 1, lower.tail = FALSE)) / qchisq(0.5, 1))
summary_tab <- data.frame(
  model = names(models),
  genomic_inflation_lambda = round(lambda_gc, 3),
  n_significant_bonferroni = sapply(models, function(r) sum(r$p < bonf)),
  n_significant_fdr5 = sapply(models, function(r) sum(p.adjust(r$p, "BH") < ALPHA))
)
cat(sprintf("\nBonferroni threshold: p < %.2e  (-log10 p > %.2f)\n", bonf, -log10(bonf)))
print(summary_tab, row.names = FALSE)
write.csv(summary_tab, "results/R_model_comparison.csv", row.names = FALSE)

all_res <- do.call(rbind, lapply(names(models), function(nm)
  cbind(model = nm, map, models[[nm]], fdr = p.adjust(models[[nm]]$p, "BH"))))
write.csv(subset(all_res, model == "MLM (Q + K, LOCO)"), "results/R_gwas_mlm_all_snps.csv", row.names = FALSE)

truth <- read.csv("data/simulation_truth.csv")

# 5a. PCA plot
pc_df <- data.frame(PC1 = pcs[, 1], PC2 = pcs[, 2], subpopulation = pheno$subpopulation)
g <- ggplot(pc_df, aes(PC1, PC2, colour = subpopulation)) + geom_point(alpha = 0.8) +
  labs(x = sprintf("PC1 (%.1f%%)", var_exp[1]), y = sprintf("PC2 (%.1f%%)", var_exp[2]),
       title = "Population structure", colour = NULL)
ggsave("figures/R_pca.png", g, width = 6, height = 4.5, dpi = 150)

# 5b. QQ plots: points far above the line everywhere = inflation (false positives)
qq <- do.call(rbind, lapply(names(models), function(nm) {
  pv <- sort(models[[nm]]$p)
  data.frame(model = sprintf("%s  (lambda = %.2f)", nm, lambda_gc[nm]),
             expected = -log10(ppoints(length(pv))), observed = -log10(pv))
}))
g <- ggplot(qq, aes(expected, observed)) + geom_abline(colour = "red") +
  geom_point(size = 0.8) + facet_wrap(~model) +
  labs(x = "Expected -log10(p)", y = "Observed -log10(p)", title = "QQ plots by model")
ggsave("figures/R_qq_plots.png", g, width = 10, height = 3.8, dpi = 150)

# 5c. Manhattan plots: naive GLM vs MLM
chr_len <- tapply(map$pos, map$chr, max)
offset  <- c(0, cumsum(as.numeric(chr_len)))[seq_along(chr_len)]
names(offset) <- names(chr_len)
mh <- subset(all_res, model %in% c("GLM (naive)", "MLM (Q + K, LOCO)"))
mh$bp_cum <- mh$pos + offset[as.character(mh$chr)]
mh$logp <- -log10(mh$p)
axis_mid <- tapply(mh$bp_cum, mh$chr, function(x) mean(range(x)))
truth$bp_cum <- truth$pos + offset[as.character(truth$chr)]
g <- ggplot(mh, aes(bp_cum, logp, colour = factor(chr %% 2))) +
  geom_vline(data = truth, aes(xintercept = bp_cum), linetype = "dashed", colour = "darkgreen") +
  geom_point(size = 0.9) +
  geom_hline(yintercept = -log10(bonf), colour = "red") +
  scale_colour_manual(values = c("#2166AC", "#92C5DE"), guide = "none") +
  scale_x_continuous(breaks = axis_mid, labels = names(axis_mid)) +
  facet_wrap(~model, ncol = 1) +
  labs(x = "Chromosome", y = "-log10(p)",
       title = "Manhattan plots: anthracnose severity",
       subtitle = "Red line = Bonferroni threshold; green dashes = true simulated QTL")
ggsave("figures/R_manhattan.png", g, width = 10, height = 6.5, dpi = 150)

# -----------------------------------------------------------------------------
# 6. Candidate regions (MLM, Bonferroni-significant SNPs)
# -----------------------------------------------------------------------------
# SNPs within 1 Mb of each other on the same chromosome are grouped into one
# region; the region is extended 250 kb either side of the outermost SNPs.
sig <- subset(all_res, model == "MLM (Q + K, LOCO)" & p < bonf)
sig <- sig[order(sig$chr, sig$pos), ]
if (nrow(sig) > 0) {
  grp <- cumsum(c(1, diff(sig$pos) > 1e6 | diff(sig$chr) != 0))
  regions <- do.call(rbind, lapply(split(sig, grp), function(d) {
    lead <- d[which.min(d$p), ]
    data.frame(chr = lead$chr, start = max(min(d$pos) - 250000, 1), end = max(d$pos) + 250000,
               n_sig_snps = nrow(d), lead_snp = lead$snp_id, lead_pos = lead$pos,
               lead_p = signif(lead$p, 3), lead_effect = round(lead$beta, 3))
  }))
  # Check against the simulation truth
  regions$contains_true_qtl <- mapply(function(c, s, e) any(truth$chr == c & truth$pos >= s & truth$pos <= e),
                                      regions$chr, regions$start, regions$end)
  cat("\nCandidate regions (MLM):\n"); print(regions, row.names = FALSE)
  write.csv(regions, "results/R_candidate_regions.csv", row.names = FALSE)
}

cat("\nDone. Tables are in results/ and figures are in figures/.\n")
