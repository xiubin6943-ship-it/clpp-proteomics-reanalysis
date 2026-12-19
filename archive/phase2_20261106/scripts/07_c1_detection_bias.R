#!/usr/bin/env Rscript
# C1: detection-bias adjustment for the repaired protein category enrichment.
#
# Fixed inputs: PROTEIN_IDENTITY_MASTER.tsv, primary eligible accession
# background (n=2076), published candidate set C337. No candidate, category,
# threshold or background is changed here. This is a measurement-bias
# sensitivity analysis, not a search for adjusted significance.
#
# Outputs (results/):
#   C1_ANALYSIS_DATASET.tsv
#   C1_COVARIATE_QC.tsv
#   C1_COVARIATE_CORRELATION.tsv
#   C1_PCA_LOADINGS.tsv
#   C1_LOGISTIC_ADJUSTED.tsv
#   C1_STRATIFIED_MH.tsv
#   C1_STRATUM_SPECIFIC.tsv
#   C1_SESSION_INFO.txt
#
# Seed: 20261106 (models are deterministic; recorded for consistency).

suppressPackageStartupMessages({
  library(stats)
})

set.seed(20261106)
options(stringsAsFactors = FALSE)

root <- "./phase2_20261106"
resdir <- file.path(root, "results")
master_path <- file.path(resdir, "PROTEIN_IDENTITY_MASTER.tsv")

m <- read.delim(master_path, check.names = FALSE, stringsAsFactors = FALSE)
e <- m[m$eligible_2076 == 1, , drop = FALSE]
stopifnot(nrow(e) == 2076)
stopifnot(sum(e$candidate_published_C337) == 337)

num_cols <- c(
  "total_r1", "total_r2", "total_r3",
  "cov95_r1", "cov95_r2", "cov95_r3",
  "peptides_r1", "peptides_r2", "peptides_r3",
  "n_kept_runs", "n_valid_119", "unused_r1", "unused_r2", "unused_r3"
)
for (cc in num_cols) e[[cc]] <- as.numeric(e[[cc]])

# Pre-specified, extractable detection covariates.
e$pep_mean <- rowMeans(e[, c("peptides_r1", "peptides_r2", "peptides_r3")], na.rm = TRUE)
e$total_mean <- rowMeans(e[, c("total_r1", "total_r2", "total_r3")], na.rm = TRUE)
e$unused_mean <- rowMeans(e[, c("unused_r1", "unused_r2", "unused_r3")], na.rm = TRUE)
e$cov_mean <- rowMeans(e[, c("cov95_r1", "cov95_r2", "cov95_r3")], na.rm = TRUE)
e$log_pep <- log2(e$pep_mean + 1)
e$log_total <- log2(e$total_mean + 1)
e$mapping_medium <- as.integer(e$mapping_confidence == "medium")
e$mapping_high <- as.integer(e$mapping_confidence == "high")

# Candidate QC: missingness, distribution, candidate-versus-background shift.
qc_rows <- list()
for (v in c("pep_mean", "log_pep", "total_mean", "log_total", "unused_mean",
            "cov_mean", "n_kept_runs", "n_valid_119")) {
  x <- e[[v]]
  cand <- x[e$candidate_published_C337 == 1]
  non <- x[e$candidate_published_C337 == 0]
  wx <- suppressWarnings(wilcox.test(cand, non, exact = FALSE))
  qc_rows[[v]] <- data.frame(
    covariate = v,
    n_nonmissing = sum(!is.na(x)),
    n_missing = sum(is.na(x)),
    mean = mean(x, na.rm = TRUE),
    sd = sd(x, na.rm = TRUE),
    median = median(x, na.rm = TRUE),
    q1 = unname(quantile(x, 0.25, na.rm = TRUE)),
    q3 = unname(quantile(x, 0.75, na.rm = TRUE)),
    min = min(x, na.rm = TRUE),
    max = max(x, na.rm = TRUE),
    candidate_median = median(cand, na.rm = TRUE),
    noncandidate_median = median(non, na.rm = TRUE),
    mannwhitney_p = wx$p.value,
    stringsAsFactors = FALSE
  )
}
qc <- do.call(rbind, qc_rows)
write.table(qc, file.path(resdir, "C1_COVARIATE_QC.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Spearman correlation among the covariates (collinearity is expected:
# peptide count and Total score are two views of the same evidence).
cor_vars <- c("log_pep", "log_total", "cov_mean", "n_kept_runs", "n_valid_119")
cormat <- cor(e[, cor_vars], method = "spearman", use = "pairwise.complete.obs")
cor_out <- data.frame(covariate = rownames(cormat), cormat, check.names = FALSE)
write.table(cor_out, file.path(resdir, "C1_COVARIATE_CORRELATION.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# VIF for the full covariate set, computed on standardized values.
Xvif <- scale(e[, c("log_pep", "log_total", "cov_mean", "n_kept_runs")])
vif_rows <- list()
for (j in seq_len(ncol(Xvif))) {
  y <- Xvif[, j]
  Z <- Xvif[, -j, drop = FALSE]
  fit <- lm(y ~ Z)
  r2 <- summary(fit)$r.squared
  vif_rows[[j]] <- data.frame(
    covariate = colnames(Xvif)[j],
    r2_against_other_covariates = r2,
    vif = 1 / (1 - r2)
  )
}
vif <- do.call(rbind, vif_rows)
write.table(vif, file.path(resdir, "C1_VIF.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Composite detection score: PC1/PC2 of standardized log peptide count,
# log Total, coverage and completeness. PC1 is oriented so that higher values
# mean better detection. This avoids putting two near-collinear variables
# (log_pep and log_total, Spearman ~0.97) into one model as if independent.
pca <- prcomp(Xvif, center = FALSE, scale. = FALSE)
e$det_pc1 <- pca$x[, 1]
if (sum(pca$rotation[, 1]) < 0) e$det_pc1 <- -e$det_pc1
e$det_pc2 <- pca$x[, 2]
if (sum(pca$rotation[, 2]) < 0) e$det_pc2 <- -e$det_pc2
var_explained <- (pca$sdev^2) / sum(pca$sdev^2)
loadings <- data.frame(
  covariate = rownames(pca$rotation),
  PC1 = pca$rotation[, 1],
  PC2 = pca$rotation[, 2],
  PC3 = pca$rotation[, 3],
  PC4 = pca$rotation[, 4],
  stringsAsFactors = FALSE
)
loadings$variance_explained_PC1 <- var_explained[1]
loadings$variance_explained_PC2 <- var_explained[2]
write.table(loadings, file.path(resdir, "C1_PCA_LOADINGS.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Fixed strata: detection quintile, peptide tertile, completeness 3 vs <3.
e$det_quintile <- cut(
  e$det_pc1,
  breaks = unique(quantile(e$det_pc1, probs = seq(0, 1, 0.2), na.rm = TRUE)),
  include.lowest = TRUE, labels = FALSE
)
e$pep_tertile <- cut(
  e$pep_mean,
  breaks = unique(quantile(e$pep_mean, probs = seq(0, 1, 1 / 3), na.rm = TRUE)),
  include.lowest = TRUE, labels = FALSE
)
e$completeness3 <- as.integer(e$n_kept_runs == 3)

# Crude category associations, for direct comparison with adjusted estimates.
crude_rows <- list()
for (cat in sort(unique(e$category))) {
  tab <- table(factor(e$category == cat, levels = c(FALSE, TRUE)),
               factor(e$candidate_published_C337, levels = c(0, 1)))
  a <- tab["TRUE", "1"]; b <- tab["TRUE", "0"]
  c <- tab["FALSE", "1"]; d <- tab["FALSE", "0"]
  ft <- fisher.test(tab)
  or_h <- ((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5))
  se <- sqrt(1 / (a + 0.5) + 1 / (b + 0.5) + 1 / (c + 0.5) + 1 / (d + 0.5))
  crude_rows[[cat]] <- data.frame(
    category = cat,
    crude_OR_haldane = or_h,
    crude_ci_lo = exp(log(or_h) - 1.96 * se),
    crude_ci_hi = exp(log(or_h) + 1.96 * se),
    crude_fisher_p = ft$p.value,
    stringsAsFactors = FALSE
  )
}
crude <- do.call(rbind, crude_rows)
crude$crude_q_BH7 <- p.adjust(crude$crude_fisher_p, method = "BH")

# Logistic adjusted models. Two specifications:
#   pc:   category + det_pc1 + det_pc2 (parsimonious detection composite)
#   full: category + log_pep + log_total + cov_mean + n_kept_runs
#         + mapping_medium for annotated categories; mapping_medium is omitted
#         for unannotated because it is definitionally collinear with the
#         category (270/273 unannotated have mapping_confidence = none).
fit_rows <- list(); fit_diag <- list()
for (cat in sort(unique(e$category))) {
  e$in_cat <- as.integer(e$category == cat)
  fpc <- glm(candidate_published_C337 ~ in_cat + det_pc1 + det_pc2,
             data = e, family = binomial)
  if (cat == "unannotated") {
    ffull <- glm(candidate_published_C337 ~ in_cat + log_pep + log_total +
                   cov_mean + n_kept_runs, data = e, family = binomial)
    mapping_note <- "mapping_medium omitted: definitionally collinear with unannotated"
  } else {
    ffull <- glm(candidate_published_C337 ~ in_cat + log_pep + log_total +
                   cov_mean + n_kept_runs + mapping_medium, data = e,
                 family = binomial)
    mapping_note <- "mapping_medium included (medium vs high)"
  }
  for (tag in c("pc", "full")) {
    f <- if (tag == "pc") fpc else ffull
    co <- summary(f)$coefficients
    term <- "in_cat"
    est <- co[term, "Estimate"]; se <- co[term, "Std. Error"]
    p <- co[term, "Pr(>|z|)"]
    fit_rows[[paste(cat, tag)]] <- data.frame(
      category = cat,
      model = tag,
      OR_adjusted = exp(est),
      ci_lo = exp(est - 1.96 * se),
      ci_hi = exp(est + 1.96 * se),
      p = p,
      converged = f$converged,
      max_fitted = max(f$fitted.values),
      min_fitted = min(f$fitted.values),
      n = nrow(e),
      mapping_covariate = mapping_note,
      stringsAsFactors = FALSE
    )
    fit_diag[[paste(cat, tag)]] <- data.frame(
      category = cat, model = tag,
      term = rownames(co), estimate = co[, "Estimate"],
      se = co[, "Std. Error"], p = co[, "Pr(>|z|)"],
      stringsAsFactors = FALSE
    )
  }
}
fit <- do.call(rbind, fit_rows)
fit$q_BH7 <- ave(fit$p, fit$model, FUN = function(p) p.adjust(p, method = "BH"))
fit <- merge(fit, crude, by = "category", all.x = TRUE, sort = FALSE)
fit$status <- ifelse(fit$converged & fit$max_fitted < 0.99 & fit$min_fitted > 0.001,
                     "PASS", "CHECK_SEPARATION")
write.table(fit, file.path(resdir, "C1_LOGISTIC_ADJUSTED.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
fit_diag <- do.call(rbind, fit_diag)
write.table(fit_diag, file.path(resdir, "C1_LOGISTIC_COEFFICIENTS.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Mantel-Haenszel stratified estimates. Strata are fixed before inspection.
# If a stratum has a zero cell, 0.5 is added to all four cells of that stratum
# for the descriptive stratum-specific OR and for the MH variance; the number
# of corrected strata is recorded. No protein is deleted.
mh_one <- function(dat, cat, stratum_col) {
  strata <- sort(unique(dat[[stratum_col]]))
  rows <- list()
  for (s in strata) {
    g <- dat[dat[[stratum_col]] == s, , drop = FALSE]
    a <- sum(g$category == cat & g$candidate_published_C337 == 1)
    b <- sum(g$category != cat & g$candidate_published_C337 == 1)
    c <- sum(g$category == cat & g$candidate_published_C337 == 0)
    d <- sum(g$category != cat & g$candidate_published_C337 == 0)
    n <- nrow(g)
    corrected <- FALSE
    if (min(a, b, c, d) == 0) {
      a <- a + 0.5; b <- b + 0.5; c <- c + 0.5; d <- d + 0.5
      n <- n + 2
      corrected <- TRUE
    }
    or_s <- (a * d) / (b * c)
    se_s <- sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    rows[[as.character(s)]] <- data.frame(
      category = cat, stratum_type = stratum_col, stratum = as.character(s),
      n_stratum = nrow(g), a_candidate_in_category = a,
      b_candidate_outside = b, c_noncandidate_in_category = c,
      d_noncandidate_outside = d, OR_stratum = or_s,
      ci_lo_stratum = exp(log(or_s) - 1.96 * se_s),
      ci_hi_stratum = exp(log(or_s) + 1.96 * se_s),
      zero_cell_corrected = corrected, stringsAsFactors = FALSE
    )
  }
  ss <- do.call(rbind, rows)
  a <- ss$a_candidate_in_category; b <- ss$b_candidate_outside
  c <- ss$c_noncandidate_in_category; d <- ss$d_noncandidate_outside
  n <- ss$n_stratum
  num <- sum(a * d / n); den <- sum(b * c / n)
  if (num == 0 || den == 0) {
    mh <- data.frame(category = cat, stratum_type = stratum_col,
                     OR_MH = NA_real_, ci_lo = NA_real_, ci_hi = NA_real_,
                     p_MH = NA_real_, p_heterogeneity = NA_real_,
                     n_strata = length(strata), n_zero_cell_strata = sum(ss$zero_cell_corrected),
                     status = "NOT_ESTIMABLE_ZERO_MARGIN", stringsAsFactors = FALSE)
    return(list(mh = mh, strata = ss))
  }
  P <- sum((a + d) * a * d / n^2)
  Q <- sum(((a + d) * b * c / n^2) + ((b + c) * a * d / n^2))
  R <- sum((b + c) * b * c / n^2)
  var_mh <- P / (2 * num^2) + Q / (2 * num * den) + R / (2 * den^2)
  or_mh <- num / den
  se_mh <- sqrt(var_mh)
  z <- log(or_mh) / se_mh
  p_mh <- 2 * pnorm(-abs(z))
  # Inverse-variance heterogeneity Q (descriptive; Haldane-corrected strata).
  log_or <- log(ss$OR_stratum)
  v <- 1 / a + 1 / b + 1 / c + 1 / d
  w <- 1 / v
  pooled <- sum(w * log_or) / sum(w)
  qhet <- sum(w * (log_or - pooled)^2)
  phet <- if (length(strata) > 1) pchisq(qhet, df = length(strata) - 1, lower.tail = FALSE) else NA_real_
  mh <- data.frame(
    category = cat, stratum_type = stratum_col,
    OR_MH = or_mh, ci_lo = exp(log(or_mh) - 1.96 * se_mh),
    ci_hi = exp(log(or_mh) + 1.96 * se_mh), p_MH = p_mh,
    p_heterogeneity = phet, n_strata = length(strata),
    n_zero_cell_strata = sum(ss$zero_cell_corrected),
    status = "PASS", stringsAsFactors = FALSE
  )
  list(mh = mh, strata = ss)
}

mh_rows <- list(); stratum_rows <- list()
for (cat in sort(unique(e$category))) {
  for (st in c("det_quintile", "pep_tertile", "completeness3")) {
    out <- mh_one(e, cat, st)
    mh_rows[[paste(cat, st)]] <- out$mh
    stratum_rows[[paste(cat, st)]] <- out$strata
  }
}
mh <- do.call(rbind, mh_rows)
mh$q_BH7_MH <- ave(mh$p_MH, mh$stratum_type,
                   FUN = function(p) p.adjust(p, method = "BH"))
write.table(mh, file.path(resdir, "C1_STRATIFIED_MH.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
strata <- do.call(rbind, stratum_rows)
write.table(strata, file.path(resdir, "C1_STRATUM_SPECIFIC.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Reproducible analysis dataset.
out_cols <- c(
  "accession", "gn_raw", "ncbi_gene_id", "ncbi_gene_symbol", "category",
  "candidate_published_C337", "pep_mean", "total_mean", "unused_mean",
  "cov_mean", "n_kept_runs", "n_valid_119", "mapping_confidence",
  "log_pep", "log_total", "det_pc1", "det_pc2", "det_quintile",
  "pep_tertile", "completeness3"
)
write.table(e[, out_cols], file.path(resdir, "C1_ANALYSIS_DATASET.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

sink(file.path(resdir, "C1_SESSION_INFO.txt"))
cat("C1 detection-bias adjustment\n")
cat("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "\n")
cat("Seed:", 20261106, "\n")
cat("R:", R.version.string, "\n")
cat("Input:", master_path, "\n")
cat("Input SHA256:", system2("sha256sum", master_path, stdout = TRUE), "\n")
cat("Background: eligible_2076, n =", nrow(e), "\n")
cat("Candidates: C337, n =", sum(e$candidate_published_C337), "\n")
cat("Covariates: log2(mean Peptides(95%)+1), log2(mean Total+1), mean %Cov(95), n_kept_runs, mapping_confidence\n")
cat("Primary composite: PC1+PC2 of standardized covariates, variance explained:",
    paste(round(var_explained[1:2], 6), collapse = ", "), "\n")
cat("Full-model VIF:\n"); print(vif)
cat("PCA loadings:\n"); print(loadings)
cat("Logistic model call (pc): glm(candidate_published_C337 ~ in_cat + det_pc1 + det_pc2, binomial)\n")
cat("Logistic model call (full): glm(candidate_published_C337 ~ in_cat + log_pep + log_total + cov_mean + n_kept_runs [+ mapping_medium], binomial)\n")
cat("MH strata: detection quintile, peptide tertile, n_kept_runs==3 vs <3\n")
cat("No candidate/category/background/threshold was changed.\n")
sink()

cat("C1 complete\n")
cat("n =", nrow(e), "candidates =", sum(e$candidate_published_C337), "\n")
print(fit[, c("category", "model", "OR_adjusted", "ci_lo", "ci_hi", "p", "q_BH7")],
      row.names = FALSE)
cat("\nMH:\n")
print(mh[, c("category", "stratum_type", "OR_MH", "ci_lo", "ci_hi", "p_MH", "p_heterogeneity")],
      row.names = FALSE)
