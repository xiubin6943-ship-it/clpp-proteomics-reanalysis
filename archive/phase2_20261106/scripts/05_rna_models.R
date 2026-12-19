#!/usr/bin/env Rscript
# Track B: independent RNA-seq differential-expression models on GSE126915.
# Primary: edgeR quasi-likelihood F-test (robust empirical Bayes), filterByExpr set.
# Sensitivity: DESeq2 parametric Wald.
# Historical: Welch t-test, pre-spec TMM/log2(CPM+1) and author-compatible variant.
# No original input is modified.

suppressPackageStartupMessages({
  library(edgeR)
  library(DESeq2)
  library(limma)
  library(matrixStats)
})

set.seed(20261106)
options(stringsAsFactors = FALSE)

root <- normalizePath(".")
resdir <- file.path(root, "results")
dir.create(resdir, showWarnings = FALSE)

counts_path <- "./GSE126915_all.counts.txt.gz"
mmc3_path <- "./audit_work/sheets/mmc3_transcriptome__Additional_file.tsv"

write_tsv <- function(df, path) {
  write.table(df, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
sha256 <- function(path) {
  out <- system2("sha256sum", shQuote(path), stdout = TRUE, stderr = FALSE)
  strsplit(out, " ")[[1]][1]
}

counts_df <- read.delim(counts_path, check.names = FALSE)
mat <- as.matrix(counts_df[, -1, drop = FALSE])
rownames(mat) <- counts_df$AccID
storage.mode(mat) <- "integer"
condition <- factor(ifelse(grepl("^A2308", colnames(mat)), "A2308", "dp"),
                    levels = c("A2308", "dp"))
stopifnot(sum(condition == "A2308") == 3, sum(condition == "dp") == 3)
stopifnot(all(colnames(mat) == c("A2308_1", "A2308_2", "A2308_3", "dp-1", "dp-2", "dp-3")))

mmc3 <- read.delim(mmc3_path, check.names = FALSE)
for (cc in c("transcript_log2FC", "transcript_padj")) {
  mmc3[[cc]] <- as.numeric(mmc3[[cc]])
}
mmc3$published_sig <- !is.na(mmc3$transcript_padj) & mmc3$transcript_padj < 0.05 &
  !is.na(mmc3$transcript_log2FC) & abs(mmc3$transcript_log2FC) >= 1
mmc3$published_dir <- ifelse(mmc3$published_sig,
                             ifelse(mmc3$transcript_log2FC > 0, "up", "down"), "ns")

# ---------------- QC on all 3,399 genes ----------------
y_raw <- DGEList(counts = mat, group = condition)
y_all <- calcNormFactors(y_raw, method = "TMM")
logcpm_all <- cpm(y_all, log = TRUE, prior.count = 0.25)
vg <- order(rowVars(logcpm_all), decreasing = TRUE)[1:min(1000, nrow(logcpm_all))]
pca <- prcomp(t(logcpm_all[vg, , drop = FALSE]), center = TRUE, scale. = FALSE)
var_explained <- (pca$sdev^2) / sum(pca$sdev^2)

dds_qc <- DESeqDataSetFromMatrix(
  countData = mat,
  colData = data.frame(condition = condition, row.names = colnames(mat)),
  design = ~condition
)
dds_qc <- estimateSizeFactors(dds_qc)
sf_all <- sizeFactors(dds_qc)
norm_all <- counts(dds_qc, normalized = TRUE)
log_norm_all <- log2(norm_all + 1)
rle_median <- apply(log_norm_all, 2, function(z) median(z - rowMedians(log_norm_all)))

qc_samples <- data.frame(
  sample = colnames(mat),
  condition = as.character(condition),
  lib_size = colSums(mat),
  tmm_norm_factor = y_all$samples$norm.factors,
  deseq2_size_factor = sf_all,
  detected_genes = colSums(mat > 0),
  median_count = apply(mat, 2, median),
  mean_count = colMeans(mat),
  rle_median = as.numeric(rle_median),
  PC1 = pca$x[, 1],
  PC2 = pca$x[, 2],
  PC3 = pca$x[, 3],
  PC1_var_explained = var_explained[1],
  PC2_var_explained = var_explained[2],
  PC3_var_explained = var_explained[3],
  row.names = NULL
)
write_tsv(qc_samples, file.path(resdir, "RNA_QC_SAMPLES.tsv"))

qc_dist <- data.frame()
for (i in 1:(ncol(logcpm_all) - 1)) {
  for (j in (i + 1):ncol(logcpm_all)) {
    qc_dist <- rbind(qc_dist, data.frame(
      sample1 = colnames(logcpm_all)[i],
      sample2 = colnames(logcpm_all)[j],
      spearman = cor(logcpm_all[, i], logcpm_all[, j], method = "spearman"),
      euclidean_log2cpm = sqrt(sum((logcpm_all[, i] - logcpm_all[, j])^2))
    ))
  }
}
write_tsv(qc_dist, file.path(resdir, "RNA_QC_DISTANCES.tsv"))

det_counts <- as.data.frame(table(n_detected = rowSums(mat > 0)))
colnames(det_counts) <- c("n_samples_detected", "n_genes")
det_counts$n_samples_detected <- as.integer(as.character(det_counts$n_samples_detected))
write_tsv(det_counts, file.path(resdir, "RNA_QC_GENE_DETECTION.tsv"))

# ---------------- tested sets ----------------
keep_primary <- filterByExpr(y_raw, group = condition)
keep_author <- rownames(mat) %in% mmc3$gene_id
stopifnot(sum(keep_author) == 3374)

# ---------------- model functions ----------------
fit_edger <- function(cnt, grp, robust, model_id) {
  y <- DGEList(counts = cnt, group = grp)
  y <- calcNormFactors(y, method = "TMM")
  design <- model.matrix(~grp)
  y <- estimateDisp(y, design, robust = robust)
  fit <- glmQLFit(y, design, robust = robust)
  tt <- topTags(glmQLFTest(fit, coef = "grpdp"), n = Inf, sort.by = "none")$table
  lcpm <- cpm(y, log = TRUE, prior.count = 0.25)
  data.frame(
    gene = rownames(tt),
    log2FC = as.numeric(tt$logFC),
    pvalue = as.numeric(tt$PValue),
    padj = p.adjust(tt$PValue, method = "BH"),
    abundance_log2cpm = rowMeans(lcpm),
    mean_count = rowMeans(cnt),
    n_detected = rowSums(cnt > 0),
    row.names = NULL
  )
}

fit_edger_lrt <- function(cnt, grp) {
  y <- DGEList(counts = cnt, group = grp)
  y <- calcNormFactors(y, method = "TMM")
  design <- model.matrix(~grp)
  y <- estimateDisp(y, design, robust = FALSE)
  fit <- glmFit(y, design)
  tt <- topTags(glmLRT(fit, coef = "grpdp"), n = Inf, sort.by = "none")$table
  lcpm <- cpm(y, log = TRUE, prior.count = 0.25)
  data.frame(
    gene = rownames(tt),
    log2FC = as.numeric(tt$logFC),
    pvalue = as.numeric(tt$PValue),
    padj = p.adjust(tt$PValue, method = "BH"),
    abundance_log2cpm = rowMeans(lcpm),
    mean_count = rowMeans(cnt),
    n_detected = rowSums(cnt > 0),
    row.names = NULL
  )
}

fit_deseq2 <- function(cnt, grp) {
  cd <- data.frame(condition = grp, row.names = colnames(cnt))
  dds <- DESeqDataSetFromMatrix(countData = cnt, colData = cd, design = ~condition)
  dds <- DESeq(dds, fitType = "parametric", quiet = TRUE)
  res <- results(dds, contrast = c("condition", "dp", "A2308"),
                 independentFiltering = FALSE, alpha = 0.05)
  data.frame(
    gene = rownames(res),
    log2FC = as.numeric(res$log2FoldChange),
    pvalue = as.numeric(res$pvalue),
    padj = p.adjust(res$pvalue, method = "BH"),
    baseMean = as.numeric(res$baseMean),
    row.names = NULL
  )
}

fit_welch <- function(cnt, grp, mode) {
  if (mode == "prespec") {
    y <- calcNormFactors(DGEList(counts = cnt, group = grp), method = "TMM")
    cpm_mat <- cpm(y)
    expr <- log2(cpm_mat + 1)
  } else if (mode == "author") {
    cd <- data.frame(condition = grp, row.names = colnames(cnt))
    dds <- DESeqDataSetFromMatrix(countData = cnt, colData = cd, design = ~condition)
    dds <- estimateSizeFactors(dds)
    expr <- log2(counts(dds, normalized = TRUE) + 1)
  } else {
    stop("unknown Welch mode")
  }
  p <- apply(expr, 1, function(z) {
    tryCatch(
      t.test(z[grp == "dp"], z[grp == "A2308"], var.equal = FALSE)$p.value,
      error = function(e) NA_real_
    )
  })
  fc <- rowMeans(expr[, grp == "dp", drop = FALSE]) -
    rowMeans(expr[, grp == "A2308", drop = FALSE])
  data.frame(
    gene = rownames(expr),
    log2FC = as.numeric(fc),
    pvalue = as.numeric(p),
    padj = p.adjust(p, method = "BH"),
    row.names = NULL
  )
}

sig_call <- function(fc, padj) {
  !is.na(fc) & !is.na(padj) & padj < 0.05 & abs(fc) >= 1
}

# ---------------- run one tested set ----------------
run_set <- function(set_id, keep) {
  cnt <- mat[keep, , drop = FALSE]
  common_lcpm <- cpm(
    calcNormFactors(DGEList(counts = cnt, group = condition), method = "TMM"),
    log = TRUE, prior.count = 0.25
  )
  common_abund <- rowMeans(common_lcpm)

  models <- list(
    edger_primary_robust = fit_edger(cnt, condition, TRUE, "edger_primary_robust"),
    edger_author_nonrobust = fit_edger(cnt, condition, FALSE, "edger_author_nonrobust"),
    edger_lrt_author_variant = fit_edger_lrt(cnt, condition),
    deseq2 = fit_deseq2(cnt, condition),
    welch_prespec_TMM_log2cpm1 = fit_welch(cnt, condition, "prespec"),
    welch_author_reproduction = fit_welch(cnt, condition, "author")
  )

  merged <- data.frame(
    gene = rownames(cnt),
    n_detected = rowSums(cnt > 0),
    mean_count = rowMeans(cnt),
    abundance_log2cpm = common_abund,
    row.names = NULL
  )
  for (nm in names(models)) {
    m <- models[[nm]]
    m <- m[match(merged$gene, m$gene), , drop = FALSE]
    merged[[paste0(nm, "_log2FC")]] <- m$log2FC
    merged[[paste0(nm, "_pvalue")]] <- m$pvalue
    merged[[paste0(nm, "_padj")]] <- m$padj
    merged[[paste0(nm, "_sig")]] <- sig_call(m$log2FC, m$padj)
    merged[[paste0(nm, "_dir")]] <- ifelse(
      merged[[paste0(nm, "_sig")]],
      ifelse(m$log2FC > 0, "up", "down"), "ns"
    )
    if (nm == "deseq2") {
      merged[[paste0(nm, "_baseMean")]] <- m$baseMean
    }
    write_tsv(m, file.path(resdir, paste0("RNA_", nm, "_", set_id, ".tsv")))
  }

  if (set_id == "author_3374") {
    idx <- match(merged$gene, mmc3$gene_id)
    merged$published_log2FC <- mmc3$transcript_log2FC[idx]
    merged$published_padj <- mmc3$transcript_padj[idx]
    merged$published_sig <- mmc3$published_sig[idx]
    merged$published_dir <- mmc3$published_dir[idx]
  }
  write_tsv(merged, file.path(resdir, paste0("RNA_MODEL_GENE_TABLE_", set_id, ".tsv")))
  list(merged = merged, models = models, cnt = cnt)
}

cat("Running primary set (filterByExpr):", sum(keep_primary), "genes\n")
primary <- run_set("primary_filterByExpr", keep_primary)
cat("Running author set (mmc3 3374):", sum(keep_author), "genes\n")
author <- run_set("author_3374", keep_author)

# ---------------- comparison helpers ----------------
compare_models <- function(merged, model, ref = "edger_primary_robust") {
  a_sig <- merged[[paste0(model, "_sig")]]
  b_sig <- merged[[paste0(ref, "_sig")]]
  a_fc <- merged[[paste0(model, "_log2FC")]]
  b_fc <- merged[[paste0(ref, "_log2FC")]]
  a_p <- merged[[paste0(model, "_pvalue")]]
  b_p <- merged[[paste0(ref, "_pvalue")]]
  a_padj <- merged[[paste0(model, "_padj")]]
  b_padj <- merged[[paste0(ref, "_padj")]]
  both <- a_sig & b_sig
  only_a <- a_sig & !b_sig
  only_b <- b_sig & !a_sig
  ov <- sum(both)
  jac <- if ((sum(a_sig) + sum(b_sig) - ov) > 0) ov / (sum(a_sig) + sum(b_sig) - ov) else NA_real_
  dir_conc <- if (ov > 0) mean(
    ifelse(a_fc[both] > 0, "up", "down") == ifelse(b_fc[both] > 0, "up", "down")
  ) else NA_real_
  ok <- !is.na(a_fc) & !is.na(b_fc)
  pear <- if (sum(ok) > 2) cor(a_fc[ok], b_fc[ok], method = "pearson") else NA_real_
  spear <- if (sum(ok) > 2) cor(a_fc[ok], b_fc[ok], method = "spearman") else NA_real_
  data.frame(
    n_tested = sum(!is.na(a_fc) & !is.na(a_p)),
    n_pvalue_na = sum(is.na(a_p)),
    n_sig = sum(a_sig),
    n_up = sum(a_sig & a_fc > 0),
    n_down = sum(a_sig & a_fc < 0),
    n_sig_ref = sum(b_sig),
    overlap_ref = ov,
    jaccard_ref = jac,
    direction_concordance_ref = dir_conc,
    pearson_log2FC_ref = pear,
    spearman_log2FC_ref = spear,
    median_abs_effect_diff_ref = if (sum(ok) > 0) median(abs(a_fc[ok] - b_fc[ok])) else NA_real_,
    mean_abs_effect_diff_ref = if (sum(ok) > 0) mean(abs(a_fc[ok] - b_fc[ok])) else NA_real_,
    n_sig_model_only = sum(only_a),
    n_sig_ref_only = sum(only_b),
    n_both_sig = ov
  )
}

compare_published <- function(merged, model) {
  a_sig <- merged[[paste0(model, "_sig")]]
  b_sig <- merged$published_sig
  a_fc <- merged[[paste0(model, "_log2FC")]]
  b_fc <- merged$published_log2FC
  both <- a_sig & b_sig
  ov <- sum(both)
  jac <- if ((sum(a_sig) + sum(b_sig) - ov) > 0) ov / (sum(a_sig) + sum(b_sig) - ov) else NA_real_
  dir_conc <- if (ov > 0) mean(
    ifelse(a_fc[both] > 0, "up", "down") == ifelse(b_fc[both] > 0, "up", "down")
  ) else NA_real_
  ok <- !is.na(a_fc) & !is.na(b_fc)
  data.frame(
    published_n_sig = sum(b_sig),
    overlap_published = ov,
    jaccard_published = jac,
    direction_concordance_published = dir_conc,
    pearson_log2FC_published = if (sum(ok) > 2) cor(a_fc[ok], b_fc[ok], method = "pearson") else NA_real_,
    spearman_log2FC_published = if (sum(ok) > 2) cor(a_fc[ok], b_fc[ok], method = "spearman") else NA_real_
  )
}

model_roles <- c(
  edger_primary_robust = "PRIMARY",
  deseq2 = "SENSITIVITY",
  welch_prespec_TMM_log2cpm1 = "HISTORICAL_PRE_SPEC",
  edger_author_nonrobust = "AUTHOR_REPRODUCTION",
  edger_lrt_author_variant = "AUTHOR_REPRODUCTION_LRT",
  welch_author_reproduction = "AUTHOR_REPRODUCTION"
)

comparison_rows <- list()
for (set_info in list(
  list(set_id = "primary_filterByExpr", obj = primary),
  list(set_id = "author_3374", obj = author)
)) {
  merged <- set_info$obj$merged
  for (nm in names(model_roles)) {
    row <- compare_models(merged, nm)
    row$set_id <- set_info$set_id
    row$model_id <- nm
    row$role <- model_roles[[nm]]
    if (set_info$set_id == "author_3374") {
      row <- cbind(row, compare_published(merged, nm))
    } else {
      row$published_n_sig <- NA_integer_
      row$overlap_published <- NA_integer_
      row$jaccard_published <- NA_real_
      row$direction_concordance_published <- NA_real_
      row$pearson_log2FC_published <- NA_real_
      row$spearman_log2FC_published <- NA_real_
    }
    comparison_rows[[length(comparison_rows) + 1]] <- row
  }
}
comparison <- do.call(rbind, comparison_rows)
write_tsv(comparison, file.path(resdir, "RNA_MODEL_COMPARISON.tsv"))

# ---------------- manuscript verification ----------------
get_counts <- function(merged, model) {
  sig <- merged[[paste0(model, "_sig")]]
  c(n_sig = sum(sig), n_up = sum(sig & merged[[paste0(model, "_log2FC")]] > 0),
    n_down = sum(sig & merged[[paste0(model, "_log2FC")]] < 0))
}
counts_author <- lapply(model_roles, function(x) NULL)
for (nm in names(model_roles)) counts_author[[nm]] <- get_counts(author$merged, nm)

cmp_two <- function(merged, a, b) {
  a_sig <- merged[[paste0(a, "_sig")]]
  b_sig <- merged[[paste0(b, "_sig")]]
  ov <- sum(a_sig & b_sig)
  jac <- ov / (sum(a_sig) + sum(b_sig) - ov)
  fc_a <- merged[[paste0(a, "_log2FC")]]
  fc_b <- merged[[paste0(b, "_log2FC")]]
  ok <- !is.na(fc_a) & !is.na(fc_b)
  list(overlap = ov, jaccard = jac,
       spearman = cor(fc_a[ok], fc_b[ok], method = "spearman"))
}
cmp_pub <- function(merged, a) {
  a_sig <- merged[[paste0(a, "_sig")]]
  b_sig <- merged$published_sig
  ov <- sum(a_sig & b_sig)
  jac <- ov / (sum(a_sig) + sum(b_sig) - ov)
  fc_a <- merged[[paste0(a, "_log2FC")]]
  fc_b <- merged$published_log2FC
  ok <- !is.na(fc_a) & !is.na(fc_b)
  list(overlap = ov, jaccard = jac,
       spearman = cor(fc_a[ok], fc_b[ok], method = "spearman"))
}

ver_rows <- list()
add_ver <- function(check, observed, expected, status, note = "") {
  ver_rows[[length(ver_rows) + 1]] <<- data.frame(
    check = check, observed = as.character(observed),
    expected = as.character(expected), status = status, note = note
  )
}
add_ver("mmc3_published_calls", sum(mmc3$published_sig), 1168,
        ifelse(sum(mmc3$published_sig) == 1168, "PASS", "FAIL"),
        "published transcript table at padj<0.05 and |log2FC|>=1")
add_ver("welch_author_rebuild_n_sig", counts_author$welch_author_reproduction["n_sig"], 1169,
        ifelse(counts_author$welch_author_reproduction["n_sig"] == 1169, "PASS", "FAIL"),
        "DESeq2 size factors + log2(normalized count+1) + Welch")
add_ver("edger_author_nonrobust_n_sig", counts_author$edger_author_nonrobust["n_sig"], 1783,
        ifelse(counts_author$edger_author_nonrobust["n_sig"] == 1783, "PASS", "FAIL"),
        "TMM + QL F-test, robust=FALSE")
add_ver("deseq2_n_sig", counts_author$deseq2["n_sig"], 1826,
        ifelse(counts_author$deseq2["n_sig"] == 1826, "PASS", "FAIL"),
        "parametric Wald, independentFiltering=FALSE")
add_ver("edger_primary_robust_n_sig", counts_author$edger_primary_robust["n_sig"], NA,
        "PRIMARY", "pre-specified robust QL; differs from author non-robust variant")
add_ver("welch_prespec_n_sig", counts_author$welch_prespec_TMM_log2cpm1["n_sig"], NA,
        "PRE_SPEC", "pre-specified historical comparator; not the author Welch pipeline")

w_e <- cmp_two(author$merged, "welch_author_reproduction", "edger_author_nonrobust")
w_d <- cmp_two(author$merged, "welch_author_reproduction", "deseq2")
w_p <- cmp_pub(author$merged, "welch_author_reproduction")
add_ver("welch_vs_edger_overlap", w_e$overlap, 1160, ifelse(w_e$overlap == 1160, "PASS", "FAIL"), "S11 fingerprint")
add_ver("welch_vs_edger_jaccard", sprintf("%.10f", w_e$jaccard), "0.6473214286",
        ifelse(abs(w_e$jaccard - 0.647321428571429) < 1e-9, "PASS", "FAIL"), "S11 fingerprint")
add_ver("welch_vs_edger_spearman", sprintf("%.10f", w_e$spearman), "0.9972668522",
        ifelse(abs(w_e$spearman - 0.997266852219895) < 1e-9, "PASS", "FAIL"), "S11 fingerprint")
add_ver("welch_vs_deseq2_overlap", w_d$overlap, 1168, ifelse(w_d$overlap == 1168, "PASS", "FAIL"), "S11 fingerprint")
add_ver("welch_vs_deseq2_jaccard", sprintf("%.10f", w_d$jaccard), "0.6392993979",
        ifelse(abs(w_d$jaccard - 0.639299397920088) < 1e-9, "PASS", "FAIL"), "S11 fingerprint")
add_ver("welch_vs_deseq2_spearman", sprintf("%.10f", w_d$spearman), "0.9972732241",
        ifelse(abs(w_d$spearman - 0.997273224131746) < 1e-9, "PASS", "FAIL"), "S11 fingerprint")
add_ver("welch_vs_manuscript_overlap", w_p$overlap, 1167, ifelse(w_p$overlap == 1167, "PASS", "FAIL"), "S11 fingerprint")
add_ver("welch_vs_manuscript_jaccard", sprintf("%.10f", w_p$jaccard), "0.9974358974",
        ifelse(abs(w_p$jaccard - 0.997435897435897) < 1e-9, "PASS", "FAIL"), "S11 fingerprint")
add_ver("welch_vs_manuscript_spearman", sprintf("%.10f", w_p$spearman), "0.9973046088",
        ifelse(abs(w_p$spearman - 0.997304608804701) < 1e-9, "PASS", "FAIL"), "S11 fingerprint")
verification <- do.call(rbind, ver_rows)
write_tsv(verification, file.path(resdir, "RNA_MANUSCRIPT_VERIFICATION.tsv"))

# ---------------- effect-size differences by abundance and detection ----------------
author_merged <- author$merged
r <- rank(author_merged$abundance_log2cpm, ties.method = "first")
author_merged$abundance_decile <- as.integer(ceiling(r / (nrow(author_merged) / 10)))
author_merged$abundance_decile[author_merged$abundance_decile > 10] <- 10

pairs_effect <- list(
  c("edger_primary_robust", "deseq2"),
  c("edger_primary_robust", "welch_author_reproduction"),
  c("edger_author_nonrobust", "welch_author_reproduction")
)
eff_rows <- list()
for (d in 1:10) {
  sub <- author_merged[author_merged$abundance_decile == d, ]
  for (pp in pairs_effect) {
    a <- pp[1]; b <- pp[2]
    diff <- sub[[paste0(a, "_log2FC")]] - sub[[paste0(b, "_log2FC")]]
    ok <- !is.na(diff)
    eff_rows[[length(eff_rows) + 1]] <- data.frame(
      set_id = "author_3374", stratum_type = "abundance_decile", stratum = as.character(d),
      n = sum(ok),
      abundance_min = min(sub$abundance_log2cpm, na.rm = TRUE),
      abundance_max = max(sub$abundance_log2cpm, na.rm = TRUE),
      model_a = a, model_b = b,
      mean_diff = mean(diff[ok]), median_diff = median(diff[ok]),
      mean_abs_diff = mean(abs(diff[ok])), median_abs_diff = median(abs(diff[ok]))
    )
  }
}
for (stratum in c("all6", "5", "le4")) {
  if (stratum == "all6") sub <- author_merged[author_merged$n_detected == 6, ]
  if (stratum == "5") sub <- author_merged[author_merged$n_detected == 5, ]
  if (stratum == "le4") sub <- author_merged[author_merged$n_detected <= 4, ]
  if (nrow(sub) == 0) next
  for (pp in pairs_effect) {
    a <- pp[1]; b <- pp[2]
    diff <- sub[[paste0(a, "_log2FC")]] - sub[[paste0(b, "_log2FC")]]
    ok <- !is.na(diff)
    eff_rows[[length(eff_rows) + 1]] <- data.frame(
      set_id = "author_3374", stratum_type = "detection", stratum = stratum,
      n = sum(ok),
      abundance_min = min(sub$abundance_log2cpm, na.rm = TRUE),
      abundance_max = max(sub$abundance_log2cpm, na.rm = TRUE),
      model_a = a, model_b = b,
      mean_diff = mean(diff[ok]), median_diff = median(diff[ok]),
      mean_abs_diff = mean(abs(diff[ok])), median_abs_diff = median(abs(diff[ok]))
    )
  }
}
effect_diffs <- do.call(rbind, eff_rows)
write_tsv(effect_diffs, file.path(resdir, "RNA_EFFECT_DIFF_ABUNDANCE_DETECTION.tsv"))

# ---------------- DE-set decomposition ----------------
classify_pair <- function(merged, a, b) {
  a_sig <- merged[[paste0(a, "_sig")]]
  b_sig <- merged[[paste0(b, "_sig")]]
  a_fc <- merged[[paste0(a, "_log2FC")]]
  b_fc <- merged[[paste0(b, "_log2FC")]]
  a_padj <- merged[[paste0(a, "_padj")]]
  b_padj <- merged[[paste0(b, "_padj")]]
  cls <- rep("neither", nrow(merged))
  cls[a_sig & b_sig] <- "both_sig"
  a_only <- a_sig & !b_sig
  b_only <- b_sig & !a_sig
  a_low <- !is.na(b_padj) & b_padj < 0.05 & !is.na(b_fc) & abs(b_fc) < 1
  a_high <- !is.na(b_fc) & abs(b_fc) >= 1 & (is.na(b_padj) | b_padj >= 0.05)
  cls[a_only & a_low] <- "only_A_B_padj_sig_fc_low"
  cls[a_only & a_high] <- "only_A_B_fc_high_padj_ns"
  cls[a_only & !a_low & !a_high] <- "only_A_B_both_fail"
  b_low <- !is.na(a_padj) & a_padj < 0.05 & !is.na(a_fc) & abs(a_fc) < 1
  b_high <- !is.na(a_fc) & abs(a_fc) >= 1 & (is.na(a_padj) | a_padj >= 0.05)
  cls[b_only & b_low] <- "only_B_A_padj_sig_fc_low"
  cls[b_only & b_high] <- "only_B_A_fc_high_padj_ns"
  cls[b_only & !b_low & !b_high] <- "only_B_A_both_fail"
  cls
}

decomp_rows <- list()
discord_rows <- list()
for (pp in pairs_effect) {
  a <- pp[1]; b <- pp[2]
  cls <- classify_pair(author_merged, a, b)
  tab <- as.data.frame(table(cls))
  colnames(tab) <- c("class", "n_genes")
  tab$model_a <- a; tab$model_b <- b; tab$set_id <- "author_3374"
  decomp_rows[[length(decomp_rows) + 1]] <- tab
  odd <- author_merged[cls != "both_sig" & cls != "neither", ]
  if (nrow(odd) > 0) {
    odd_cls <- cls[cls != "both_sig" & cls != "neither"]
    discord_rows[[length(discord_rows) + 1]] <- data.frame(
      set_id = "author_3374", model_a = a, model_b = b,
      gene = odd$gene, class = odd_cls,
      A_log2FC = odd[[paste0(a, "_log2FC")]], A_padj = odd[[paste0(a, "_padj")]],
      B_log2FC = odd[[paste0(b, "_log2FC")]], B_padj = odd[[paste0(b, "_padj")]],
      abundance_log2cpm = odd$abundance_log2cpm
    )
  }
}
decomp <- do.call(rbind, decomp_rows)
write_tsv(decomp, file.path(resdir, "RNA_DE_DECOMPOSITION.tsv"))
if (length(discord_rows) > 0) {
  write_tsv(do.call(rbind, discord_rows), file.path(resdir, "RNA_DE_DISCORDANT_GENES.tsv"))
} else {
  write_tsv(data.frame(), file.path(resdir, "RNA_DE_DISCORDANT_GENES.tsv"))
}

# ---------------- session info and provenance ----------------
sink(file.path(resdir, "TRACK_B_SESSION_INFO.txt"))
cat("Track B RNA-seq model run\n")
cat("Date:", as.character(Sys.time()), "\n")
cat("R:", R.version.string, "\n")
cat("Seed: 20261106\n")
cat("Primary model: edgeR quasi-likelihood F-test, robust empirical Bayes, filterByExpr set\n")
cat("Sensitivity: DESeq2 parametric Wald, independentFiltering=FALSE\n")
cat("Historical: Welch t-test, pre-spec TMM log2(CPM+1) and author-compatible DESeq2-size-factor log2(norm+1)\n")
cat("Threshold: BH padj < 0.05 and |log2FC| >= 1\n")
cat("Positive direction: dp (Delta clpP) minus A2308\n\n")
cat("Input SHA256:\n")
for (p in c(counts_path, mmc3_path)) cat(sha256(p), " ", p, "\n", sep = "")
cat("Script SHA256:\n")
cat(sha256(normalizePath("scripts/05_rna_models.R")), "  scripts/05_rna_models.R\n", sep = "")
cat("\nTested sets:\n")
cat("all genes:", nrow(mat), "\n")
cat("filterByExpr primary:", sum(keep_primary), "\n")
cat("author mmc3:", sum(keep_author), "\n")
cat("filterByExpr excluded:", sum(!keep_primary), "\n")
cat("\nLibrary sizes:\n"); print(colSums(mat))
cat("\nTMM factors:\n"); print(y_all$samples$norm.factors)
cat("\nDESeq2 size factors (all genes):\n"); print(sf_all)
cat("\nModel calls:\n")
print(comparison[comparison$set_id == "author_3374",
                 c("model_id", "role", "n_tested", "n_sig", "n_up", "n_down",
                   "n_pvalue_na", "overlap_ref", "jaccard_ref",
                   "direction_concordance_ref", "spearman_log2FC_ref")])
cat("\nManuscript verification:\n")
print(verification)
cat("\nPackage versions:\n")
for (p in c("edgeR", "DESeq2", "limma", "matrixStats", "SummarizedExperiment")) {
  cat(p, as.character(packageVersion(p)), "\n")
}
cat("\nSession info:\n")
print(sessionInfo())
sink()

cat("Done. Outputs in", resdir, "\n")
