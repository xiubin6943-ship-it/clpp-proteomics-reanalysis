#!/usr/bin/env Rscript
# Fair clusterProfiler baseline on the same candidate/background/TERM2GENE
# inputs used by proteo_audit. The one-sided hypergeometric test is native to
# clusterProfiler and is not treated as identical to the two-sided Fisher test.

suppressPackageStartupMessages(library(clusterProfiler))

args_all <- commandArgs(trailingOnly = FALSE)
script_arg <- args_all[grep("^--file=", args_all)]
if (length(script_arg) == 1) {
  root <- normalizePath(file.path(dirname(sub("^--file=", "", script_arg)), ".."),
                        mustWork = TRUE)
} else {
  root <- normalizePath("./phase5_R3", mustWork = TRUE)
}
spec_root <- file.path(root, "results", "specs")
out_root <- file.path(root, "results", "clusterprofiler")
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

spec_dirs <- sort(list.dirs(spec_root, recursive = FALSE, full.names = TRUE))
run_info <- list()

for (spec_dir in spec_dirs) {
  spec_id <- basename(spec_dir)
  status <- read.delim(file.path(spec_dir, "status.tsv"), check.names = FALSE,
                       colClasses = "character")
  terms <- read.delim(file.path(spec_dir, "terms.tsv"), check.names = FALSE,
                      colClasses = "character")
  background <- read.delim(file.path(spec_dir, "background.tsv"), check.names = FALSE,
                           colClasses = "character")
  candidate_ids <- status$unit_id[status$candidate == "1"]
  background_ids <- background$unit_id
  term2gene <- unique(terms[, c("go_id", "unit_id")])
  colnames(term2gene) <- c("term", "gene")
  term2name <- unique(terms[, c("go_id", "go_name")])
  colnames(term2name) <- c("term", "name")

  out_file <- file.path(out_root, paste0(spec_id, ".tsv"))
  info <- list(
    spec_id = spec_id,
    n_candidate = length(candidate_ids),
    n_background = length(background_ids),
    n_term_rows = nrow(term2gene),
    n_terms_input = length(unique(term2gene$term)),
    r_version = R.version.string,
    clusterprofiler_version = as.character(packageVersion("clusterProfiler"))
  )

  if (length(candidate_ids) == 0 || nrow(term2gene) == 0) {
    empty <- data.frame(
      ID = character(), Description = character(), GeneRatio = character(),
      BgRatio = character(), pvalue = numeric(), p.adjust = numeric(),
      qvalue = numeric(), geneID = character(), Count = integer(),
      stringsAsFactors = FALSE
    )
    write.table(empty, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
    info$status <- "EMPTY_INPUT"
    info$n_terms_tested <- 0L
    run_info[[spec_id]] <- info
    next
  }

  res <- tryCatch(
    enricher(
      gene = candidate_ids,
      universe = background_ids,
      TERM2GENE = term2gene,
      TERM2NAME = term2name,
      minGSSize = 5,
      maxGSSize = 100000,
      pvalueCutoff = 1,
      qvalueCutoff = 1,
      pAdjustMethod = "BH"
    ),
    error = function(e) {
      info$status <<- paste("ERROR:", conditionMessage(e))
      NULL
    }
  )

  if (is.null(res)) {
    empty <- data.frame(
      ID = character(), Description = character(), GeneRatio = character(),
      BgRatio = character(), pvalue = numeric(), p.adjust = numeric(),
      qvalue = numeric(), geneID = character(), Count = integer(),
      stringsAsFactors = FALSE
    )
    write.table(empty, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
    info$n_terms_tested <- 0L
    run_info[[spec_id]] <- info
    next
  }

  df <- as.data.frame(res)
  write.table(df, out_file, sep = "\t", quote = FALSE, row.names = FALSE)
  info$status <- "OK"
  info$n_terms_tested <- nrow(df)
  info$n_q_lt_0_05 <- sum(df$p.adjust < 0.05, na.rm = TRUE)
  # clusterProfiler intersects USER_DATA genes with `universe`; unannotated
  # background and candidate IDs therefore do not enter its 2x2 table.
  info$n_effective_universe <- length(res@universe)
  info$n_effective_candidate <- length(unique(res@gene))
  run_info[[spec_id]] <- info
}

json_path <- file.path(out_root, "CLUSTERPROFILER_RUN_INFO.json")
lines <- c("{")
for (i in seq_along(run_info)) {
  nm <- names(run_info)[i]
  x <- run_info[[nm]]
  kv <- paste0(
    "  \"", nm, "\": {",
    "\"status\": \"", x$status, "\", ",
    "\"n_candidate\": ", x$n_candidate, ", ",
    "\"n_background\": ", x$n_background, ", ",
    "\"n_term_rows\": ", x$n_term_rows, ", ",
    "\"n_terms_input\": ", x$n_terms_input, ", ",
    "\"n_terms_tested\": ", x$n_terms_tested, ", ",
    "\"n_q_lt_0_05\": ", ifelse(is.null(x$n_q_lt_0_05), 0, x$n_q_lt_0_05), ", ",
    "\"n_effective_universe\": ", ifelse(is.null(x$n_effective_universe), 0, x$n_effective_universe), ", ",
    "\"n_effective_candidate\": ", ifelse(is.null(x$n_effective_candidate), 0, x$n_effective_candidate), ", ",
    "\"r_version\": \"", x$r_version, "\", ",
    "\"clusterprofiler_version\": \"", x$clusterprofiler_version, "\"",
    "}", ifelse(i < length(run_info), ",", "")
  )
  lines <- c(lines, kv)
}
lines <- c(lines, "}")
writeLines(lines, json_path)
cat("clusterProfiler runs:", length(run_info), "\n")
