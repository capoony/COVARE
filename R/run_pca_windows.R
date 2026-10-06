#!/usr/bin/env Rscript
# ==============================================================================
# run_pca_windows.R
#
# Stage 05: PCA within each genomic window.
#
# For each eligible window: extracts the SNP x sample allele-frequency
# sub-matrix, drops any SNP rows with missing values (complete-case, applied
# per-window), centers each SNP across samples (no scaling by default),
# computes the SVD, and records eigenvalues, variance proportions, sample
# scores, SNP loadings, participation-ratio effective dimensionality (D_eff),
# normalized effective dimensionality (D_norm), and the configured PC
# selection strategy.
#
# Usage:
#   Rscript run_pca_windows.R --config <config.yaml>
# ==============================================================================

suppressWarnings(suppressMessages({
  library(optparse)
  library(data.table)
  library(future.apply)
}))

script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE))))
source(file.path(script_dir, "lib_config.R"))
source(file.path(script_dir, "lib_pca.R"))

option_list <- list(
  make_option("--config", type = "character", help = "Path to pipeline_config.yaml")
)
opt <- parse_args(OptionParser(option_list = option_list))
if (is.null(opt$config)) stop("Usage error: --config is required.", call. = FALSE)

cfg <- load_pipeline_config(opt$config)
win_dir <- file.path(cfg$paths$output_dir, "03_windows")
out_dir <- file.path(cfg$paths$output_dir, "04_pca")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

windows_rds <- file.path(win_dir, "windows.rds")
if (!file.exists(windows_rds)) {
  stop("Input error: windows.rds not found. Run stage 04 (window definition) first.", call. = FALSE)
}
win_data <- readRDS(windows_rds)
wins <- win_data$windows
d <- readRDS(win_data$filtered_data_path)

af_mat_full <- as.matrix(d$af[, d$sample_cols, with = FALSE])
sample_cols <- d$sample_cols

cat("=== COVARE :: Stage 05 - PCA within windows ===\n")
cat(sprintf("Total windows to process: %d\n", nrow(wins)))

pc_sel_cfg <- cfg$pca$pc_selection
scale_pca <- isTRUE(cfg$pca$scale)
transform_pca <- cfg$pca$transform %||% "none"
logit_epsilon <- cfg$pca$logit_epsilon %||% 0.001
if (transform_pca == "logit") {
  cat(sprintf("Applying logit transform to window allele-frequency matrices before PCA (epsilon = %g).\n", logit_epsilon))
}

plan(multisession, workers = max(1, as.integer(cfg$compute$threads)))

process_window <- function(i) {
  idx <- wins$snp_idx_first[i]:wins$snp_idx_last[i]
  sub <- af_mat_full[idx, , drop = FALSE]
  complete_rows <- rowSums(is.na(sub)) == 0
  sub <- sub[complete_rows, , drop = FALSE]

  base_row <- data.table(
    window_id = wins$window_id[i],
    n_snps_used = nrow(sub),
    n_snps_dropped_missing = sum(!complete_rows),
    status = NA_character_
  )

  if (nrow(sub) < 2 || ncol(sub) < 3) {
    base_row$status <- "insufficient_data"
    return(list(summary = base_row, scores = NULL, loadings = NULL))
  }

  # Optional logit transform, applied per window AFTER complete-case
  # filtering but BEFORE centering/SVD (pca.transform: "logit"; default
  # "none" leaves raw allele frequencies unchanged - see lib_pca.R).
  if (transform_pca == "logit") {
    sub <- logit_transform_matrix(sub, epsilon = logit_epsilon)
  }

  pca_res <- tryCatch(pca_window(sub, scale = scale_pca), error = function(e) {
    base_row$status <<- paste0("pca_error:", conditionMessage(e))
    NULL
  })
  if (is.null(pca_res)) {
    return(list(summary = base_row, scores = NULL, loadings = NULL))
  }

  base_row$status <- "ok"
  base_row$rank <- pca_res$rank
  base_row$D_eff <- pca_res$D_eff
  base_row$D_norm <- pca_res$D_norm
  base_row$total_variance <- pca_res$total_variance

  sel <- select_pcs(pca_res, pc_sel_cfg$strategy, pc_sel_cfg$n_pcs %||% 2, pc_sel_cfg$cum_var_threshold %||% 0.8)
  base_row$pc_selection_strategy <- pc_sel_cfg$strategy
  base_row$n_pcs_selected <- length(sel)

  eig_row <- data.table(
    window_id = wins$window_id[i],
    pc = seq_along(pca_res$lambda),
    eigenvalue = pca_res$lambda,
    variance_proportion = pca_res$variance_proportion,
    cumulative_variance = pca_res$cumulative_variance,
    selected = seq_along(pca_res$lambda) %in% sel
  )

  scores_dt <- NULL
  if (length(sel) > 0) {
    sc <- pca_res$sample_scores[, sel, drop = FALSE]
    colnames(sc) <- paste0("PC", sel)
    scores_dt <- data.table(window_id = wins$window_id[i], Sample = sample_cols, as.data.table(sc))
  }

  list(summary = base_row, eig = eig_row, scores = scores_dt,
       n_selected = length(sel), selected_pcs = sel)
}

cat("Running PCA on all windows (parallel, threads =", cfg$compute$threads, ") ...\n")
results <- future_lapply(seq_len(nrow(wins)), process_window, future.seed = TRUE)

summary_list <- lapply(results, function(r) r$summary)
summary_dt <- rbindlist(summary_list, fill = TRUE)

eig_list <- lapply(results, function(r) r$eig)
eig_list <- eig_list[!sapply(eig_list, is.null)]
eig_dt <- if (length(eig_list) > 0) rbindlist(eig_list) else data.table()

scores_list <- lapply(results, function(r) r$scores)
scores_list <- scores_list[!sapply(scores_list, is.null)]
scores_dt <- if (length(scores_list) > 0) rbindlist(scores_list, fill = TRUE) else data.table()

wins_annotated <- merge(wins, summary_dt, by = "window_id", all.x = TRUE)

fwrite(wins_annotated, file.path(out_dir, "windows_pca_summary.tsv"), sep = "\t")
fwrite(eig_dt, file.path(out_dir, "eigenvalues_long.tsv"), sep = "\t")
fwrite(scores_dt, file.path(out_dir, "pc_scores_long.tsv"), sep = "\t")

saveRDS(list(windows = wins_annotated, eigenvalues = eig_dt, scores = scores_dt,
             filtered_data_path = win_data$filtered_data_path),
        file.path(out_dir, "pca_results.rds"))

n_ok <- sum(summary_dt$status == "ok", na.rm = TRUE)
cat(sprintf("PCA complete: %d / %d windows successfully analysed.\n", n_ok, nrow(wins)))
cat("Stage 05 complete. Output:", out_dir, "\n")

`%||%` <- function(a, b) if (is.null(a)) b else a
quit(status = 0)
