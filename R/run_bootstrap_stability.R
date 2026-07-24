#!/usr/bin/env Rscript
# ==============================================================================
# run_bootstrap_stability.R
#
# Stage 07: PCA stability / bootstrap analysis (OPTIONAL - can be
# computationally intensive; controlled by config bootstrap.enabled).
#
# For each window with status "ok", resamples SNP rows with replacement
# n_boot times, repeats the PCA, and compares bootstrap PC scores to the
# original scores:
#   - if adjacent eigenvalues are well separated (ratio >= eigenvalue_ratio_
#     threshold), computes per-axis correlation R_kb = |cor(t_k, t_kb*)|
#     and reports median + 95% CI across bootstrap replicates;
#   - if adjacent eigenvalues are similar (ratio < threshold), compares the
#     joint retained subspace using Procrustes analysis (vegan::procrustes)
#     rather than relying on individual-axis correlations, because PC order
#     may switch.
#
# Usage:
#   Rscript run_bootstrap_stability.R --config <config.yaml>
# ==============================================================================

suppressWarnings(suppressMessages({
  library(optparse)
  library(data.table)
  library(future.apply)
  library(vegan)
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
out_dir <- file.path(cfg$paths$output_dir, "06_bootstrap")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("=== HaplotypePCA :: Stage 07 - Bootstrap / stability analysis ===\n")

if (!isTRUE(cfg$bootstrap$enabled)) {
  cat("Bootstrap stage disabled in config (bootstrap.enabled: false). Skipping.\n")
  fwrite(data.table(), file.path(out_dir, "bootstrap_stability.tsv"), sep = "\t")
  quit(status = 0)
}

pca_rds <- file.path(cfg$paths$output_dir, "04_pca", "pca_results.rds")
if (!file.exists(pca_rds)) {
  stop("Input error: pca_results.rds not found. Run stage 05 (PCA) first.", call. = FALSE)
}
pca_data <- readRDS(pca_rds)
d <- readRDS(pca_data$filtered_data_path)
af_mat_full <- as.matrix(d$af[, d$sample_cols, with = FALSE])

wins <- pca_data$windows
wins_ok <- wins[status == "ok"]
cat(sprintf("Windows eligible for bootstrap: %d / %d\n", nrow(wins_ok), nrow(wins)))

n_boot <- cfg$bootstrap$n_boot
ratio_thresh <- cfg$bootstrap$eigenvalue_ratio_threshold
scale_pca <- isTRUE(cfg$pca$scale)
set.seed(cfg$bootstrap$seed)

plan(multisession, workers = max(1, as.integer(cfg$compute$threads)))

bootstrap_one_window <- function(wi) {
  idx <- wins_ok$snp_idx_first[wi]:wins_ok$snp_idx_last[wi]
  sub <- af_mat_full[idx, , drop = FALSE]
  complete_rows <- rowSums(is.na(sub)) == 0
  sub <- sub[complete_rows, , drop = FALSE]
  m <- nrow(sub)
  if (m < 4) return(NULL)

  orig <- tryCatch(pca_window(sub, scale = scale_pca), error = function(e) NULL)
  if (is.null(orig) || orig$rank == 0) return(NULL)

  r <- min(orig$rank, 2)  # focus stability assessment on top axes (PC1/PC2)
  eig_ratio <- if (r >= 2) orig$lambda[1] / orig$lambda[2] else Inf
  use_procrustes <- r >= 2 && eig_ratio < ratio_thresh

  cor_boot <- matrix(NA_real_, nrow = n_boot, ncol = r)
  procrustes_r2 <- rep(NA_real_, n_boot)

  for (b in seq_len(n_boot)) {
    boot_rows <- sample(seq_len(m), m, replace = TRUE)
    sub_b <- sub[boot_rows, , drop = FALSE]
    pca_b <- tryCatch(pca_window(sub_b, scale = scale_pca), error = function(e) NULL)
    if (is.null(pca_b) || pca_b$rank == 0) next

    rb <- min(pca_b$rank, r)
    if (use_procrustes) {
      X0 <- orig$sample_scores[, seq_len(r), drop = FALSE]
      Xb <- pca_b$sample_scores[, seq_len(rb), drop = FALSE]
      if (rb < r) Xb <- cbind(Xb, matrix(0, nrow(Xb), r - rb))
      pr <- tryCatch(vegan::procrustes(X0, Xb, symmetric = TRUE), error = function(e) NULL)
      if (!is.null(pr)) procrustes_r2[b] <- 1 - pr$ss / sum(scale(X0, scale = FALSE)^2)
    } else {
      for (k in seq_len(r)) {
        if (k <= rb) {
          cor_boot[b, k] <- suppressWarnings(abs(cor(orig$sample_scores[, k], pca_b$sample_scores[, k])))
        }
      }
    }
  }

  out <- data.table(window_id = wins_ok$window_id[wi], method = if (use_procrustes) "procrustes" else "per_axis_correlation",
                     eigenvalue_ratio_pc1_pc2 = eig_ratio)
  if (use_procrustes) {
    out$stability_median <- median(procrustes_r2, na.rm = TRUE)
    out$stability_ci_lower <- quantile(procrustes_r2, 0.025, na.rm = TRUE)
    out$stability_ci_upper <- quantile(procrustes_r2, 0.975, na.rm = TRUE)
    out$pc <- "joint_subspace"
  } else {
    rows <- lapply(seq_len(r), function(k) {
      data.table(window_id = wins_ok$window_id[wi], method = "per_axis_correlation",
                 eigenvalue_ratio_pc1_pc2 = eig_ratio, pc = paste0("PC", k),
                 stability_median = median(cor_boot[, k], na.rm = TRUE),
                 stability_ci_lower = quantile(cor_boot[, k], 0.025, na.rm = TRUE),
                 stability_ci_upper = quantile(cor_boot[, k], 0.975, na.rm = TRUE))
    })
    out <- rbindlist(rows)
  }
  out
}

cat(sprintf("Running SNP bootstrap (n_boot=%d) on %d windows (parallel, threads=%s) ...\n",
            n_boot, nrow(wins_ok), cfg$compute$threads))
results <- future_lapply(seq_len(nrow(wins_ok)), bootstrap_one_window, future.seed = TRUE)
results <- results[!sapply(results, is.null)]
results_dt <- if (length(results) > 0) rbindlist(results, fill = TRUE) else data.table()

fwrite(results_dt, file.path(out_dir, "bootstrap_stability.tsv"), sep = "\t")
cat(sprintf("Bootstrap stability analysis complete: %d window/PC entries.\n", nrow(results_dt)))
cat("Stage 07 complete. Output:", out_dir, "\n")
quit(status = 0)
