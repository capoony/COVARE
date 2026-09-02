#!/usr/bin/env Rscript
# ==============================================================================
# run_pc_models.R
#
# Stage 06: Statistical models fitted to PC scores.
#
# Fits the same fixed/random-effects biological model used for the SNP-wise
# analysis to each retained PC score per window, using a Gaussian error
# structure (as required for continuous, unbounded PC scores). Records
# eigenvalue, variance explained, cumulative variance explained, effective
# dimensionality, model coefficients, focal-term statistic, p-value, effect
# size, and confidence interval. PC sign is arbitrary; hypothesis tests are
# sign-invariant (Wald test on the focal-term coefficient), but the estimated
# sign is retained for interpretation and flagged as arbitrary.
#
# model.focal_term may list MULTIPLE terms (e.g. Generation, Treatment,
# Generation:Treatment); a single model is fit per window x PC, and one
# output row is produced per window x PC x focal_term combination (see the
# `focal_term` column).
#
# Usage:
#   Rscript run_pc_models.R --config <config.yaml>
# ==============================================================================

suppressWarnings(suppressMessages({
  library(optparse)
  library(data.table)
  library(future.apply)
}))

script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE))))
source(file.path(script_dir, "lib_config.R"))
source(file.path(script_dir, "lib_models.R"))

option_list <- list(
  make_option("--config", type = "character", help = "Path to pipeline_config.yaml")
)
opt <- parse_args(OptionParser(option_list = option_list))
if (is.null(opt$config)) stop("Usage error: --config is required.", call. = FALSE)

cfg <- load_pipeline_config(opt$config)
pca_dir <- file.path(cfg$paths$output_dir, "04_pca")
out_dir <- file.path(cfg$paths$output_dir, "05_pc_models")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

pca_rds <- file.path(pca_dir, "pca_results.rds")
if (!file.exists(pca_rds)) {
  stop("Input error: pca_results.rds not found. Run stage 05 (PCA) first.", call. = FALSE)
}
pca_data <- readRDS(pca_rds)
d <- readRDS(pca_data$filtered_data_path)
meta <- as.data.frame(d$metadata)
id_col <- d$id_col

scores <- pca_data$scores
eig <- pca_data$eigenvalues
wins <- pca_data$windows

cat("=== HaplotypePCA :: Stage 06 - PC-score models ===\n")

focal_terms <- cfg$model$focal_term
cat(sprintf("Focal term(s): %s\n", paste(focal_terms, collapse = ", ")))

if (nrow(scores) == 0) {
  cat("No PC scores available (no windows produced selected PCs). Writing empty outputs.\n")
  fwrite(data.table(), file.path(out_dir, "pc_model_results.tsv"), sep = "\t")
  quit(status = 0)
}

# Merge metadata onto scores by Sample
scores_meta <- merge(scores, as.data.table(meta), by.x = "Sample", by.y = id_col, all.x = TRUE)

pc_cols <- grep("^PC[0-9]+$", names(scores), value = TRUE)
window_ids <- unique(scores$window_id)

# Increase the future.globals.maxSize limit: with many windows/samples, the
# exported globals (scores_meta, eig, etc.) can comfortably exceed the
# future package's conservative 500 MiB default. 8 GiB accommodates large
# genome-wide datasets while still catching genuinely runaway exports.
options(future.globals.maxSize = 8 * 1024^3)
plan(multisession, workers = max(1, as.integer(cfg$compute$threads)))


fit_window_pc <- function(wid) {
  sub_meta <- scores_meta[window_id == wid]
  rows <- list()
  for (pcname in pc_cols) {
    if (all(is.na(sub_meta[[pcname]]))) next
    df <- as.data.frame(sub_meta)
    df$.y <- df[[pcname]]
    df <- df[!is.na(df$.y), ]
    if (nrow(df) < 3) next

    res <- tryCatch(
      fit_one_model(df, ".y", cfg$model$fixed_formula, cfg$model$random_formula %||% "", "gaussian", focal_terms,
                    treatment_cols = cfg$samples$treatment_col, replicate_col = cfg$samples$replicate_col),
      error = function(e) list(

        n_obs = nrow(df), converged = FALSE, warning_msg = NA_character_,
        error_msg = conditionMessage(e), model_family = "gaussian",
        failure_code = "unexpected_error",
        term_stats = empty_focal_term_stats(focal_terms, "unexpected_error")
      )
    )

    pc_num <- as.integer(sub("PC", "", pcname))
    eig_row <- eig[window_id == wid & pc == pc_num]

    ts <- res$term_stats
    ci_lo <- rep(NA_real_, nrow(ts))
    ci_hi <- rep(NA_real_, nrow(ts))
    has_ci <- !is.na(ts$estimate) & !is.na(ts$std_error)
    ci_lo[has_ci] <- ts$estimate[has_ci] - 1.96 * ts$std_error[has_ci]
    ci_hi[has_ci] <- ts$estimate[has_ci] + 1.96 * ts$std_error[has_ci]

    rows[[length(rows) + 1]] <- data.table(
      window_id = wid, pc = pcname,
      eigenvalue = if (nrow(eig_row) > 0) eig_row$eigenvalue[1] else NA_real_,
      variance_proportion = if (nrow(eig_row) > 0) eig_row$variance_proportion[1] else NA_real_,
      cumulative_variance = if (nrow(eig_row) > 0) eig_row$cumulative_variance[1] else NA_real_,
      n_obs = res$n_obs, converged = res$converged, is_singular = isTRUE(res$is_singular),
      warning_msg = res$warning_msg %||% NA_character_,
      error_msg = res$error_msg %||% NA_character_,
      focal_term = ts$focal_term,
      estimate = ts$estimate, std_error = ts$std_error,
      statistic = ts$statistic, df_denom = ts$df_denom, p_value = ts$p_value,
      raw_estimate = ts$raw_estimate, raw_std_error = ts$raw_std_error,
      raw_statistic = ts$raw_statistic, raw_p_value = ts$raw_p_value,
      ci_lower = ci_lo, ci_upper = ci_hi,
      failure_code = ifelse(!is.na(ts$term_failure_code), ts$term_failure_code, res$failure_code %||% NA_character_),
      sign_note = "PC sign is arbitrary; test statistic is sign-invariant; estimate sign shown for interpretation only."
    )
  }
  if (length(rows) == 0) return(NULL)
  rbindlist(rows)
}

cat(sprintf("Fitting Gaussian models to PC scores across %d windows (parallel, threads = %s) ...\n",
            length(window_ids), cfg$compute$threads))
results_list <- future_lapply(window_ids, fit_window_pc, future.seed = TRUE)
results_list <- results_list[!sapply(results_list, is.null)]
results_dt <- if (length(results_list) > 0) rbindlist(results_list) else data.table()

# Merge in window annotation (CHROM, start, end, midpoint, window_type, etc.)
win_cols <- c("window_id", "CHROM", "window_type", "requested_size", "requested_step",
              "start", "end", "midpoint", "observed_span_bp", "n_snps",
              "D_eff", "D_norm")
win_cols <- intersect(win_cols, names(wins))
results_full <- merge(results_dt, wins[, ..win_cols], by = "window_id", all.x = TRUE)

fwrite(results_full, file.path(out_dir, "pc_model_results.tsv"), sep = "\t")
saveRDS(results_full, file.path(out_dir, "pc_model_results.rds"))

cat(sprintf("PC-score model fitting complete: %d window x PC x focal_term combinations tested.\n", nrow(results_full)))
cat("Stage 06 complete. Output:", out_dir, "\n")

`%||%` <- function(a, b) if (is.null(a)) b else a
quit(status = 0)
