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
# If model.contrasts is configured (generic treatment-specific temporal
# slope contrasts - see lib_config.R/lib_models.R), the SAME single fitted
# model per window x PC is ALSO used, via the SAME shared
# compute_slope_contrasts() implementation used by run_snpwise_models.R, to
# estimate every treatment-level temporal slope in PC-score space and every
# configured contrast, written to pc_slopes.tsv and pc_contrasts.tsv. No
# refitting occurs. As with the focal-term statistics, PC sign is
# arbitrary: a global sign flip of a PC multiplies every treatment-level
# slope (and hence every contrast estimate) by -1 but leaves |statistic|
# and p-value unchanged, so contrast HYPOTHESIS TESTS remain valid and
# directly comparable to the SNP-wise contrasts of the same name; only the
# raw sign of the estimate is arbitrary (flagged via sign_note, as for the
# focal-term table). If model.contrasts is absent/empty, pc_slopes.tsv /
# pc_contrasts.tsv are still written (with zero rows) and downstream stages
# transparently skip contrast-based processing - i.e. legacy behaviour is
# fully preserved.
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

cat("=== COVARE :: Stage 06 - PC-score models ===\n")

focal_terms <- cfg$model$focal_term
cat(sprintf("Focal term(s): %s\n", paste(focal_terms, collapse = ", ")))

# ------------------------------------------------------------------------------
# Generic treatment-specific temporal slope contrasts (optional; see
# lib_config.R/lib_models.R). If model.contrasts is not configured, this
# block is a no-op and the pipeline behaves exactly as before. Uses the
# SAME shared implementation/validation as run_snpwise_models.R.
# ------------------------------------------------------------------------------
contrasts_cfg <- cfg$model$contrasts
time_variable <- cfg$model$time_variable
treatment_variable <- cfg$model$treatment_variable
if (has_model_contrasts(cfg)) {
  if (is.null(time_variable) || !nzchar(time_variable) ||
      is.null(treatment_variable) || !nzchar(treatment_variable)) {
    stop("Config error: model.contrasts is set but model.time_variable and/or ",
         "model.treatment_variable is missing; both are required to evaluate slope contrasts.",
         call. = FALSE)
  }
  if (!(treatment_variable %in% names(meta))) {
    stop("Config error: model.treatment_variable '", treatment_variable,
         "' is not a column in the metadata.", call. = FALSE)
  }
  observed_levels <- unique(as.character(meta[[treatment_variable]]))
  validate_contrasts_against_levels(contrasts_cfg, observed_levels)
  cat(sprintf("Generic slope contrasts configured: %s (time_variable = %s, treatment_variable = %s)\n",
              paste(names(contrasts_cfg), collapse = ", "), time_variable, treatment_variable))
}

if (nrow(scores) == 0) {
  cat("No PC scores available (no windows produced selected PCs). Writing empty outputs.\n")
  fwrite(data.table(), file.path(out_dir, "pc_model_results.tsv"), sep = "\t")
  fwrite(data.table(), file.path(out_dir, "pc_slopes.tsv"), sep = "\t")
  fwrite(data.table(), file.path(out_dir, "pc_contrasts.tsv"), sep = "\t")
  fwrite(data.table(), file.path(out_dir, "pc_omnibus.tsv"), sep = "\t")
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
  slope_rows <- list()
  contrast_rows <- list()
  omnibus_rows <- list()
  for (pcname in pc_cols) {
    if (all(is.na(sub_meta[[pcname]]))) next
    df <- as.data.frame(sub_meta)
    df$.y <- df[[pcname]]
    df <- df[!is.na(df$.y), ]
    if (nrow(df) < 3) next

    res <- tryCatch(
      fit_one_model(df, ".y", cfg$model$fixed_formula, cfg$model$random_formula %||% "", "gaussian", focal_terms,
                    treatment_cols = cfg$samples$treatment_col, replicate_col = cfg$samples$replicate_col,
                    time_variable = time_variable, treatment_variable = treatment_variable, contrasts = contrasts_cfg),
      error = function(e) list(

        n_obs = nrow(df), converged = FALSE, warning_msg = NA_character_,
        error_msg = conditionMessage(e), model_family = "gaussian",
        failure_code = "unexpected_error",
        term_stats = empty_focal_term_stats(focal_terms, "unexpected_error"),
        slopes = empty_slope_stats(),
        contrasts = empty_contrast_stats(names(contrasts_cfg), "unexpected_error")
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
      p_value_method = ts$p_value_method,
      raw_estimate = ts$raw_estimate, raw_std_error = ts$raw_std_error,
      raw_statistic = ts$raw_statistic, raw_p_value = ts$raw_p_value,
      ci_lower = ci_lo, ci_upper = ci_hi,
      failure_code = ifelse(!is.na(ts$term_failure_code), ts$term_failure_code, res$failure_code %||% NA_character_),
      sign_note = "PC sign is arbitrary; test statistic is sign-invariant; estimate sign shown for interpretation only."
    )

    sl <- res$slopes %||% empty_slope_stats()
    if (nrow(sl) > 0) {
      slope_rows[[length(slope_rows) + 1]] <- data.table(
        window_id = wid, pc = pcname, level = sl$level,
        estimate = sl$estimate, std_error = sl$std_error, statistic = sl$statistic,
        df_denom = sl$df_denom, p_value = sl$p_value, failure_code = sl$failure_code,
        sign_note = "PC sign is arbitrary; test statistic is sign-invariant; estimate sign shown for interpretation only."
      )
    }
    om <- res$omnibus
    if (!is.null(om) && nrow(om) > 0) {
      omnibus_rows[[length(omnibus_rows) + 1]] <- data.table(window_id = wid, pc = pcname, om)
    }
    ct <- res$contrasts %||% empty_contrast_stats()
    if (nrow(ct) > 0) {
      contrast_rows[[length(contrast_rows) + 1]] <- data.table(
        window_id = wid, pc = pcname, contrast = ct$contrast,
        estimate = ct$estimate, std_error = ct$std_error, statistic = ct$statistic,
        df_denom = ct$df_denom, p_value = ct$p_value, failure_code = ct$failure_code,
        sign_note = "PC sign is arbitrary; test statistic is sign-invariant; estimate sign shown for interpretation only."
      )
    }
  }
  list(
    term_stats = if (length(rows) == 0) NULL else rbindlist(rows),
    slopes = if (length(slope_rows) == 0) NULL else rbindlist(slope_rows),
    contrasts = if (length(contrast_rows) == 0) NULL else rbindlist(contrast_rows),
    omnibus = if (length(omnibus_rows) == 0) NULL else rbindlist(omnibus_rows, fill = TRUE)
  )
}

cat(sprintf("Fitting Gaussian models to PC scores across %d windows (parallel, threads = %s) ...\n",
            length(window_ids), cfg$compute$threads))
results_list <- future_lapply(window_ids, fit_window_pc, future.seed = TRUE)

# Merge in window annotation (CHROM, start, end, midpoint, window_type, etc.)
win_cols <- c("window_id", "CHROM", "window_type", "requested_size", "requested_step",
              "start", "end", "midpoint", "observed_span_bp", "n_snps",
              "D_eff", "D_norm")
win_cols <- intersect(win_cols, names(wins))

term_stats_list <- lapply(results_list, `[[`, "term_stats")
term_stats_list <- term_stats_list[!sapply(term_stats_list, is.null)]
results_dt <- if (length(term_stats_list) > 0) rbindlist(term_stats_list) else data.table()
results_full <- merge(results_dt, wins[, ..win_cols], by = "window_id", all.x = TRUE)

fwrite(results_full, file.path(out_dir, "pc_model_results.tsv"), sep = "\t")
saveRDS(results_full, file.path(out_dir, "pc_model_results.rds"))

cat(sprintf("PC-score model fitting complete: %d window x PC x focal_term combinations tested.\n", nrow(results_full)))

# ------------------------------------------------------------------------------
# Generic treatment-specific temporal slope contrasts: tidy per-window x PC
# x treatment-level slope table, and per-window x PC x contrast table (see
# lib_models.R:compute_slope_contrasts()). Written unconditionally (with
# zero rows if contrasts are not configured), merged with window annotation
# exactly like pc_model_results.tsv, so downstream stages can propagate
# contrast identity/genomic coordinates identically to the focal-term path.
# ------------------------------------------------------------------------------
slopes_list <- lapply(results_list, `[[`, "slopes")
slopes_list <- slopes_list[!sapply(slopes_list, is.null)]
slopes_dt <- if (length(slopes_list) > 0) rbindlist(slopes_list) else data.table()
if (nrow(slopes_dt) > 0) {
  slopes_full <- merge(slopes_dt, wins[, ..win_cols], by = "window_id", all.x = TRUE)
} else {
  slopes_full <- data.table()
}
fwrite(slopes_full, file.path(out_dir, "pc_slopes.tsv"), sep = "\t")
saveRDS(slopes_full, file.path(out_dir, "pc_slopes.rds"))

contrasts_list <- lapply(results_list, `[[`, "contrasts")
contrasts_list <- contrasts_list[!sapply(contrasts_list, is.null)]
contrasts_dt <- if (length(contrasts_list) > 0) rbindlist(contrasts_list) else data.table()
if (nrow(contrasts_dt) > 0) {
  contrasts_full <- merge(contrasts_dt, wins[, ..win_cols], by = "window_id", all.x = TRUE)
} else {
  contrasts_full <- data.table()
}
fwrite(contrasts_full, file.path(out_dir, "pc_contrasts.tsv"), sep = "\t")
saveRDS(contrasts_full, file.path(out_dir, "pc_contrasts.rds"))

omnibus_list <- lapply(results_list, `[[`, "omnibus")
omnibus_list <- omnibus_list[!sapply(omnibus_list, is.null)]
omnibus_dt <- if (length(omnibus_list) > 0) rbindlist(omnibus_list, fill = TRUE) else data.table()
omnibus_full <- if (nrow(omnibus_dt) > 0) merge(omnibus_dt, wins[, ..win_cols], by = "window_id", all.x = TRUE) else data.table(window_id = character(), pc = character(), focal_term = character(), formula_term = character(), test = character(), statistic = numeric(), df_num = numeric(), df_denom = numeric(), p_value = numeric(), failure_code = character())
fwrite(omnibus_full, file.path(out_dir, "pc_omnibus.tsv"), sep = "\t")

if (nrow(contrasts_full) > 0) {
  cat(sprintf("PC-score slope contrasts complete: %d window x PC x contrast combinations tested.\n", nrow(contrasts_full)))
} else {
  cat("NOTE: no model.contrasts configured; pc_slopes.tsv / pc_contrasts.tsv written with zero rows.\n")
}

cat("Stage 06 complete. Output:", out_dir, "\n")
quit(status = 0)
