#!/usr/bin/env Rscript
# ==============================================================================
# run_snpwise_models.R
#
# Stage 03: SNP-wise GLM/GLMM analysis.
#
# Fits the configured model (gaussian / binomial / betabinomial, with
# optional random effects) to every retained SNP, extracting the focal-term
# test statistic, p-value, effect size, and convergence/failure status.
# Failed models are retained with an informative failure code rather than
# being dropped. Supports parallel execution.
#
# If NO weight/depth matrix is in use (none supplied, or
# model.use_weights_as_denominator is false), the configured family is
# overridden: every SNP is fit with a GAUSSIAN error structure on the
# arcsine square-root transformed allele frequency, asin(sqrt(p)), to
# account for the skewed (mean-dependent) variances of allele frequencies at
# low and high frequencies. Effect sizes are then on the asin(sqrt(p)) scale.
#
# model.focal_term may list MULTIPLE terms (e.g. Generation, Treatment,
# Generation:Treatment); a single model is fit per SNP, and one output row
# is produced per SNP x focal_term combination (see the `focal_term` column).
#
# If model.contrasts is configured (generic treatment-specific temporal
# slope contrasts - see lib_config.R/lib_models.R), the SAME single fitted
# model per SNP is ALSO used to estimate every treatment-level temporal
# slope and every configured contrast (arbitrary linear combination of
# slopes), written to snpwise_slopes.tsv and snpwise_contrasts.tsv
# respectively. No refitting occurs; contrasts are evaluated from the
# fitted model's own coefficients/vcov. If model.contrasts is absent/empty,
# these two files are still written (with zero rows) and downstream stages
# transparently skip contrast-based processing - i.e. legacy behaviour is
# fully preserved.
#
# Usage:
#   Rscript run_snpwise_models.R --config <config.yaml>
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
in_dir <- file.path(cfg$paths$output_dir, "01_filtered_data")
out_dir <- file.path(cfg$paths$output_dir, "02_snp_models")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

filtered_path <- file.path(in_dir, "filtered_data.rds")
if (!file.exists(filtered_path)) {
  stop("Input error: filtered_data.rds not found. Run stage 02 (filtering) first.", call. = FALSE)
}
d <- readRDS(filtered_path)

af <- d$af
weight <- d$weight
sample_cols <- d$sample_cols
meta <- d$metadata

cat(sprintf("=== COVARE :: Stage 03 - SNP-wise models ===\n"))
cat(sprintf("SNPs to test: %d ; samples: %d\n", nrow(af), length(sample_cols)))

focal_terms <- cfg$model$focal_term
cat(sprintf("Focal term(s): %s\n", paste(focal_terms, collapse = ", ")))

# ------------------------------------------------------------------------------
# Validate that all model terms exist in metadata
# ------------------------------------------------------------------------------
missing_terms <- check_formula_terms(cfg$model$fixed_formula, names(meta))
missing_terms <- c(missing_terms, check_formula_terms(cfg$model$random_formula %||% "", names(meta)))
missing_terms <- unique(missing_terms)
if (length(missing_terms) > 0) {
  stop("Config error: model formula references column(s) not present in metadata: ",
       paste(missing_terms, collapse = ", "), call. = FALSE)
}

family <- cfg$model$family
use_weights <- isTRUE(cfg$model$use_weights_as_denominator) && isTRUE(d$has_weights)

# Without a weight/depth matrix there are no read counts to build a
# cbind(successes, failures) response from, so the model is fit with a
# gaussian error structure on arcsine square-root transformed allele
# frequencies, asin(sqrt(p)), which stabilizes the variance of proportions
# (variance is skewed at low and high frequencies). This overrides the
# configured family for stage 03.
use_asin_sqrt <- !use_weights
if (use_asin_sqrt) {
  if (!identical(family, "gaussian")) {
    cat(sprintf("NOTE: no weight/depth matrix in use; overriding model.family '%s' with 'gaussian'.\n", family))
  }
  cat("NOTE: no weight/depth matrix in use; SNP-wise models are fit with a gaussian error\n",
      "      structure on arcsine square-root transformed allele frequencies,\n",
      "      asin(sqrt(p)), to account for the skewed variances at low and high\n",
      "      frequencies. Effect sizes are on the asin(sqrt(p)) scale. To use count-based\n",
      "      (binomial/betabinomial) inference instead, supply a weight/depth matrix and\n",
      "      set use_weights_as_denominator: true.\n")
  family <- "gaussian"
}

# ------------------------------------------------------------------------------
# Generic treatment-specific temporal slope contrasts (optional; see
# lib_config.R/lib_models.R). If model.contrasts is not configured, this
# block is a no-op and the pipeline behaves exactly as before.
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

# Increase the future.globals.maxSize limit: with many SNPs/samples, the
# exported globals (af_mat, w_mat, meta_df, etc.) can comfortably exceed the
# future package's conservative 500 MiB default. 8 GiB accommodates large
# genome-wide datasets while still catching genuinely runaway exports.
options(future.globals.maxSize = 8 * 1024^3)
plan(multisession, workers = max(1, as.integer(cfg$compute$threads)))
set.seed(cfg$compute$seed)

n_snp <- nrow(af)
af_mat <- as.matrix(af[, sample_cols, with = FALSE])
w_mat <- if (use_weights) as.matrix(weight[, sample_cols, with = FALSE]) else NULL

meta_df <- as.data.frame(meta)

fit_snp <- function(i) {
  p <- af_mat[i, ]
  ok <- !is.na(p)
  df <- meta_df[ok, , drop = FALSE]

  if (family %in% c("binomial", "betabinomial") && use_weights) {
    depth <- round(w_mat[i, ok])
    succ <- round(p[ok] * depth)
    fail <- depth - succ
    fail[fail < 0] <- 0
    df$.succ <- succ
    df$.fail <- fail
    response_expr <- "cbind(.succ, .fail)"
  } else if (use_asin_sqrt) {
    # Arcsine square-root transform; clamp to [0, 1] to guard against
    # floating-point excursions that would otherwise yield NaN.
    df$.y <- asin(sqrt(pmin(1, pmax(0, p[ok]))))
    response_expr <- ".y"
  } else {
    df$.y <- p[ok]
    response_expr <- ".y"
  }

  res <- tryCatch(
    fit_one_model(df, response_expr, cfg$model$fixed_formula, cfg$model$random_formula %||% "", family, focal_terms,
                  treatment_cols = cfg$samples$treatment_col, replicate_col = cfg$samples$replicate_col,
                  time_variable = time_variable, treatment_variable = treatment_variable, contrasts = contrasts_cfg),
    error = function(e) list(

      n_obs = sum(ok), converged = FALSE, warning_msg = NA_character_,
      error_msg = conditionMessage(e), model_family = family,
      failure_code = "unexpected_error",
      term_stats = empty_focal_term_stats(focal_terms, "unexpected_error"),
      slopes = empty_slope_stats(),
      contrasts = empty_contrast_stats(names(contrasts_cfg), "unexpected_error")
    )
  )
  res
}

cat("Fitting SNP-wise models (parallel, threads =", cfg$compute$threads, ") ...\n")
results_list <- future_lapply(seq_len(n_snp), fit_snp, future.seed = TRUE)

results_dt <- rbindlist(lapply(seq_len(n_snp), function(i) {
  r <- results_list[[i]]
  ts <- r$term_stats
  data.table(
    CHROM = af$CHROM_[i], POS = af$POS_[i],
    SNP_ID = if (!is.null(af$SNP_ID)) af$SNP_ID[i] else NA_character_,
    n_obs = r$n_obs, converged = r$converged, is_singular = isTRUE(r$is_singular),
    warning_msg = r$warning_msg %||% NA_character_,
    error_msg = r$error_msg %||% NA_character_,
    model_family = r$model_family,
    dispersion_ratio = r$dispersion_ratio %||% NA_real_,
    focal_term = ts$focal_term,
    estimate = ts$estimate, std_error = ts$std_error, statistic = ts$statistic,
    df_denom = ts$df_denom, p_value = ts$p_value,
    p_value_method = ts$p_value_method,
    raw_estimate = ts$raw_estimate, raw_std_error = ts$raw_std_error,
    raw_statistic = ts$raw_statistic, raw_p_value = ts$raw_p_value,
    failure_code = ifelse(!is.na(ts$term_failure_code), ts$term_failure_code, r$failure_code %||% NA_character_)
  )
}))

fwrite(results_dt, file.path(out_dir, "snpwise_results.tsv"), sep = "\t")

n_failed <- sum(!is.na(results_dt$failure_code))
n_converged <- sum(results_dt$converged, na.rm = TRUE)
cat(sprintf("SNP-wise modeling complete: %d SNPs x %d focal term(s) tested, %d converged rows, %d failed/flagged rows.\n",
            n_snp, length(focal_terms), n_converged, n_failed))

# ------------------------------------------------------------------------------
# Generic treatment-specific temporal slope contrasts: tidy per-SNP x
# treatment-level slope table, and per-SNP x contrast table (see
# lib_models.R:compute_slope_contrasts()). Written unconditionally (with
# zero rows if contrasts are not configured) so downstream stages have a
# stable file to check for existence/row count.
# ------------------------------------------------------------------------------
slopes_dt <- rbindlist(lapply(seq_len(n_snp), function(i) {
  r <- results_list[[i]]
  sl <- r$slopes %||% empty_slope_stats()
  if (nrow(sl) == 0) return(NULL)
  data.table(
    CHROM = af$CHROM_[i], POS = af$POS_[i],
    SNP_ID = if (!is.null(af$SNP_ID)) af$SNP_ID[i] else NA_character_,
    level = sl$level, estimate = sl$estimate, std_error = sl$std_error,
    statistic = sl$statistic, df_denom = sl$df_denom, p_value = sl$p_value,
    failure_code = sl$failure_code
  )
}), fill = TRUE)
if (nrow(slopes_dt) == 0) slopes_dt <- data.table()
fwrite(slopes_dt, file.path(out_dir, "snpwise_slopes.tsv"), sep = "\t")

contrasts_dt <- rbindlist(lapply(seq_len(n_snp), function(i) {
  r <- results_list[[i]]
  ct <- r$contrasts %||% empty_contrast_stats()
  if (nrow(ct) == 0) return(NULL)
  data.table(
    CHROM = af$CHROM_[i], POS = af$POS_[i],
    SNP_ID = if (!is.null(af$SNP_ID)) af$SNP_ID[i] else NA_character_,
    contrast = ct$contrast, estimate = ct$estimate, std_error = ct$std_error,
    statistic = ct$statistic, df_denom = ct$df_denom, p_value = ct$p_value,
    failure_code = ct$failure_code
  )
}), fill = TRUE)
if (nrow(contrasts_dt) == 0) contrasts_dt <- data.table()
fwrite(contrasts_dt, file.path(out_dir, "snpwise_contrasts.tsv"), sep = "\t")

if (nrow(contrasts_dt) > 0) {
  cat(sprintf("SNP-wise slope contrasts complete: %d SNPs x %d contrast(s) tested.\n",
              n_snp, length(contrasts_cfg)))
} else {
  cat("NOTE: no model.contrasts configured; snpwise_slopes.tsv / snpwise_contrasts.tsv written with zero rows.\n")
}

# ------------------------------------------------------------------------------
# Omnibus (multi-df) tests of whole focal terms (only terms spanning >1
# coefficient, e.g. Generation:Treatment with >2 treatment levels). Separate
# file: these p-values are NOT coefficient-level p-values.
# ------------------------------------------------------------------------------
omnibus_dt <- rbindlist(lapply(seq_len(n_snp), function(i) {
  om <- results_list[[i]]$omnibus
  if (is.null(om) || nrow(om) == 0) return(NULL)
  data.table(CHROM = af$CHROM_[i], POS = af$POS_[i],
             SNP_ID = if (!is.null(af$SNP_ID)) af$SNP_ID[i] else NA_character_, om)
}), fill = TRUE)
if (nrow(omnibus_dt) == 0) omnibus_dt <- data.table(CHROM = character(), POS = integer(), SNP_ID = character(), focal_term = character(), formula_term = character(), test = character(), statistic = numeric(), df_num = numeric(), df_denom = numeric(), p_value = numeric(), failure_code = character())
fwrite(omnibus_dt, file.path(out_dir, "snpwise_omnibus.tsv"), sep = "\t")

summary_dt <- data.table(
  metric = c("n_snp_tested", "n_converged", "n_failed", "family", "response_transform", "fixed_formula", "random_formula", "focal_terms",
             "time_variable", "treatment_variable", "contrasts"),
  value = c(n_snp, n_converged, n_failed, family, if (use_asin_sqrt) "asin_sqrt" else "none",
            cfg$model$fixed_formula, cfg$model$random_formula %||% "",
            paste(focal_terms, collapse = ";"), time_variable %||% "", treatment_variable %||% "",
            paste(names(contrasts_cfg), collapse = ";"))
)
fwrite(summary_dt, file.path(out_dir, "snpwise_summary.tsv"), sep = "\t")

cat("Stage 03 complete. Output:", out_dir, "\n")
quit(status = 0)
