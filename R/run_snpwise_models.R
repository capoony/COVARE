#!/usr/bin/env Rscript
# ==============================================================================
# run_snpwise_models.R
#
# Stage 03: SNP-wise GLM/GLMM analysis.
#
# Fits the configured model (gaussian / binomial / quasibinomial /
# betabinomial, with optional random effects) to every retained SNP,
# extracting the focal-term test statistic, p-value, effect size, and
# convergence/failure status. Failed models are retained with an informative
# failure code rather than being dropped. Supports parallel execution.
#
# model.focal_term may list MULTIPLE terms (e.g. Generation, Treatment,
# Generation:Treatment); a single model is fit per SNP, and one output row
# is produced per SNP x focal_term combination (see the `focal_term` column).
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

cat(sprintf("=== HaplotypePCA :: Stage 03 - SNP-wise models ===\n"))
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

if (family %in% c("binomial", "betabinomial") && !use_weights) {
  cat("NOTE: no weight/depth matrix in use; binomial-family SNP-wise models will use the\n",
      "      continuous allele frequency directly as a quasi-proportion response.\n",
      "      This is a conservative fallback; for statistically rigorous binomial\n",
      "      inference, supply a weight/depth matrix and set use_weights_as_denominator: true.\n")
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
  } else {
    df$.y <- p[ok]
    response_expr <- ".y"
  }

  res <- tryCatch(
    fit_one_model(df, response_expr, cfg$model$fixed_formula, cfg$model$random_formula %||% "", family, focal_terms,
                  treatment_cols = cfg$samples$treatment_col, replicate_col = cfg$samples$replicate_col),
    error = function(e) list(

      n_obs = sum(ok), converged = FALSE, warning_msg = NA_character_,
      error_msg = conditionMessage(e), model_family = family,
      failure_code = "unexpected_error",
      term_stats = empty_focal_term_stats(focal_terms, "unexpected_error")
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
    focal_term = ts$focal_term,
    estimate = ts$estimate, std_error = ts$std_error, statistic = ts$statistic,
    df_denom = ts$df_denom, p_value = ts$p_value,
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

summary_dt <- data.table(
  metric = c("n_snp_tested", "n_converged", "n_failed", "family", "fixed_formula", "random_formula", "focal_terms"),
  value = c(n_snp, n_converged, n_failed, family, cfg$model$fixed_formula, cfg$model$random_formula %||% "",
            paste(focal_terms, collapse = ";"))
)
fwrite(summary_dt, file.path(out_dir, "snpwise_summary.tsv"), sep = "\t")

cat("Stage 03 complete. Output:", out_dir, "\n")
quit(status = 0)
