#!/usr/bin/env Rscript
# ==============================================================================
# run_permutations.R
#
# Stage 08 (numbered 07 in results/ tree as 07_permutations): Permutation
# tests (OPTIONAL - controlled by config permutation.enabled).
#
# Implements a full re-run of the local PCA + PC-score-model workflow under
# permutation of the configured permute_variable, permuted among independent
# units of the configured block_variable (e.g. whole replicate populations),
# preserving within-block (e.g. within-replicate temporal) structure. This
# avoids permuting already-computed PC scores, and instead reruns the entire
# analysis for each permutation as required by the source document.
#
# Empirical p-values are computed as:
#   p_emp = (1 + #{T_b >= T_obs}) / (B + 1)
#
# model.focal_term may list MULTIPLE terms; the same permuted model fit is
# used to extract the test statistic for EACH focal term, producing one
# output row per window x focal_term combination.
#
# Usage:
#   Rscript run_permutations.R --config <config.yaml>
# ==============================================================================

suppressWarnings(suppressMessages({
  library(optparse)
  library(data.table)
  library(future.apply)
}))

script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE))))
source(file.path(script_dir, "lib_config.R"))
source(file.path(script_dir, "lib_pca.R"))
source(file.path(script_dir, "lib_models.R"))

`%||%` <- function(a, b) if (is.null(a)) b else a

option_list <- list(
  make_option("--config", type = "character", help = "Path to pipeline_config.yaml")
)
opt <- parse_args(OptionParser(option_list = option_list))
if (is.null(opt$config)) stop("Usage error: --config is required.", call. = FALSE)

cfg <- load_pipeline_config(opt$config)
out_dir <- file.path(cfg$paths$output_dir, "07_permutations")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("=== HaplotypePCA :: Stage - Permutation tests ===\n")

if (!isTRUE(cfg$permutation$enabled)) {
  cat("Permutation stage disabled in config (permutation.enabled: false). Skipping.\n")
  fwrite(data.table(), file.path(out_dir, "permutation_results.tsv"), sep = "\t")
  quit(status = 0)
}

pca_rds <- file.path(cfg$paths$output_dir, "04_pca", "pca_results.rds")
if (!file.exists(pca_rds)) {
  stop("Input error: pca_results.rds not found. Run stage 05 (PCA) first.", call. = FALSE)
}
pca_data <- readRDS(pca_rds)
d <- readRDS(pca_data$filtered_data_path)
af_mat_full <- as.matrix(d$af[, d$sample_cols, with = FALSE])
meta <- as.data.frame(d$metadata)
id_col <- d$id_col
sample_cols <- d$sample_cols

wins <- pca_data$windows
wins_ok <- wins[status == "ok"]

permute_var <- cfg$permutation$permute_variable
block_var <- cfg$permutation$block_variable
n_perm <- cfg$permutation$n_perm
scale_pca <- isTRUE(cfg$pca$scale)
focal_terms <- cfg$model$focal_term

if (!(permute_var %in% names(meta))) stop("Config error: permutation.permute_variable not found in metadata: ", permute_var, call. = FALSE)
if (!(block_var %in% names(meta))) stop("Config error: permutation.block_variable not found in metadata: ", block_var, call. = FALSE)

cat(sprintf("Permuting '%s' among independent '%s' blocks, %d permutations, across %d eligible windows.\n",
            permute_var, block_var, n_perm, nrow(wins_ok)))
cat(sprintf("Focal term(s): %s\n", paste(focal_terms, collapse = ", ")))

set.seed(cfg$permutation$seed)

# Build a block -> permute_variable-value lookup (one value per block, since
# permutation must operate on whole blocks / replicate populations, not on
# individual repeated observations).
block_map <- unique(meta[, c(block_var, permute_var)])
if (any(duplicated(block_map[[block_var]]))) {
  stop("Permutation error: block_variable '", block_var, "' does not have a unique value of permute_variable '",
       permute_var, "' per block. The permute_variable must be constant within each block (e.g. treatment is fixed",
       " per replicate population) for a valid whole-block permutation.", call. = FALSE)
}

compute_observed_and_permuted <- function(wi) {
  idx <- wins_ok$snp_idx_first[wi]:wins_ok$snp_idx_last[wi]
  sub <- af_mat_full[idx, , drop = FALSE]
  complete_rows <- rowSums(is.na(sub)) == 0
  sub <- sub[complete_rows, , drop = FALSE]
  if (nrow(sub) < 2) return(NULL)

  # Returns a named numeric vector of |statistic| per focal term, or NULL.
  run_pipeline <- function(meta_perm) {
    pca_res <- tryCatch(pca_window(sub, scale = scale_pca), error = function(e) NULL)
    if (is.null(pca_res) || pca_res$rank == 0) return(NULL)
    df <- meta_perm
    df$.y <- pca_res$sample_scores[, 1]  # PC1, sign-invariant test statistic used
    res <- tryCatch(
      fit_one_model(df, ".y", cfg$model$fixed_formula, cfg$model$random_formula %||% "", "gaussian", focal_terms,
                    treatment_cols = cfg$samples$treatment_col, replicate_col = cfg$samples$replicate_col),
      error = function(e) NULL
    )

    if (is.null(res)) return(NULL)
    stats <- abs(res$term_stats$statistic)
    names(stats) <- res$term_stats$focal_term
    if (all(is.na(stats))) return(NULL)
    stats
  }

  meta_ord <- meta[match(sample_cols, meta[[id_col]]), ]
  t_obs <- run_pipeline(meta_ord)
  if (is.null(t_obs)) return(NULL)

  t_perm_list <- future_lapply(seq_len(n_perm), function(b) {
    perm_map <- block_map
    perm_map[[permute_var]] <- sample(perm_map[[permute_var]])
    meta_perm <- meta_ord
    meta_perm[[permute_var]] <- perm_map[[permute_var]][match(meta_perm[[block_var]], perm_map[[block_var]])]
    run_pipeline(meta_perm)
  }, future.seed = TRUE)

  rows <- lapply(focal_terms, function(ft) {
    obs_val <- t_obs[[ft]]
    if (is.null(obs_val) || is.na(obs_val)) return(NULL)
    perm_vals <- vapply(t_perm_list, function(x) if (is.null(x)) NA_real_ else x[[ft]], numeric(1))
    perm_vals <- perm_vals[!is.na(perm_vals)]
    p_emp <- (1 + sum(perm_vals >= obs_val)) / (length(perm_vals) + 1)
    data.table(window_id = wins_ok$window_id[wi], focal_term = ft,
               t_obs = obs_val, n_valid_perm = length(perm_vals), p_emp = p_emp)
  })
  rows <- rows[!sapply(rows, is.null)]
  if (length(rows) == 0) return(NULL)
  rbindlist(rows)
}

plan(multisession, workers = max(1, as.integer(cfg$compute$threads)))

cat("Running full PCA+model re-fit for each permutation (this may be slow) ...\n")
results <- lapply(seq_len(nrow(wins_ok)), compute_observed_and_permuted)
results <- results[!sapply(results, is.null)]
results_dt <- if (length(results) > 0) rbindlist(results) else data.table()

fwrite(results_dt, file.path(out_dir, "permutation_results.tsv"), sep = "\t")
cat(sprintf("Permutation testing complete: %d window x focal_term combinations tested.\n", nrow(results_dt)))
cat("Stage complete. Output:", out_dir, "\n")
quit(status = 0)
