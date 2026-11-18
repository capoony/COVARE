#!/usr/bin/env Rscript
# ==============================================================================
# run_multiple_testing.R
#
# Stage 07: Multiple-testing correction.

#
# Applies the configured correction method (BH, Storey q-value, or Bonferroni,
# with automatic fallback to BH if 'qvalue' is unavailable; see lib_fdr.R)
# separately and
# transparently to:
#   - SNP-wise test p-values, stratified by focal_term (each configured
#     focal term is its own independent test family)
#   - PC-score model p-values, separately for EACH window-definition
#     (window_type x requested_size x requested_step combination), for
#     each PC, AND for each focal_term, because overlapping windows,
#     different PCs, and different focal terms are not independent test
#     families.
#   - Generic treatment-specific temporal slope contrasts (if configured -
#     see lib_config.R/lib_models.R), stratified by contrast NAME for the
#     SNP-wise contrast table, and by window definition x PC x contrast
#     name for the PCA-window contrast table - mirroring the focal_term
#     stratification above exactly, since each named contrast (e.g.
#     "bacterial_response", "nonadditive_BxV", ...) is its own independent
#     test family, genome-wide.
#
# Usage:
#   Rscript run_multiple_testing.R --config <config.yaml>
# ==============================================================================

suppressWarnings(suppressMessages({
  library(optparse)
  library(data.table)
}))

script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE))))
source(file.path(script_dir, "lib_config.R"))
source(file.path(script_dir, "lib_fdr.R"))

option_list <- list(
  make_option("--config", type = "character", help = "Path to pipeline_config.yaml")
)
opt <- parse_args(OptionParser(option_list = option_list))
if (is.null(opt$config)) stop("Usage error: --config is required.", call. = FALSE)

cfg <- load_pipeline_config(opt$config)
out_dir <- file.path(cfg$paths$output_dir, "06_multiple_testing")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

method <- cfg$multiple_testing$method

cat("=== COVARE :: Stage 07 - Multiple-testing correction ===\n")

cat(sprintf("Method: %s\n", method))

# Back-fill NA p-values from raw_p_values for singular-but-converged models
# so they are included in multiple testing correction.
#
# IMPORTANT: this must be restricted to rows that actually CONVERGED (i.e.
# genuinely "singular-but-converged" fits, per lib_models.R, which are
# interpretable and just have a boundary random-effect variance
# component) - NOT to genuinely non-converged fits (converged == FALSE),
# whose p_value is NA precisely because the optimizer never found a
# stable solution and the Wald statistic/p-value (preserved in raw_p_value
# purely as a QC/diagnostic field) is not interpretable at all. Blindly
# back-filling from raw_p_value for ANY NA row (as an earlier version of
# this function did) silently reintroduces spurious, often exactly-zero
# p-values for non-converged fits into the PRIMARY p_value column used
# for multiple-testing correction and candidate-region calling, producing
# implausible extreme "significant" hits driven entirely by failed model
# fits rather than real signal.
back_fill_pvalues <- function(dt) {
  dt <- copy(dt)
  if (all(c("raw_p_value", "converged") %in% names(dt))) {
    na_idx <- which(is.na(dt$p_value) & !is.na(dt$raw_p_value) & dt$converged %in% TRUE)
    if (length(na_idx) > 0) {
      dt$p_value[na_idx] <- dt$raw_p_value[na_idx]
    }
  }
  dt
}

# ------------------------------------------------------------------------------
# SNP-wise correction (one test family per focal_term)
# ------------------------------------------------------------------------------
snp_path <- file.path(cfg$paths$output_dir, "02_snp_models", "snpwise_results.tsv")
if (file.exists(snp_path)) {
  snp_dt <- fread(snp_path)
  # Back-fill p-values from raw_p_values for singular-but-converged models
  snp_dt <- back_fill_pvalues(snp_dt)
  if ("focal_term" %in% names(snp_dt)) {
    snp_dt[, p_adj := adjust_pvalues(p_value, method), by = focal_term]
  } else {
    snp_dt[, p_adj := adjust_pvalues(p_value, method)]
  }
  fwrite(snp_dt, file.path(out_dir, "snpwise_results_adjusted.tsv"), sep = "\t")
  cat(sprintf("SNP-wise: %d tests adjusted; %d significant at q/p_adj < 0.05.\n",
              sum(!is.na(snp_dt$p_adj)), sum(snp_dt$p_adj < 0.05, na.rm = TRUE)))
} else {
  cat("NOTE: SNP-wise results not found; skipping SNP-wise correction.\n")
}

# ------------------------------------------------------------------------------
# PC-model correction, stratified by window definition, PC, AND focal_term
# ------------------------------------------------------------------------------
pc_path <- file.path(cfg$paths$output_dir, "05_pc_models", "pc_model_results.tsv")
if (file.exists(pc_path)) {
  pc_dt <- fread(pc_path)
  if (nrow(pc_dt) > 0) {
    # Back-fill p-values from raw_p_values for singular-but-converged models
    pc_dt <- back_fill_pvalues(pc_dt)
    strat_cols <- intersect(c("window_type", "requested_size", "requested_step", "pc", "focal_term"), names(pc_dt))
    # Per-stratum correction (legacy; retained for backward compatibility).
    # Each window definition x PC x focal term is its own BH family. NOTE: this
    # splits the discovery set into many small families and does NOT control
    # the FDR across the whole discovery analysis.
    pc_dt[, p_adj_perstratum := adjust_pvalues(p_value, method), by = strat_cols]
    pc_dt[, p_adj := p_adj_perstratum]
    # Family-wide correction (default for combined discovery reporting): ONE
    # correction over every converged focal test in the dataset, across all
    # window definitions, sizes, steps, PC axes and focal terms in the family.
    # Non-converged rows have no valid p-value and are excluded from the family.
    pc_dt[, p_adj_family := NA_real_]
    fam_idx <- which(pc_dt$converged %in% TRUE & !is.na(pc_dt$p_value))
    if (length(fam_idx) > 0) {
      pc_dt$p_adj_family[fam_idx] <- adjust_pvalues(pc_dt$p_value[fam_idx], method)
    }
    fwrite(pc_dt, file.path(out_dir, "pc_model_results_adjusted.tsv"), sep = "\t")
    cat(sprintf("PC-model: %d tests adjusted (stratified by %s); %d significant at q/p_adj < 0.05.\n",
                sum(!is.na(pc_dt$p_adj)), paste(strat_cols, collapse = ", "), sum(pc_dt$p_adj < 0.05, na.rm = TRUE)))
  } else {
    fwrite(pc_dt, file.path(out_dir, "pc_model_results_adjusted.tsv"), sep = "\t")
    cat("NOTE: PC-model results table is empty; nothing to adjust.\n")
  }
} else {
  cat("NOTE: PC-model results not found; skipping PC-model correction.\n")
}

# ------------------------------------------------------------------------------
# SNP-wise generic slope contrast correction (one test family per contrast)
# ------------------------------------------------------------------------------
snp_contrasts_path <- file.path(cfg$paths$output_dir, "02_snp_models", "snpwise_contrasts.tsv")
if (file.exists(snp_contrasts_path)) {
  snp_ct <- fread(snp_contrasts_path)
  if (nrow(snp_ct) > 0) {
    if ("contrast" %in% names(snp_ct)) {
      snp_ct[, p_adj := adjust_pvalues(p_value, method), by = contrast]
    } else {
      snp_ct[, p_adj := adjust_pvalues(p_value, method)]
    }
    fwrite(snp_ct, file.path(out_dir, "snpwise_contrasts_adjusted.tsv"), sep = "\t")
    cat(sprintf("SNP-wise contrasts: %d tests adjusted (stratified by contrast); %d significant at q/p_adj < 0.05.\n",
                sum(!is.na(snp_ct$p_adj)), sum(snp_ct$p_adj < 0.05, na.rm = TRUE)))
  } else {
    fwrite(snp_ct, file.path(out_dir, "snpwise_contrasts_adjusted.tsv"), sep = "\t")
    cat("NOTE: no model.contrasts configured; snpwise_contrasts_adjusted.tsv written with zero rows.\n")
  }
} else {
  cat("NOTE: SNP-wise contrasts results not found; skipping SNP-wise contrast correction.\n")
}

# ------------------------------------------------------------------------------
# PCA-window generic slope contrast correction, stratified by window
# definition, PC, AND contrast name
# ------------------------------------------------------------------------------
pc_contrasts_path <- file.path(cfg$paths$output_dir, "05_pc_models", "pc_contrasts.tsv")
if (file.exists(pc_contrasts_path)) {
  pc_ct <- fread(pc_contrasts_path)
  if (nrow(pc_ct) > 0) {
    strat_cols_ct <- intersect(c("window_type", "requested_size", "requested_step", "pc", "contrast"), names(pc_ct))
    pc_ct[, p_adj := adjust_pvalues(p_value, method), by = strat_cols_ct]
    fwrite(pc_ct, file.path(out_dir, "pc_contrasts_adjusted.tsv"), sep = "\t")
    cat(sprintf("PC-model contrasts: %d tests adjusted (stratified by %s); %d significant at q/p_adj < 0.05.\n",
                sum(!is.na(pc_ct$p_adj)), paste(strat_cols_ct, collapse = ", "), sum(pc_ct$p_adj < 0.05, na.rm = TRUE)))
  } else {
    fwrite(pc_ct, file.path(out_dir, "pc_contrasts_adjusted.tsv"), sep = "\t")
    cat("NOTE: no model.contrasts configured; pc_contrasts_adjusted.tsv written with zero rows.\n")
  }
} else {
  cat("NOTE: PC-model contrasts results not found; skipping PC-model contrast correction.\n")
}

# ------------------------------------------------------------------------------
# Omnibus (multi-df) term tests: their own test families, never pooled with
# coefficient-level (focal_term) or contrast p-values.
#   SNP-wise: stratified by focal_term; PCA: window definition x PC x focal_term.
# ------------------------------------------------------------------------------
snp_om_path <- file.path(cfg$paths$output_dir, "02_snp_models", "snpwise_omnibus.tsv")
if (file.exists(snp_om_path)) {
  snp_om <- fread(snp_om_path)
  if (nrow(snp_om) > 0) {
    snp_om[, p_adj := adjust_pvalues(p_value, method), by = focal_term]
    fwrite(snp_om, file.path(out_dir, "snpwise_omnibus_adjusted.tsv"), sep = "\t")
    cat(sprintf("SNP-wise omnibus: %d tests adjusted (stratified by focal_term); %d significant at p_adj < 0.05.\n",
                sum(!is.na(snp_om$p_adj)), sum(snp_om$p_adj < 0.05, na.rm = TRUE)))
  } else {
    fwrite(snp_om, file.path(out_dir, "snpwise_omnibus_adjusted.tsv"), sep = "\t")
    cat("NOTE: no multi-df focal term; snpwise_omnibus_adjusted.tsv written with zero rows.\n")
  }
}
pc_om_path <- file.path(cfg$paths$output_dir, "05_pc_models", "pc_omnibus.tsv")
if (file.exists(pc_om_path)) {
  pc_om <- fread(pc_om_path)
  if (nrow(pc_om) > 0) {
    strat_cols_om <- intersect(c("window_type", "requested_size", "requested_step", "pc", "focal_term"), names(pc_om))
    pc_om[, p_adj := adjust_pvalues(p_value, method), by = strat_cols_om]
    fwrite(pc_om, file.path(out_dir, "pc_omnibus_adjusted.tsv"), sep = "\t")
    cat(sprintf("PC-model omnibus: %d tests adjusted (stratified by %s); %d significant at p_adj < 0.05.\n",
                sum(!is.na(pc_om$p_adj)), paste(strat_cols_om, collapse = ", "), sum(pc_om$p_adj < 0.05, na.rm = TRUE)))
  } else {
    fwrite(pc_om, file.path(out_dir, "pc_omnibus_adjusted.tsv"), sep = "\t")
    cat("NOTE: no multi-df focal term; pc_omnibus_adjusted.tsv written with zero rows.\n")
  }
}

cat("Stage 07 complete. Output:", out_dir, "\n")
quit(status = 0)

