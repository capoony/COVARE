#!/usr/bin/env Rscript
# ==============================================================================
# run_multiple_testing.R
#
# Stage 08: Multiple-testing correction.
#
# Applies the configured correction method (BH or Storey q-value, with
# automatic fallback to BH if 'qvalue' is unavailable) separately and
# transparently to:
#   - SNP-wise test p-values, stratified by focal_term (each configured
#     focal term is its own independent test family)
#   - PC-score model p-values, separately for EACH window-definition
#     (window_type x requested_size x requested_step combination), for
#     each PC, AND for each focal_term, because overlapping windows,
#     different PCs, and different focal terms are not independent test
#     families.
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
out_dir <- file.path(cfg$paths$output_dir, "08_multiple_testing")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

method <- cfg$multiple_testing$method

cat("=== HaplotypePCA :: Stage 08 - Multiple-testing correction ===\n")
cat(sprintf("Method: %s\n", method))

# ------------------------------------------------------------------------------
# SNP-wise correction (one test family per focal_term)
# ------------------------------------------------------------------------------
snp_path <- file.path(cfg$paths$output_dir, "02_snp_models", "snpwise_results.tsv")
if (file.exists(snp_path)) {
  snp_dt <- fread(snp_path)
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
    strat_cols <- intersect(c("window_type", "requested_size", "requested_step", "pc", "focal_term"), names(pc_dt))
    pc_dt[, p_adj := adjust_pvalues(p_value, method), by = strat_cols]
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

cat("Stage 08 complete. Output:", out_dir, "\n")
quit(status = 0)
