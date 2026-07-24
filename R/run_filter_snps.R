#!/usr/bin/env Rscript
# ==============================================================================
# run_filter_snps.R
#
# Stage 02: SNP filtering.
#
# Applies configurable SNP-level filters to the validated allele-frequency
# matrix: missing data, mean-AF bounds, global MAF, AF variance, weight/depth
# bounds, excluded chromosomes/regions, duplicated positions, and invariant
# SNPs. At minimum implements: remove SNPs with missing values, remove
# invariant SNPs, filter by minimum mean AF / global MAF.
#
# Usage:
#   Rscript run_filter_snps.R --config <config.yaml>
#
# Exit codes: 0 success, 1 failure (e.g. no SNPs remain after filtering).
# ==============================================================================

suppressWarnings(suppressMessages({
  library(optparse)
  library(data.table)
}))

script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE))))
source(file.path(script_dir, "lib_config.R"))

option_list <- list(
  make_option("--config", type = "character", help = "Path to pipeline_config.yaml")
)
opt <- parse_args(OptionParser(option_list = option_list))
if (is.null(opt$config)) stop("Usage error: --config is required.", call. = FALSE)

cfg <- load_pipeline_config(opt$config)
in_dir <- file.path(cfg$paths$output_dir, "00_validation")
out_dir <- file.path(cfg$paths$output_dir, "01_filtered_data")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

validated_path <- file.path(in_dir, "validated_data.rds")
if (!file.exists(validated_path)) {
  stop("Input error: validated_data.rds not found. Run stage 01 (validation) first.", call. = FALSE)
}
validated <- readRDS(validated_path)

af <- validated$af
weight <- validated$weight
sample_cols <- validated$sample_cols
n_snp_start <- nrow(af)

log_lines <- character(0)
logmsg <- function(...) {
  msg <- sprintf(...)
  cat(msg, "\n")
  log_lines[[length(log_lines) + 1]] <<- msg
}
logmsg("=== HaplotypePCA :: Stage 02 - SNP filtering ===")
logmsg("Starting SNP count: %d", n_snp_start)

af_mat <- as.matrix(af[, sample_cols, with = FALSE])
keep <- rep(TRUE, nrow(af))
removed_ledger <- list()

add_removed <- function(idx, reason) {
  if (any(idx)) {
    removed_ledger[[length(removed_ledger) + 1]] <<- data.table(
      CHROM = af$CHROM_[idx], POS = af$POS_[idx], reason = reason
    )
  }
}

flt <- cfg$filtering

# 1. Excluded chromosomes
excl_chroms <- unlist(flt$exclude_chroms)
if (length(excl_chroms) > 0) {
  idx <- keep & (af$CHROM_ %in% excl_chroms)
  add_removed(idx, "excluded_chromosome")
  keep <- keep & !idx
  logmsg("Removed %d SNPs on excluded chromosomes: %s", sum(idx), paste(excl_chroms, collapse = ", "))
}

# 2. Excluded regions (BED)
if (!is.null(flt$exclude_regions_bed) && flt$exclude_regions_bed != "") {
  if (!file.exists(flt$exclude_regions_bed)) {
    stop("Config error: exclude_regions_bed file not found: ", flt$exclude_regions_bed, call. = FALSE)
  }
  bed <- fread(flt$exclude_regions_bed, header = FALSE)
  setnames(bed, 1:3, c("chrom", "start", "end"))
  idx <- keep & FALSE
  for (i in seq_len(nrow(bed))) {
    hit <- af$CHROM_ == bed$chrom[i] & af$POS_ >= bed$start[i] & af$POS_ <= bed$end[i]
    idx <- idx | hit
  }
  idx <- idx & keep
  add_removed(idx, "excluded_region")
  keep <- keep & !idx
  logmsg("Removed %d SNPs overlapping excluded regions.", sum(idx))
}

# 3. Duplicated positions
if (isTRUE(flt$remove_duplicated_positions)) {
  dup_idx <- keep & validated$dup_pos_flag
  add_removed(dup_idx, "duplicated_position")
  keep <- keep & !validated$dup_pos_flag
  logmsg("Removed %d SNPs with duplicated chromosome:position.", sum(dup_idx))
}

# 4. Missing data (minimum requirement: remove SNPs with missing values unless a
#    nonzero max_missing_frac is explicitly configured)
missing_frac <- rowSums(is.na(af_mat)) / ncol(af_mat)
max_missing <- flt$max_missing_frac %||% 0
idx <- keep & (missing_frac > max_missing)
add_removed(idx, "missing_data")
keep <- keep & !idx
logmsg("Removed %d SNPs exceeding max_missing_frac=%.4f.", sum(idx), max_missing)

# 5. Mean AF bounds / global MAF
mean_af <- rowMeans(af_mat, na.rm = TRUE)
global_maf <- pmin(mean_af, 1 - mean_af)

idx <- keep & (mean_af < flt$min_mean_af)
add_removed(idx, "below_min_mean_af")
keep <- keep & !idx
logmsg("Removed %d SNPs below min_mean_af=%.4f.", sum(idx), flt$min_mean_af)

idx <- keep & (mean_af > flt$max_mean_af)
add_removed(idx, "above_max_mean_af")
keep <- keep & !idx
logmsg("Removed %d SNPs above max_mean_af=%.4f.", sum(idx), flt$max_mean_af)

idx <- keep & (global_maf < flt$min_maf)
add_removed(idx, "below_min_maf")
keep <- keep & !idx
logmsg("Removed %d SNPs below min_maf=%.4f.", sum(idx), flt$min_maf)

# 6. Variance filter / invariant SNPs
af_var <- apply(af_mat, 1, function(x) if (all(is.na(x))) NA_real_ else var(x, na.rm = TRUE))
if (isTRUE(flt$remove_invariant)) {
  idx <- keep & (is.na(af_var) | af_var <= 0)
  add_removed(idx, "invariant")
  keep <- keep & !idx
  logmsg("Removed %d invariant SNPs (variance == 0).", sum(idx))
}
if (!is.null(flt$min_variance) && flt$min_variance > 0) {
  idx <- keep & (is.na(af_var) | af_var < flt$min_variance)
  add_removed(idx, "below_min_variance")
  keep <- keep & !idx
  logmsg("Removed %d SNPs below min_variance=%.6f.", sum(idx), flt$min_variance)
}

# 6b. Excess zero-frequency filter: remove SNPs where more than
# max_zero_frac of (non-missing) samples have an exact allele frequency of
# zero. Such SNPs are typically effectively absent/monomorphic-reference
# across most pools (often reflecting low coverage or mapping artifacts)
# and behave poorly in binomial/beta-binomial models (boundary/near-boundary
# fits, non-convergence, spurious extreme test statistics). Default 0.10
# (10%); set filtering.max_zero_frac to 1.0 (or higher) to disable.
max_zero_frac <- flt$max_zero_frac %||% 0.10
if (!is.null(max_zero_frac) && max_zero_frac < 1) {
  n_nonmissing <- rowSums(!is.na(af_mat))
  n_zero <- rowSums(af_mat == 0, na.rm = TRUE)
  zero_frac <- ifelse(n_nonmissing > 0, n_zero / n_nonmissing, NA_real_)
  idx <- keep & (!is.na(zero_frac) & zero_frac > max_zero_frac)
  add_removed(idx, "excess_zero_frequency")
  keep <- keep & !idx
  logmsg("Removed %d SNPs with zero-frequency fraction exceeding max_zero_frac=%.4f.", sum(idx), max_zero_frac)
}


# 7. Weight/depth bounds
if (validated$has_weights && !is.null(weight)) {
  w_mat <- as.matrix(weight[, sample_cols, with = FALSE])
  mean_weight <- rowMeans(w_mat, na.rm = TRUE)
  if (!is.null(flt$min_weight) && flt$min_weight > 0) {
    idx <- keep & (mean_weight < flt$min_weight)
    add_removed(idx, "below_min_weight")
    keep <- keep & !idx
    logmsg("Removed %d SNPs below min_weight=%s.", sum(idx), flt$min_weight)
  }
  if (!is.null(flt$max_weight) && flt$max_weight > 0) {
    idx <- keep & (mean_weight > flt$max_weight)
    add_removed(idx, "above_max_weight")
    keep <- keep & !idx
    logmsg("Removed %d SNPs above max_weight=%s.", sum(idx), flt$max_weight)
  }
}

n_snp_final <- sum(keep)
logmsg("SNPs retained after filtering: %d / %d (%.2f%%)", n_snp_final, n_snp_start, 100 * n_snp_final / n_snp_start)

if (n_snp_final == 0) {
  stop("Filtering error: no SNPs remain after applying configured filters. Relax filtering thresholds.", call. = FALSE)
}

af_filtered <- af[keep, ]
weight_filtered <- if (validated$has_weights) weight[keep, ] else NULL

removed_dt <- if (length(removed_ledger) > 0) rbindlist(removed_ledger) else data.table(CHROM = character(0), POS = numeric(0), reason = character(0))
fwrite(removed_dt, file.path(out_dir, "removed_snps.tsv"), sep = "\t")

filtered <- list(
  af = af_filtered,
  weight = weight_filtered,
  metadata = validated$metadata,
  sample_cols = sample_cols,
  id_col = validated$id_col,
  generation_col = validated$generation_col,
  treatment_col = validated$treatment_col,
  replicate_col = validated$replicate_col,
  has_weights = validated$has_weights
)
saveRDS(filtered, file.path(out_dir, "filtered_data.rds"))

summary_dt <- data.table(
  metric = c("n_snp_start", "n_snp_final", "n_removed"),
  value = c(n_snp_start, n_snp_final, n_snp_start - n_snp_final)
)
fwrite(summary_dt, file.path(out_dir, "filtering_summary.tsv"), sep = "\t")
writeLines(log_lines, file.path(out_dir, "filtering_report.txt"))

logmsg("Filtering stage complete. Output: %s", out_dir)
quit(status = 0)
