#!/usr/bin/env Rscript
# ==============================================================================
# run_candidate_regions.R
#
# Stage 08: Comparison between SNP-wise and PCA-based results, and candidate

# region integration.
#
# Merges adjacent significant windows (per window-definition AND per
# focal_term, since different focal terms are independent test families) into
# candidate regions, and classifies each candidate region by cross-referencing
# it with SNP-wise significant SNPs (for the SAME focal_term) falling inside
# its span:
#   - "snp_cluster": >=2 individually significant SNP-wise hits inside region
#   - "subthreshold_coordinated": 0-1 significant SNP-wise hits, but a
#     significant PCA window (i.e. coordinated sub-threshold response)
#   - "one_dimensional": PC1 dominates variance (PC1 var. prop. high, PC2 low)
#   - "multidimensional": more than one PC contributes non-trivially
#
# Usage:
#   Rscript run_candidate_regions.R --config <config.yaml>
# ==============================================================================

suppressWarnings(suppressMessages({
  library(optparse)
  library(data.table)
}))

script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE))))
source(file.path(script_dir, "lib_config.R"))

option_list <- list(
  make_option("--config", type = "character", help = "Path to pipeline_config.yaml"),
  make_option("--alpha", type = "double", default = 0.05, help = "Significance threshold on adjusted p-value [default 0.05]")
)
opt <- parse_args(OptionParser(option_list = option_list))
if (is.null(opt$config)) stop("Usage error: --config is required.", call. = FALSE)

cfg <- load_pipeline_config(opt$config)
mt_dir <- file.path(cfg$paths$output_dir, "06_multiple_testing")
out_dir <- file.path(cfg$paths$output_dir, "07_candidate_regions")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

alpha <- opt$alpha
cat("=== HaplotypePCA :: Stage 08 - Candidate region integration ===\n")

cat(sprintf("Significance threshold (adjusted p): %.4f\n", alpha))

snp_path <- file.path(mt_dir, "snpwise_results_adjusted.tsv")
pc_path <- file.path(mt_dir, "pc_model_results_adjusted.tsv")

if (!file.exists(snp_path) || !file.exists(pc_path)) {
  stop("Input error: adjusted results not found. Run stage 07 (multiple testing) first.", call. = FALSE)
}


snp_dt <- fread(snp_path)
pc_dt <- fread(pc_path)

if (nrow(pc_dt) == 0) {
  cat("NOTE: no PC-model results available; writing empty candidate-region output.\n")
  fwrite(data.table(), file.path(out_dir, "candidate_regions.tsv"), sep = "\t")
  quit(status = 0)
}

has_focal_snp <- "focal_term" %in% names(snp_dt)
has_focal_pc <- "focal_term" %in% names(pc_dt)

sig_snp <- snp_dt[!is.na(p_adj) & p_adj < alpha]
cat(sprintf("Significant SNP-wise hits: %d / %d\n", nrow(sig_snp), nrow(snp_dt)))

# ------------------------------------------------------------------------------
# Merge adjacent significant windows per window-definition (and per
# focal_term, if present) into regions
# ------------------------------------------------------------------------------
sig_win <- pc_dt[!is.na(p_adj) & p_adj < alpha]
cat(sprintf("Significant window x PC hits: %d / %d\n", nrow(sig_win), nrow(pc_dt)))

if (nrow(sig_win) == 0) {
  cat("No significant windows at the specified threshold; writing empty candidate-region table.\n")
  fwrite(data.table(), file.path(out_dir, "candidate_regions.tsv"), sep = "\t")
  quit(status = 0)
}

# collapse to one row per significant window (x focal_term, if present); take
# best/minimum p_adj across PCs within that window x focal_term
collapse_by <- c("window_id", "CHROM", "window_type", "requested_size", "requested_step")
if (has_focal_pc) collapse_by <- c(collapse_by, "focal_term")

sig_win_collapsed <- sig_win[, .(
  best_p_adj = min(p_adj), n_sig_pcs = .N,
  start = start[1], end = end[1], midpoint = midpoint[1]
), by = collapse_by]

order_by <- c("CHROM", "window_type", "requested_size", "requested_step")
if (has_focal_pc) order_by <- c(order_by, "focal_term")
order_by <- c(order_by, "start")
setorderv(sig_win_collapsed, order_by)

# Merge windows whose spans overlap or are directly adjacent within the same
# chromosome, window-definition, & focal_term into contiguous candidate regions.
merge_adjacent <- function(dt) {
  setorder(dt, start)
  region_id <- integer(nrow(dt))
  cur <- 1L
  region_id[1] <- cur
  cur_end <- dt$end[1]
  for (i in seq_len(nrow(dt))[-1]) {
    if (dt$start[i] <= cur_end) {
      region_id[i] <- cur
      cur_end <- max(cur_end, dt$end[i])
    } else {
      cur <- cur + 1L
      region_id[i] <- cur
      cur_end <- dt$end[i]
    }
  }
  dt$region_id <- region_id
  dt
}

group_by_cols <- c("CHROM", "window_type", "requested_size", "requested_step")
if (has_focal_pc) group_by_cols <- c(group_by_cols, "focal_term")
sig_win_collapsed <- sig_win_collapsed[, merge_adjacent(.SD), by = group_by_cols]

region_group_cols <- c("CHROM", "window_type", "requested_size", "requested_step", "region_id")
if (has_focal_pc) region_group_cols <- c(region_group_cols, "focal_term")

regions <- sig_win_collapsed[, .(
  region_start = min(start), region_end = max(end),
  n_windows = .N, best_p_adj = min(best_p_adj)
), by = region_group_cols]

# ------------------------------------------------------------------------------
# Classify each region using SNP-wise overlap (same focal_term) and PC1/PC2
# variance structure
# ------------------------------------------------------------------------------
pc1_var <- pc_dt[pc == "PC1", .(window_id, variance_proportion)]
pc2_var <- pc_dt[pc == "PC2", .(window_id, variance_proportion)]

classify_region <- function(chrom, s, e, ft = NA_character_) {
  if (has_focal_snp && !is.na(ft)) {
    n_snp_hits <- nrow(sig_snp[CHROM == chrom & POS >= s & POS <= e & focal_term == ft])
  } else {
    n_snp_hits <- nrow(sig_snp[CHROM == chrom & POS >= s & POS <= e])
  }

  if (has_focal_pc && !is.na(ft)) {
    wids <- sig_win_collapsed[CHROM == chrom & start <= e & end >= s & focal_term == ft]$window_id
  } else {
    wids <- sig_win_collapsed[CHROM == chrom & start <= e & end >= s]$window_id
  }
  pc1v <- mean(pc1_var[window_id %in% wids]$variance_proportion, na.rm = TRUE)
  pc2v <- mean(pc2_var[window_id %in% wids]$variance_proportion, na.rm = TRUE)

  dim_class <- if (is.na(pc1v)) "unknown" else if (is.na(pc2v) || (pc1v > 0 && pc2v / pc1v < 0.5)) "one_dimensional" else "multidimensional"

  snp_class <- if (n_snp_hits >= 2) "snp_cluster" else "subthreshold_coordinated"

  data.table(n_snp_hits = n_snp_hits, pc1_var_mean = pc1v, pc2_var_mean = pc2v,
             snp_overlap_class = snp_class, dimensionality_class = dim_class)
}

class_list <- lapply(seq_len(nrow(regions)), function(i) {
  ft <- if (has_focal_pc) regions$focal_term[i] else NA_character_
  classify_region(regions$CHROM[i], regions$region_start[i], regions$region_end[i], ft)
})
class_dt <- rbindlist(class_list)

regions_full <- cbind(regions, class_dt)
order_final <- c("CHROM", "region_start")
setorderv(regions_full, order_final)

fwrite(regions_full, file.path(out_dir, "candidate_regions.tsv"), sep = "\t")

cat(sprintf("Candidate regions identified: %d\n", nrow(regions_full)))
cat("Classification summary:\n")
print(table(regions_full$snp_overlap_class, regions_full$dimensionality_class))

cat("Stage 08 complete. Output:", out_dir, "\n")
quit(status = 0)

