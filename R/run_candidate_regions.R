#!/usr/bin/env Rscript
# ==============================================================================
# run_candidate_regions.R
#
# Stage 08: Comparison between SNP-wise and PCA-based results, and candidate

# region integration.
#
# Merges adjacent significant windows (per window-definition AND per
# focal_term, since different focal terms are independent test families, AND
# per PC, since stage 07 Bonferroni-corrects each (window definition x PC x
# focal_term/contrast) family SEPARATELY - see run_multiple_testing.R - so a
# window's significance is a per-PC property, never pooled/min-ed across
# PCs) into candidate regions, and classifies each candidate region by
# cross-referencing it with SNP-wise significant SNPs (for the SAME
# focal_term) falling inside its span:
#   - "snp_cluster": >=2 individually significant SNP-wise hits inside region
#   - "subthreshold_coordinated": 0-1 significant SNP-wise hits, but a
#     significant PCA window (i.e. coordinated sub-threshold response)
#   - "one_dimensional": PC1 dominates variance (PC1 var. prop. high, PC2 low)
#   - "multidimensional": more than one PC contributes non-trivially
#
# If generic treatment-specific temporal slope contrasts are configured (see
# lib_config.R/lib_models.R), the SAME merge/classify logic above is ALSO
# applied, separately, to the contrast-adjusted SNP-wise/PCA-window tables,
# grouping/matching by CONTRAST NAME instead of focal_term - i.e. SNP-wise
# "bacterial_response" hits are only ever compared/merged with PCA-window
# "bacterial_response" hits, never with a different contrast - written to
# candidate_regions_by_contrast.tsv. This block is a no-op (and the file is
# written with zero rows) when model.contrasts is not configured.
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
cat("=== COVARE :: Stage 08 - Candidate region integration ===\n")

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
  fwrite(data.table(), file.path(out_dir, "candidate_regions_by_contrast.tsv"), sep = "\t")
  quit(status = 0)
}

# ------------------------------------------------------------------------------
# Shared merge/classify implementation, parameterized by the test-family
# grouping column (either "focal_term" for the legacy path, or "contrast"
# for the generic treatment-specific temporal slope contrasts - see
# lib_config.R/lib_models.R). Ensures SNP-wise and PCA-window evidence for
# the SAME test family (focal term OR contrast) are always merged/compared
# together, and never mixed across different families. ALSO never mixes
# across different PCs: pc_dt is Bonferroni-corrected per (window
# definition x PC x focal_term/contrast) family in stage 07, so a window's
# p_adj < alpha is a per-PC fact, and merging/region-building is grouped by
# "pc" throughout - each PC produces its own, independent set of regions.
# ------------------------------------------------------------------------------
#' @param pc_variance_dt a table with columns window_id, pc,
#'   variance_proportion, used ONLY for the PC1/PC2 dimensionality
#'   classification (variance structure is a property of the window/PCA
#'   decomposition itself, independent of which focal_term/contrast is
#'   being tested, so this can - and by default does - come from the main
#'   pc_dt argument; for contrast tables, which do not carry
#'   variance_proportion, pass the focal-term-based PC-model table instead).
build_candidate_regions <- function(snp_dt, pc_dt, family_col, alpha, pc_variance_dt = pc_dt) {
  # Bonferroni correction (stage 07) is applied SEPARATELY per (window
  # definition x PC x focal_term/contrast) family - see
  # run_multiple_testing.R - so a window's significance is a per-PC
  # property: PC1's own p_adj < alpha is what makes it a PC1 candidate,
  # regardless of what PC2..PCn's p_adj happen to be. Regions must
  # therefore ALSO be built per PC, never pooled/min-ed across PCs -
  # otherwise a region could be reported as significant purely because of
  # a PC that is not even shown in the corresponding Manhattan figure (see
  # build_manhattan_plot() in run_figures.R, which is always drawn one PC
  # at a time). Hence "pc" is required in pc_dt and is included in every
  # grouping key below.
  if (!"pc" %in% names(pc_dt)) {
    stop("build_candidate_regions() requires a 'pc' column in pc_dt; candidate regions are built per PC, never pooled across PCs.", call. = FALSE)
  }

  has_family_snp <- family_col %in% names(snp_dt)
  has_family_pc <- family_col %in% names(pc_dt)

  sig_snp <- snp_dt[!is.na(p_adj) & p_adj < alpha]

  sig_win <- pc_dt[!is.na(p_adj) & p_adj < alpha]
  if (nrow(sig_win) == 0) return(list(regions = data.table(), sig_snp = sig_snp, sig_win = sig_win))

  collapse_by <- c("window_id", "CHROM", "window_type", "requested_size", "requested_step", "pc")
  if (has_family_pc) collapse_by <- c(collapse_by, family_col)

  sig_win_collapsed <- sig_win[, .(
    best_p_adj = min(p_adj), n_sig_pcs = .N,
    start = start[1], end = end[1], midpoint = midpoint[1]
  ), by = collapse_by]

  order_by <- c("CHROM", "window_type", "requested_size", "requested_step", "pc")
  if (has_family_pc) order_by <- c(order_by, family_col)
  order_by <- c(order_by, "start")
  setorderv(sig_win_collapsed, order_by)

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

  # "pc" is included below so that adjacent-window merging (merge_adjacent)
  # and region aggregation NEVER combine hits from different PCs into one
  # region - each PC gets its own, entirely independent set of candidate
  # regions, exactly mirroring the per-PC Bonferroni families of stage 07
  # and the per-PC Manhattan figures of stage 09.
  group_by_cols <- c("CHROM", "window_type", "requested_size", "requested_step", "pc")
  if (has_family_pc) group_by_cols <- c(group_by_cols, family_col)
  sig_win_collapsed <- sig_win_collapsed[, merge_adjacent(.SD), by = group_by_cols]

  region_group_cols <- c("CHROM", "window_type", "requested_size", "requested_step", "pc", "region_id")
  if (has_family_pc) region_group_cols <- c(region_group_cols, family_col)

  regions <- sig_win_collapsed[, .(
    region_start = min(start), region_end = max(end),
    n_windows = .N, best_p_adj = min(best_p_adj)
  ), by = region_group_cols]

  pc1_var <- pc_variance_dt[pc == "PC1", .(window_id, variance_proportion)]
  pc2_var <- pc_variance_dt[pc == "PC2", .(window_id, variance_proportion)]

  # region_pc restricts the window_id lookup to the SAME PC the region was
  # built from (sig_win_collapsed now spans multiple PCs, since "pc" is no
  # longer part of what gets pooled away - see the note above), so the
  # dimensionality classification of a PC1 region is never contaminated by
  # a spatially-overlapping PC2/PC3 region's windows.
  classify_region <- function(chrom, s, e, region_pc, fam = NA_character_) {
    if (has_family_snp && !is.na(fam)) {
      n_snp_hits <- nrow(sig_snp[CHROM == chrom & POS >= s & POS <= e & get(family_col) == fam])
    } else {
      n_snp_hits <- nrow(sig_snp[CHROM == chrom & POS >= s & POS <= e])
    }

    wids_dt <- sig_win_collapsed[CHROM == chrom & start <= e & end >= s & pc == region_pc]
    if (has_family_pc && !is.na(fam)) wids_dt <- wids_dt[get(family_col) == fam]
    wids <- wids_dt$window_id
    pc1v <- mean(pc1_var[window_id %in% wids]$variance_proportion, na.rm = TRUE)
    pc2v <- mean(pc2_var[window_id %in% wids]$variance_proportion, na.rm = TRUE)

    dim_class <- if (is.na(pc1v)) "unknown" else if (is.na(pc2v) || (pc1v > 0 && pc2v / pc1v < 0.5)) "one_dimensional" else "multidimensional"

    snp_class <- if (n_snp_hits >= 2) "snp_cluster" else "subthreshold_coordinated"

    data.table(n_snp_hits = n_snp_hits, pc1_var_mean = pc1v, pc2_var_mean = pc2v,
               snp_overlap_class = snp_class, dimensionality_class = dim_class)
  }

  class_list <- lapply(seq_len(nrow(regions)), function(i) {
    fam <- if (has_family_pc) regions[[family_col]][i] else NA_character_
    classify_region(regions$CHROM[i], regions$region_start[i], regions$region_end[i], regions$pc[i], fam)
  })
  class_dt <- rbindlist(class_list)

  regions_full <- cbind(regions, class_dt)
  setorderv(regions_full, c("CHROM", "pc", "region_start"))
  list(regions = regions_full, sig_snp = sig_snp, sig_win = sig_win)
}

# ------------------------------------------------------------------------------
# Legacy focal_term-based candidate regions (unchanged behaviour)
# ------------------------------------------------------------------------------
sig_snp_ft <- snp_dt[!is.na(p_adj) & p_adj < alpha]
cat(sprintf("Significant SNP-wise hits: %d / %d\n", nrow(sig_snp_ft), nrow(snp_dt)))

sig_win_ft <- pc_dt[!is.na(p_adj) & p_adj < alpha]
cat(sprintf("Significant window x PC hits: %d / %d\n", nrow(sig_win_ft), nrow(pc_dt)))

if (nrow(sig_win_ft) == 0) {
  cat("No significant windows at the specified threshold; writing empty candidate-region table.\n")
  fwrite(data.table(), file.path(out_dir, "candidate_regions.tsv"), sep = "\t")
} else {
  built <- build_candidate_regions(snp_dt, pc_dt, "focal_term", alpha)
  regions_full <- built$regions
  fwrite(regions_full, file.path(out_dir, "candidate_regions.tsv"), sep = "\t")
  cat(sprintf("Candidate regions identified: %d\n", nrow(regions_full)))
  cat("Classification summary:\n")
  print(table(regions_full$snp_overlap_class, regions_full$dimensionality_class))
}

# ------------------------------------------------------------------------------
# Generic treatment-specific temporal slope contrast candidate regions (see
# lib_config.R/lib_models.R). Uses the SAME shared build_candidate_regions()
# implementation above, grouping/matching by CONTRAST NAME instead of
# focal_term, so SNP-wise and PCA-window evidence is only ever compared for
# the SAME biological contrast (e.g. SNP "bacterial_response" vs PCA
# "bacterial_response"). No-op (zero-row output) if model.contrasts is not
# configured or the contrast-adjusted result files are absent/empty.
# ------------------------------------------------------------------------------
snp_contrasts_path <- file.path(mt_dir, "snpwise_contrasts_adjusted.tsv")
pc_contrasts_path <- file.path(mt_dir, "pc_contrasts_adjusted.tsv")

if (file.exists(snp_contrasts_path) && file.exists(pc_contrasts_path)) {
  snp_ct <- fread(snp_contrasts_path)
  pc_ct <- fread(pc_contrasts_path)

  if (nrow(snp_ct) == 0 || nrow(pc_ct) == 0) {
    cat("NOTE: no model.contrasts configured (or empty contrast tables); candidate_regions_by_contrast.tsv written with zero rows.\n")
    fwrite(data.table(), file.path(out_dir, "candidate_regions_by_contrast.tsv"), sep = "\t")
  } else {
    sig_snp_ct <- snp_ct[!is.na(p_adj) & p_adj < alpha]
    sig_win_ct <- pc_ct[!is.na(p_adj) & p_adj < alpha]
    cat(sprintf("Significant SNP-wise contrast hits: %d / %d\n", nrow(sig_snp_ct), nrow(snp_ct)))
    cat(sprintf("Significant window x PC contrast hits: %d / %d\n", nrow(sig_win_ct), nrow(pc_ct)))

    if (nrow(sig_win_ct) == 0) {
      cat("No significant contrast windows at the specified threshold; writing empty candidate-region-by-contrast table.\n")
      fwrite(data.table(), file.path(out_dir, "candidate_regions_by_contrast.tsv"), sep = "\t")
    } else {
      built_ct <- build_candidate_regions(snp_ct, pc_ct, "contrast", alpha, pc_variance_dt = pc_dt)
      regions_ct <- built_ct$regions
      fwrite(regions_ct, file.path(out_dir, "candidate_regions_by_contrast.tsv"), sep = "\t")
      cat(sprintf("Candidate regions (by contrast) identified: %d\n", nrow(regions_ct)))
      cat("Classification summary (by contrast):\n")
      print(table(regions_ct$snp_overlap_class, regions_ct$dimensionality_class))
    }
  }
} else {
  cat("NOTE: contrast-adjusted result files not found; skipping candidate_regions_by_contrast.tsv.\n")
  fwrite(data.table(), file.path(out_dir, "candidate_regions_by_contrast.tsv"), sep = "\t")
}

cat("Stage 08 complete. Output:", out_dir, "\n")
quit(status = 0)

