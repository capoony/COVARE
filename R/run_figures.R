#!/usr/bin/env Rscript
# ==============================================================================
# run_figures.R
#
# Stage 09: Publication-ready figures.

#
# Generates: SNP-wise Manhattan plot(s); PCA-window Manhattan plot(s) (one
# SEPARATE plot per PC - PC1, PC2, PC3, ... - PCs are never mixed/combined
# within a single Manhattan plot); genomic tracks of effective
# dimensionality (D_eff), PC1/PC2 variance explained, and leading
# eigenvalues; scree plots for a sample of windows; PC-score trajectory
# plots across generations and treatments (top 12 windows PER PC, one
# figure per PC, with each facet panel labeled by window genomic position);
# heatmap of allele-frequency trajectories for the top candidate region;
# bootstrap stability plot; overlap between SNP-wise and PCA-based candidate
# regions.
#
# All Manhattan-style and genomic-track figures use a classic Manhattan-plot
# layout: chromosomes concatenated along a single cumulative x-axis, with
# alternating grey background shading per chromosome and chromosome labels
# centered on the x-axis (i.e. each chromosome occupies its own clearly
# separated section of the plot).
#
# Because model.focal_term may list MULTIPLE focal terms (e.g. Generation,
# Treatment, Generation:Treatment) and multiple window definitions
# (window_type x requested_size x requested_step) may be configured, ALL
# p-value-based figures (SNP-wise Manhattan, PCA-window Manhattan) are
# produced ONCE PER FOCAL TERM, and ALL PCA-window-based figures (Manhattan
# and genomic tracks) are produced ONCE PER WINDOW DEFINITION (and, for
# Manhattan plots, ONCE PER PC), as separate output files.
#
# Uses consistent chromosome ordering (from plotting.chrom_order_file if
# given, else natural sort of observed chromosome names) and coordinate
# scales across all genomic-track figures.
#
# MULTIPLE-TESTING CONVENTION
# ---------------------------
# Every Manhattan-style figure plots the RAW p-value p_value on its natural
# -log10(p) scale (NOT p_adj directly - see the detailed note above
# build_manhattan_plot() for why), but multiple testing is still fully
# reflected: the dashed threshold line is drawn at the Bonferroni-adjusted
# alpha (-log10(alpha_sig / family_n)), and the highlighted SNPs/windows are
# exactly the rows with p_adj < alpha_sig in the stage 07 output
# (06_multiple_testing/*_adjusted.tsv, corrected with
# multiple_testing.method from the config within the proper test family -
# per focal term, or per window definition x PC x contrast) - i.e. exactly
# the candidate windows reported in 07_candidate_regions/ (stage 08, which
# builds candidate regions SEPARATELY per PC, never pooling p_adj across
# PCs), so any mismatch between figures and tables is impossible by
# construction. Note that figures show only the chromosomes listed in
# plotting.chroms and only the first pca.pc_selection.n_pcs PC axes, so a
# figure is always a subset (never a superset) of the genome-wide
# significant set for that PC; each panel's subtitle states how many of the
# family's tests are actually shown.
#
# OUTPUT LAYOUT
# -------------
# Figures are written into numbered SUB-DIRECTORIES of 08_figures/ rather than
# into 08_figures/ itself, because a full run otherwise produces several
# thousand files (one per PC x window definition x focal term/contrast):
#
#   08_figures/01_snpwise_manhattan/             manhattan_snpwise_<focal_term>
#   08_figures/02_snpwise_manhattan_contrasts/   manhattan_snpwise_contrast_<contrast>
#   08_figures/03_pca_manhattan/<wdef>/          manhattan_pca_windows_<PC>_<focal_term>
#   08_figures/04_pca_manhattan_contrasts/<wdef>/manhattan_pca_windows_contrast_<PC>_<contrast>
#   08_figures/05_genome_tracks/<wdef>/          track_effective_dimensionality_*,
#                                                track_<pc>_variance_*,
#                                                track_leading_eigenvalue_*
#   08_figures/06_compound_manhattan/            compound_manhattan_pc1_<focal_term>_<wdef>
#   08_figures/07_scree/                         scree_plots_sample
#   08_figures/08_pc_trajectories/<wdef>/        pc_score_trajectory_top_windows_<PC>_<focal_term>
#   08_figures/09_pc_trajectories_contrasts/<wdef>/pc_score_trajectory_top_windows_contrast_<PC>_<contrast>
#   08_figures/10_snp_trajectories/<wdef>/       snp_af_trajectory_top_window_<PC>_<focal_term>
#   08_figures/11_snp_trajectories_contrasts/<wdef>/snp_af_trajectory_top_window_contrast_<PC>_<contrast>
#   08_figures/12_candidate_regions/             heatmap_top_candidate_region,
#                                                overlap_snpwise_vs_pca
#
# where <wdef> is the sanitized window definition (e.g.
# physical_sz50000_st10000). The window definition also remains part of the
# file name, so figures stay unambiguous when copied elsewhere. See the
# FIG_DIRS / wdef_subdir() definitions below.
#
# PC-AXIS LIMIT
# -------------
# All per-PC figures (PCA-window Manhattan plots, PC-score trajectory plots,
# and their SNP-level companion plots, for focal terms AND contrasts) are
# limited to the first pca.pc_selection.n_pcs PC axes (numeric order:
# PC1, PC2, ..., PC10, ...); set n_pcs: 0 in the config to plot every PC
# present in the results. Model fitting and every machine-readable result
# table still cover ALL PCs retained by pca.pc_selection.
#
# Usage:
#   Rscript run_figures.R --config <config.yaml>
# ==============================================================================

suppressWarnings(suppressMessages({
  library(optparse)
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(scales)
}))

# NOTE: On high-core-count machines, data.table's internal OpenMP-parallel
# operations (e.g. large fread()/merge()/melt() calls on the multi-hundred-MB
# SNP-wise and PCA-window result tables produced by this pipeline) have been
# observed to trigger a "realloc(): invalid pointer" segfault. This is a
# known class of data.table/OpenMP memory-corruption issue on machines with
# very large numbers of cores. Restricting data.table to a small, fixed
# number of threads avoids the crash while keeping fread() reasonably fast.
suppressWarnings(setDTthreads(threads = min(4L, max(1L, data.table::getDTthreads(verbose = FALSE)))))

script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE))))
source(file.path(script_dir, "lib_config.R"))
source(file.path(script_dir, "lib_io.R"))


option_list <- list(
  make_option("--config", type = "character", help = "Path to pipeline_config.yaml")
)
opt <- parse_args(OptionParser(option_list = option_list))
if (is.null(opt$config)) stop("Usage error: --config is required.", call. = FALSE)

cfg <- load_pipeline_config(opt$config)
out_dir <- file.path(cfg$paths$output_dir, "08_figures")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

formats <- unlist(cfg$plotting$formats)
if (length(formats) == 0) formats <- c("pdf", "png")

# ------------------------------------------------------------------------------
# Figure SUBDIRECTORY layout.
#
# A full-dataset run produces one figure per PC x window definition x focal
# term/contrast for several figure families, which easily adds up to several
# thousand files. They are therefore NOT written into the top-level
# 08_figures/ directory but distributed across the numbered sub-directories
# below (numbered so that a simple directory listing follows the pipeline's
# logical order: SNP-wise -> PCA-window -> tracks -> summaries -> trajectories
# -> candidate regions).
#
# Figure families that are additionally crossed with window definition (and
# which therefore have the highest file counts) are nested ONE level deeper,
# into a per-window-definition sub-directory
# (e.g. 03_pca_manhattan/physical_sz50000_st10000/), so that no single
# directory grows into the thousands. The window definition is ALSO still
# part of the file name (as before), so figures remain unambiguous when
# copied out of their sub-directory.
# ------------------------------------------------------------------------------
FIG_DIRS <- list(
  snp_manhattan             = "01_snpwise_manhattan",
  snp_manhattan_contrast    = "02_snpwise_manhattan_contrasts",
  pca_manhattan             = "03_pca_manhattan",
  pca_manhattan_contrast    = "04_pca_manhattan_contrasts",
  genome_tracks             = "05_genome_tracks",
  compound_manhattan        = "06_compound_manhattan",
  scree                     = "07_scree",
  pc_trajectories           = "08_pc_trajectories",
  pc_trajectories_contrast  = "09_pc_trajectories_contrasts",
  snp_trajectories          = "10_snp_trajectories",
  snp_trajectories_contrast = "11_snp_trajectories_contrasts",
  candidate_regions         = "12_candidate_regions"
)

# Pre-create every sub-directory so that even a run producing no figure at
# all leaves the documented layout in place (and so that parallel/looped
# ggsave() calls never race on dir.create()).
for (sd in FIG_DIRS) dir.create(file.path(out_dir, sd), recursive = TRUE, showWarnings = FALSE)

# Sub-directory for one window definition, e.g.
# "03_pca_manhattan/physical_sz50000_st10000"; falls back to the parent
# FIG_DIRS entry when no window definition applies (NA/empty label).
wdef_subdir <- function(base, label) {
  if (is.null(label) || length(label) == 0 || is.na(label) || !nzchar(label)) return(base)
  file.path(base, sanitize(as.character(label)))
}

#' Save one figure into 08_figures/<subdir>/ in every configured format.
#'
#' @param p ggplot object to save
#' @param name file name WITHOUT extension (may itself contain a
#'   sanitized window-definition/PC/focal-term/contrast suffix)
#' @param subdir sub-directory of 08_figures/ to write into; may be a
#'   nested relative path (e.g. file.path(FIG_DIRS$pca_manhattan, wdef))
#'   and may be "" for the top-level directory
#' @param width,height figure size in inches (before `scale`)
#' @param dpi resolution for raster formats
#' @param scale global size multiplier applied to width/height
#' @return invisibly, the figure path RELATIVE to 08_figures/ (without
#'   extension), so callers can log exactly where a figure was written.
save_plot <- function(p, name, width = 18, height = 6,dpi=300,scale = 0.5, subdir = "") {
  target_dir <- out_dir
  if (!is.null(subdir) && nzchar(subdir)) {
    target_dir <- file.path(out_dir, subdir)
    dir.create(target_dir, recursive = TRUE, showWarnings = FALSE)
  }
  for (fmt in formats) {
    # bg = "transparent" makes the outer device background (and, for PDF,
    # the page background) transparent. Combined with the transparent
    # plot.background/panel.background/legend.background theme elements
    # set for every plot in this script (see theme_set() below and the
    # per-plot theme() calls), this yields fully transparent figures with
    # no opaque white panel/plot backdrop, for every output format.
    ggsave(file.path(target_dir, paste0(name, ".", fmt)), plot = p, width = width*scale, height = height*scale,dpi=dpi, limitsize = FALSE, bg = "transparent")
  }
  invisible(if (nzchar(subdir)) file.path(subdir, name) else name)
}

sanitize <- function(x) gsub("[^A-Za-z0-9]+", "_", x)

title_case <- function(x) {
  paste0(toupper(substring(x, 1, 1)), substring(x, 2))
}

# ------------------------------------------------------------------------------
# Maximum number of PC axes to ILLUSTRATE.
#
# The number of PCs retained per window is chosen by pca.pc_selection in the
# config (strategy + n_pcs/cum_var_threshold). Under the "cumulative_variance"
# strategy the retained set can span a large part of the spectrum (e.g. 25
# PCs), and every retained PC is modelled (stage 05/06) and would otherwise
# also be plotted. pca.pc_selection.n_pcs is used here as a hard UPPER LIMIT on
# how many PC axes are plotted (per-PC Manhattan plots, per-PC PC-score
# trajectory plots, per-PC SNP-level allele-frequency trajectory plots),
# evaluated in NUMERIC PC order (PC1, PC2, ..., PC10, ...) rather than
# lexicographic order, and applied per window definition.
#
#   n_pcs: 2   -> only PC1/PC2 figures are drawn (fewest files)
#   n_pcs: 5   -> PC1 ... PC5
#   n_pcs: 0   -> no limit: every PC present in the results is plotted
#
# Model fitting and all machine-readable result tables are UNAFFECTED: they
# still cover every PC selected by pca.pc_selection.
# ------------------------------------------------------------------------------
pc_number <- function(pc) suppressWarnings(as.integer(sub("^[^0-9]*", "", as.character(pc))))
max_pcs_plotted <- suppressWarnings(as.integer(cfg$pca$pc_selection$n_pcs %||% 2))
if (is.na(max_pcs_plotted) || max_pcs_plotted < 0L) max_pcs_plotted <- NA_integer_

#' Order PC labels numerically (PC1, PC2, ..., PC10) and keep at most
#' max_pcs_plotted of them (all of them when the limit is 0/NA).
order_and_limit_pcs <- function(pcs) {
  pcs <- as.character(pcs)
  pcs <- pcs[order(pc_number(pcs), pcs)]
  if (is.na(max_pcs_plotted) || max_pcs_plotted == 0L || max_pcs_plotted >= length(pcs)) {
    return(pcs)
  }
  pcs[seq_len(max_pcs_plotted)]
}

#' Fall back to the "raw" (pre-reliability-NA-out) estimate/std_error/
#' statistic/p_value for PLOTTING PURPOSES ONLY, wherever the primary
#' p_value is NA because the underlying model fit did not converge and/or
#' was singular (see lib_models.R fit_one_model()). The raw_* columns
#' preserve the as-fitted Wald/LRT statistics for every model fit
#' (including unreliable ones) precisely so that Manhattan/genomic-track/
#' trajectory figures can show every tested SNP/window without NA-driven
#' gaps, at the user's request.
#'
#' IMPORTANT: this fallback is applied ONLY in this figures script, to a
#' COPY of the data used for plotting. It never touches the underlying
#' result tables (snpwise_results*.tsv, pc_model_results*.tsv) or the
#' multiple-testing-corrected p_adj columns, which continue to treat
#' non-converged/singular fits as missing (NA), exactly as before, for
#' multiple-testing correction and candidate-region calling.
#'
#' A `plotted_unreliable` logical column is added marking which rows were
#' filled in from raw_* (i.e. did not converge / singular fit), so callers
#' may optionally use it to visually flag such points if desired.
#' @param dt data.table (modified by reference and also returned)
#' @return dt, with p_value/statistic/estimate/std_error back-filled from
#'   raw_* where the primary column was NA and a raw_* value is available.
fill_raw_pvalue_fallback <- function(dt) {
  dt <- copy(dt)
  
  # Back-fill NA p_value/statistic/estimate/std_error from raw_* columns
  # for models that converged but may be singular. This includes all
  # p-values if they converged, even if singular.
  has_raw_cols <- all(c("raw_p_value", "raw_statistic", "raw_estimate", "raw_std_error") %in% names(dt))
  
  # Mark which rows will be filled in from raw_* BEFORE doing the back-fill
  dt[, plotted_unreliable := FALSE]
  
  if (has_raw_cols) {
    # Identify rows with NA p_value but available raw_p_value (these will be back-filled)
    na_idx <- which(is.na(dt$p_value) & !is.na(dt$raw_p_value))
    if (length(na_idx) > 0) {
      dt$plotted_unreliable[na_idx] <- TRUE
      dt$p_value[na_idx] <- dt$raw_p_value[na_idx]
      if ("statistic" %in% names(dt)) {
        dt$statistic[na_idx] <- dt$raw_statistic[na_idx]
      }
      if ("estimate" %in% names(dt)) {
        dt$estimate[na_idx] <- dt$raw_estimate[na_idx]
      }
      if ("std_error" %in% names(dt)) {
        dt$std_error[na_idx] <- dt$raw_std_error[na_idx]
      }
    }
  }
  
  dt
}


#' Determine which chromosomes/contigs to plot, and in what order.
#'
#' Priority:
#'   1. plotting$chroms (explicit list in the config, e.g. c("X","2L","2R",
#'      "3L","3R")) - if given, ONLY these chromosomes are plotted, in
#'      exactly this order; anything else observed in the data (e.g. small
#'      unplaced scaffolds) is dropped.
#'   2. plotting$chrom_order_file (one chromosome name per line) - if given,
#'      defines the plot order for chromosomes also present in the data;
#'      this does NOT restrict to a subset (any additional observed
#'      chromosomes not listed in the file are appended, naturally sorted),
#'      preserving prior behaviour for users who rely on this option purely
#'      for ordering rather than filtering.
#'   3. Otherwise: all observed chromosomes, natural sort order.
get_chrom_order <- function(chroms) {
  restrict_to <- character(0)

  if (!is.null(cfg$plotting$chroms) && length(cfg$plotting$chroms) > 0) {
    restrict_to <- cfg$plotting$chroms
  }

  if (length(restrict_to) > 0) {
    ord <- restrict_to[restrict_to %in% chroms]
    if (length(ord) == 0) {
      warning("plotting$chroms is set but none of the requested chromosomes (",
        paste(restrict_to, collapse = ", "), ") were found in the data; falling back to all observed chromosomes.",
        call. = FALSE
      )
    } else {
      return(ord)
    }
  }

  if (!is.null(cfg$plotting$chrom_order_file) && cfg$plotting$chrom_order_file != "" && file.exists(cfg$plotting$chrom_order_file)) {
    ord <- readLines(cfg$plotting$chrom_order_file)
    ord <- ord[ord %in% chroms]
    missing <- setdiff(chroms, ord)
    c(ord, sort(missing))
  } else {
    sort(chroms)
  }
}


#' Determine the FOCAL chromosomal arms used to select which windows the
#' trajectory plots are shown for.
#'
#' The top-ranked windows driving the PC-score and SNP-level trajectory
#' figures (sections 7 / 7b) are ranked genome-wide by p-value, so with a
#' fragmented reference assembly the top 12 windows of a window
#' definition x PC combination can easily be dominated by small unplaced
#' scaffolds/contigs. Those windows are usually not biologically
#' interpretable (short, often repeat- or assembly-artefact-driven), and
#' mixing them into the trajectory figures makes the panels incomparable
#' with the Manhattan/track figures, which already display only the
#' focal arms. The candidate windows are therefore restricted to the
#' focal arms BEFORE the top-N ranking, so the trajectory panels always
#' show the top windows OF THE FOCAL ARMS.
#'
#' Priority (mirrors get_chrom_order() above):
#'   1. plotting$trajectory_chroms (explicit override, e.g. a single arm
#'      of interest for a focused figure);
#'   2. plotting$chroms (the same focal-arm whitelist used by all
#'      Manhattan/track figures - the default, so trajectories and
#'      Manhattan plots always agree);
#'   3. plotting$chrom_order_file (one chromosome name per line);
#'   4. otherwise NULL = no restriction (all observed chromosomes),
#'      preserving the previous behaviour for small/contiguous genomes.
#'
#' @param chroms observed chromosome names (any type)
#' @return character vector of chromosomes to keep, or NULL for "no
#'   restriction"
get_focal_arm_chroms <- function(chroms) {
  chroms <- unique(as.character(chroms))
  restrict_to <- character(0)

  if (!is.null(cfg$plotting$trajectory_chroms) && length(cfg$plotting$trajectory_chroms) > 0) {
    restrict_to <- as.character(unlist(cfg$plotting$trajectory_chroms))
  } else if (!is.null(cfg$plotting$chroms) && length(cfg$plotting$chroms) > 0) {
    restrict_to <- as.character(cfg$plotting$chroms)
  }

  if (length(restrict_to) == 0 &&
      !is.null(cfg$plotting$chrom_order_file) && cfg$plotting$chrom_order_file != "" &&
      file.exists(cfg$plotting$chrom_order_file)) {
    restrict_to <- readLines(cfg$plotting$chrom_order_file)
  }

  restrict_to <- restrict_to[!is.na(restrict_to) & nzchar(restrict_to)]
  if (length(restrict_to) == 0) return(NULL)

  keep <- restrict_to[restrict_to %in% chroms]
  if (length(keep) == 0) {
    warning("Focal-arm restriction is configured but none of the requested ",
      "chromosomes (", paste(restrict_to, collapse = ", "), ") were found in ",
      "the trajectory results; using all observed chromosomes instead.",
      call. = FALSE
    )
    return(NULL)
  }
  unique(keep)
}


#' Restrict a per-window result table to the focal chromosomal arms (see
#' get_focal_arm_chroms()), logging how much was dropped. No-op (returns
#' the input unchanged) when no focal arms are configured, or when the
#' table has no CHROM column.
restrict_to_focal_arms <- function(dt, what = "trajectory") {
  if (!"CHROM" %in% names(dt)) return(dt)
  focal <- get_focal_arm_chroms(dt$CHROM)
  if (is.null(focal)) return(dt)

  n_before <- nrow(dt)
  out <- dt[as.character(CHROM) %in% focal]
  n_dropped <- n_before - nrow(out)

  cat(sprintf(
    "NOTE: %s figures restricted to focal chromosome arm(s) [%s]: %d of %d candidate window rows retained (%d on other chromosomes/scaffolds excluded).\n",
    what, paste(focal, collapse = ", "), nrow(out), n_before, n_dropped
  ))
  out
}


cat("=== COVARE :: Stage 09 - Figures ===\n")


# All plots use a transparent plot/panel/legend background (in addition to
# ggsave(..., bg = "transparent") in save_plot() above), so that every
# figure produced by this script - including those that do not explicitly
# re-set theme_bw() further down (e.g. scree plots, PC-score trajectories,
# the candidate-region heatmap, the SNP-wise/PCA-based overlap plot) - has
# a fully transparent background rather than an opaque white one.
theme_set(
  theme_bw(base_size = 11) +
    theme(
      plot.background = element_rect(fill = "transparent", colour = NA),
      panel.background = element_rect(fill = "transparent", colour = NA),
      legend.background = element_rect(fill = "transparent", colour = NA),
      legend.box.background = element_rect(fill = "transparent", colour = NA)
    )
)
alpha_sig <- 0.05

# ------------------------------------------------------------------------------
# Full-chromosome-length x-axis extents.
#
# build_manhattan_plot()/build_genome_track() facet by chromosome using
# facet_grid(scales = "free_x", space = "free_x"), so - unless told
# otherwise - each chromosome panel's x-axis range is auto-scaled to the
# MIN/MAX genomic position among the rows actually being PLOTTED (i.e.
# SNPs/windows with a non-NA p-value/statistic after model-fitting and
# filtering), NOT the true full length of the chromosome. Whenever the
# plotted SNPs/windows are systematically missing near a chromosome's true
# start/end (e.g. no reliable model fits close to a chromosome tip, or a
# window definition that simply produces no window there), this silently
# truncates the visible x-axis to something shorter than the real
# chromosome, which is misleading.
#
# To fix this, the TRUE per-chromosome min/max coordinate is read directly
# from the allele-frequency matrix (paths.af_matrix - the authoritative
# source of genomic coordinates for the whole pipeline, read once here,
# selecting only the chromosome/position columns for speed) and used to
# anchor every chromosome facet's x-axis to the full observed chromosome
# extent, via an invisible geom_blank() layer (see build_manhattan_plot()/
# build_genome_track() below).
# ------------------------------------------------------------------------------

#' Read the true per-chromosome min/max genomic position directly from the
#' allele-frequency matrix (only the chromosome + position columns are
#' read, for speed, even for very large AF matrices).
#' @return data.table(CHROM, chr_min, chr_max), or NULL if the AF matrix is
#'   unavailable or its chromosome/position columns cannot be identified.
get_af_chrom_extents <- function(path, delimiter = "auto") {
  if (is.null(path) || is.na(path) || path == "" || !file.exists(path)) {
    return(NULL)
  }
  sep <- tryCatch(detect_delimiter(path, delimiter), error = function(e) NULL)
  if (is.null(sep)) {
    return(NULL)
  }

  hdr <- tryCatch(names(fread(path, sep = sep, header = TRUE, nrows = 0)), error = function(e) NULL)
  if (is.null(hdr)) {
    return(NULL)
  }
  low <- tolower(hdr)
  chrom_candidates <- c("chrom", "chromosome", "chr", "scaffold", "contig")
  pos_candidates <- c("pos", "position", "bp")
  chrom_col <- hdr[match(TRUE, low %in% chrom_candidates)]
  pos_col <- hdr[match(TRUE, low %in% pos_candidates)]
  if (length(chrom_col) == 0 || is.na(chrom_col) || length(pos_col) == 0 || is.na(pos_col)) {
    return(NULL)
  }

  dt <- tryCatch(fread(path, sep = sep, header = TRUE, select = c(chrom_col, pos_col)),
    error = function(e) NULL
  )
  if (is.null(dt) || nrow(dt) == 0) {
    return(NULL)
  }
  setnames(dt, c(chrom_col, pos_col), c("CHROM", "POS"))
  dt[, .(chr_min = min(POS, na.rm = TRUE), chr_max = max(POS, na.rm = TRUE)), by = CHROM]
}

chrom_extents <- tryCatch(get_af_chrom_extents(cfg$paths$af_matrix, cfg$input_format$delimiter),
  error = function(e) NULL
)
if (is.null(chrom_extents)) {
  cat("NOTE: could not determine full chromosome extents from paths.af_matrix; Manhattan/track x-axes will fall back to the range of plotted data points.\n")
} else {
  cat(sprintf("Read full chromosome extents for %d chromosome(s)/contig(s) from the allele-frequency matrix.\n", nrow(chrom_extents)))
}

#' Build an invisible geom_blank() anchor layer that forces each chromosome
#' facet panel's x-axis range to span the TRUE full chromosome length (from
#' chrom_extents), rather than just the range of the plotted rows. Returns
#' NULL (no-op) if chrom_extents is unavailable or none of chrom_order's
#' chromosomes are present in it.
chrom_extent_anchor_layer <- function(chrom_col, pos_col, chrom_order) {
  if (is.null(chrom_extents)) {
    return(NULL)
  }
  ext <- chrom_extents[CHROM %in% chrom_order]
  if (nrow(ext) == 0) {
    return(NULL)
  }
  anchor <- rbindlist(list(
    data.table(CHROM = ext$CHROM, POS = ext$chr_min),
    data.table(CHROM = ext$CHROM, POS = ext$chr_max)
  ))
  anchor[[chrom_col]] <- factor(anchor$CHROM, levels = chrom_order)
  anchor[[pos_col]] <- anchor$POS
  geom_blank(data = anchor, mapping = aes(x = .data[[pos_col]]), inherit.aes = FALSE)
}


# ------------------------------------------------------------------------------
# Shared Manhattan-plot geometry helpers: cumulative genomic x-axis with
# alternating chromosome background shading (classic Manhattan-plot layout).
# ------------------------------------------------------------------------------

#' Compute per-chromosome cumulative-position offsets.
compute_chr_layout <- function(dt, chrom_col, pos_col, chrom_order) {
  dt <- copy(dt)
  dt[[chrom_col]] <- factor(dt[[chrom_col]], levels = chrom_order)
  dt <- dt[!is.na(get(chrom_col))]
  chr_data <- dt[, .(
    chr_len = max(get(pos_col), na.rm = TRUE) - min(get(pos_col), na.rm = TRUE),
    chr_start = min(get(pos_col), na.rm = TRUE)
  ),
  by = chrom_col
  ]
  setorderv(chr_data, chrom_col)
  chr_data[, tot_pos_start := cumsum(shift(as.numeric(chr_len), fill = 0))]
  chr_data[, tot_pos_end := tot_pos_start + as.numeric(chr_len)]
  chr_data[, center := (tot_pos_start + tot_pos_end) / 2]
  chr_data[, chr_index := seq_len(.N)]
  list(dt = dt, chr_data = chr_data)
}

#' Add cumulative plot_pos to a data.table using a precomputed chr_data table.
add_plot_pos <- function(dt, chrom_col, pos_col, chr_data) {
  dt <- copy(dt)
  dt <- merge(dt, chr_data[, c(chrom_col, "chr_start", "tot_pos_start"), with = FALSE], by = chrom_col)
  dt[, plot_pos := get(pos_col) - chr_start + tot_pos_start]
  dt
}

#' Alternating chromosome background shading layer.
chrom_bg_layer <- function(chr_data) {
  geom_rect(
    data = chr_data[chr_index %% 2 == 0],
    aes(xmin = tot_pos_start, xmax = tot_pos_end, ymin = -Inf, ymax = Inf),
    inherit.aes = FALSE, fill = "grey90", alpha = 0.5
  )
}

#' Shared chromosome-labeled x-axis scale.
chrom_x_scale <- function(chr_data, xlab = "Chromosome") {
  scale_x_continuous(breaks = chr_data$center, labels = as.character(chr_data[[1]]), expand = c(0, 0), name = xlab)
}

# ------------------------------------------------------------------------------
# Generic Manhattan plot builder, faceted by chromosome (layout adapted from
# InfectionSelection/scripts/Plot_SlidingWindow_PCA_Manhattan.R): each
# chromosome is drawn in its own facet panel on its own (free) genomic-
# position x-axis scale, with panel widths proportional to chromosome span
# (space = "free_x"), rather than a single cumulative-offset x-axis.
#
# -log10(p) values (the RAW, natural-scale p-value) are plotted UNCAPPED
# (full range, no artificial ceiling), and a dashed Bonferroni-cutoff
# threshold line is drawn, with SNPs/windows that are significant after
# multiple-testing correction highlighted in blue: semi-transparent blue
# triangles (SNP-wise) or SOLID blue circles (PCA-window; sig_alpha = 1).
# The y-axis label includes the focal-term name
# (y_axis_label) so it is immediately clear which test the plot refers to.
#
# MULTIPLE-TESTING CONVENTION (pval_adj_col / family_n)
# ------------------------------------------------------
# The Y-AXIS always plots the RAW p-value (pval_col, default "p_value") on
# its natural -log10(p) scale, NOT the Bonferroni-adjusted p_adj - plotting
# p_adj directly would squash the ~99% of tests that are non-significant
# (p_adj = 1) into a flat, uninformative wall of points at y = 0.
#
# Instead, multiple testing is reflected two ways, both driven by the true
# genome-wide test family that stage 07 (see R/run_multiple_testing.R)
# corrected over (per focal term, or per window definition x PC x contrast,
# over ALL chromosomes - not just the ones in plotting.chroms):
#   - The DASHED THRESHOLD LINE is drawn at the Bonferroni-adjusted alpha,
#     i.e. -log10(alpha_sig / family_n), where family_n is passed in
#     explicitly (falls back to the number of plotted rows if omitted).
#   - The HIGHLIGHTED POINTS are exactly the rows with p_adj < alpha_sig in
#     06_multiple_testing/*_adjusted.tsv (passed via pval_adj_col = "p_adj"
#     at every call site below), i.e. exactly the windows that stage 08
#     merges into 07_candidate_regions/candidate_regions{,_by_contrast}.tsv,
#     regardless of which chromosomes happen to be plotted.
#
# NOTE on family_n: it is used (i) for the subtitle's coverage note
# ("X of Y tests of this family shown"), because plotting.chroms hides every
# scaffold/Y window that DOES belong to the corrected family, and (ii) for
# the Bonferroni threshold line's denominator. It is always the genome-wide
# test count of the family, computed BEFORE the chromosome whitelist is
# applied.
#
# NOTE on PCs: PCA-window figures are drawn per PC and capped at the first
# pca.pc_selection.n_pcs PC axes. Stage 08 builds candidate regions
# SEPARATELY per PC (grouped by the "pc" column, never pooling/min-ing
# p_adj across PCs), mirroring the per-PC Bonferroni families of stage 07
# - so a region reported "for PC1" is driven ONLY by PC1's own p_adj, and
# is exactly the set of windows highlighted in the PC1 figure below (same
# for PC2, PC3, ... subject only to the pca.pc_selection.n_pcs plotting
# cap - see README section 7.1 and the subtitle of each panel).
#
# When connect_points = TRUE (used for PCA-window Manhattan plots), the
# -log10(p_adj) values are additionally connected by a thin line within each
# chromosome (ordered by genomic position), in addition to being drawn as
# points, to make it easier to visually track the outcome-statistic profile
# across consecutive windows.
#
# IMPORTANT (avoiding an artificial -log10(p) ceiling around ~300): very
# small p-values can underflow to an exact double-precision 0 (p_adj ==
# 0). Naively computing -log10(pmax(p_adj, .Machine$double.xmin)) would
# then clip ALL such SNPs/windows to the SAME value
# (-log10(.Machine$double.xmin) ~ 307.65), artificially truncating the most
# extreme signals to a flat ceiling around -log10(p) = 300. When a Wald
# test-statistic column (stat_col, default "statistic") is present, any row
# with an underflowed p_adj == 0 has its -log10(p_adj) recomputed directly
# from the test statistic using pnorm(..., log.p = TRUE) (which operates in
# log-space and does not suffer the same underflow) plus log10(family_n),
# so extremely significant SNPs/windows are shown at their true, uncapped
# height rather than all being clipped to one ceiling value.
#
# NOTE: as of this pipeline version, degenerate/unreliable model fits
# (non-converged and/or singular boundary fits - see lib_models.R) already
# have their p_value/statistic set to NA at the modeling stage, so such
# artefactual extreme values should no longer reach this plotting function
# in the first place; the uncapping logic below still applies to any
# genuinely-underflowed p-values from reliable fits. Because multiple-testing
# correction treats those unreliable fits as missing, they have no p_adj and
# are therefore (intentionally) NOT drawn in the p_adj-based Manhattan plots.
# ------------------------------------------------------------------------------
build_manhattan_plot <- function(dt, chrom_col = "CHROM", pos_col = "POS", pval_col = "p_value",
                                 stat_col = "statistic", chrom_order, title = "", subtitle_extra = "",
                                 y_axis_label = NULL, connect_points = FALSE,
                                 sig_color = "red", sig_shape = 17, sig_alpha = 0.3, highlight_sig = TRUE,
                                 y_axis_side = "left",
                                 line_color = "grey50", nonsig_point_color = "grey30",
                                 pval_adj_col = NULL, family_n = NULL) {
  dt <- copy(dt)
  dt <- dt[!is.na(get(pval_col))]
  if (nrow(dt) == 0) {
    return(NULL)
  }

  dt[[chrom_col]] <- factor(dt[[chrom_col]], levels = chrom_order)
  dt <- dt[!is.na(get(chrom_col))]
  # n_plotted = number of rows actually DRAWN (i.e. after the chromosome
  # whitelist above), which is what the subtitle reports; family_n (see
  # below) is the number of tests in the underlying genome-wide test family
  # that multiple-testing correction was applied to.
  n_plotted <- nrow(dt)
  # Ensure rows are ordered by genomic position within each chromosome so
  # that, when connect_points = TRUE, the connecting line follows genomic
  # order rather than the (arbitrary) row order of dt.
  setorderv(dt, c(chrom_col, pos_col))

  # The y-axis always shows the RAW -log10(p) (the natural scale; plotting the
  # adjusted p_adj would squash the vast majority of non-significant tests,
  # all of which have p_adj = 1, onto a meaningless plateau of points at 0).
  dt[, p_safe := pmax(get(pval_col), .Machine$double.xmin * 100)]
  dt[, neg_log_p := -log10(p_safe)]

  # Uncap -log10(p) for rows where the raw p_value underflowed to exact 0,
  # using the Wald test statistic (computed in log-space via pnorm) instead
  # of the flat-ceiling fallback above - see note above.
  if (stat_col %in% names(dt)) {
    underflowed <- which(dt[[pval_col]] == 0 & !is.na(dt[[stat_col]]))
    if (length(underflowed) > 0) {
      z <- abs(dt[[stat_col]][underflowed])
      log_p <- log(2) + stats::pnorm(z, lower.tail = FALSE, log.p = TRUE)
      dt$neg_log_p[underflowed] <- -log_p / log(10)
    }
  }
  # Guard: a non-finite -log10(p) (e.g. from an Inf Wald statistic of a
  # degenerate fit) makes ggplot's axis-break computation fail with "'to'
  # must be a finite number" and aborts the whole figures stage. Such rows
  # carry no usable information, so drop them (with a note) before plotting.
  n_nonfinite <- sum(!is.finite(dt$neg_log_p))
  if (n_nonfinite > 0) {
    cat(sprintf("NOTE: dropped %d row(s) with non-finite -log10(p) from the Manhattan plot.\n", n_nonfinite))
    dt <- dt[is.finite(neg_log_p)]
    if (nrow(dt) == 0) return(NULL)
  }

  # ----------------------------------------------------------------------------
  # Significance bookkeeping.
  #
  # The DASHED THRESHOLD LINE is drawn at the Bonferroni cut-off
  #   -log10(alpha / family_n)
  # where family_n is the size of the genome-wide test family that stage 07
  # (multiple testing) corrected over (per focal term, or per window
  # definition x PC x contrast, over ALL chromosomes). If family_n is not
  # supplied, it falls back to the number of PLOTTED rows (legacy behaviour;
  # note that this fallback is systematically too lenient whenever
  # plotting.chroms hides chromosomes, because the correction family is
  # genome-wide).
  #
  # The HIGHLIGHTED POINTS are determined by the ALREADY-CORRECTED p-value:
  # when pval_adj_col is given (every call site in this script passes
  # pval_adj_col = "p_adj"), a point is highlighted iff
  # p_adj < alpha_sig, i.e. the highlighted set is EXACTLY the significant
  # set of 06_multiple_testing/*_adjusted.tsv - and hence exactly the windows
  # that stage 08 merges into 07_candidate_regions/candidate_regions*.tsv -
  # regardless of which chromosomes are plotted. (For non-Bonferroni methods
  # such as BH, p_adj < alpha is likewise the method's own significance rule,
  # while the dashed line merely shows the Bonferroni-equivalent cut-off for
  # visual reference.)
  #
  # When pval_adj_col is NULL (callers without corrected p-values), the
  # highlighted set is raw p < alpha/family_n instead.
  # ----------------------------------------------------------------------------
  n_family <- if (is.null(family_n) || !is.finite(family_n) || family_n <= 0) n_plotted else family_n
  bonf_thresh_p <- alpha_sig / n_family
  bonf_thresh <- -log10(bonf_thresh_p)

  if (!is.null(pval_adj_col) && pval_adj_col %in% names(dt)) {
    dt[, bonf_sig := get(pval_adj_col) < alpha_sig]
  } else {
    dt[, bonf_sig := get(pval_col) < bonf_thresh_p]
  }
  n_sig_bonf <- sum(dt$bonf_sig, na.rm = TRUE)

  pval_name <- "p"
  stat_label <- quote(p)
  y_lab <- if (!is.null(y_axis_label)) {
    bquote(-log[10](.(stat_label)) ~ "[" * .(y_axis_label) * "]")
  } else {
    bquote(-log[10](.(stat_label)))
  }

  p <- ggplot(dt, aes(x = .data[[pos_col]], y = neg_log_p))
  if (isTRUE(connect_points)) {
    # Connect consecutive -log10(p) values (e.g. across PCA windows) with a
    # thin line per chromosome, drawn underneath the points/highlighting.
    # line_color is configurable and defaults to grey50; every call site
    # below (SNP-wise and PCA-window Manhattan) uses this same grey, so the
    # blue Bonferroni-significant points stand out against the grey
    # connecting line/background in both figure families.
    p <- p + geom_line(color = line_color, alpha = 0.6, linewidth = 0.4)
  }
  # Bonferroni-significant points are highlighted using the configurable
  # sig_color/sig_shape/sig_alpha. Every call site below uses the SAME colour
  # scheme - grey (nonsig_point_color, default grey30) for all non-significant
  # points and blue (sig_color = "blue") for the highlighted, multiple-testing-
  # significant ones - so SNP-wise and PCA-window figures share one colour
  # convention. Only the point SHAPE and OPACITY still differ: semi-transparent
  # blue triangles (sig_shape = 17, sig_alpha = 0.3, the default) for SNP-wise
  # plots, and SOLID blue circles (sig_shape = 21, sig_alpha = 1 - see the
  # PCA-window call sites below) for PCA-window plots, so the significant
  # windows stand out as fully saturated points against the translucent grey
  # background. Non-significant points always keep alpha = 0.3.
  sig_shape_name <- if (identical(sig_shape, 17)) "triangles" else if (identical(sig_shape, 21)) "circles" else "points"

  anchor_layer <- chrom_extent_anchor_layer(chrom_col, pos_col, chrom_order)

  if (isTRUE(highlight_sig)) {
    p <- p +
      # Non-significant points use the configurable nonsig_point_color
      # (default grey30, used by EVERY call site below - SNP-wise and
      # PCA-window alike), fill matched to color so it also applies if the
      # point shape uses a separate fill aesthetic, and always the
      # translucent alpha = 0.3.
      geom_point(data = dt[bonf_sig == FALSE], color = nonsig_point_color, fill = nonsig_point_color, size = 0.8, alpha = 0.3) +
      # Highlighted points use sig_alpha (default 0.3, as for the SNP-wise
      # plots; the PCA-window call sites pass sig_alpha = 1 so significant
      # windows are drawn SOLID blue).
      geom_point(data = dt[bonf_sig == TRUE], color = sig_color, fill = sig_color, size = 0.8, alpha = sig_alpha)
  } else {
    # SNPs plotted uniformly in nonsig_point_color with 70% transparency (alpha = 0.3).
    p <- p +
      geom_point(color = nonsig_point_color, fill = nonsig_point_color, size = 0.8, alpha = 0.3)
  }
  if (!is.null(anchor_layer)) p <- p + anchor_layer

  # Subtitle: state the Bonferroni cut-off drawn as the dashed line, the
  # number of significant points among the plotted rows, and - when family_n
  # is known and larger than the number of plotted rows - how many of the
  # genome-wide tests of this family are visible in the figure (the
  # chromosome whitelist plotting.chroms hides the rest), so the figure can
  # never be mistaken for a complete genome-wide overview.
  coverage_txt <- if (!is.null(family_n) && is.finite(family_n) && family_n > n_plotted) {
    paste0(" ; ", n_plotted, " of ", family_n, " tests of this family shown")
  } else {
    ""
  }
  adj_used <- !is.null(pval_adj_col) && pval_adj_col %in% names(dt)
  sig_txt <- if (adj_used) {
    paste0("significant (", pval_adj_col, " < ", alpha_sig, "): ", n_sig_bonf, " / ", n_plotted, " plotted")
  } else {
    paste0("significant (p < ", sprintf("%.2g", bonf_thresh_p), "): ", n_sig_bonf, " / ", n_plotted, " plotted")
  }
  hl_txt <- if (isTRUE(highlight_sig)) {
    paste0(" (highlighted as ", sig_color, " ", sig_shape_name, ")")
  } else {
    " (not highlighted)"
  }
  cut_txt <- sprintf("Bonferroni cut-off p = %.2g (dashed line)", bonf_thresh_p)
  subtitle_txt <- paste0(subtitle_extra, cut_txt, " ; ", sig_txt, hl_txt, coverage_txt)

  hline_color <- if (isTRUE(highlight_sig)) sig_color else "black"

  p <- p +
    geom_hline(yintercept = bonf_thresh, linetype = "dashed", color = hline_color, alpha = 0.5, linewidth = 0.5) +
    facet_grid(as.formula(paste(". ~", chrom_col)), scales = "free_x", space = "free_x") +
    scale_x_continuous(labels = function(x) format(x / 1e6, digits = 1)) +
    scale_y_continuous(name = y_lab, expand = expansion(mult = c(0, 0.05)), position = y_axis_side) +
    labs(
      x = "Genomic position (Mb)",
      title = title,
      subtitle = subtitle_txt
    ) +

    theme_bw(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      axis.text.x = element_text(size = 7, angle = 45, hjust = 1),
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10),
      strip.text = element_text(size = 9, face = "bold"),
      strip.background = element_rect(fill = "grey90"),
      plot.background = element_rect(fill = "transparent", colour = NA),
      panel.background = element_rect(fill = "transparent", colour = NA),
      legend.background = element_rect(fill = "transparent", colour = NA),
      legend.box.background = element_rect(fill = "transparent", colour = NA)
    )
  p
}



#' Generic genomic-track builder (line/point track), now using the SAME
#' per-chromosome facet layout as build_manhattan_plot() (facet_grid(. ~
#' chrom_col), scales = "free_x", space = "free_x", one panel per
#' chromosome sized proportional to its span) rather than a single
#' cumulative-offset x-axis with alternating background shading. This keeps
#' all genomic figures (Manhattan plots and D_eff / variance / eigenvalue
#' tracks) visually consistent.
build_genome_track <- function(dt, chrom_col = "CHROM", pos_col = "midpoint", y_col,
                               chrom_order, y_label, title = "", color_col = NULL) {
  dt <- copy(dt)
  dt <- dt[!is.na(get(y_col))]
  if (nrow(dt) == 0) {
    return(NULL)
  }

  dt[[chrom_col]] <- factor(dt[[chrom_col]], levels = chrom_order)
  dt <- dt[!is.na(get(chrom_col))]
  setorderv(dt, c(chrom_col, pos_col))

  aes_map <- if (!is.null(color_col)) aes(x = .data[[pos_col]], y = .data[[y_col]], color = .data[[color_col]]) else aes(x = .data[[pos_col]], y = .data[[y_col]])

  anchor_layer <- chrom_extent_anchor_layer(chrom_col, pos_col, chrom_order)

  p <- ggplot(dt, aes_map) +
    geom_line(alpha = 0.7)
  if (!is.null(anchor_layer)) p <- p + anchor_layer
  p <- p +
    facet_grid(as.formula(paste(". ~", chrom_col)), scales = "free_x", space = "free_x") +
    scale_x_continuous(labels = function(x) format(x / 1e6, digits = 1)) +
    labs(x = "Genomic position (Mb)", y = y_label, title = title) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      axis.text.x = element_text(size = 7, angle = 45, hjust = 1),
      plot.title = element_text(face = "bold", size = 14),
      strip.text = element_text(size = 9, face = "bold"),
      strip.background = element_rect(fill = "grey90"),
      plot.background = element_rect(fill = "transparent", colour = NA),
      panel.background = element_rect(fill = "transparent", colour = NA),
      legend.background = element_rect(fill = "transparent", colour = NA),
      legend.box.background = element_rect(fill = "transparent", colour = NA)
    )
  if (is.null(color_col)) p <- p + theme(legend.position = "none")
  p
}


# ------------------------------------------------------------------------------
# 1. SNP-wise Manhattan plot(s) - one per focal_term
# ------------------------------------------------------------------------------
snp_path <- file.path(cfg$paths$output_dir, "06_multiple_testing", "snpwise_results_adjusted.tsv")

if (file.exists(snp_path)) {
  snp_dt <- fread(snp_path)
  snp_dt <- snp_dt[!is.na(p_value)]
  # Per-focal-term size of the TRUE stage-07 correction family (all rows with a
  # finite p_adj, i.e. every corrected test - including the singular-fit rows
  # that are dropped from plotting just below). Used only for the subtitle's
  # coverage note and the p_adj-underflow recovery, both of which must refer to
  # the genome-wide family that stage 07 actually corrected.
  snp_family_n <- if ("focal_term" %in% names(snp_dt)) {
    snp_dt[, .(family_n = sum(!is.na(p_adj))), by = focal_term]
  } else {
    data.table(focal_term = NA_character_, family_n = sum(!is.na(snp_dt$p_adj)))
  }
  # SNP-wise-specific: unlike PCA-window p-values (which are always shown
  # even when the underlying window model fit is singular - see the PCA
  # section below), SNP-wise p-values from singular model fits are
  # excluded from ALL plots that use snp_dt (the SNP-wise Manhattan
  # plot(s) below, and the SNP-wise background of the compound
  # Manhattan plot further down), because a single-SNP model has far
  # less information to support a boundary (singular) random-effect fit
  # than a PCA-window model aggregating many SNPs, making singular
  # SNP-wise fits comparatively less trustworthy for visualization.
  if ("is_singular" %in% names(snp_dt)) {
    n_singular_snp <- sum(snp_dt$is_singular %in% TRUE)
    snp_dt <- snp_dt[!(is_singular %in% TRUE)]
    cat(sprintf("NOTE: excluded %d singular-fit SNP-wise p-value(s) from plotting.\n", n_singular_snp))
  }
  if (nrow(snp_dt) > 0) {
    chrom_order <- get_chrom_order(unique(snp_dt$CHROM))

    focal_terms_snp <- if ("focal_term" %in% names(snp_dt)) unique(snp_dt$focal_term) else NA_character_

    for (ft in focal_terms_snp) {
      sub <- if (!is.na(ft)) snp_dt[focal_term == ft] else snp_dt
      # "family_n" = number of TESTS in this focal-term family genome-wide
      # (stage 07's correction family), taken from snp_family_n (computed above
      # BEFORE the singular-fit rows were dropped from plotting), so both the
      # coverage note and the p_adj-underflow recovery refer to the family that
      # stage 07 actually corrected.
      n_family_snp <- if (!is.na(ft)) snp_family_n[focal_term == ft]$family_n else snp_family_n$family_n[1]
      if (length(n_family_snp) == 0 || is.na(n_family_snp)) n_family_snp <- sum(!is.na(sub$p_adj))
      p <- build_manhattan_plot(
        sub,
        chrom_col = "CHROM", pos_col = "POS", pval_col = "p_value",
        chrom_order = chrom_order,
        title = paste0("SNP-wise Manhattan plot", if (!is.na(ft)) paste0(" \u2014 focal term: ", ft) else ""),
        subtitle_extra = "",
        y_axis_label = if (!is.na(ft)) ft else "SNP-wise",
        # SNP-wise Manhattan plots: highlight the multiple-testing-significant
        # SNPs (p_adj < alpha_sig) as BLUE triangles - the same blue used
        # for the highlighted windows of the PCA-window Manhattan plots,
        # against the same grey background - exactly the significant set of
        # snpwise_results_adjusted.tsv.
        highlight_sig = TRUE,
        sig_color = "blue", sig_shape = 17,
        # Y-axis = raw p (natural scale); dashed line = Bonferroni-adjusted
        # alpha = alpha_sig / family_n; highlighted set = p_adj < alpha_sig
        # (exactly the significant set of snpwise_results_adjusted.tsv).
        pval_adj_col = "p_adj", family_n = n_family_snp
      )
      if (!is.null(p)) {
        fname <- if (!is.na(ft)) paste0("manhattan_snpwise_", sanitize(ft)) else "manhattan_snpwise"
        fig_rel <- save_plot(p, fname, width = 18, height = 6, subdir = FIG_DIRS$snp_manhattan)
        cat("Wrote", fig_rel, "(*)\n")
      }
    }
  }
}

# ------------------------------------------------------------------------------
# 1b. SNP-wise Manhattan plot(s) per generic treatment-specific temporal
# slope CONTRAST (see lib_config.R/lib_models.R model.contrasts). Mirrors
# section 1 above exactly, but grouped/named by CONTRAST instead of
# focal_term, sourced from snpwise_contrasts_adjusted.tsv. No-op if
# model.contrasts is not configured (file absent or zero rows).
# ------------------------------------------------------------------------------
snp_contrasts_path <- file.path(cfg$paths$output_dir, "06_multiple_testing", "snpwise_contrasts_adjusted.tsv")
if (file.exists(snp_contrasts_path)) {
  snp_ct_dt <- fread(snp_contrasts_path)
  # A zero-row/zero-column contrast file (written when model.contrasts is
  # not configured - see run_multiple_testing.R) reads back as a
  # column-less data.table; guard on "p_value" %in% names(...) before
  # filtering so this remains a silent no-op rather than an error.
  if ("p_value" %in% names(snp_ct_dt)) snp_ct_dt <- snp_ct_dt[!is.na(p_value)]
  # Per-contrast size of the true stage-07 correction family (see the
  # equivalent snp_family_n note in section 1 above).
  snp_ct_family_n <- if (nrow(snp_ct_dt) > 0 && all(c("contrast", "p_adj") %in% names(snp_ct_dt))) {
    snp_ct_dt[, .(family_n = sum(!is.na(p_adj))), by = contrast]
  } else {
    NULL
  }
  if (nrow(snp_ct_dt) > 0 && "p_value" %in% names(snp_ct_dt)) {
    chrom_order_ct <- get_chrom_order(unique(snp_ct_dt$CHROM))
    for (ctn in unique(snp_ct_dt$contrast)) {
      sub <- snp_ct_dt[contrast == ctn]
      # See the equivalent SNP-wise focal-term call above: family_n = the
      # genome-wide test family of this contrast (stage 07 corrects the
      # SNP-wise contrast table one family per contrast name).
      n_family_snp_ct <- if (!is.null(snp_ct_family_n)) snp_ct_family_n[contrast == ctn]$family_n else numeric(0)
      if (length(n_family_snp_ct) == 0 || is.na(n_family_snp_ct)) n_family_snp_ct <- sum(!is.na(sub$p_adj))
      p <- build_manhattan_plot(
        sub,
        chrom_col = "CHROM", pos_col = "POS", pval_col = "p_value",
        chrom_order = chrom_order_ct,
        title = paste0("SNP-wise Manhattan plot \u2014 contrast: ", ctn),
        subtitle_extra = "",
        y_axis_label = ctn,
        # Highlight the multiple-testing-significant SNPs of this contrast
        # (p_adj < alpha_sig) as blue triangles, matching the blue highlight
        # colour of the PCA-window Manhattan plots.
        highlight_sig = TRUE,
        sig_color = "blue", sig_shape = 17,
        pval_adj_col = "p_adj", family_n = n_family_snp_ct
      )
      if (!is.null(p)) {
        fname <- paste0("manhattan_snpwise_contrast_", sanitize(ctn))
        fig_rel <- save_plot(p, fname, width = 18, height = 6, subdir = FIG_DIRS$snp_manhattan_contrast)
        cat("Wrote", fig_rel, "(*)\n")
      }
    }
  }
}


# ------------------------------------------------------------------------------
# 2. PCA-window Manhattan plot(s) - one SEPARATE plot per PC (PC1, PC2, PC3,
#    ...) x window definition x focal_term. PCs are NEVER mixed/combined
#    within a single Manhattan plot: each PC is an independent axis of
#    allele-frequency variation with its own eigenvalue/variance explained
#    and its own (non-comparable) test statistic, so pooling "best p-value
#    across PCs" into a single track would conflate distinct signals.
# ------------------------------------------------------------------------------
pc_path <- file.path(cfg$paths$output_dir, "06_multiple_testing", "pc_model_results_adjusted.tsv")

if (file.exists(pc_path)) {
  pc_dt <- fread(pc_path)
  # Rows with NA p_value (non-converged/singular fits, which stage 07 leaves
  # uncorrected, i.e. with NA p_adj) are simply omitted downstream, leaving a
  # gap in the PCA-window Manhattan/track/trajectory figures rather than
  # substituting an unreliable raw statistic (see fill_raw_pvalue_fallback()
  # above). The Manhattan plots below plot p_adj, which exists only for the
  # fits that stage 07 actually corrected - so an unreliable fit can never be
  # drawn as a "Bonferroni-significant" window. The raw_* back-fill is still
  # applied here because the ranking/labelling of the trajectory panels below
  # (top-12 windows) uses p_value, where showing every fitted window is
  # preferable to NA-driven gaps.
  pc_dt <- fill_raw_pvalue_fallback(pc_dt)
  if (nrow(pc_dt) > 0) {
    chrom_order <- get_chrom_order(unique(pc_dt$CHROM))
    has_focal_pc <- "focal_term" %in% names(pc_dt)
    focal_terms_pc <- if (has_focal_pc) unique(pc_dt$focal_term) else NA_character_

    win_defs <- unique(pc_dt[, .(window_type, requested_size, requested_step)])
    # Only the first max_pcs_plotted PCs (numeric order) are plotted - see
    # the "Maximum number of PC axes to ILLUSTRATE" block above.
    pc_names <- order_and_limit_pcs(unique(pc_dt$pc))

    for (wi in seq_len(nrow(win_defs))) {
      wt <- win_defs$window_type[wi]
      rs <- win_defs$requested_size[wi]
      rp <- win_defs$requested_step[wi]
      wdef_label <- sprintf("%s_sz%s_st%s", wt, rs, rp)
      pc_sub_wdef <- pc_dt[window_type == wt & requested_size == rs & requested_step == rp]

      for (ft in focal_terms_pc) {
        pc_sub <- if (has_focal_pc && !is.na(ft)) pc_sub_wdef[focal_term == ft] else pc_sub_wdef
        if (nrow(pc_sub) == 0) next

        for (pcn in pc_names) {
          pc_one <- pc_sub[pc == pcn, .(window_id, CHROM, midpoint, p_value, p_adj, statistic)]
          pc_one <- pc_one[is.finite(p_adj)]
          if (nrow(pc_one) == 0) next
          # family_n = genome-wide number of tests for THIS (window definition
          # x PC x focal term) family, i.e. exactly the family stage 07
          # Bonferroni-corrected (see run_multiple_testing.R); computed from
          # the unfiltered per-PC subset so the subtitle can state how many of
          # the family's tests the chromosome whitelist actually shows.
          n_family_pc <- sum(!is.na(pc_sub[pc == pcn]$p_adj))

          p <- build_manhattan_plot(
            pc_one,
            chrom_col = "CHROM", pos_col = "midpoint", pval_col = "p_value",
            stat_col = "statistic",
            chrom_order = chrom_order,
            title = paste0(
              "PCA-window Manhattan plot (", pcn, ") \u2014 ", wdef_label,
              if (has_focal_pc && !is.na(ft)) paste0(" \u2014 focal term: ", ft) else ""
            ),
            subtitle_extra = "",
            connect_points = TRUE,
            # Same grey/blue palette as the SNP-wise Manhattan plots:
            # Bonferroni-significant PCA windows are drawn as SOLID blue
            # circles (sig_color = "blue" matches the highlighted SNPs,
            # sig_alpha = 1 makes them fully opaque), while sig_shape = 21
            # keeps the shape difference between the two analysis levels
            # (semi-transparent blue triangles vs. solid blue circles).
            sig_color = "blue", sig_shape = 21, sig_alpha = 1,
            # Y-axis = raw p (natural scale); dashed line = Bonferroni-
            # adjusted alpha; highlighted windows = exactly those entering
            # 07_candidate_regions/candidate_regions.tsv (p_adj < alpha).
            pval_adj_col = "p_adj", family_n = n_family_pc,
            # PCA-window Manhattan plots: y-axis label/ticks placed on the
            # right side of the plot (rather than the default left side
            # used by the SNP-wise Manhattan plots).
            y_axis_side = "right",
            # Non-significant connecting line and points use the SAME grey
            # as the SNP-wise Manhattan plots (the defaults no longer need
            # to be overridden: line_color = grey50, nonsig_point_color =
            # grey30), so the blue Bonferroni-significant points stand out
            # against a grey background in both figure families.
            line_color = "grey50", nonsig_point_color = "grey30"
          )

          if (!is.null(p)) {
            fname <- paste0(
              "manhattan_pca_windows_", sanitize(wdef_label), "_", sanitize(pcn),
              if (has_focal_pc && !is.na(ft)) paste0("_", sanitize(ft)) else ""
            )
            fig_rel <- save_plot(p, fname, subdir = wdef_subdir(FIG_DIRS$pca_manhattan, wdef_label))
            cat("Wrote", fig_rel, "(*)\n")
          }
        }
      }
    }

    # ------------------------------------------------------------------------
    # 2b (contrast). PCA-window Manhattan plot(s) per generic
    # treatment-specific temporal slope CONTRAST, mirroring block 2 above
    # exactly (one plot per PC x window definition x contrast), sourced
    # from pc_contrasts_adjusted.tsv. No-op if model.contrasts is not
    # configured.
    # ------------------------------------------------------------------------
    pc_ct_path <- file.path(cfg$paths$output_dir, "06_multiple_testing", "pc_contrasts_adjusted.tsv")
    if (file.exists(pc_ct_path)) {
      pc_ct_dt <- fread(pc_ct_path)
      # See the analogous guard in the SNP-wise contrast block above: a
      # zero-row/zero-column file (model.contrasts not configured) reads
      # back column-less, so skip fill_raw_pvalue_fallback()/downstream
      # column access entirely in that case.
      if (ncol(pc_ct_dt) > 0) pc_ct_dt <- fill_raw_pvalue_fallback(pc_ct_dt)
      if (nrow(pc_ct_dt) > 0 && "p_value" %in% names(pc_ct_dt)) {
        chrom_order_ct2 <- get_chrom_order(unique(pc_ct_dt$CHROM))
        win_defs_ct <- unique(pc_ct_dt[, .(window_type, requested_size, requested_step)])
        # PC-axis plot cap, as in block 2 above.
        pc_names_ct <- order_and_limit_pcs(unique(pc_ct_dt$pc))

        for (wi in seq_len(nrow(win_defs_ct))) {
          wt <- win_defs_ct$window_type[wi]
          rs <- win_defs_ct$requested_size[wi]
          rp <- win_defs_ct$requested_step[wi]
          wdef_label <- sprintf("%s_sz%s_st%s", wt, rs, rp)
          pc_ct_sub_wdef <- pc_ct_dt[window_type == wt & requested_size == rs & requested_step == rp]

          for (ctn in unique(pc_ct_sub_wdef$contrast)) {
            pc_ct_sub <- pc_ct_sub_wdef[contrast == ctn]
            if (nrow(pc_ct_sub) == 0) next

            for (pcn in pc_names_ct) {
              pc_one <- pc_ct_sub[pc == pcn, .(window_id, CHROM, midpoint, p_value, p_adj, statistic)]
              pc_one <- pc_one[is.finite(p_adj)]
              if (nrow(pc_one) == 0) next
              # family_n = genome-wide number of tests for this (window
              # definition x PC x contrast) family - the exact family stage 07
              # Bonferroni-corrected, and the family whose significant members
              # make up 07_candidate_regions/candidate_regions_by_contrast.tsv.
              n_family_pc_ct <- sum(!is.na(pc_ct_sub[pc == pcn]$p_adj))

              p <- build_manhattan_plot(
                pc_one,
                chrom_col = "CHROM", pos_col = "midpoint", pval_col = "p_value",
                stat_col = "statistic",
                chrom_order = chrom_order_ct2,
                title = paste0("PCA-window Manhattan plot (", pcn, ") \u2014 ", wdef_label, " \u2014 contrast: ", ctn),
                subtitle_extra = "",
                connect_points = TRUE,
                # Same grey/blue palette as the SNP-wise Manhattan plots:
                # SOLID blue highlighted windows (circles, sig_alpha = 1)
                # on a translucent grey background.
                sig_color = "blue", sig_shape = 21, sig_alpha = 1,
                y_axis_side = "right",
                line_color = "grey50", nonsig_point_color = "grey30",
                # See the focal-term PCA-window call above: y-axis = raw p,
                # dashed line = Bonferroni-adjusted alpha, and the blue
                # circles are exactly the windows listed for this contrast
                # in candidate_regions_by_contrast.tsv (p_adj < alpha).
                pval_adj_col = "p_adj", family_n = n_family_pc_ct
              )

              if (!is.null(p)) {
                fname <- paste0("manhattan_pca_windows_contrast_", sanitize(wdef_label), "_", sanitize(pcn), "_", sanitize(ctn))
                fig_rel <- save_plot(p, fname, subdir = wdef_subdir(FIG_DIRS$pca_manhattan_contrast, wdef_label))
                cat("Wrote", fig_rel, "(*)\n")
              }
            }
          }
        }
      }
    }

    # ------------------------------------------------------------------------
    # 3-5. Genomic tracks: D_eff, PC1/PC2 variance, leading eigenvalue.
    # These properties are intrinsic to the PCA of each window (independent
    # of focal_term), so duplicate rows arising from multiple focal terms are
    # first collapsed to one row per window_id x pc.
    # One figure per window definition.
    # ------------------------------------------------------------------------
    for (wi in seq_len(nrow(win_defs))) {
      wt <- win_defs$window_type[wi]
      rs <- win_defs$requested_size[wi]
      rp <- win_defs$requested_step[wi]
      wdef_label <- sprintf("%s_sz%s_st%s", wt, rs, rp)
      pc_sub_wdef <- pc_dt[window_type == wt & requested_size == rs & requested_step == rp]
      if (nrow(pc_sub_wdef) == 0) next

      # D_eff track
      deff_dt <- unique(pc_sub_wdef[, .(window_id, CHROM, midpoint, D_eff)])
      p <- build_genome_track(deff_dt,
        y_col = "D_eff", chrom_order = chrom_order,
        y_label = expression(D[eff]),
        title = paste0("Effective dimensionality across the genome \u2014 ", wdef_label)
      )
      if (!is.null(p)) {
        fname <- paste0("track_effective_dimensionality_", sanitize(wdef_label))
        fig_rel <- save_plot(p, fname, subdir = wdef_subdir(FIG_DIRS$genome_tracks, wdef_label))
        cat("Wrote", fig_rel, "(*)\n")
      }

      # Leading-PC variance track: always the first min(2, <PC-axis plot cap>)
      # PCs of this window definition's result table (PC1/PC2 in the default
      # configuration), consistent with the PC-axis cap applied to the
      # per-PC figures above.
      lead_pcs <- order_and_limit_pcs(unique(pc_sub_wdef$pc))
      lead_pcs <- lead_pcs[seq_len(min(2L, length(lead_pcs)))]
      var_dt <- unique(pc_sub_wdef[pc %in% lead_pcs, .(window_id, CHROM, midpoint, pc, variance_proportion)])
      if (nrow(var_dt) > 0) {
        p <- build_genome_track(var_dt,
          y_col = "variance_proportion", chrom_order = chrom_order,
          y_label = "Variance explained",
          title = paste0(paste(lead_pcs, collapse = " / "), " variance explained across the genome \u2014 ", wdef_label),
          color_col = "pc"
        )
        if (!is.null(p)) {
          p <- p + labs(color = "PC")
          fname <- paste0("track_", tolower(paste(lead_pcs, collapse = "_")), "_variance_", sanitize(wdef_label))
          fig_rel <- save_plot(p, fname, subdir = wdef_subdir(FIG_DIRS$genome_tracks, wdef_label))
          cat("Wrote", fig_rel, "(*)\n")
        }
      }

      # Leading eigenvalue track (PC1)
      eig_dt <- unique(pc_sub_wdef[pc == "PC1", .(window_id, CHROM, midpoint, eigenvalue)])
      p <- build_genome_track(eig_dt,
        y_col = "eigenvalue", chrom_order = chrom_order,
        y_label = expression(lambda[1]),
        title = paste0("Leading eigenvalue (PC1) across the genome \u2014 ", wdef_label)
      )
      if (!is.null(p)) {
        fname <- paste0("track_leading_eigenvalue_", sanitize(wdef_label))
        fig_rel <- save_plot(p, fname, subdir = wdef_subdir(FIG_DIRS$genome_tracks, wdef_label))
        cat("Wrote", fig_rel, "(*)\n")
      }
    }
  }
}

# ------------------------------------------------------------------------------
# 2b. Compound Manhattan plot(s): SNP-wise -log10(p_adj) as a light-grey
#     background, faceted by chromosome using the SAME classic facet_grid
#     layout as every other Manhattan plot in this script, with the PC1
#     window-Manhattan track for ONE window definition overlaid in color and
#     a proper ggplot2 secondary y-axis (scale_y_continuous(sec.axis=...)) on
#     the right, correctly re-labelled to that window definition's own true
#     -log10(p_adj) scale.
#
#     Both tracks plot the stage-07-corrected p_adj (not the raw p-value) and
#     mark "significant" at the plain significance level, so the black circles
#     around PC1 windows are exactly the PC1 windows with p_adj < 0.05 of that
#     window definition (as used by stage 08), rather than the raw-p/Bonferroni
#     re-derivation used by earlier versions of this script.
#
# Because SNP-wise p-values and each window definition's PC1 p-values live on
# very different scales/numbers of tests, and combining >1 independent right-
# hand axis onto a single faceted ggplot panel is not natively supported (a
# ggplot2 scale can only carry ONE secondary axis), ONE SEPARATE compound
# plot is produced PER WINDOW DEFINITION (physical, snp_count-small,
# snp_count-large), each using a fixed color (green/red/blue, in window-
# definition order) for its PC1 track and matching secondary-axis styling.
# Plot titles are omitted.
#
# The focal term used is the LAST entry of model.focal_term (i.e. the
# interaction term when both a main effect and an interaction are configured,
# e.g. "Generation:Treatment" for the Tobler 2014 dataset; the only entry
# otherwise), so this generalizes across all bundled datasets without
# per-dataset special-casing.
# ------------------------------------------------------------------------------
if (exists("snp_dt") && exists("pc_dt") && nrow(snp_dt) > 0 && nrow(pc_dt) > 0) {
  focal_terms_cfg <- unlist(cfg$model$focal_term)
  chosen_focal <- if (length(focal_terms_cfg) > 0) tail(focal_terms_cfg, 1) else NA_character_

  snp_sub_c <- if ("focal_term" %in% names(snp_dt) && !is.na(chosen_focal)) snp_dt[focal_term == chosen_focal] else copy(snp_dt)
  pc_sub_c <- if ("focal_term" %in% names(pc_dt) && !is.na(chosen_focal)) pc_dt[focal_term == chosen_focal] else copy(pc_dt)
  pc_sub_c <- pc_sub_c[pc == "PC1"]

  chrom_order_compound <- get_chrom_order(unique(c(as.character(snp_sub_c$CHROM), as.character(pc_sub_c$CHROM))))

  win_defs_c <- unique(pc_sub_c[, .(window_type, requested_size, requested_step)])
  setorderv(win_defs_c, c("window_type", "requested_size"))

  if (nrow(snp_sub_c) > 0 && nrow(pc_sub_c) > 0 && nrow(win_defs_c) > 0) {
    # Fixed green/red/blue palette, one color per window definition (in the
    # same physical -> snp_count-ascending order used elsewhere in this
    # script), so a given window definition always gets the same color
    # across datasets/figures.
    track_colors <- c("green4", "red", "blue")

    compute_neg_log_p <- function(dt, pval_col = "p_value", stat_col = "statistic") {
      dt <- copy(dt)
      dt[, p_safe := pmax(get(pval_col), .Machine$double.xmin * 100)]
      dt[, neg_log_p := -log10(p_safe)]
      if (stat_col %in% names(dt)) {
        underflowed <- which(dt[[pval_col]] == 0 & !is.na(dt[[stat_col]]))
        if (length(underflowed) > 0) {
          z <- abs(dt[[stat_col]][underflowed])
          log_p <- log(2) + stats::pnorm(z, lower.tail = FALSE, log.p = TRUE)
          dt$neg_log_p[underflowed] <- -log_p / log(10)
        }
      }
      # Drop non-finite -log10(p) (e.g. Inf statistic of a degenerate fit),
      # which would otherwise break the secondary-axis break computation.
      dt <- dt[is.finite(neg_log_p)]
      dt
    }

    # Y-axis = raw p (natural scale, see build_manhattan_plot() above for the
    # rationale); highlighting below still uses the Bonferroni-adjusted p_adj.
    snp_plot_dt <- compute_neg_log_p(snp_sub_c[!is.na(p_value)])
    snp_plot_dt[["CHROM"]] <- factor(snp_plot_dt$CHROM, levels = chrom_order_compound)
    snp_plot_dt <- snp_plot_dt[!is.na(CHROM)]

    if (nrow(snp_plot_dt) > 0) {
      snp_y_max <- max(snp_plot_dt$neg_log_p, na.rm = TRUE) * 1.05
      anchor_layer_c <- chrom_extent_anchor_layer("CHROM", "POS", chrom_order_compound)

      for (wi in seq_len(nrow(win_defs_c))) {
        wt <- win_defs_c$window_type[wi]
        rs <- win_defs_c$requested_size[wi]
        rp <- win_defs_c$requested_step[wi]
        wdef_label <- sprintf("%s_sz%s_st%s", wt, rs, rp)
        sub_track <- pc_sub_c[window_type == wt & requested_size == rs & requested_step == rp]
        sub_track <- sub_track[is.finite(p_value)]
        if (nrow(sub_track) == 0) next
        sub_track <- compute_neg_log_p(sub_track)
        sub_track[["CHROM"]] <- factor(sub_track$CHROM, levels = chrom_order_compound)
        sub_track <- sub_track[!is.na(CHROM)]
        if (nrow(sub_track) == 0) next
        setorderv(sub_track, c("CHROM", "midpoint"))

        track_max <- max(sub_track$neg_log_p, na.rm = TRUE)
        if (!is.finite(track_max) || track_max <= 0) next
        # Rescale this window definition's -log10(p) onto the SAME visual
        # range as the SNP-wise background [0, snp_y_max]; the secondary
        # axis below inverts this transform to relabel the right-hand axis
        # back to the track's own true -log10(p) scale.
        sub_track[, display_y := neg_log_p / track_max * snp_y_max]

        # Bonferroni-significant PC1 windows (within this window definition)
        # are additionally highlighted with black circles, using the
        # ALREADY-Bonferroni-adjusted p_adj from stage 07 (so the highlighted
        # set matches 07_candidate_regions/ exactly), while the track itself
        # is drawn on the raw, natural -log10(p) scale.
        sub_track[, bonf_sig := p_adj < alpha_sig]
        n_sig_bonf_track <- sum(sub_track$bonf_sig, na.rm = TRUE)

        col <- track_colors[((wi - 1) %% length(track_colors)) + 1]

        p_compound <- ggplot() +
          geom_point(
            data = snp_plot_dt, aes(x = POS, y = neg_log_p),
             color="grey", size = 0.7, alpha = 0.6
          )
        if (!is.null(anchor_layer_c)) p_compound <- p_compound + anchor_layer_c
        p_compound <- p_compound +
          geom_line(data = sub_track, aes(x = midpoint, y = display_y), color = col, alpha = 0.7, linewidth = 0.4) +

          geom_point(data = sub_track, aes(x = midpoint, y = display_y), color = col, size = 0.8, alpha = 0.8) +
          geom_point(
            data = sub_track[bonf_sig == TRUE], aes(x = midpoint, y = display_y),
            shape = 21, color = "black", fill = NA, size = 2.2, stroke = 0.7
          ) +
          facet_grid(as.formula(". ~ CHROM"), scales = "free_x", space = "free_x") +

          scale_x_continuous(labels = function(x) format(x / 1e6, digits = 1)) +
          scale_y_continuous(
            name = expression(-log[10](p) ~ "(SNP-wise)"),
            limits = c(0, snp_y_max), expand = expansion(mult = c(0, 0.02)),
            sec.axis = sec_axis(~ . / snp_y_max * track_max,
              name = bquote(-log[10](p) ~ "(PC1, " * .(wdef_label) * ")")
            )
          ) +
          labs(x = "Genomic position (Mb)") +
          theme_bw(base_size = 11) +
          theme(
            panel.grid.minor = element_blank(),
            axis.text.x = element_text(size = 7, angle = 45, hjust = 1),
            strip.text = element_text(size = 9, face = "bold"),
            strip.background = element_rect(fill = "grey90"),
            axis.title.y.right = element_text(color = col),
            axis.text.y.right = element_text(color = col),
            axis.ticks.y.right = element_line(color = col),
            axis.line.y.right = element_line(color = col),
            plot.title = element_blank(),
            plot.subtitle = element_blank(),
            plot.background = element_rect(fill = "transparent", colour = NA),
            panel.background = element_rect(fill = "transparent", colour = NA),
            legend.background = element_rect(fill = "transparent", colour = NA),
            legend.box.background = element_rect(fill = "transparent", colour = NA)
          )

        fname <- paste0("compound_manhattan_pc1_", sanitize(chosen_focal), "_", sanitize(wdef_label))
        fig_rel <- save_plot(p_compound, fname, width = 18, height = 6, subdir = FIG_DIRS$compound_manhattan)
        cat("Wrote", fig_rel, "(*) [track:", wdef_label, "]\n")
      }
    }
  }
}



# ------------------------------------------------------------------------------
# 6. Scree plots for a sample of windows
#
# NOTE: deliberately NOT capped by the PC-axis plot limit (n_pcs) applied to
# the per-PC figures above - the scree plot shows the FULL eigenvalue
# spectrum per window, which is exactly the information used to CHOOSE the
# number of PCs (pca.pc_selection) in the first place. It is a single
# figure, so it also does not contribute to the file-count problem the
# sub-directory layout addresses.
# ------------------------------------------------------------------------------

eig_long_path <- file.path(cfg$paths$output_dir, "04_pca", "eigenvalues_long.tsv")
if (file.exists(eig_long_path)) {
  eig_long <- fread(eig_long_path)
  if (nrow(eig_long) > 0) {
    sample_windows <- unique(eig_long$window_id)
    sample_windows <- sample_windows[seq(1, length(sample_windows), by = max(1, floor(length(sample_windows) / 6)))][1:min(6, length(sample_windows))]
    scree_dt <- eig_long[window_id %in% sample_windows]
    p <- ggplot(scree_dt, aes(x = pc, y = variance_proportion)) +
      geom_col(fill = "steelblue") +
      facet_wrap(~window_id, scales = "free_x", labeller = label_wrap_gen(width = 22)) +
      labs(x = "Principal component", y = "Variance explained", title = "Scree plots (sample of windows)")
    fig_rel <- save_plot(p, "scree_plots_sample", width = 12, height = 8, subdir = FIG_DIRS$scree)
    cat("Wrote", fig_rel, ".*\n")
  }
}

# ------------------------------------------------------------------------------
# 7. PC-score trajectory plots across generations and treatments - one
#    SEPARATE figure PER WINDOW DEFINITION (window_type x requested_size x
#    requested_step) x PC (top 12 windows for that window definition x PC,
#    ranked by p-value, faceted into one figure per focal_term x window
#    definition x PC). PCs are never mixed within a figure, and windows from
#    different window definitions are never mixed within a figure either -
#    the window definition is always encoded in the output filename (see
#    fname below) so it is unambiguous which window-size combination each
#    figure is based on. Each facet panel is labeled with the window's
#    genomic position (CHROM:start-end), not just its window_id, so it is
#    immediately clear WHERE in the genome each trajectory comes from.
#    Treatment (and replicate) values are always coerced to factors for the
#    color/grouping aesthetics, even if numerically encoded in the metadata,
#    so that they are treated as categorical grouping variables rather than
#    continuous covariates.
#
#    In addition, for the single TOP-RANKED (rank 1) window of each
#    focal_term x window definition x PC combination, a companion figure is
#    produced showing allele-frequency trajectories (same generation x
#    treatment layout) for the top 9 SNPs (ranked by SNP-wise p-value, same
#    focal term) located within that top window, giving SNP-level
#    resolution underneath the window-level PC-score signal.
# ------------------------------------------------------------------------------
pc_res_path <- file.path(cfg$paths$output_dir, "05_pc_models", "pc_model_results.tsv")
scores_path <- file.path(cfg$paths$output_dir, "04_pca", "pc_scores_long.tsv")
if (file.exists(pc_res_path) && file.exists(scores_path)) {
  pc_res <- fread(pc_res_path)
  # Rows with NA p_value (non-converged fits only) are simply excluded
  # from the ranking/labeling of trajectory-plot panels below (see
  # fill_raw_pvalue_fallback() above, now a no-op pass-through) rather
  # than substituting an unreliable raw statistic.
  pc_res <- fill_raw_pvalue_fallback(pc_res)
  scores_long <- fread(scores_path)
  filt_rds <- file.path(cfg$paths$output_dir, "01_filtered_data", "filtered_data.rds")
  if (nrow(pc_res) > 0 && file.exists(filt_rds)) {
    d <- readRDS(filt_rds)
    meta <- as.data.table(d$metadata)
    af_traj <- d$af

    has_focal_res <- "focal_term" %in% names(pc_res)
    focal_terms_res <- if (has_focal_res) unique(pc_res$focal_term) else NA_character_
    # Only the first max_pcs_plotted PCs (numeric order) get trajectory
    # figures - see the "Maximum number of PC axes to ILLUSTRATE" block.
    pc_names_res <- order_and_limit_pcs(unique(pc_res$pc))

    n_top_windows <- 12L
    n_top_snps <- 9L

    # Window position columns (CHROM/start/end/midpoint), one row per
    # window_id, used to build the "CHROM:start-end" facet-panel label.
    has_win_pos <- all(c("CHROM", "start", "end") %in% names(pc_res))
    win_pos_dt <- if (has_win_pos) unique(pc_res[, .(window_id, CHROM, start, end)]) else NULL

    # Window definitions (window_type x requested_size x requested_step)
    # present in the PC-model results, used to split the trajectory
    # figures (and their SNP-level companion figures) into one set per
    # window definition, exactly mirroring the PCA-window Manhattan/track
    # figures above.
    has_win_def <- all(c("window_type", "requested_size", "requested_step") %in% names(pc_res))
    win_defs_res <- if (has_win_def) unique(pc_res[, .(window_type, requested_size, requested_step)]) else data.table(window_type = NA_character_, requested_size = NA, requested_step = NA)

    for (ft in focal_terms_res) {
      sub_res_ft0 <- if (has_focal_res && !is.na(ft)) pc_res[focal_term == ft] else pc_res
      sub_res_ft0 <- sub_res_ft0[!is.na(p_value)]
      # Only the top windows ON THE FOCAL CHROMOSOMAL ARMS are shown
      # (plotting.trajectory_chroms, defaulting to plotting.chroms): the
      # window ranking below is genome-wide, so without this restriction
      # the top-12 panels would often be filled by small unplaced
      # scaffolds instead of the chromosome arms the analysis focuses on.
      # The same restricted set feeds the SNP-level companion figure.
      sub_res_ft0 <- restrict_to_focal_arms(sub_res_ft0, what = "PC-score/SNP-level trajectory (focal term)")
      if (nrow(sub_res_ft0) == 0) next

      # Same-focal-term SNP-wise results, used below to rank the top 9 SNPs
      # within each PC's top-ranked window.
      snp_dt_ft <- NULL
      if (exists("snp_dt") && nrow(snp_dt) > 0) {
        snp_dt_ft <- if ("focal_term" %in% names(snp_dt) && !is.na(ft)) snp_dt[focal_term == ft] else copy(snp_dt)
        snp_dt_ft <- snp_dt_ft[!is.na(p_value)]
      }

      for (wi in seq_len(nrow(win_defs_res))) {
        wt <- win_defs_res$window_type[wi]
        rs <- win_defs_res$requested_size[wi]
        rp <- win_defs_res$requested_step[wi]
        wdef_label <- if (has_win_def) sprintf("%s_sz%s_st%s", wt, rs, rp) else NA_character_
        sub_res_ft <- if (has_win_def) sub_res_ft0[window_type == wt & requested_size == rs & requested_step == rp] else sub_res_ft0
        if (nrow(sub_res_ft) == 0) next

      for (pcn in pc_names_res) {
        sub_res <- sub_res_ft[pc == pcn]
        if (nrow(sub_res) == 0) next

        top_n <- sub_res[order(p_value)][seq_len(min(n_top_windows, .N))]
        if (nrow(top_n) == 0) next

        traj_list <- list()
        for (i in seq_len(nrow(top_n))) {
          wid <- top_n$window_id[i]
          pval_i <- top_n$p_value[i]
          sub_scores <- scores_long[window_id == wid, c("Sample", pcn), with = FALSE]
          if (nrow(sub_scores) == 0) next
          setnames(sub_scores, pcn, "score")
          plot_df_i <- merge(sub_scores, meta, by.x = "Sample", by.y = d$id_col)

          # Build a "CHROM:start-end" window-position label for the facet
          # header, falling back to the window_id if position columns are
          # unavailable for some reason.
          win_label <- wid
          if (!is.null(win_pos_dt)) {
            wp <- win_pos_dt[window_id == wid]
            if (nrow(wp) > 0) {
              win_label <- sprintf(
                "%s:%s-%s", wp$CHROM[1],
                format(wp$start[1], big.mark = ",", scientific = FALSE),
                format(wp$end[1], big.mark = ",", scientific = FALSE)
              )
            }
          }

          plot_df_i[, panel_label := sprintf("%s\np=%.2e (rank %d)", win_label, pval_i, i)]
          plot_df_i[, panel_rank := i]
          traj_list[[length(traj_list) + 1]] <- plot_df_i
        }
        if (length(traj_list) == 0) next
        plot_df <- rbindlist(traj_list, use.names = TRUE, fill = TRUE)
        plot_df[, panel_label := factor(panel_label, levels = unique(panel_label[order(panel_rank)]))]

        gen_col <- cfg$samples$generation_col
        # treatment_col may list multiple crossed treatment factors (e.g.
        # c("bacterial","viral")); combine them into a single interaction
        # factor for the color aesthetic so every distinct treatment
        # combination gets its own color. Treatment (and replicate) columns
        # are ALWAYS coerced to factor(), even if numerically encoded (e.g.
        # 0/1), so they are treated as categorical grouping variables.
        treat_cols <- cfg$samples$treatment_col
        rep_col <- cfg$samples$replicate_col

        for (cc in unique(c(treat_cols, rep_col))) {
          if (!is.null(cc) && nzchar(cc) && cc %in% names(plot_df)) {
            plot_df[[cc]] <- factor(plot_df[[cc]])
          }
        }

        if (length(treat_cols) > 1) {
          plot_df[, .Treatment_combined := do.call(interaction, c(lapply(treat_cols, function(cc) plot_df[[cc]]), sep = "."))]
          treat_col_use <- ".Treatment_combined"
          treat_label <- paste(treat_cols, collapse = " x ")
        } else {
          treat_col_use <- treat_cols[1]
          treat_label <- treat_cols[1]
        }
        plot_df[[treat_col_use]] <- factor(plot_df[[treat_col_use]])

        p <- ggplot(plot_df, aes(
          x = .data[[gen_col]], y = score, color = .data[[treat_col_use]],
          group = interaction(.data[[treat_col_use]], .data[[rep_col]])
        )) +
          geom_line(alpha = 0.6) +
          geom_point(size = 0.8) +
          # label_wrap_gen() wraps long facet strip labels (window position +
          # p-value + rank) onto multiple lines instead of letting ggplot
          # silently truncate/overflow them within the narrow facet strips.
          facet_wrap(~panel_label, scales = "free_y", labeller = label_wrap_gen(width = 22)) +
          labs(
            x = "Generation", y = paste(pcn, "score"), color = treat_label,
            title = paste0(
              "Top ", length(traj_list), " candidate window PC-score trajectories (", pcn, ")",
              if (has_focal_res && !is.na(ft)) paste0(" (focal term: ", ft, ")") else ""
            )
          ) +
          theme(strip.text = element_text(size = 8, face = "bold"))
        fname <- paste0(
          "pc_score_trajectory_top_windows_",
          if (has_win_def && !is.na(wdef_label)) paste0(sanitize(wdef_label), "_") else "",
          sanitize(pcn),
          if (has_focal_res && !is.na(ft)) paste0("_", sanitize(ft)) else ""
        )
        fig_rel <- save_plot(p, fname, width = 18, height = 12,
                             subdir = wdef_subdir(FIG_DIRS$pc_trajectories, if (has_win_def) wdef_label else NA))
        cat("Wrote", fig_rel, "(*)\n")

        # --------------------------------------------------------------
        # SNP-level companion figure: allele-frequency trajectories (same
        # generation x treatment layout as the PC-score trajectory plot
        # above) for the top 9 SNPs (by SNP-wise p-value, same focal term)
        # located within the SINGLE TOP-RANKED (rank 1) window of this
        # focal_term x window definition x PC combination.
        # --------------------------------------------------------------
        if (!is.null(snp_dt_ft) && nrow(snp_dt_ft) > 0 && !is.null(af_traj) && !is.null(win_pos_dt)) {
          top1 <- top_n[1, ]
          wp1 <- win_pos_dt[window_id == top1$window_id[1]]
          if (nrow(wp1) > 0) {
            snp_in_win <- snp_dt_ft[CHROM == wp1$CHROM[1] & POS >= wp1$start[1] & POS <= wp1$end[1]]
            snp_in_win <- snp_in_win[order(p_value)][seq_len(min(n_top_snps, .N))]
            if (nrow(snp_in_win) > 0) {
              af_idx <- which(af_traj$CHROM_ == wp1$CHROM[1] & af_traj$POS_ %in% snp_in_win$POS)
              if (length(af_idx) > 0) {
                af_sub <- af_traj[af_idx, c("POS_", d$sample_cols), with = FALSE]
                af_long <- melt(af_sub, id.vars = "POS_", variable.name = "Sample", value.name = "AF")
                af_long <- merge(af_long, meta, by.x = "Sample", by.y = d$id_col)
                af_long <- merge(af_long, snp_in_win[, .(POS, p_value)], by.x = "POS_", by.y = "POS")

                af_long[, panel_rank := frank(p_value, ties.method = "min")]
                # Position on its own line, p-value/rank on the next: avoids
                # label_wrap_gen() splitting the parenthesised "(p=..., rank
                # N)" suffix across an awkward third line.
                af_long[, panel_label := sprintf("%s:%s\np=%.2e (rank %d)", wp1$CHROM[1], format(POS_, big.mark = ",", scientific = FALSE), p_value, panel_rank)]
                af_long[, panel_label := factor(panel_label, levels = unique(panel_label[order(panel_rank)]))]

                # Reuse the same Generation/Treatment/Replicate column setup
                # (gen_col, treat_cols, rep_col, treat_col_use, treat_label)
                # already established above for the PC-score trajectory
                # plot, so both figures use identical grouping/coloring.
                for (cc in unique(c(treat_cols, rep_col))) {
                  if (!is.null(cc) && nzchar(cc) && cc %in% names(af_long)) {
                    af_long[[cc]] <- factor(af_long[[cc]])
                  }
                }
                if (length(treat_cols) > 1) {
                  af_long[, .Treatment_combined := do.call(interaction, c(lapply(treat_cols, function(cc) af_long[[cc]]), sep = "."))]
                }
                af_long[[treat_col_use]] <- factor(af_long[[treat_col_use]])

                p_snp <- ggplot(af_long, aes(
                  x = .data[[gen_col]], y = AF, color = .data[[treat_col_use]],
                  group = interaction(.data[[treat_col_use]], .data[[rep_col]])
                )) +
                  geom_line(alpha = 0.6) +
                  geom_point(size = 0.8) +
                  facet_wrap(~panel_label, scales = "free_y", labeller = label_wrap_gen(width = 14)) +
                  labs(
                    x = "Generation", y = "Allele frequency", color = treat_label,
                    title = paste0(
                      "Top ", nrow(snp_in_win), " SNP allele-frequency trajectories \u2014 top ", pcn, " window",
                      if (has_win_def && !is.na(wdef_label)) paste0(" (", wdef_label, ")") else "",
                      if (has_focal_res && !is.na(ft)) paste0(" (focal term: ", ft, ")") else ""
                    )
                  ) +
                  theme(strip.text = element_text(size = 7, face = "bold"))
                fname_snp <- paste0(
                  "snp_af_trajectory_top_window_",
                  if (has_win_def && !is.na(wdef_label)) paste0(sanitize(wdef_label), "_") else "",
                  sanitize(pcn),
                  if (has_focal_res && !is.na(ft)) paste0("_", sanitize(ft)) else ""
                )
                fig_rel <- save_plot(p_snp, fname_snp, width = 12, height = 10,
                                   subdir = wdef_subdir(FIG_DIRS$snp_trajectories, if (has_win_def) wdef_label else NA))
                cat("Wrote", fig_rel, "(*)\n")
              }
            }
          }
        }
      }
      }
    }
  }
}

# ------------------------------------------------------------------------------
# 7b. PC-score trajectory plots per generic treatment-specific temporal
# slope CONTRAST, mirroring section 7 above exactly (top 12 windows per
# window definition x PC x contrast, plus the SNP-level companion figure
# for the top-ranked window), sourced from pc_contrasts.tsv /
# snpwise_contrasts.tsv (RAW, pre-multiple-testing-correction, matching the
# convention used for the focal_term-based trajectory ranking above). Reuses
# scores_long / meta / af_traj / win_pos_dt / gen_col / treat_cols / rep_col
# already established above. No-op if model.contrasts is not configured.
# ------------------------------------------------------------------------------
pc_ct_res_path <- file.path(cfg$paths$output_dir, "05_pc_models", "pc_contrasts.tsv")
snp_ct_res_path <- file.path(cfg$paths$output_dir, "02_snp_models", "snpwise_contrasts.tsv")
if (file.exists(pc_ct_res_path) && file.exists(scores_path) && exists("scores_long") && exists("meta") && exists("d")) {
  pc_ct_res <- fread(pc_ct_res_path)
  # Guard against a zero-row/zero-column file (model.contrasts not
  # configured - see run_pc_models.R/run_snpwise_models.R), which reads
  # back as a column-less data.table.
  if ("p_value" %in% names(pc_ct_res)) pc_ct_res <- pc_ct_res[!is.na(p_value)] else pc_ct_res <- data.table()
  if (nrow(pc_ct_res) > 0) {
    # Only the top windows ON THE FOCAL CHROMOSOMAL ARMS are shown (see the
    # matching restriction applied to the focal-term trajectory loop above):
    # the per-contrast/per-PC window ranking below is genome-wide, so
    # without this restriction the top-12 panels would often be filled by
    # small unplaced scaffolds instead of the chromosome arms the analysis
    # focuses on.
    pc_ct_res <- restrict_to_focal_arms(pc_ct_res, what = "PC-score/SNP-level trajectory (contrast)")
  }
  if (nrow(pc_ct_res) > 0) {
    snp_ct_res_raw <- if (file.exists(snp_ct_res_path)) fread(snp_ct_res_path) else data.table()
    snp_ct_res <- if ("p_value" %in% names(snp_ct_res_raw)) snp_ct_res_raw[!is.na(p_value)] else data.table()
    # Only the first max_pcs_plotted PCs (numeric order) get contrast
    # trajectory figures - see the "Maximum number of PC axes to
    # ILLUSTRATE" block above.
    pc_names_ct_res <- order_and_limit_pcs(unique(pc_ct_res$pc))
    win_pos_dt_ct <- if (all(c("CHROM", "start", "end") %in% names(pc_ct_res))) unique(pc_ct_res[, .(window_id, CHROM, start, end)]) else win_pos_dt
    win_defs_ct_res <- unique(pc_ct_res[, .(window_type, requested_size, requested_step)])

    for (ctn in unique(pc_ct_res$contrast)) {
      sub_ct0 <- pc_ct_res[contrast == ctn]
      if (nrow(sub_ct0) == 0) next
      snp_ct_ctn <- if (nrow(snp_ct_res) > 0) snp_ct_res[contrast == ctn] else data.table()

      for (wi in seq_len(nrow(win_defs_ct_res))) {
        wt <- win_defs_ct_res$window_type[wi]; rs <- win_defs_ct_res$requested_size[wi]; rp <- win_defs_ct_res$requested_step[wi]
        wdef_label_ct <- sprintf("%s_sz%s_st%s", wt, rs, rp)
        sub_ct <- sub_ct0[window_type == wt & requested_size == rs & requested_step == rp]
        if (nrow(sub_ct) == 0) next

        for (pcn in pc_names_ct_res) {
          sub_pc_ct <- sub_ct[pc == pcn]
          if (nrow(sub_pc_ct) == 0) next
          top_n_ct <- sub_pc_ct[order(p_value)][seq_len(min(12L, .N))]
          if (nrow(top_n_ct) == 0) next

          traj_list_ct <- list()
          for (i in seq_len(nrow(top_n_ct))) {
            wid <- top_n_ct$window_id[i]; pval_i <- top_n_ct$p_value[i]
            sub_scores <- scores_long[window_id == wid, c("Sample", pcn), with = FALSE]
            if (nrow(sub_scores) == 0) next
            setnames(sub_scores, pcn, "score")
            plot_df_i <- merge(sub_scores, meta, by.x = "Sample", by.y = d$id_col)
            win_label <- wid
            wp <- win_pos_dt_ct[window_id == wid]
            if (nrow(wp) > 0) {
              win_label <- sprintf("%s:%s-%s", wp$CHROM[1], format(wp$start[1], big.mark = ",", scientific = FALSE), format(wp$end[1], big.mark = ",", scientific = FALSE))
            }
            plot_df_i[, panel_label := sprintf("%s\np=%.2e (rank %d)", win_label, pval_i, i)]
            plot_df_i[, panel_rank := i]
            traj_list_ct[[length(traj_list_ct) + 1]] <- plot_df_i
          }
          if (length(traj_list_ct) == 0) next
          plot_df_ct <- rbindlist(traj_list_ct, use.names = TRUE, fill = TRUE)
          plot_df_ct[, panel_label := factor(panel_label, levels = unique(panel_label[order(panel_rank)]))]

          gen_col_ct <- cfg$samples$generation_col
          treat_cols_ct <- cfg$samples$treatment_col
          rep_col_ct <- cfg$samples$replicate_col
          for (cc in unique(c(treat_cols_ct, rep_col_ct))) {
            if (!is.null(cc) && nzchar(cc) && cc %in% names(plot_df_ct)) plot_df_ct[[cc]] <- factor(plot_df_ct[[cc]])
          }
          if (length(treat_cols_ct) > 1) {
            plot_df_ct[, .Treatment_combined := do.call(interaction, c(lapply(treat_cols_ct, function(cc) plot_df_ct[[cc]]), sep = "."))]
            treat_col_use_ct <- ".Treatment_combined"; treat_label_ct <- paste(treat_cols_ct, collapse = " x ")
          } else {
            treat_col_use_ct <- treat_cols_ct[1]; treat_label_ct <- treat_cols_ct[1]
          }
          plot_df_ct[[treat_col_use_ct]] <- factor(plot_df_ct[[treat_col_use_ct]])

          p_ct <- ggplot(plot_df_ct, aes(
            x = .data[[gen_col_ct]], y = score, color = .data[[treat_col_use_ct]],
            group = interaction(.data[[treat_col_use_ct]], .data[[rep_col_ct]])
          )) +
            geom_line(alpha = 0.6) + geom_point(size = 0.8) +
            facet_wrap(~panel_label, scales = "free_y", labeller = label_wrap_gen(width = 22)) +
            labs(x = "Generation", y = paste(pcn, "score"), color = treat_label_ct,
                 title = paste0("Top ", length(traj_list_ct), " candidate window PC-score trajectories (", pcn, ") \u2014 contrast: ", ctn)) +
            theme(strip.text = element_text(size = 8, face = "bold"))
          fname_ct <- paste0("pc_score_trajectory_top_windows_contrast_", sanitize(wdef_label_ct), "_", sanitize(pcn), "_", sanitize(ctn))
          fig_rel <- save_plot(p_ct, fname_ct, width = 18, height = 12,
                               subdir = wdef_subdir(FIG_DIRS$pc_trajectories_contrast, wdef_label_ct))
          cat("Wrote", fig_rel, "(*)\n")

          # SNP-level companion figure for the top-ranked (rank 1) window
          if (nrow(snp_ct_ctn) > 0 && !is.null(af_traj)) {
            top1_ct <- top_n_ct[1, ]
            wp1_ct <- win_pos_dt_ct[window_id == top1_ct$window_id[1]]
            if (nrow(wp1_ct) > 0) {
              snp_in_win_ct <- snp_ct_ctn[CHROM == wp1_ct$CHROM[1] & POS >= wp1_ct$start[1] & POS <= wp1_ct$end[1]]
              snp_in_win_ct <- snp_in_win_ct[order(p_value)][seq_len(min(9L, .N))]
              if (nrow(snp_in_win_ct) > 0) {
                af_idx_ct <- which(af_traj$CHROM_ == wp1_ct$CHROM[1] & af_traj$POS_ %in% snp_in_win_ct$POS)
                if (length(af_idx_ct) > 0) {
                  af_sub_ct <- af_traj[af_idx_ct, c("POS_", d$sample_cols), with = FALSE]
                  af_long_ct <- melt(af_sub_ct, id.vars = "POS_", variable.name = "Sample", value.name = "AF")
                  af_long_ct <- merge(af_long_ct, meta, by.x = "Sample", by.y = d$id_col)
                  af_long_ct <- merge(af_long_ct, snp_in_win_ct[, .(POS, p_value)], by.x = "POS_", by.y = "POS")
                  af_long_ct[, panel_rank := frank(p_value, ties.method = "min")]
                  af_long_ct[, panel_label := sprintf("%s:%s\np=%.2e (rank %d)", wp1_ct$CHROM[1], format(POS_, big.mark = ",", scientific = FALSE), p_value, panel_rank)]
                  af_long_ct[, panel_label := factor(panel_label, levels = unique(panel_label[order(panel_rank)]))]
                  for (cc in unique(c(treat_cols_ct, rep_col_ct))) {
                    if (!is.null(cc) && nzchar(cc) && cc %in% names(af_long_ct)) af_long_ct[[cc]] <- factor(af_long_ct[[cc]])
                  }
                  if (length(treat_cols_ct) > 1) {
                    af_long_ct[, .Treatment_combined := do.call(interaction, c(lapply(treat_cols_ct, function(cc) af_long_ct[[cc]]), sep = "."))]
                  }
                  af_long_ct[[treat_col_use_ct]] <- factor(af_long_ct[[treat_col_use_ct]])
                  p_snp_ct <- ggplot(af_long_ct, aes(
                    x = .data[[gen_col_ct]], y = AF, color = .data[[treat_col_use_ct]],
                    group = interaction(.data[[treat_col_use_ct]], .data[[rep_col_ct]])
                  )) +
                    geom_line(alpha = 0.6) + geom_point(size = 0.8) +
                    facet_wrap(~panel_label, scales = "free_y", labeller = label_wrap_gen(width = 14)) +
                    labs(x = "Generation", y = "Allele frequency", color = treat_label_ct,
                         title = paste0("Top ", nrow(snp_in_win_ct), " SNP allele-frequency trajectories \u2014 top ", pcn, " window \u2014 contrast: ", ctn)) +
                    theme(strip.text = element_text(size = 7, face = "bold"))
                  fname_snp_ct <- paste0("snp_af_trajectory_top_window_contrast_", sanitize(wdef_label_ct), "_", sanitize(pcn), "_", sanitize(ctn))
                  fig_rel <- save_plot(p_snp_ct, fname_snp_ct, width = 12, height = 10,
                                     subdir = wdef_subdir(FIG_DIRS$snp_trajectories_contrast, wdef_label_ct))
                  cat("Wrote", fig_rel, "(*)\n")
                }
              }
            }
          }
        }
      }
    }
  }
}


# ------------------------------------------------------------------------------
# 8. Heatmap of allele-frequency trajectories for the top candidate region
# ------------------------------------------------------------------------------
cand_path <- file.path(cfg$paths$output_dir, "07_candidate_regions", "candidate_regions.tsv")

if (file.exists(cand_path) && file.exists(filt_rds <- file.path(cfg$paths$output_dir, "01_filtered_data", "filtered_data.rds"))) {
  cand <- fread(cand_path)
  if (nrow(cand) > 0) {
    top_region <- cand[order(best_p_adj)][1, ]
    d <- readRDS(filt_rds)
    af <- d$af
    idx <- which(af$CHROM_ == top_region$CHROM[1] & af$POS_ >= top_region$region_start[1] & af$POS_ <= top_region$region_end[1])
    if (length(idx) > 0) {
      sub <- af[idx, c("POS_", d$sample_cols), with = FALSE]
      long <- melt(sub, id.vars = "POS_", variable.name = "Sample", value.name = "AF")
      p <- ggplot(long, aes(x = Sample, y = factor(POS_), fill = AF)) +
        geom_tile() +
        scale_fill_viridis_c(name = "Allele\nfrequency") +
        labs(x = "Sample", y = "Position", title = paste(
          "Allele-frequency heatmap:", top_region$CHROM[1],
          top_region$region_start[1], "-", top_region$region_end[1]
        )) +
        theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 6), axis.text.y = element_text(size = 5))
      fig_rel <- save_plot(p, "heatmap_top_candidate_region", width = 10, height = 8, subdir = FIG_DIRS$candidate_regions)
      cat("Wrote", fig_rel, ".*\n")
    }
  }
}

# ------------------------------------------------------------------------------
# 10. Overlap between SNP-wise and PCA-based candidate regions
# ------------------------------------------------------------------------------

if (file.exists(cand_path)) {
  cand <- fread(cand_path)
  if (nrow(cand) > 0) {
    p <- ggplot(cand, aes(x = dimensionality_class, fill = snp_overlap_class)) +
      geom_bar(position = "stack") +
      labs(
        x = "Dimensionality class", y = "Number of candidate regions",
        fill = "SNP overlap class", title = "Overlap between SNP-wise and PCA-based candidate regions"
      )
    if ("focal_term" %in% names(cand)) {
      p <- p + facet_wrap(~focal_term)
    }
    fig_rel <- save_plot(p, "overlap_snpwise_vs_pca", width = 7, height = 5, subdir = FIG_DIRS$candidate_regions)
    cat("Wrote", fig_rel, ".*\n")
  }
}

cat("Stage 09 complete. Output:", out_dir, "\n")
quit(status = 0)
