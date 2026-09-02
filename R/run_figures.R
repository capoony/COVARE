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
# comparison across window sizes; bootstrap stability plot; overlap between
# SNP-wise and PCA-based candidate regions.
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

save_plot <- function(p, name, width = 18, height = 6,dpi=300,scale = 0.5) {
  for (fmt in formats) {
    ggsave(file.path(out_dir, paste0(name, ".", fmt)), plot = p, width = width*scale, height = height*scale,dpi=dpi, limitsize = FALSE)
  }
}

sanitize <- function(x) gsub("[^A-Za-z0-9]+", "_", x)

title_case <- function(x) {
  paste0(toupper(substring(x, 1, 1)), substring(x, 2))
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


cat("=== HaplotypePCA :: Stage 09 - Figures ===\n")


theme_set(theme_bw(base_size = 11))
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
# -log10(p) values are plotted UNCAPPED (full range, no artificial ceiling),
# and a Bonferroni threshold line is drawn, with SNPs/windows surpassing the
# Bonferroni threshold highlighted as red triangles. The y-axis label
# includes the focal-term name (y_axis_label) so it is immediately clear
# which test the plot refers to.
#
# When connect_points = TRUE (used for PCA-window Manhattan plots), the
# -log10(p) values are additionally connected by a thin line within each
# chromosome (ordered by genomic position), in addition to being drawn as
# points, to make it easier to visually track the outcome-statistic profile
# across consecutive windows.
#
# IMPORTANT (avoiding an artificial -log10(p) ceiling around ~300): very
# small p-values can underflow to an exact double-precision 0 (p_value ==
# 0). Naively computing -log10(pmax(p_value, .Machine$double.xmin)) would
# then clip ALL such SNPs/windows to the SAME value
# (-log10(.Machine$double.xmin) ~ 307.65), artificially truncating the most
# extreme signals to a flat ceiling around -log10(p) = 300. When a Wald
# test-statistic column (stat_col, default "statistic") is present, any row
# with an underflowed p_value == 0 has its -log10(p) recomputed directly
# from the test statistic using pnorm(..., log.p = TRUE) (which operates in
# log-space and does not suffer the same underflow), so extremely
# significant SNPs/windows are shown at their true, uncapped height rather
# than all being clipped to one ceiling value.
#
# NOTE: as of this pipeline version, degenerate/unreliable model fits
# (non-converged and/or singular boundary fits - see lib_models.R) already
# have their p_value/statistic set to NA at the modeling stage, so such
# artefactual extreme values should no longer reach this plotting function
# in the first place; the uncapping logic below still applies to any
# genuinely-underflowed p-values from reliable fits.
# ------------------------------------------------------------------------------
build_manhattan_plot <- function(dt, chrom_col = "CHROM", pos_col = "POS", pval_col = "p_value",
                                 stat_col = "statistic", chrom_order, title = "", subtitle_extra = "",
                                 y_axis_label = NULL, connect_points = FALSE,
                                 sig_color = "red", sig_shape = 17, highlight_sig = TRUE) {
  dt <- copy(dt)
  dt <- dt[!is.na(get(pval_col))]
  if (nrow(dt) == 0) {
    return(NULL)
  }

  dt[[chrom_col]] <- factor(dt[[chrom_col]], levels = chrom_order)
  dt <- dt[!is.na(get(chrom_col))]
  # Ensure rows are ordered by genomic position within each chromosome so
  # that, when connect_points = TRUE, the connecting line follows genomic
  # order rather than the (arbitrary) row order of dt.
  setorderv(dt, c(chrom_col, pos_col))

  dt[, p_safe := pmax(get(pval_col), .Machine$double.xmin * 100)]
  dt[, neg_log_p := -log10(p_safe)]

  # Uncap -log10(p) for rows where p_value underflowed to exact 0, using the
  # Wald test statistic (computed in log-space via pnorm) instead of the
  # flat-ceiling fallback above - see note above.
  if (stat_col %in% names(dt)) {
    underflowed <- which(dt[[pval_col]] == 0 & !is.na(dt[[stat_col]]))
    if (length(underflowed) > 0) {
      z <- abs(dt[[stat_col]][underflowed])
      log_p <- log(2) + stats::pnorm(z, lower.tail = FALSE, log.p = TRUE)
      dt$neg_log_p[underflowed] <- -log_p / log(10)
    }
  }

  dt[, significant := get(pval_col) < alpha_sig]

  n_sig <- sum(dt$significant, na.rm = TRUE)
  bonf_thresh_p <- alpha_sig / nrow(dt)
  dt[, bonf_sig := get(pval_col) < bonf_thresh_p]
  n_sig_bonf <- sum(dt$bonf_sig, na.rm = TRUE)
  bonf_thresh <- -log10(bonf_thresh_p)

  y_lab <- if (!is.null(y_axis_label)) bquote(-log[10](p) ~ "[" * .(y_axis_label) * "]") else expression(-log[10](p))

  p <- ggplot(dt, aes(x = .data[[pos_col]], y = neg_log_p))
  if (isTRUE(connect_points)) {
    # Connect consecutive -log10(p) values (e.g. across PCA windows) with a
    # thin line per chromosome, drawn underneath the points/highlighting.
    p <- p + geom_line(color = "grey50", alpha = 0.6, linewidth = 0.4)
  }
  # Bonferroni-significant points are highlighted using the configurable
  # sig_color/sig_shape (default: red triangles for SNP-wise plots; PCA-
  # window Manhattan plots use blue circles - see call sites below - to
  # visually distinguish PCA-based signals from SNP-wise signals).
  sig_shape_name <- if (identical(sig_shape, 17)) "triangles" else if (identical(sig_shape, 21)) "circles" else "points"

  anchor_layer <- chrom_extent_anchor_layer(chrom_col, pos_col, chrom_order)

  if (isTRUE(highlight_sig)) {
    p <- p +
      geom_point(data = dt[bonf_sig == FALSE], color = "grey30", size = 0.8, alpha = 0.3) +
      geom_point(data = dt[bonf_sig == TRUE], color = sig_color, fill = sig_color, size = 1.4, alpha = 0.9, shape = sig_shape)
  } else {
    # SNPs plotted uniformly in grey with 70% transparency (alpha = 0.3).
    p <- p +
      geom_point(color = "grey30", size = 0.8, alpha = 0.3)
  }
  if (!is.null(anchor_layer)) p <- p + anchor_layer

  subtitle_txt <- if (isTRUE(highlight_sig)) {
    paste0(
      subtitle_extra, "Sig. (p<", alpha_sig, "): ", n_sig, " / ", nrow(dt),
      " ; Bonferroni (highlighted as ", sig_color, " ", sig_shape_name, "): ", n_sig_bonf
    )
  } else {
    paste0(
      subtitle_extra, "Sig. (p<", alpha_sig, "): ", n_sig, " / ", nrow(dt),
      " ; Bonferroni threshold: ", n_sig_bonf, " (not highlighted)"
    )
  }

  hline_color <- if (isTRUE(highlight_sig)) sig_color else "black"

  p <- p +
    geom_hline(yintercept = bonf_thresh, linetype = "dashed", color = hline_color, alpha = 0.5, linewidth = 0.5) +
    facet_grid(as.formula(paste(". ~", chrom_col)), scales = "free_x", space = "free_x") +
    scale_x_continuous(labels = function(x) format(x / 1e6, digits = 1)) +
    scale_y_continuous(name = y_lab, expand = expansion(mult = c(0, 0.05))) +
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
      strip.background = element_rect(fill = "grey90")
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
      strip.background = element_rect(fill = "grey90")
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
      p <- build_manhattan_plot(
        sub,
        chrom_col = "CHROM", pos_col = "POS", pval_col = "p_value",
        chrom_order = chrom_order,
        title = paste0("SNP-wise Manhattan plot", if (!is.na(ft)) paste0(" \u2014 focal term: ", ft) else ""),
        subtitle_extra = "",
        y_axis_label = if (!is.na(ft)) ft else "SNP-wise",
        # SNP-wise Manhattan plots: do NOT highlight Bonferroni-significant
        # SNPs (no red triangles) - all SNPs are plotted uniformly in grey.
        highlight_sig = FALSE
      )
      if (!is.null(p)) {
        fname <- if (!is.na(ft)) paste0("manhattan_snpwise_", sanitize(ft)) else "manhattan_snpwise"
        save_plot(p, fname, width = 18, height = 6)
        cat("Wrote", fname, "(*)\n")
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
  # Rows with NA p_value (non-converged fits only) are simply omitted
  # downstream, leaving a gap in the PCA-window Manhattan/track/trajectory
  # figures rather than substituting an unreliable raw statistic (see
  # fill_raw_pvalue_fallback() above, now a no-op pass-through). p_adj /
  # multiple-testing correction upstream is unaffected.
  pc_dt <- fill_raw_pvalue_fallback(pc_dt)
  if (nrow(pc_dt) > 0) {
    chrom_order <- get_chrom_order(unique(pc_dt$CHROM))
    has_focal_pc <- "focal_term" %in% names(pc_dt)
    focal_terms_pc <- if (has_focal_pc) unique(pc_dt$focal_term) else NA_character_

    win_defs <- unique(pc_dt[, .(window_type, requested_size, requested_step)])
    pc_names <- sort(unique(pc_dt$pc))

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
          pc_one <- pc_sub[pc == pcn, .(window_id, CHROM, midpoint, p_value, statistic)]
          pc_one <- pc_one[is.finite(p_value)]
          if (nrow(pc_one) == 0) next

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
            # Highlight Bonferroni-significant PCA windows as blue circles
            # (rather than the default red triangles used for SNP-wise
            # Manhattan plots), to visually distinguish PCA-based signals.
            sig_color = "blue", sig_shape = 21
          )

          if (!is.null(p)) {
            fname <- paste0(
              "manhattan_pca_windows_", sanitize(wdef_label), "_", sanitize(pcn),
              if (has_focal_pc && !is.na(ft)) paste0("_", sanitize(ft)) else ""
            )
            save_plot(p, fname)
            cat("Wrote", fname, "(*)\n")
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
        save_plot(p, fname)
        cat("Wrote", fname, "(*)\n")
      }

      # PC1/PC2 variance track
      var_dt <- unique(pc_sub_wdef[pc %in% c("PC1", "PC2"), .(window_id, CHROM, midpoint, pc, variance_proportion)])
      if (nrow(var_dt) > 0) {
        p <- build_genome_track(var_dt,
          y_col = "variance_proportion", chrom_order = chrom_order,
          y_label = "Variance explained",
          title = paste0("PC1 / PC2 variance explained across the genome \u2014 ", wdef_label),
          color_col = "pc"
        )
        if (!is.null(p)) {
          p <- p + labs(color = "PC")
          fname <- paste0("track_pc1_pc2_variance_", sanitize(wdef_label))
          save_plot(p, fname)
          cat("Wrote", fname, "(*)\n")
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
        save_plot(p, fname)
        cat("Wrote", fname, "(*)\n")
      }
    }
  }
}

# ------------------------------------------------------------------------------
# 2b. Compound Manhattan plot(s): SNP-wise -log10(p) as a light-grey
#     background, faceted by chromosome using the SAME classic facet_grid
#     layout as every other Manhattan plot in this script, with the PC1
#     window-Manhattan track for ONE window definition overlaid in color and
#     a proper ggplot2 secondary y-axis (scale_y_continuous(sec.axis=...)) on
#     the right, correctly re-labelled to that window definition's own true
#     -log10(p) scale.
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
      dt
    }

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
        # are additionally highlighted with black circles.
        bonf_thresh_p_track <- alpha_sig / nrow(sub_track)
        sub_track[, bonf_sig := p_value < bonf_thresh_p_track]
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
            plot.subtitle = element_blank()
          )

        fname <- paste0("compound_manhattan_pc1_", sanitize(chosen_focal), "_", sanitize(wdef_label))
        save_plot(p_compound, fname, width = 18, height = 6)
        cat("Wrote", fname, "(*) [track:", wdef_label, "]\n")
      }
    }
  }
}



# ------------------------------------------------------------------------------
# 6. Scree plots for a sample of windows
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
      facet_wrap(~window_id, scales = "free_x") +
      labs(x = "Principal component", y = "Variance explained", title = "Scree plots (sample of windows)")
    save_plot(p, "scree_plots_sample", width = 12, height = 8)
    cat("Wrote scree_plots_sample.*\n")
  }
}

# ------------------------------------------------------------------------------
# 7. PC-score trajectory plots across generations and treatments - one
#    SEPARATE figure PER PC (top 12 windows for that PC, ranked by p-value,
#    faceted into one figure per focal_term x PC). PCs are never mixed
#    within a figure. Each facet panel is labeled with the window's genomic
#    position (CHROM:start-end), not just its window_id, so it is
#    immediately clear WHERE in the genome each trajectory comes from.
#    Treatment (and replicate) values are always coerced to factors for the
#    color/grouping aesthetics, even if numerically encoded in the metadata,
#    so that they are treated as categorical grouping variables rather than
#    continuous covariates.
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

    has_focal_res <- "focal_term" %in% names(pc_res)
    focal_terms_res <- if (has_focal_res) unique(pc_res$focal_term) else NA_character_
    pc_names_res <- sort(unique(pc_res$pc))

    n_top_windows <- 12L

    # Window position columns (CHROM/start/end/midpoint), one row per
    # window_id, used to build the "CHROM:start-end" facet-panel label.
    has_win_pos <- all(c("CHROM", "start", "end") %in% names(pc_res))
    win_pos_dt <- if (has_win_pos) unique(pc_res[, .(window_id, CHROM, start, end)]) else NULL

    for (ft in focal_terms_res) {
      sub_res_ft <- if (has_focal_res && !is.na(ft)) pc_res[focal_term == ft] else pc_res
      sub_res_ft <- sub_res_ft[!is.na(p_value)]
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

          plot_df_i[, panel_label := sprintf("%s (p=%.2e, rank %d)", win_label, pval_i, i)]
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
          facet_wrap(~panel_label, scales = "free_y") +
          labs(
            x = "Generation", y = paste(pcn, "score"), color = treat_label,
            title = paste0(
              "Top ", length(traj_list), " candidate window PC-score trajectories (", pcn, ")",
              if (has_focal_res && !is.na(ft)) paste0(" (focal term: ", ft, ")") else ""
            )
          ) +
          theme(strip.text = element_text(size = 8, face = "bold"))
        fname <- paste0(
          "pc_score_trajectory_top_windows_", sanitize(pcn),
          if (has_focal_res && !is.na(ft)) paste0("_", sanitize(ft)) else ""
        )
        save_plot(p, fname, width = 18, height = 12)
        cat("Wrote", fname, "(*)\n")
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
      save_plot(p, "heatmap_top_candidate_region", width = 10, height = 8)
      cat("Wrote heatmap_top_candidate_region.*\n")
    }
  }
}

# ------------------------------------------------------------------------------
# 9. Comparison across window sizes (D_eff distribution by window definition)
# ------------------------------------------------------------------------------
pca_summary_path <- file.path(cfg$paths$output_dir, "04_pca", "windows_pca_summary.tsv")
if (file.exists(pca_summary_path)) {
  win_pca <- fread(pca_summary_path)
  win_pca <- win_pca[status == "ok"]
  if (nrow(win_pca) > 0) {
    win_pca[, window_def := paste(window_type, requested_size, requested_step, sep = "_")]
    p <- ggplot(win_pca, aes(x = window_def, y = D_eff)) +
      geom_boxplot(outlier.size = 0.5) +
      labs(x = "Window definition", y = expression(D[eff]), title = "Effective dimensionality by window definition") +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    save_plot(p, "comparison_window_sizes_Deff", width = 8, height = 5)
    cat("Wrote comparison_window_sizes_Deff.*\n")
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
    save_plot(p, "overlap_snpwise_vs_pca", width = 7, height = 5)
    cat("Wrote overlap_snpwise_vs_pca.*\n")
  }
}

cat("Stage 09 complete. Output:", out_dir, "\n")
quit(status = 0)
