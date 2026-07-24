#!/usr/bin/env Rscript
# ==============================================================================
# run_figures.R
#
# Stage 10: Publication-ready figures.
#
# Generates: SNP-wise Manhattan plot(s); PCA-window Manhattan plot(s);
# genomic tracks of effective dimensionality (D_eff), PC1/PC2 variance
# explained, and leading eigenvalues; scree plots for a sample of windows;
# PC-score trajectory plots across generations and treatments; heatmap of
# allele-frequency trajectories for the top candidate region; comparison
# across window sizes; bootstrap stability plot; overlap between SNP-wise
# and PCA-based candidate regions.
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
# and genomic tracks) are produced ONCE PER WINDOW DEFINITION, as separate
# output files.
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

option_list <- list(
  make_option("--config", type = "character", help = "Path to pipeline_config.yaml")
)
opt <- parse_args(OptionParser(option_list = option_list))
if (is.null(opt$config)) stop("Usage error: --config is required.", call. = FALSE)

cfg <- load_pipeline_config(opt$config)
out_dir <- file.path(cfg$paths$output_dir, "10_figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

formats <- unlist(cfg$plotting$formats)
if (length(formats) == 0) formats <- c("pdf", "png")

save_plot <- function(p, name, width = 14, height = 6) {
  for (fmt in formats) {
    ggsave(file.path(out_dir, paste0(name, ".", fmt)), plot = p, width = width, height = height, limitsize = FALSE)
  }
}

sanitize <- function(x) gsub("[^A-Za-z0-9]+", "_", x)

title_case <- function(x) {
  paste0(toupper(substring(x, 1, 1)), substring(x, 2))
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
              paste(restrict_to, collapse = ", "), ") were found in the data; falling back to all observed chromosomes.", call. = FALSE)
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


cat("=== HaplotypePCA :: Stage 10 - Figures ===\n")

theme_set(theme_bw(base_size = 11))
alpha_sig <- 0.05

# ------------------------------------------------------------------------------
# Shared Manhattan-plot geometry helpers: cumulative genomic x-axis with
# alternating chromosome background shading (classic Manhattan-plot layout).
# ------------------------------------------------------------------------------

#' Compute per-chromosome cumulative-position offsets.
compute_chr_layout <- function(dt, chrom_col, pos_col, chrom_order) {
  dt <- copy(dt)
  dt[[chrom_col]] <- factor(dt[[chrom_col]], levels = chrom_order)
  dt <- dt[!is.na(get(chrom_col))]
  chr_data <- dt[, .(chr_len = max(get(pos_col), na.rm = TRUE) - min(get(pos_col), na.rm = TRUE),
                      chr_start = min(get(pos_col), na.rm = TRUE)),
                  by = chrom_col]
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
# -log10(p) values are plotted uncapped (full range), and a Bonferroni
# threshold line is drawn, with SNPs/windows surpassing the Bonferroni
# threshold highlighted in blue. The y-axis label includes the focal-term
# name (y_axis_label) so it is immediately clear which test the plot refers
# to.
# ------------------------------------------------------------------------------
build_manhattan_plot <- function(dt, chrom_col = "CHROM", pos_col = "POS", pval_col = "p_value",
                                  chrom_order, title = "", subtitle_extra = "",
                                  y_axis_label = NULL) {
  dt <- copy(dt)
  dt <- dt[!is.na(get(pval_col))]
  if (nrow(dt) == 0) return(NULL)

  dt[[chrom_col]] <- factor(dt[[chrom_col]], levels = chrom_order)
  dt <- dt[!is.na(get(chrom_col))]

  dt[, p_safe := pmax(get(pval_col), .Machine$double.xmin * 100)]
  dt[, neg_log_p := -log10(p_safe)]
  dt[, significant := get(pval_col) < alpha_sig]

  n_sig <- sum(dt$significant, na.rm = TRUE)
  bonf_thresh_p <- alpha_sig / nrow(dt)
  dt[, bonf_sig := get(pval_col) < bonf_thresh_p]
  n_sig_bonf <- sum(dt$bonf_sig, na.rm = TRUE)
  bonf_thresh <- -log10(bonf_thresh_p)

  y_lab <- if (!is.null(y_axis_label)) bquote(-log[10](p) ~ "[" * .(y_axis_label) * "]") else expression(-log[10](p))

  p <- ggplot(dt, aes(x = .data[[pos_col]], y = neg_log_p)) +
    geom_point(data = dt[bonf_sig == FALSE], color = "grey30", size = 0.8, alpha = 0.4) +
    geom_point(data = dt[bonf_sig == TRUE], color = "blue", size = 1.2, alpha = 0.8, shape = 17) +
    geom_hline(yintercept = bonf_thresh, linetype = "dashed", color = "red", alpha = 0.5, linewidth = 0.5) +
    facet_grid(as.formula(paste(". ~", chrom_col)), scales = "free_x", space = "free_x") +
    scale_x_continuous(labels = function(x) format(x / 1e6, digits = 1)) +
    scale_y_continuous(name = y_lab, expand = expansion(mult = c(0, 0.05))) +
    labs(
      x = "Genomic position (Mb)",
      title = title,
      subtitle = paste0(subtitle_extra, "Sig. (p<", alpha_sig, "): ", n_sig, " / ", nrow(dt),
                         " ; Bonferroni (highlighted in blue): ", n_sig_bonf)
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
  if (nrow(dt) == 0) return(NULL)

  dt[[chrom_col]] <- factor(dt[[chrom_col]], levels = chrom_order)
  dt <- dt[!is.na(get(chrom_col))]
  setorderv(dt, c(chrom_col, pos_col))

  aes_map <- if (!is.null(color_col)) aes(x = .data[[pos_col]], y = .data[[y_col]], color = .data[[color_col]]) else aes(x = .data[[pos_col]], y = .data[[y_col]])

  p <- ggplot(dt, aes_map) +
    geom_line(alpha = 0.7) +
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
snp_path <- file.path(cfg$paths$output_dir, "08_multiple_testing", "snpwise_results_adjusted.tsv")
if (file.exists(snp_path)) {
  snp_dt <- fread(snp_path)
  snp_dt <- snp_dt[!is.na(p_value)]
  if (nrow(snp_dt) > 0) {
    chrom_order <- get_chrom_order(unique(snp_dt$CHROM))
    focal_terms_snp <- if ("focal_term" %in% names(snp_dt)) unique(snp_dt$focal_term) else NA_character_

    for (ft in focal_terms_snp) {
      sub <- if (!is.na(ft)) snp_dt[focal_term == ft] else snp_dt
      p <- build_manhattan_plot(
        sub, chrom_col = "CHROM", pos_col = "POS", pval_col = "p_value",
        chrom_order = chrom_order,
        title = paste0("SNP-wise Manhattan plot", if (!is.na(ft)) paste0(" \u2014 focal term: ", ft) else ""),
        subtitle_extra = "",
        y_axis_label = if (!is.na(ft)) ft else "SNP-wise"
      )
      if (!is.null(p)) {
        fname <- if (!is.na(ft)) paste0("manhattan_snpwise_", sanitize(ft)) else "manhattan_snpwise"
        save_plot(p, fname, width = 16, height = 6)
        cat("Wrote", fname, "(*)\n")
      }
    }
  }
}


# ------------------------------------------------------------------------------
# 2. PCA-window Manhattan plot(s) - one per window definition x focal_term
#    (best p-value per window across PCs, within that focal_term)
# ------------------------------------------------------------------------------
pc_path <- file.path(cfg$paths$output_dir, "08_multiple_testing", "pc_model_results_adjusted.tsv")
if (file.exists(pc_path)) {
  pc_dt <- fread(pc_path)
  if (nrow(pc_dt) > 0) {
    chrom_order <- get_chrom_order(unique(pc_dt$CHROM))
    has_focal_pc <- "focal_term" %in% names(pc_dt)
    focal_terms_pc <- if (has_focal_pc) unique(pc_dt$focal_term) else NA_character_

    win_defs <- unique(pc_dt[, .(window_type, requested_size, requested_step)])

    for (wi in seq_len(nrow(win_defs))) {
      wt <- win_defs$window_type[wi]; rs <- win_defs$requested_size[wi]; rp <- win_defs$requested_step[wi]
      wdef_label <- sprintf("%s_sz%s_st%s", wt, rs, rp)
      pc_sub_wdef <- pc_dt[window_type == wt & requested_size == rs & requested_step == rp]

      for (ft in focal_terms_pc) {
        pc_sub <- if (has_focal_pc && !is.na(ft)) pc_sub_wdef[focal_term == ft] else pc_sub_wdef
        if (nrow(pc_sub) == 0) next

        best_per_window <- pc_sub[, .(p_value = min(p_value, na.rm = TRUE), midpoint = midpoint[1]),
                                   by = .(window_id, CHROM)]
        best_per_window <- best_per_window[is.finite(p_value)]
        if (nrow(best_per_window) == 0) next

        p <- build_manhattan_plot(
          best_per_window, chrom_col = "CHROM", pos_col = "midpoint", pval_col = "p_value",
          chrom_order = chrom_order,
          title = paste0("PCA-window Manhattan plot (best PC per window) \u2014 ", wdef_label,
                          if (has_focal_pc && !is.na(ft)) paste0(" \u2014 focal term: ", ft) else ""),
          subtitle_extra = ""
        )
        if (!is.null(p)) {
          fname <- paste0("manhattan_pca_windows_", sanitize(wdef_label),
                           if (has_focal_pc && !is.na(ft)) paste0("_", sanitize(ft)) else "")
          save_plot(p, fname)
          cat("Wrote", fname, "(*)\n")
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
      wt <- win_defs$window_type[wi]; rs <- win_defs$requested_size[wi]; rp <- win_defs$requested_step[wi]
      wdef_label <- sprintf("%s_sz%s_st%s", wt, rs, rp)
      pc_sub_wdef <- pc_dt[window_type == wt & requested_size == rs & requested_step == rp]
      if (nrow(pc_sub_wdef) == 0) next

      # D_eff track
      deff_dt <- unique(pc_sub_wdef[, .(window_id, CHROM, midpoint, D_eff)])
      p <- build_genome_track(deff_dt, y_col = "D_eff", chrom_order = chrom_order,
                               y_label = expression(D[eff]),
                               title = paste0("Effective dimensionality across the genome \u2014 ", wdef_label))
      if (!is.null(p)) {
        fname <- paste0("track_effective_dimensionality_", sanitize(wdef_label))
        save_plot(p, fname)
        cat("Wrote", fname, "(*)\n")
      }

      # PC1/PC2 variance track
      var_dt <- unique(pc_sub_wdef[pc %in% c("PC1", "PC2"), .(window_id, CHROM, midpoint, pc, variance_proportion)])
      if (nrow(var_dt) > 0) {
        p <- build_genome_track(var_dt, y_col = "variance_proportion", chrom_order = chrom_order,
                                 y_label = "Variance explained",
                                 title = paste0("PC1 / PC2 variance explained across the genome \u2014 ", wdef_label),
                                 color_col = "pc")
        if (!is.null(p)) {
          p <- p + labs(color = "PC")
          fname <- paste0("track_pc1_pc2_variance_", sanitize(wdef_label))
          save_plot(p, fname)
          cat("Wrote", fname, "(*)\n")
        }
      }

      # Leading eigenvalue track (PC1)
      eig_dt <- unique(pc_sub_wdef[pc == "PC1", .(window_id, CHROM, midpoint, eigenvalue)])
      p <- build_genome_track(eig_dt, y_col = "eigenvalue", chrom_order = chrom_order,
                               y_label = expression(lambda[1]),
                               title = paste0("Leading eigenvalue (PC1) across the genome \u2014 ", wdef_label))
      if (!is.null(p)) {
        fname <- paste0("track_leading_eigenvalue_", sanitize(wdef_label))
        save_plot(p, fname)
        cat("Wrote", fname, "(*)\n")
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
# 7. PC-score trajectory plots across generations and treatments (top window,
#    one per focal_term)
# ------------------------------------------------------------------------------
pc_res_path <- file.path(cfg$paths$output_dir, "05_pc_models", "pc_model_results.tsv")
scores_path <- file.path(cfg$paths$output_dir, "04_pca", "pc_scores_long.tsv")
if (file.exists(pc_res_path) && file.exists(scores_path)) {
  pc_res <- fread(pc_res_path)
  scores_long <- fread(scores_path)
  filt_rds <- file.path(cfg$paths$output_dir, "01_filtered_data", "filtered_data.rds")
  if (nrow(pc_res) > 0 && file.exists(filt_rds)) {
    d <- readRDS(filt_rds)
    meta <- as.data.table(d$metadata)

    has_focal_res <- "focal_term" %in% names(pc_res)
    focal_terms_res <- if (has_focal_res) unique(pc_res$focal_term) else NA_character_

    for (ft in focal_terms_res) {
      sub_res <- if (has_focal_res && !is.na(ft)) pc_res[focal_term == ft] else pc_res
      top <- sub_res[order(p_value)][1, ]
      if (nrow(top) == 0 || is.na(top$p_value)) next

      wid <- top$window_id[1]; pcname <- top$pc[1]
      sub_scores <- scores_long[window_id == wid, c("Sample", pcname), with = FALSE]
      setnames(sub_scores, pcname, "score")
      plot_df <- merge(sub_scores, meta, by.x = "Sample", by.y = d$id_col)

      gen_col <- cfg$samples$generation_col
      # treatment_col may list multiple crossed treatment factors (e.g.
      # c("bacterial","viral")); combine them into a single interaction
      # factor for the color aesthetic so every distinct treatment
      # combination gets its own color.
      treat_cols <- cfg$samples$treatment_col
      rep_col <- cfg$samples$replicate_col

      if (length(treat_cols) > 1) {
        plot_df[, .Treatment_combined := do.call(interaction, c(lapply(treat_cols, function(cc) plot_df[[cc]]), sep = "."))]
        treat_col_use <- ".Treatment_combined"
        treat_label <- paste(treat_cols, collapse = " x ")
      } else {
        treat_col_use <- treat_cols[1]
        treat_label <- treat_cols[1]
      }

      p <- ggplot(plot_df, aes(x = .data[[gen_col]], y = score, color = .data[[treat_col_use]], group = interaction(.data[[treat_col_use]], .data[[rep_col]]))) +
        geom_line(alpha = 0.6) +
        geom_point() +
        labs(x = "Generation", y = paste(pcname, "score"), color = treat_label,
             title = paste0("Top candidate window PC-score trajectory: ", wid,
                             if (has_focal_res && !is.na(ft)) paste0(" (focal term: ", ft, ")") else ""))
      fname <- if (has_focal_res && !is.na(ft)) paste0("pc_score_trajectory_top_window_", sanitize(ft)) else "pc_score_trajectory_top_window"
      save_plot(p, fname, width = 8, height = 5)
      cat("Wrote", fname, "(*)\n")
    }
  }
}


# ------------------------------------------------------------------------------
# 8. Heatmap of allele-frequency trajectories for the top candidate region
# ------------------------------------------------------------------------------
cand_path <- file.path(cfg$paths$output_dir, "09_candidate_regions", "candidate_regions.tsv")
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
        labs(x = "Sample", y = "Position", title = paste("Allele-frequency heatmap:", top_region$CHROM[1],
                                                            top_region$region_start[1], "-", top_region$region_end[1])) +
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
# 10. Bootstrap stability plot
# ------------------------------------------------------------------------------
boot_path <- file.path(cfg$paths$output_dir, "06_bootstrap", "bootstrap_stability.tsv")
if (file.exists(boot_path)) {
  boot_dt <- fread(boot_path)
  if (nrow(boot_dt) > 0) {
    p <- ggplot(boot_dt, aes(x = pc, y = stability_median)) +
      geom_boxplot(outlier.size = 0.5) +
      labs(x = "PC / method", y = "Stability (median correlation or Procrustes R2)",
           title = "PCA bootstrap stability across windows")
    save_plot(p, "bootstrap_stability", width = 6, height = 5)
    cat("Wrote bootstrap_stability.*\n")
  }
}

# ------------------------------------------------------------------------------
# 11. Overlap between SNP-wise and PCA-based candidate regions
# ------------------------------------------------------------------------------
if (file.exists(cand_path)) {
  cand <- fread(cand_path)
  if (nrow(cand) > 0) {
    p <- ggplot(cand, aes(x = dimensionality_class, fill = snp_overlap_class)) +
      geom_bar(position = "stack") +
      labs(x = "Dimensionality class", y = "Number of candidate regions",
           fill = "SNP overlap class", title = "Overlap between SNP-wise and PCA-based candidate regions")
    if ("focal_term" %in% names(cand)) {
      p <- p + facet_wrap(~focal_term)
    }
    save_plot(p, "overlap_snpwise_vs_pca", width = 7, height = 5)
    cat("Wrote overlap_snpwise_vs_pca.*\n")
  }
}

cat("Stage 10 complete. Output:", out_dir, "\n")
quit(status = 0)
