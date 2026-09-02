#!/usr/bin/env Rscript
# ==============================================================================
# run_recombination_correlation.R
#
# Correlates per-window effective dimensionality (D_eff) produced by the
# HaplotypePCA pipeline with the Comeron et al. Drosophila melanogaster
# genetic map (release 6 / "v6" genome coordinates by default).
#
# IMPORTANT: this analysis is restricted to D. melanogaster datasets only
# (Martins 2014 and Tobler 2014). Barghi 2017 is D. simulans and its genomic
# coordinates are NOT compatible with the D. melanogaster Comeron map, so it
# is deliberately excluded here (correlating it against a different species'
# recombination landscape would be biologically meaningless, even though
# chromosome-arm names happen to match).
#
# Only D_eff (raw effective dimensionality) is used as the dimensionality
# metric in this analysis (D_norm is intentionally NOT computed/reported
# here).
#
# The Comeron map (Dmelanogaster-Crossover Rates-All-Chromosomes-100kb.R5 &
# R6.xlsx, https://comeron.lab.uiowa.edu/) reports the local crossover rate
# c (cM/Mb/female meiosis) for ~100 kb windows tiled across the five main
# chromosome arms (X, 2L, 2R, 3L, 3R), for BOTH release 5 and (inferred)
# release 6 coordinates, as two separate worksheets, each internally laid out
# as 5 side-by-side column blocks (one block per chromosome arm):
#   Chromosome /Arm | Midpoint 100kb window (bp) | c (cM/Mb/female meiosis) | (notes) | (blank)
#
# For each configured dataset (04_pca/windows_pca_summary.tsv), every window's
# genomic midpoint is matched to the NEAREST Comeron map window midpoint on
# the same chromosome arm (nearest-neighbour join within chromosome), and the
# corresponding recombination rate is attached. Windows on chromosomes/
# scaffolds not present in the Comeron map (e.g. chromosome 4, unplaced
# scaffolds - relevant mainly for Martins 2014, whose AF matrix contains many
# non-standard scaffold names) are necessarily dropped from the correlation
# (they have no recombination-rate estimate available).
#
# Outputs (written to --outdir):
#   recombination_map_v6.tsv                  tidy parsed Comeron map (CHROM, midpoint_bp, c_cM_Mb)
#   windows_with_recombination_<Name>.tsv     per-dataset merged window x recomb-rate table
#   correlation_summary.tsv                   one row per dataset x window definition x method (D_eff only)
#   figures/scatter_Deff_vs_recomb_<Name>.png/pdf
#   figures/track_Deff_and_recombination_<Name>_<windef>.png/pdf
#   recombination_correlation_report.md       short human-readable summary
#
# Usage:
#   Rscript run_recombination_correlation.R \
#     --recomb-xlsx data/RecombinationMap/Comeron_recomb_rates.xlsx \
#     --sheet "R6 Recomb Melanogaster" \
#     --outdir results/recombination_correlation \
#     --datasets "Martins2014=results/results_Martins2014,Tobler2014=results/results_Tobler2014"
# ==============================================================================

suppressWarnings(suppressMessages({
  library(optparse)
  library(readxl)
  library(data.table)
  library(ggplot2)
  library(patchwork)
}))

option_list <- list(
  make_option("--recomb-xlsx", type = "character",
              help = "Path to the Comeron Drosophila melanogaster crossover-rate xlsx file"),
  make_option("--sheet", type = "character", default = "R6 Recomb Melanogaster",
              help = "Worksheet name to use [default: %default] (use 'R5 Recomb Melanogaster' for release-5 coordinates)"),
  make_option("--outdir", type = "character", default = "results/recombination_correlation",
              help = "Output directory [default: %default]"),
  make_option("--datasets", type = "character",
              help = paste("Comma-separated Name=output_dir pairs for D. melanogaster datasets ONLY",
                            "(Barghi 2017 is D. simulans and must NOT be included), e.g.",
                            "'Martins2014=results/results_Martins2014,Tobler2014=results/results_Tobler2014'")),
  make_option("--formats", type = "character", default = "pdf,png",
              help = "Comma-separated figure output formats [default: %default]")
)
opt <- parse_args(OptionParser(option_list = option_list))

if (is.null(opt[["recomb-xlsx"]])) stop("Usage error: --recomb-xlsx is required.", call. = FALSE)
if (is.null(opt$datasets)) stop("Usage error: --datasets is required (Name=path,Name2=path2,...).", call. = FALSE)

recomb_xlsx <- opt[["recomb-xlsx"]]
sheet_name <- opt$sheet
out_dir <- opt$outdir
fig_dir <- file.path(out_dir, "figures")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
formats <- strsplit(opt$formats, ",")[[1]]

# Parse "Name=path,Name2=path2" into a named character vector.
parse_kv_list <- function(s) {
  pairs <- strsplit(s, ",")[[1]]
  pairs <- trimws(pairs)
  pairs <- pairs[nzchar(pairs)]
  kv <- strsplit(pairs, "=")
  vals <- vapply(kv, function(x) paste(x[-1], collapse = "="), character(1))
  names(vals) <- vapply(kv, `[`, character(1), 1)
  vals
}
datasets <- parse_kv_list(opt$datasets)
if (length(datasets) == 0) stop("Usage error: --datasets parsed to zero entries.", call. = FALSE)

# Safety guard: refuse to run on the known D. simulans dataset name, in case
# it is accidentally passed in (e.g. copy-pasted from run_all_datasets.sh).
simulans_like <- grep("barghi", names(datasets), ignore.case = TRUE, value = TRUE)
if (length(simulans_like) > 0) {
  stop("Refusing to correlate D. simulans dataset(s) (", paste(simulans_like, collapse = ", "),
       ") against the D. melanogaster Comeron recombination map. ",
       "Barghi et al. (2017) is D. simulans; only D. melanogaster datasets ",
       "(e.g. Martins 2014, Tobler 2014) should be passed via --datasets.", call. = FALSE)
}

save_plot <- function(p, name, width = 10, height = 6) {
  for (fmt in formats) {
    ggsave(file.path(fig_dir, paste0(name, ".", fmt)), plot = p, width = width, height = height, limitsize = FALSE)
  }
}

cat("=== HaplotypePCA :: Recombination-map correlation (D. melanogaster only) ===\n")
cat("Recombination map file:", recomb_xlsx, "\n")
cat("Sheet:                 ", sheet_name, "\n")
cat("Output directory:      ", out_dir, "\n")
cat("Metric:                 D_eff only (D_norm intentionally excluded)\n")
cat("Datasets:\n")
for (nm in names(datasets)) cat(sprintf("  - %s : %s\n", nm, datasets[nm]))

# ------------------------------------------------------------------------------
# 1. Parse the Comeron xlsx: 5 side-by-side column blocks (one per chromosome
#    arm), each laid out as Chromosome/Arm | Midpoint(bp) | c(cM/Mb) | ...
# ------------------------------------------------------------------------------
parse_comeron_sheet <- function(path, sheet) {
  raw <- suppressMessages(read_excel(path, sheet = sheet, col_names = FALSE))
  raw <- as.data.frame(raw)
  n_col <- ncol(raw)

  # Each block is 5 columns wide: Chromosome/Arm, Midpoint, c(cM/Mb), notes, blank.
  # The first block starts at column 2 (column 1 holds the sheet title in row 1).
  block_starts <- seq(2, n_col, by = 5)

  blocks <- list()
  for (s in block_starts) {
    if (s + 2 > n_col) next
    sub <- raw[-1, c(s, s + 1, s + 2)]
    names(sub) <- c("CHROM_raw", "midpoint_bp", "c_cM_Mb")
    sub <- sub[!is.na(sub$CHROM_raw) & nzchar(trimws(sub$CHROM_raw)), ]
    if (nrow(sub) == 0) next
    sub$midpoint_bp <- suppressWarnings(as.numeric(sub$midpoint_bp))
    sub$c_cM_Mb <- suppressWarnings(as.numeric(sub$c_cM_Mb))
    blocks[[length(blocks) + 1]] <- sub
  }
  dt <- rbindlist(blocks, use.names = TRUE, fill = TRUE)
  dt <- dt[!is.na(midpoint_bp)]
  # "ChrX" / "Chr2L" / ... -> "X" / "2L" / ...
  dt[, CHROM := sub("^Chr", "", CHROM_raw)]
  dt[, CHROM_raw := NULL]
  setcolorder(dt, c("CHROM", "midpoint_bp", "c_cM_Mb"))
  setorder(dt, CHROM, midpoint_bp)
  dt
}

recomb_dt <- parse_comeron_sheet(recomb_xlsx, sheet_name)
cat(sprintf("Parsed recombination map: %d windows across %d chromosome arm(s) (%s).\n",
            nrow(recomb_dt), uniqueN(recomb_dt$CHROM), paste(sort(unique(recomb_dt$CHROM)), collapse = ", ")))
fwrite(recomb_dt, file.path(out_dir, "recombination_map_v6.tsv"), sep = "\t")

# ------------------------------------------------------------------------------
# 2. Per-dataset: read windows_pca_summary.tsv, nearest-neighbour-join to the
#    recombination map (within chromosome), and compute correlations.
# ------------------------------------------------------------------------------
recomb_key <- copy(recomb_dt)
setkey(recomb_key, CHROM, midpoint_bp)

correlation_rows <- list()
merged_all <- list()

for (nm in names(datasets)) {
  pca_path <- file.path(datasets[nm], "04_pca", "windows_pca_summary.tsv")
  if (!file.exists(pca_path)) {
    warning("Skipping dataset '", nm, "': file not found: ", pca_path, call. = FALSE)
    next
  }
  pca_dt <- fread(pca_path)
  pca_dt <- pca_dt[status == "ok" & is.finite(D_eff)]
  if (nrow(pca_dt) == 0) {
    warning("Skipping dataset '", nm, "': no 'ok' windows with finite D_eff.", call. = FALSE)
    next
  }
  # Only the columns needed downstream (D_eff only - D_norm intentionally
  # dropped). "rank" (PCA rank = number of non-trivial eigenvalues, bounded
  # by sample size) and "n_snps"/"observed_span_bp" (used to derive SNP
  # density, SNPs per kb) are kept so that the D_eff ~ recombination
  # relationship can be tested for confounding by rank and/or local SNP
  # density in the multiple-regression models below.
  keep_cols <- intersect(c("window_id", "CHROM", "window_type", "requested_size", "requested_step",
                            "start", "end", "midpoint", "observed_span_bp", "n_snps", "rank", "D_eff", "status"),
                          names(pca_dt))
  pca_dt <- pca_dt[, ..keep_cols]

  chroms_present <- intersect(unique(pca_dt$CHROM), unique(recomb_dt$CHROM))
  n_dropped <- sum(!(pca_dt$CHROM %in% chroms_present))
  if (n_dropped > 0) {
    cat(sprintf("  [%s] dropping %d / %d windows on chromosome(s)/scaffold(s) absent from the recombination map (%s).\n",
                nm, n_dropped, nrow(pca_dt),
                paste(setdiff(unique(pca_dt$CHROM), chroms_present), collapse = ", ")))
  }
  pca_sub <- pca_dt[CHROM %in% chroms_present]
  if (nrow(pca_sub) == 0) {
    warning("Skipping dataset '", nm, "': no windows on chromosomes present in the recombination map.", call. = FALSE)
    next
  }

  setkey(pca_sub, CHROM, midpoint)
  # Nearest-neighbour join, within CHROM, of each window's midpoint to the
  # closest Comeron 100kb-window midpoint.
  joined <- recomb_key[pca_sub, on = .(CHROM, midpoint_bp = midpoint), roll = "nearest"]
  setnames(joined, "midpoint_bp", "midpoint")
  joined[, dataset := nm]

  out_path <- file.path(out_dir, paste0("windows_with_recombination_", nm, ".tsv"))
  fwrite(joined, out_path, sep = "\t")
  cat(sprintf("  [%s] wrote %s (%d rows)\n", nm, out_path, nrow(joined)))
  merged_all[[nm]] <- joined

  # Correlations per window definition x method (D_eff only).
  win_defs <- unique(joined[, .(window_type, requested_size, requested_step)])
  for (wi in seq_len(nrow(win_defs))) {
    wt <- win_defs$window_type[wi]; rs <- win_defs$requested_size[wi]; rp <- win_defs$requested_step[wi]
    sub <- joined[window_type == wt & requested_size == rs & requested_step == rp & is.finite(c_cM_Mb)]
    if (nrow(sub) < 3) next
    x <- sub$c_cM_Mb; y <- sub$D_eff
    ok <- is.finite(x) & is.finite(y)
    if (sum(ok) < 3) next
    for (method in c("pearson", "spearman")) {
      ct <- tryCatch(cor.test(x[ok], y[ok], method = method), error = function(e) NULL)
      if (is.null(ct)) next
      correlation_rows[[length(correlation_rows) + 1]] <- data.table(
        dataset = nm, window_type = wt, requested_size = rs, requested_step = rp,
        metric = "D_eff", method = method, n = sum(ok),
        estimate = unname(ct$estimate), p_value = ct$p.value
      )
    }
  }
}

if (length(correlation_rows) == 0) stop("No correlations could be computed for any dataset.", call. = FALSE)
correlation_summary <- rbindlist(correlation_rows, use.names = TRUE, fill = TRUE)
setorder(correlation_summary, dataset, window_type, requested_size, requested_step, method)
fwrite(correlation_summary, file.path(out_dir, "correlation_summary.tsv"), sep = "\t")
cat("Wrote correlation_summary.tsv (", nrow(correlation_summary), "rows).\n")

# ------------------------------------------------------------------------------
# 2b. Multiple-regression robustness check: is the D_eff ~ recombination
#     relationship simply because higher-recombination windows also happen
#     to have higher PCA rank (itself bounded by sample size / usable SNP
#     count) and/or higher local SNP density? Fit, per dataset x window
#     definition:
#       Model 1: D_eff ~ Recombination
#       Model 2: D_eff ~ Recombination + Rank
#       Model 3: D_eff ~ Recombination + Rank + SNP_density
#     SNP_density is defined as n_snps / (observed_span_bp / 1000) (SNPs per
#     kb) when observed_span_bp is available (physical windows); for
#     snp_count windows (fixed n_snps per window by construction) SNP
#     density is instead the reciprocal window span (n_snps is constant),
#     which still captures local marker density variation driven by
#     variable window genomic span. If Recombination remains a significant
#     predictor after adding Rank (and SNP density), the D_eff-recombination
#     relationship is not simply an artefact of rank/density covariation.
# ------------------------------------------------------------------------------
regression_rows <- list()

for (nm in names(merged_all)) {
  dt <- merged_all[[nm]]
  win_defs <- unique(dt[, .(window_type, requested_size, requested_step)])
  for (wi in seq_len(nrow(win_defs))) {
    wt <- win_defs$window_type[wi]; rs <- win_defs$requested_size[wi]; rp <- win_defs$requested_step[wi]
    sub <- dt[window_type == wt & requested_size == rs & requested_step == rp]
    sub <- sub[is.finite(c_cM_Mb) & is.finite(D_eff) & is.finite(rank)]
    if (nrow(sub) < 10) next

    sub[, SNP_density := if ("observed_span_bp" %in% names(sub) && all(is.finite(observed_span_bp) & observed_span_bp > 0))
      n_snps / (observed_span_bp / 1000) else NA_real_]
    has_density <- all(is.finite(sub$SNP_density))

    model_specs <- list(
      m1_recomb_only = D_eff ~ c_cM_Mb,
      m2_recomb_plus_rank = D_eff ~ c_cM_Mb + rank
    )
    if (has_density) {
      model_specs$m3_recomb_plus_rank_plus_density <- D_eff ~ c_cM_Mb + rank + SNP_density
    }

    for (model_name in names(model_specs)) {
      fit <- tryCatch(lm(model_specs[[model_name]], data = sub), error = function(e) NULL)
      if (is.null(fit)) next
      co <- summary(fit)$coefficients
      if (!("c_cM_Mb" %in% rownames(co))) next
      regression_rows[[length(regression_rows) + 1]] <- data.table(
        dataset = nm, window_type = wt, requested_size = rs, requested_step = rp,
        model = model_name, n = nrow(sub),
        recomb_estimate = co["c_cM_Mb", "Estimate"],
        recomb_se = co["c_cM_Mb", "Std. Error"],
        recomb_t = co["c_cM_Mb", "t value"],
        recomb_p = co["c_cM_Mb", "Pr(>|t|)"],
        rank_estimate = if ("rank" %in% rownames(co)) co["rank", "Estimate"] else NA_real_,
        rank_p = if ("rank" %in% rownames(co)) co["rank", "Pr(>|t|)"] else NA_real_,
        snp_density_estimate = if ("SNP_density" %in% rownames(co)) co["SNP_density", "Estimate"] else NA_real_,
        snp_density_p = if ("SNP_density" %in% rownames(co)) co["SNP_density", "Pr(>|t|)"] else NA_real_,
        adj_r_squared = summary(fit)$adj.r.squared
      )
    }
  }
}

regression_summary <- NULL
if (length(regression_rows) > 0) {
  regression_summary <- rbindlist(regression_rows, use.names = TRUE, fill = TRUE)
  setorder(regression_summary, dataset, window_type, requested_size, requested_step, model)
  fwrite(regression_summary, file.path(out_dir, "regression_summary.tsv"), sep = "\t")
  cat("Wrote regression_summary.tsv (", nrow(regression_summary), "rows).\n")
} else {
  warning("No multiple-regression models could be fitted (insufficient data).", call. = FALSE)
}

# ------------------------------------------------------------------------------
# 3. Figures
# ------------------------------------------------------------------------------
theme_set(theme_bw(base_size = 11))

for (nm in names(merged_all)) {
  dt <- merged_all[[nm]]
  dt <- dt[is.finite(c_cM_Mb) & is.finite(D_eff)]
  if (nrow(dt) == 0) next
  dt[, window_def := paste0(window_type, "_sz", requested_size, "_st", requested_step)]

  # --- Scatter: D_eff vs recombination rate, faceted by window definition ---
  spear <- correlation_summary[dataset == nm & method == "spearman"]
  ann <- spear[, .(window_type, requested_size, requested_step, estimate, p_value)]
  ann[, window_def := paste0(window_type, "_sz", requested_size, "_st", requested_step)]
  ann[, label := sprintf("rho = %.3f\np = %.2g", estimate, p_value)]

  p <- ggplot(dt, aes(x = c_cM_Mb, y = D_eff)) +
    geom_point(alpha = 0.15, size = 0.6, color = "steelblue") +
    geom_smooth(method = "loess", color = "firebrick", se = TRUE, linewidth = 0.7) +
    facet_wrap(~window_def, scales = "free") +
    labs(x = "Recombination rate c (cM/Mb/female meiosis) [Comeron R6 map]",
         y = expression(D[eff]),
         title = paste0(nm, ": effective dimensionality (D_eff) vs. recombination rate")) +
    geom_text(data = ann, aes(x = Inf, y = Inf, label = label), hjust = 1.1, vjust = 1.3,
              inherit.aes = FALSE, size = 3)
  save_plot(p, paste0("scatter_Deff_vs_recomb_", nm), width = 12, height = 8)
  cat("Wrote scatter_Deff_vs_recomb_", nm, ".*\n", sep = "")

  # --- Genome-track overlay: D_eff and recombination rate side by side, one
  #     figure per window definition (using the physical window definition
  #     preferentially if present, else the first available). ---
  win_defs <- unique(dt$window_def)
  wdef_pick <- if (any(grepl("^physical", win_defs))) win_defs[grepl("^physical", win_defs)] else win_defs

  for (wdef in wdef_pick) {
    sub <- dt[window_def == wdef]
    if (nrow(sub) == 0) next
    chrom_order <- sort(unique(sub$CHROM))
    sub[, CHROM := factor(CHROM, levels = chrom_order)]
    setorder(sub, CHROM, midpoint)

    track_long <- rbindlist(list(
      sub[, .(CHROM, midpoint, metric = "D_eff", value = D_eff)],
      sub[, .(CHROM, midpoint, metric = "Recombination rate (cM/Mb)", value = c_cM_Mb)]
    ))
    track_long[, metric := factor(metric, levels = c("D_eff", "Recombination rate (cM/Mb)"))]

    p_combined <- ggplot(track_long, aes(x = midpoint, y = value, color = metric)) +
      geom_line(alpha = 0.8) +
      scale_color_manual(values = c("D_eff" = "steelblue", "Recombination rate (cM/Mb)" = "darkorange3"), guide = "none") +
      facet_grid(metric ~ CHROM, scales = "free", space = "free_x") +
      scale_x_continuous(labels = function(x) format(x / 1e6, digits = 1)) +
      labs(x = "Genomic position (Mb)", y = NULL, title = paste0(nm, " \u2014 ", wdef)) +
      theme(strip.background = element_rect(fill = "grey90"), strip.text = element_text(face = "bold"))

    fname <- paste0("track_Deff_and_recombination_", nm, "_", gsub("[^A-Za-z0-9]+", "_", wdef))
    save_plot(p_combined, fname, width = 14, height = 7)
    cat("Wrote", fname, ".*\n")
  }
}

# ------------------------------------------------------------------------------
# 4. Short markdown summary report
# ------------------------------------------------------------------------------
fmt_row <- function(r) {
  sig <- if (r$p_value < 0.001) "***" else if (r$p_value < 0.01) "**" else if (r$p_value < 0.05) "*" else ""
  sprintf("| %s | %s (%s/%s) | %s | %d | %.3f | %.3g%s |",
          r$dataset, r$window_type, r$requested_size, r$requested_step,
          r$method, r$n, r$estimate, r$p_value, sig)
}

lines <- c(
  "# Correlation of effective dimensionality (D_eff) with local recombination rate",
  "",
  "**Scope: D. melanogaster datasets only (Martins 2014, Tobler 2014).**",
  "Barghi et al. (2017) is *D. simulans* and is deliberately excluded from this",
  "analysis, since the Comeron recombination map is specific to *D.",
  "melanogaster* and its coordinates are not valid for *D. simulans* despite",
  "sharing chromosome-arm names.",
  "",
  "**Metric: `D_eff` only** (raw effective dimensionality / participation",
  "ratio). `D_norm` (D_eff normalized by PCA rank) is intentionally NOT",
  "computed or reported in this analysis.",
  "",
  sprintf("Recombination-rate source: Comeron et al. *D. melanogaster* genetic map, sheet `%s`", sheet_name),
  sprintf("(`%s`), downloaded from https://comeron.lab.uiowa.edu/.", basename(recomb_xlsx)),
  "",
  "Each pipeline window's genomic midpoint was matched to the nearest Comeron",
  "100kb-window midpoint on the same chromosome arm (nearest-neighbour join),",
  "and Pearson/Spearman correlations were computed between the attached local",
  "recombination rate (c, cM/Mb/female meiosis) and each window's `D_eff`,",
  "separately per dataset and per window definition. Windows on chromosomes/",
  "scaffolds absent from the recombination map (e.g. chromosome 4 and the",
  "many small unplaced scaffolds in the Martins 2014 AF matrix) are",
  "necessarily excluded, since no recombination-rate estimate is available for",
  "them.",
  "",
  "## Correlation summary",
  "",
  "| Dataset | Window definition | Method | n | estimate | p-value |",
  "|---|---|---|---|---|---|"
)
for (i in seq_len(nrow(correlation_summary))) lines <- c(lines, fmt_row(correlation_summary[i]))
lines <- c(lines, "",
  "`*` p<0.05, `**` p<0.01, `***` p<0.001. Spearman's rho is the preferred",
  "statistic here since the D_eff-recombination relationship need not be linear.",
  ""
)

# --- Multiple-regression robustness section ---
if (!is.null(regression_summary) && nrow(regression_summary) > 0) {
  fmt_reg_row <- function(r) {
    sig <- function(p) if (is.na(p)) "" else if (p < 0.001) "***" else if (p < 0.01) "**" else if (p < 0.05) "*" else ""
    sprintf("| %s | %s (%s/%s) | %s | %d | %.4f | %.3g%s | %s | %s | %.3f |",
            r$dataset, r$window_type, r$requested_size, r$requested_step, r$model, r$n,
            r$recomb_estimate, r$recomb_p, sig(r$recomb_p),
            if (is.na(r$rank_p)) "-" else sprintf("%.3g%s", r$rank_p, sig(r$rank_p)),
            if (is.na(r$snp_density_p)) "-" else sprintf("%.3g%s", r$snp_density_p, sig(r$snp_density_p)),
            r$adj_r_squared)
  }
  lines <- c(lines,
    "## Robustness check: D_eff ~ Recombination + Rank (+ SNP density)",
    "",
    "A frequent and legitimate concern is that windows with higher local",
    "recombination might simply happen to have higher PCA rank (bounded by",
    "the number of usable samples/SNPs) and/or higher local SNP density, and",
    "that this - rather than recombination rate per se - drives the observed",
    "D_eff-recombination correlation. To test this directly, per dataset and",
    "window definition, three nested linear models were fit:",
    "",
    "- **m1_recomb_only**: `D_eff ~ Recombination`",
    "- **m2_recomb_plus_rank**: `D_eff ~ Recombination + Rank`",
    "- **m3_recomb_plus_rank_plus_density**: `D_eff ~ Recombination + Rank + SNP_density`",
    "  (SNP_density = SNPs per kb of window span; fitted only when window",
    "  span varies, i.e. physical windows / snp_count windows with variable",
    "  genomic span - not meaningful for windows of perfectly fixed span).",
    "",
    "| Dataset | Window definition | Model | n | Recomb. coef. | Recomb. p | Rank p | SNP density p | adj. R² |",
    "|---|---|---|---|---|---|---|---|---|"
  )
  for (i in seq_len(nrow(regression_summary))) lines <- c(lines, fmt_reg_row(regression_summary[i]))
  lines <- c(lines, "",
    "`*` p<0.05, `**` p<0.01, `***` p<0.001.",
    "",
    "**Interpretation:** if the Recombination coefficient remains significant",
    "(and similar in sign/magnitude) in `m2_recomb_plus_rank` and",
    "`m3_recomb_plus_rank_plus_density` relative to `m1_recomb_only`, the",
    "D_eff-recombination relationship is NOT simply an artefact of rank or",
    "SNP-density covariation, and the interpretation that local recombination",
    "rate itself shapes effective dimensionality is substantially",
    "strengthened. See `regression_summary.tsv` for the full machine-readable",
    "table (including standard errors and t-statistics for the recombination",
    "term)."
  )
}

lines <- c(lines, "",
  "See `correlation_summary.tsv` for the full simple-correlation table,",
  "`windows_with_recombination_<Dataset>.tsv` for the underlying merged",
  "per-window data, and `figures/` for scatter plots and genome-track overlays",
  "of D_eff vs. recombination rate."
)
writeLines(lines, file.path(out_dir, "recombination_correlation_report.md"))
cat("Wrote recombination_correlation_report.md\n")

cat("Recombination-map correlation stage complete. Output:", out_dir, "\n")
quit(status = 0)
