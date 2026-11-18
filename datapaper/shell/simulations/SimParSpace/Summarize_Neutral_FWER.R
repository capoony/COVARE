#!/usr/bin/env Rscript
# ==============================================================================
# Summarize_Neutral_FWER.R
#
# False-positive assessment of COVARE under neutral evolution (s = 0 in both
# treatments). For every neutral dataset it reads the PC-score model results
# (<neutral_root>/covare_results/dataset_XXX/05_pc_models/pc_model_results.tsv), keeps the
# Generation:Population (= Generation x Treatment) p-values and reports:
#
#   * QQ plot of observed vs expected -log10(p) (pooled, and per window definition)
#   * Empirical family-wise error rate (FWER): the proportion of datasets with at least
#     one window significant after Bonferroni correction across ALL tested windows
#     (all window definitions x all retained PCs) of that dataset, i.e.
#         min(p) * N_tests < alpha     (N_tests = number of non-NA p-values in the dataset)
#   * Secondary: FWER with Bonferroni applied within each window definition x PC family
#     (the stratification used by pipeline stage 07), and the proportion of nominal p < alpha.
#
# p-values: the pipeline's primary `p_value` column, back-filled from `raw_p_value` ONLY
# for converged (singular-but-converged) fits, exactly as run_multiple_testing.R does.
# Non-converged fits (NA p) are excluded from N_tests and counted in the report.
#
# CAVEAT: windows overlap and PCs within a window are correlated, so the tests are
# positively dependent and Bonferroni over all of them is conservative (empirical FWER is
# expected to be <= alpha). The QQ band assumes independence: use it as a guide only.
#
# Usage:
#   [MODEL_TAG=<tag>] Rscript Summarize_Neutral_FWER.R [neutral_root] [alpha=0.05] [focal_term=Generation:Population]
#   MODEL_TAG selects covare_results_<tag>/ and writes summary_<tag>/ (default: baseline model).
# Outputs in <neutral_root>/summary/:
#   window tests:  per_dataset_summary.tsv, fwer_summary.tsv, qq_plot.png/.pdf
#   SNP-wise tests (stage 03, if present; Bonferroni across all SNPs of a dataset):
#                  per_dataset_summary_snpwise.tsv, fwer_summary_snpwise.tsv,
#                  qq_plot_snpwise.png/.pdf
# ==============================================================================

suppressWarnings(suppressMessages(library(data.table)))

args <- commandArgs(trailingOnly = TRUE)
script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE))))
default_root <- normalizePath(file.path(script_dir, "..", "..", "..", "results", "simulations", "SimParSpace", "neutral"),
                              mustWork = FALSE)
root <- if (length(args) >= 1) args[1] else default_root
alpha <- if (length(args) >= 2) as.numeric(args[2]) else 0.05
focal <- if (length(args) >= 3) args[3] else "Generation:Population"

model_tag <- Sys.getenv("MODEL_TAG", "")   # "" = baseline model; otherwise covare_results_<tag>/ -> summary_<tag>/
sfx <- if (nzchar(model_tag)) paste0("_", model_tag) else ""
res_dir <- file.path(root, paste0("covare_results", sfx))
out_dir <- file.path(root, paste0("summary", sfx))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

files <- sort(Sys.glob(file.path(res_dir, "dataset_*", "05_pc_models", "pc_model_results.tsv")))
if (length(files) == 0) stop("No pc_model_results.tsv found under ", res_dir, ". Run the COVARE analysis first (run_neutral_full_workflow.sh step run_window).")
cat(sprintf("Reading %d neutral datasets from %s (focal term: %s, alpha = %g)\n", length(files), res_dir, focal, alpha))

# ---- Read p-values -----------------------------------------------------------
read_one <- function(f) {
  d <- fread(f, showProgress = FALSE)
  if (nrow(d) == 0 || !"focal_term" %in% names(d)) return(NULL)
  d <- d[focal_term == focal]
  if (nrow(d) == 0) return(NULL)
  if (!"converged" %in% names(d)) d[, converged := TRUE]
  if (!"raw_p_value" %in% names(d)) d[, raw_p_value := NA_real_]
  d[, converged := as.logical(converged)]
  # same back-fill rule as R/run_multiple_testing.R: singular-but-converged fits only
  bf <- which(is.na(d$p_value) & !is.na(d$raw_p_value) & d$converged %in% TRUE)
  if (length(bf) > 0) d[bf, p_value := raw_p_value]
  d[, `:=`(dataset = basename(dirname(dirname(f))),
           wdef = sprintf("%s_%s_%s", window_type, requested_size, requested_step))]
  d[, .(dataset, wdef, window_id, pc, p_value)]
}
all_p <- rbindlist(lapply(files, read_one))
if (nrow(all_p) == 0) stop("No '", focal, "' rows found in any results file.")
n_na <- sum(is.na(all_p$p_value))
cat(sprintf("Total tests: %d (NA p-values excluded: %d)\n", nrow(all_p), n_na))
all_p <- all_p[!is.na(p_value)]

# ---- Per-dataset Bonferroni --------------------------------------------------
per_ds <- all_p[, .(n_tests = .N, min_p = min(p_value), n_nominal = sum(p_value < alpha)), by = dataset]
per_ds[, min_p_bonf := pmin(1, min_p * n_tests)]
per_ds[, any_significant := min_p_bonf < alpha]

# Secondary: Bonferroni within each (window definition x PC) family
fam <- all_p[, .(n = .N, min_p = min(p_value)), by = .(dataset, wdef, pc)]
fam[, sig := pmin(1, min_p * n) < alpha]
per_ds <- merge(per_ds, fam[, .(any_significant_within_family = any(sig)), by = dataset], by = "dataset")
fwrite(per_ds[order(dataset)], file.path(out_dir, "per_dataset_summary.tsv"), sep = "\t")

# ---- Summary statistics ------------------------------------------------------
n_ds <- nrow(per_ds)
k <- sum(per_ds$any_significant);               ci <- binom.test(k, n_ds)$conf.int
k2 <- sum(per_ds$any_significant_within_family); ci2 <- binom.test(k2, n_ds)$conf.int
ks <- suppressWarnings(ks.test(all_p$p_value, "punif")$p.value)

summ <- data.table(
  metric = c("datasets_analysed", "alpha", "tests_per_dataset_median", "tests_per_dataset_min",
             "tests_per_dataset_max", "NA_pvalues_excluded_total",
             "empirical_FWER_bonferroni_all_windows", "FWER_95CI_low", "FWER_95CI_high",
             "n_datasets_with_at_least_1_significant_window",
             "empirical_FWER_bonferroni_within_windowdef_x_PC", "FWER_within_95CI_low", "FWER_within_95CI_high",
             "proportion_nominal_p_below_alpha", "KS_pooled_p_vs_uniform_(dependent_tests_descriptive)"),
  value = c(n_ds, alpha, median(per_ds$n_tests), min(per_ds$n_tests), max(per_ds$n_tests), n_na,
            k / n_ds, ci[1], ci[2], k, k2 / n_ds, ci2[1], ci2[2], mean(all_p$p_value < alpha), ks))
fwrite(summ, file.path(out_dir, "fwer_summary.tsv"), sep = "\t")

if (length(files) != n_ds) cat(sprintf("NOTE: %d of %d result files had no usable '%s' p-values.\n", length(files) - n_ds, length(files), focal))
cat("\n================ Neutral false-positive summary ================\n")
cat(sprintf("Datasets analysed:                        %d\n", n_ds))
cat(sprintf("Tests per dataset (median [min-max]):     %g [%g-%g]\n", median(per_ds$n_tests), min(per_ds$n_tests), max(per_ds$n_tests)))
cat(sprintf("Empirical FWER (Bonferroni, ALL windows): %d/%d = %.3f  (95%% CI %.3f-%.3f)\n", k, n_ds, k / n_ds, ci[1], ci[2]))
cat(sprintf("  (Bonferroni within window def x PC):    %d/%d = %.3f  (95%% CI %.3f-%.3f)\n", k2, n_ds, k2 / n_ds, ci2[1], ci2[2]))
cat(sprintf("Proportion of nominal p < %g:            %.4f\n", alpha, mean(all_p$p_value < alpha)))
cat("================================================================\n")

# ---- QQ plot (base R): pooled + one panel per window definition ---------------
qq_panel <- function(p, main) {
  p <- sort(p[p > 0]); n <- length(p)
  if (n == 0) { plot.new(); title(main); return(invisible()) }
  i <- seq_len(n); expd <- (i - 0.5) / n
  lo <- qbeta(0.025, i, n - i + 1); hi <- qbeta(0.975, i, n - i + 1)   # pointwise 95% band (independence assumed)
  lim <- c(0, max(-log10(p), -log10(expd)) * 1.05)
  plot(NA, xlim = c(0, -log10(min(expd)) * 1.05), ylim = lim, xlab = "Expected -log10(p)",
       ylab = "Observed -log10(p)", main = main, cex.main = 0.9)
  polygon(c(-log10(expd), rev(-log10(expd))), c(-log10(hi), rev(-log10(lo))), col = "grey88", border = NA)
  abline(0, 1, col = "red", lty = 2)
  points(-log10(expd), -log10(p), pch = 16, cex = 0.5)
  legend("topleft", bty = "n", cex = 0.8, legend = sprintf("n = %d tests", n))
}
plot_qq <- function() {
  wdefs <- sort(unique(all_p$wdef)); np <- 1 + length(wdefs)
  op <- par(mfrow = c(ceiling(np / 3), min(3, np)), mar = c(4, 4, 3, 1)); on.exit(par(op))
  qq_panel(all_p$p_value, sprintf("All windows pooled\n(%d datasets; FWER = %.3f)", n_ds, k / n_ds))
  for (w in wdefs) qq_panel(all_p[wdef == w, p_value], w)
}
nr <- ceiling((1 + length(unique(all_p$wdef))) / 3); nc <- min(3, 1 + length(unique(all_p$wdef)))
png(file.path(out_dir, "qq_plot.png"), width = 450 * nc, height = 450 * nr, res = 110); plot_qq(); invisible(dev.off())
pdf(file.path(out_dir, "qq_plot.pdf"), width = 4.5 * nc, height = 4.5 * nr); plot_qq(); invisible(dev.off())
cat(sprintf("Wrote %s/{per_dataset_summary.tsv,fwer_summary.tsv,qq_plot.png,qq_plot.pdf}\n", out_dir))

# ==============================================================================
# SNP-wise tests (stage 03): same focal term, same Bonferroni logic, per dataset.
# Family = all SNPs tested in a dataset (~80k). SNPs are in linkage disequilibrium, so
# the tests are dependent and Bonferroni is conservative here as well.
# Skipped (with a note) if no snpwise_results.tsv exist.
# ==============================================================================
snp_files <- sort(Sys.glob(file.path(res_dir, "dataset_*", "02_snp_models", "snpwise_results.tsv")))
snp_scope <- "ALL SNPs"
if (length(snp_files) == 0) {   # SNP-wise run on a random SNP subset (Generate_Neutral_Configs.R, SNP_SUBSET=n)
  snp_files <- sort(Sys.glob(file.path(root, paste0("covare_results", sfx, "_snpsub"), "dataset_*", "02_snp_models", "snpwise_results.tsv")))
  if (length(snp_files) > 0) {
    snp_scope <- "SUBSET of SNPs"
    cat("\nNOTE: SNP-wise results come from a random SNP SUBSET. Calibration (QQ, proportion p<alpha) is\n",
        "     representative; the Bonferroni FWER below is the FWER of the SUBSET (n tests = subset size) and\n",
        "     is NOT the genome-wide FWER (which would use all ~80k SNP tests).\n")
  }
}
if (length(snp_files) == 0) {
  cat("\nNOTE: no SNP-wise results (02_snp_models/snpwise_results.tsv) found; SNP-wise summary skipped.\n")
} else {
  cat(sprintf("\nReading SNP-wise results from %d datasets ...\n", length(snp_files)))
  read_snp <- function(f) {
    d <- fread(f, showProgress = FALSE, select = c("CHROM", "POS", "converged", "focal_term", "p_value", "raw_p_value"))
    d <- d[focal_term == focal]
    if (nrow(d) == 0) return(NULL)
    d[, converged := as.logical(converged)]
    bf <- which(is.na(d$p_value) & !is.na(d$raw_p_value) & d$converged %in% TRUE)   # as in run_multiple_testing.R
    if (length(bf) > 0) d[bf, p_value := raw_p_value]
    d[, dataset := basename(dirname(dirname(f)))]
    d[, .(dataset, CHROM, POS, converged, p_value)]
  }
  snp_p <- rbindlist(lapply(snp_files, read_snp))
  if (nrow(snp_p) == 0) stop("No '", focal, "' rows in the SNP-wise results.")
  n_snp_total <- nrow(snp_p); n_snp_na <- sum(is.na(snp_p$p_value)); n_snp_nc <- sum(!snp_p$converged %in% TRUE)
  snp_p <- snp_p[!is.na(p_value)]

  s_ds <- snp_p[, .(n_tests = .N, min_p = min(p_value), n_nominal = sum(p_value < alpha)), by = dataset]
  s_ds[, min_p_bonf := pmin(1, min_p * n_tests)]
  s_ds[, any_significant := min_p_bonf < alpha]
  fwrite(s_ds[order(dataset)], file.path(out_dir, "per_dataset_summary_snpwise.tsv"), sep = "\t")

  sn <- nrow(s_ds); sk <- sum(s_ds$any_significant); sci <- binom.test(sk, sn)$conf.int
  sks <- suppressWarnings(ks.test(snp_p$p_value, "punif")$p.value)
  s_summ <- data.table(
    metric = c("datasets_analysed", "alpha", "snps_per_dataset_median", "snps_per_dataset_min", "snps_per_dataset_max",
               "rows_total", "rows_NA_pvalue_excluded", "rows_not_converged",
               "empirical_FWER_bonferroni_over_tested_SNPs", "FWER_95CI_low", "FWER_95CI_high",
               "n_datasets_with_at_least_1_significant_SNP", "proportion_nominal_p_below_alpha",
               "KS_pooled_p_vs_uniform_(dependent_tests_descriptive)"),
    value = c(sn, alpha, median(s_ds$n_tests), min(s_ds$n_tests), max(s_ds$n_tests), n_snp_total, n_snp_na, n_snp_nc,
              sk / sn, sci[1], sci[2], sk, mean(snp_p$p_value < alpha), sks))
  fwrite(s_summ, file.path(out_dir, "fwer_summary_snpwise.tsv"), sep = "\t")

  cat("\n============== Neutral false-positive summary: SNP-wise ==============\n")
  cat(sprintf("Datasets analysed:                        %d\n", sn))
  cat(sprintf("SNPs tested per dataset (median [min-max]): %g [%g-%g]\n", median(s_ds$n_tests), min(s_ds$n_tests), max(s_ds$n_tests)))
  cat(sprintf("Rows with NA p (excluded) / not converged:  %d / %d of %d\n", n_snp_na, n_snp_nc, n_snp_total))
  cat(sprintf("Empirical FWER (Bonferroni, %s): %d/%d = %.3f  (95%% CI %.3f-%.3f)\n", snp_scope, sk, sn, sk / sn, sci[1], sci[2]))
  cat(sprintf("Proportion of nominal p < %g:            %.4f\n", alpha, mean(snp_p$p_value < alpha)))
  cat("======================================================================\n")

  # SNP-wise QQ plot: pooled p-values with a pointwise 95% band; plotted with thinning of the
  # non-informative bulk (every point with expected -log10(p) <= 2 is thinned to keep files small).
  qq_snp <- function() {
    p <- sort(snp_p$p_value[snp_p$p_value > 0]); n <- length(p); i <- seq_len(n); expd <- (i - 0.5) / n
    keep <- (-log10(expd) > 2) | (i %% max(1, n %/% 20000) == 0)
    lo <- qbeta(0.025, i, n - i + 1); hi <- qbeta(0.975, i, n - i + 1)
    plot(NA, xlim = c(0, -log10(min(expd)) * 1.05), ylim = c(0, max(-log10(p)) * 1.05),
         xlab = "Expected -log10(p)", ylab = "Observed -log10(p)",
         main = sprintf("SNP-wise %s\n(%d datasets, %d SNP tests; FWER = %.3f)", focal, sn, n, sk / sn), cex.main = 0.9)
    polygon(c(-log10(expd[keep]), rev(-log10(expd[keep]))), c(-log10(hi[keep]), rev(-log10(lo[keep]))), col = "grey88", border = NA)
    abline(0, 1, col = "red", lty = 2)
    points(-log10(expd[keep]), -log10(p[keep]), pch = 16, cex = 0.4)
  }
  png(file.path(out_dir, "qq_plot_snpwise.png"), width = 600, height = 600, res = 110); qq_snp(); invisible(dev.off())
  pdf(file.path(out_dir, "qq_plot_snpwise.pdf"), width = 5.5, height = 5.5); qq_snp(); invisible(dev.off())
  cat(sprintf("Wrote %s/{per_dataset_summary_snpwise.tsv,fwer_summary_snpwise.tsv,qq_plot_snpwise.png,qq_plot_snpwise.pdf}\n", out_dir))
}
