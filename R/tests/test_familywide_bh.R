#!/usr/bin/env Rscript
# ==============================================================================
# test_familywide_bh.R
#
# Regression test for the window-PC multiple-testing family.
#
# Checks that the family-wide BH correction (one BH over all converged focal
# tests per dataset) reproduces the independently verified neutral result:
#   family-wide BH : 5 / 100 datasets with >= 1 significant window at FDR 0.05
#   per-stratum BH : 47 / 100 datasets (legacy; each window x PC x focal
#                    term corrected separately)
#
# Reads the existing neutral window tables (05_pc_models), recomputes BH from
# the raw p-values, and does not refit any model.
#
# Usage: Rscript R/tests/test_familywide_bh.R
# Exit status 0 only if every check passes.
# ==============================================================================
suppressWarnings(suppressMessages(library(data.table)))

args <- commandArgs(trailingOnly = FALSE)
script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", args, value = TRUE))))
source(file.path(script_dir, "..", "lib_fdr.R"))

NEUTRAL <- "/media/inter/mkapun/projects/HaplotypePCA/datapaper/results/simulations/SimParSpace/neutral/covare_results_rslope_newrules"
FOCAL <- "GenScaled:Population"
ALPHA <- 0.05
EXPECT_FAMILY <- 5L
EXPECT_PERSTRATUM <- 47L

n_fail <- 0L
check <- function(name, ok) {
  ok <- isTRUE(ok)
  cat(sprintf("[%s] %s\n", if (ok) "PASS" else "FAIL", name))
  if (!ok) n_fail <<- n_fail + 1L
}

dirs <- Sys.glob(file.path(NEUTRAL, "dataset_*"))
check("neutral window tables present (100 datasets)", length(dirs) == 100L)

count_positive <- function(dt, group_cols) {
  hit <- dt[, {
    p <- p_value
    q <- adjust_pvalues(p, "BH")
    .(hit = any(q < ALPHA, na.rm = TRUE))
  }, by = group_cols]
  hit
}

fam_hits <- 0L
strat_hits <- 0L
for (d in dirs) {
  f <- file.path(d, "05_pc_models", "pc_model_results.tsv")
  dt <- fread(f)
  dt <- dt[focal_term == FOCAL & converged %in% TRUE & !is.na(p_value)]
  # family-wide: one BH over all converged focal tests in the dataset
  q_fam <- adjust_pvalues(dt$p_value, "BH")
  if (any(q_fam < ALPHA, na.rm = TRUE)) fam_hits <- fam_hits + 1L
  # per-stratum (legacy): BH within window x size x step x PC x focal term
  dt[, q_strat := adjust_pvalues(p_value, "BH"),
     by = .(window_type, requested_size, requested_step, pc, focal_term)]
  if (any(dt$q_strat < ALPHA, na.rm = TRUE)) strat_hits <- strat_hits + 1L
}

check(sprintf("family-wide BH: %d/100 datasets positive (expected %d)", fam_hits, EXPECT_FAMILY),
      fam_hits == EXPECT_FAMILY)
check(sprintf("per-stratum BH: %d/100 datasets positive (expected %d)", strat_hits, EXPECT_PERSTRATUM),
      strat_hits == EXPECT_PERSTRATUM)
check("family-wide result is more conservative than per-stratum", fam_hits < strat_hits)

# Unit check on the correction itself: BH on a known vector
v <- c(0.001, 0.008, 0.039, 0.041, 0.042, 0.06, 0.074, 0.205, 0.212, 0.216)
check("adjust_pvalues(BH) matches p.adjust(BH) on a fixed vector",
      isTRUE(all.equal(adjust_pvalues(v, "BH"), p.adjust(v, "BH"))))

cat(sprintf("\n%d check(s) failed.\n", n_fail))
quit(status = if (n_fail == 0L) 0L else 1L)
