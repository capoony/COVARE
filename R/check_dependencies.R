#!/usr/bin/env Rscript
# ==============================================================================
# check_dependencies.R
#
# Checks that all R packages required by the COVARE pipeline are
# installed. Optionally installs missing packages from CRAN/Bioconductor.
# Writes a package-version manifest and R sessionInfo() to the logs directory.
#
# Usage:
#   Rscript check_dependencies.R --log-dir <dir> [--install] [--no-install]
#
# Exit codes:
#   0  all required packages available (after optional install)
#   1  missing packages and installation not permitted / failed
# ==============================================================================

suppressWarnings(suppressMessages(library(optparse)))

option_list <- list(
  make_option("--log-dir", type = "character", default = "results/logs",
              help = "Directory to write dependency manifest to"),
  make_option("--install", action = "store_true", default = FALSE,
              help = "Attempt to install missing packages automatically"),
  make_option("--no-install", action = "store_true", default = FALSE,
              help = "Never attempt installation; fail immediately if packages are missing")
)
opt <- parse_args(OptionParser(option_list = option_list))

log_dir <- opt[["log-dir"]]
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

cran_pkgs <- c(
  "optparse", "yaml", "jsonlite", "data.table", "R.utils",
  "lme4", "lmerTest", "Matrix", "MASS", "car",
  "ggplot2", "patchwork", "scales", "viridisLite",
  "future.apply",
  "rmarkdown", "knitr"
)


bioc_pkgs <- c("qvalue")
# glmmTMB is on CRAN but treated separately because it can require
# compilation; it is required for model.family = "betabinomial"
# (see lib_models.R / lib_config.R).
cran_pkgs <- c(cran_pkgs, "glmmTMB")

# RhpcBLASctl allows lib_config.R to explicitly cap the number of BLAS/LAPACK
# threads used per R process (see lib_config.R for the full rationale: on
# high-core-count machines, uncapped per-worker BLAS threading combined with
# future.apply-parallel model fitting has been observed to cause segfaults
# and silently-dropped results). It is OPTIONAL because lib_config.R already
# applies an environment-variable-based fallback (OMP_NUM_THREADS /
# OPENBLAS_NUM_THREADS / MKL_NUM_THREADS) that is effective for the most
# common BLAS backends (OpenBLAS, MKL) without requiring this package; its
# absence must not block the pipeline.
cran_pkgs <- c(cran_pkgs, "RhpcBLASctl")

# qvalue (Storey q-values) is OPTIONAL: lib_fdr.R automatically falls back to
# Benjamini-Hochberg with a warning if it is not installed, so its absence
# must not block the pipeline.
optional_pkgs <- c("qvalue", "RhpcBLASctl")


all_pkgs <- c(cran_pkgs, bioc_pkgs)

missing_pkgs <- all_pkgs[!vapply(all_pkgs, requireNamespace, logical(1), quietly = TRUE)]
missing_optional <- intersect(missing_pkgs, optional_pkgs)
missing_pkgs <- setdiff(missing_pkgs, optional_pkgs)

if (length(missing_optional) > 0) {
  message("NOTE: optional package(s) not installed: ", paste(missing_optional, collapse = ", "),
          ". Affected features will fall back to a conservative default (e.g. BH instead of q-values).")
}

if (length(missing_pkgs) > 0) {
  message("Missing R packages: ", paste(missing_pkgs, collapse = ", "))

  if (isTRUE(opt[["no-install"]])) {
    message("ERROR: --no-install specified; cannot proceed with missing packages.")
    quit(status = 1)
  }

  if (isTRUE(opt$install)) {
    message("Attempting to install missing packages ...")
    cran_missing <- intersect(missing_pkgs, cran_pkgs)
    bioc_missing <- intersect(missing_pkgs, bioc_pkgs)

    if (length(cran_missing) > 0) {
      install.packages(cran_missing, repos = "https://cloud.r-project.org")
    }
    if (length(bioc_missing) > 0) {
      if (!requireNamespace("BiocManager", quietly = TRUE)) {
        install.packages("BiocManager", repos = "https://cloud.r-project.org")
      }
      BiocManager::install(bioc_missing, update = FALSE, ask = FALSE)
    }

    still_missing <- all_pkgs[!vapply(all_pkgs, requireNamespace, logical(1), quietly = TRUE)]
    if (length(still_missing) > 0) {
      message("ERROR: Failed to install: ", paste(still_missing, collapse = ", "))
      quit(status = 1)
    }
    message("All missing packages successfully installed.")
  } else {
    message("ERROR: Missing packages present and --install not specified.")
    message("Re-run with --install to attempt automatic installation, or install manually:")
    message("  install.packages(c(", paste(sprintf('"%s"', intersect(missing_pkgs, cran_pkgs)), collapse = ", "), "))")
    if (length(intersect(missing_pkgs, bioc_pkgs)) > 0) {
      message("  BiocManager::install(c(", paste(sprintf('"%s"', intersect(missing_pkgs, bioc_pkgs)), collapse = ", "), "))")
    }
    quit(status = 1)
  }
}

# Write manifest
pkg_versions <- vapply(all_pkgs, function(p) {
  tryCatch(as.character(utils::packageVersion(p)), error = function(e) NA_character_)
}, character(1))

manifest <- data.frame(package = all_pkgs, version = pkg_versions, stringsAsFactors = FALSE)
write.csv(manifest, file.path(log_dir, "package_versions.csv"), row.names = FALSE)

writeLines(capture.output(sessionInfo()), file.path(log_dir, "sessionInfo.txt"))

message("Dependency check complete. All required packages available.")
quit(status = 0)
