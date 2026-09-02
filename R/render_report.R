#!/usr/bin/env Rscript
# ==============================================================================
# render_report.R
#
# Renders run_report.Rmd to HTML using the pipeline configuration, writing
# the output into <output_dir>/09_reports/.

#
# Usage:
#   Rscript render_report.R --config <config.yaml>
# ==============================================================================

suppressWarnings(suppressMessages({
  library(optparse)
  library(rmarkdown)
}))

script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE))))
source(file.path(script_dir, "lib_config.R"))

option_list <- list(
  make_option("--config", type = "character", help = "Path to pipeline_config.yaml")
)
opt <- parse_args(OptionParser(option_list = option_list))
if (is.null(opt$config)) stop("Usage error: --config is required.", call. = FALSE)

cfg <- load_pipeline_config(opt$config)
out_dir <- file.path(cfg$paths$output_dir, "09_reports")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("=== HaplotypePCA :: Stage 10 - Final report ===\n")


# ------------------------------------------------------------------------------
# Isolate rmarkdown's intermediate knitting artifacts (e.g. run_report.knit.md,
# a temporary .Rmd copy, and any intermediate figure files) in a run-specific
# directory.
#
# By default, rmarkdown::render() writes these intermediates into the SAME
# directory as the input .Rmd file (here: R/, shared by every dataset/config),
# NOT into this run's own output_dir. Since R/run_report.Rmd itself is shared
# across all pipeline configs, running shell/main.sh concurrently for two
# different datasets/configs (e.g. via run_all_datasets.sh, or independent
# background invocations) would otherwise have both processes' render() calls
# write to the same intermediates path in R/ at the same time, silently
# corrupting/overwriting each other's report output.
#
# Using a freshly created, uniquely named subdirectory of THIS run's own
# out_dir (which is already dataset-specific) as intermediates_dir guarantees
# no collision between concurrent runs, regardless of how many pipelines are
# executing in parallel. The directory is removed again once rendering
# completes (or fails).
# ------------------------------------------------------------------------------
render_tmp_dir <- tempfile(pattern = "render_", tmpdir = out_dir)
dir.create(render_tmp_dir, recursive = TRUE, showWarnings = FALSE)
on.exit(unlink(render_tmp_dir, recursive = TRUE, force = TRUE), add = TRUE)

rmarkdown::render(
  input = file.path(script_dir, "run_report.Rmd"),
  output_file = "pipeline_summary_report.html",
  output_dir = out_dir,
  intermediates_dir = render_tmp_dir,
  params = list(config = normalizePath(opt$config)),
  envir = new.env(),
  quiet = TRUE
)

cat("Report rendered:", file.path(out_dir, "pipeline_summary_report.html"), "\n")
quit(status = 0)

