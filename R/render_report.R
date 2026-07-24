#!/usr/bin/env Rscript
# ==============================================================================
# render_report.R
#
# Renders run_report.Rmd to HTML using the pipeline configuration, writing
# the output into <output_dir>/11_reports/.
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
out_dir <- file.path(cfg$paths$output_dir, "11_reports")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("=== HaplotypePCA :: Stage 12 - Final report ===\n")

rmarkdown::render(
  input = file.path(script_dir, "run_report.Rmd"),
  output_file = "pipeline_summary_report.html",
  output_dir = out_dir,
  params = list(config = normalizePath(opt$config)),
  envir = new.env(),
  quiet = TRUE
)

cat("Report rendered:", file.path(out_dir, "pipeline_summary_report.html"), "\n")
quit(status = 0)
