#!/usr/bin/env Rscript
# ==============================================================================
# run_define_windows.R
#
# Stage 04: Definition of genomic windows.
#
# Enumerates all configured fixed physical (bp size x step) and fixed
# SNP-count (N x step) window combinations per chromosome, never spanning
# chromosome/scaffold boundaries, and annotates each window with observed
# span, SNP count, missingness, mean AF, and mean weight (where available).
#
# Usage:
#   Rscript run_define_windows.R --config <config.yaml>
# ==============================================================================

suppressWarnings(suppressMessages({
  library(optparse)
  library(data.table)
}))

script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE))))
source(file.path(script_dir, "lib_config.R"))
source(file.path(script_dir, "lib_windows.R"))

option_list <- list(
  make_option("--config", type = "character", help = "Path to pipeline_config.yaml")
)
opt <- parse_args(OptionParser(option_list = option_list))
if (is.null(opt$config)) stop("Usage error: --config is required.", call. = FALSE)

cfg <- load_pipeline_config(opt$config)
in_dir <- file.path(cfg$paths$output_dir, "01_filtered_data")
out_dir <- file.path(cfg$paths$output_dir, "03_windows")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

filtered_path <- file.path(in_dir, "filtered_data.rds")
if (!file.exists(filtered_path)) {
  stop("Input error: filtered_data.rds not found. Run stage 02 (filtering) first.", call. = FALSE)
}
d <- readRDS(filtered_path)

cat("=== HaplotypePCA :: Stage 04 - Window definition ===\n")
cat(sprintf("Chromosomes: %d ; total SNPs: %d\n", length(unique(d$af$CHROM_)), nrow(d$af)))

wins <- build_all_windows(d$af, cfg$windows)
wins <- annotate_window_stats(wins, d$af, d$weight, d$sample_cols)

cat(sprintf("Constructed %d windows across %d chromosome(s) and %d window-definition combination(s).\n",
            nrow(wins), length(unique(wins$CHROM)),
            length(unique(paste(wins$window_type, wins$requested_size, wins$requested_step)))))

fwrite(wins, file.path(out_dir, "windows.tsv"), sep = "\t")
saveRDS(list(windows = wins, filtered_data_path = filtered_path), file.path(out_dir, "windows.rds"))

by_def <- wins[, .(n_windows = .N, mean_n_snps = mean(n_snps), mean_span_bp = mean(observed_span_bp)),
                by = .(window_type, requested_size, requested_step)]
fwrite(by_def, file.path(out_dir, "windows_summary_by_definition.tsv"), sep = "\t")

cat("Window definitions summary:\n")
print(by_def)

cat("Stage 04 complete. Output:", out_dir, "\n")
quit(status = 0)
