#!/usr/bin/env Rscript
# ==============================================================================
# Generate_Neutral_Consistent_Configs.R
#
# Writes one config per neutral dataset (100 datasets) for the consistent final
# reanalysis. Inputs are the EXISTING 3000-SNP neutral subsamples and depth
# file; the only changes from neutral/configs_rslope_snpsub are the output
# directory (new, under consistent_final/) and the thread count. The model,
# windows, filtering and testing settings are copied unchanged.
#
# Usage:
#   Rscript Generate_Neutral_Consistent_Configs.R --template <config_dataset_001.yaml> \
#       --outroot <consistent_final/neutral> --threads 10
# ==============================================================================

suppressWarnings(suppressMessages({
  library(yaml)
  library(optparse)
}))

option_list <- list(
  make_option("--template", type = "character", help = "Existing neutral snpsub config (template)"),
  make_option("--outroot", type = "character", help = "New output root"),
  make_option("--threads", type = "integer", default = 10, help = "compute.threads")
)
opt <- parse_args(OptionParser(option_list = option_list))
if (is.null(opt$template) || is.null(opt$outroot)) stop("--template and --outroot are required", call. = FALSE)

tpl <- yaml::read_yaml(opt$template)
cfg_dir <- file.path(opt$outroot, "configs"); dir.create(cfg_dir, recursive = TRUE, showWarnings = FALSE)
res_root <- file.path(opt$outroot, "results"); dir.create(res_root, recursive = TRUE, showWarnings = FALSE)

neutral_root <- dirname(dirname(tpl$paths$output_dir))  # .../neutral
sub_af_root <- file.path(neutral_root, "af_snpsub")
manifest <- list()
for (k in 1:100) {
  tag <- sprintf("dataset_%03d", k)
  af <- file.path(sub_af_root, tag, "AlleleFrequencies_Ne1000_control_selected.af.gz")
  if (!file.exists(af)) stop("missing neutral AF subsample: ", af, call. = FALSE)
  cfg <- tpl
  cfg$paths$af_matrix <- file.path(sub_af_root, tag, "AlleleFrequencies_Ne1000_control_selected.af.gz")
  cfg$paths$output_dir <- file.path(res_root, tag)
  cfg$compute$threads <- opt$threads
  cfg_path <- file.path(cfg_dir, paste0("config_", tag, ".yaml"))
  write_yaml(cfg, cfg_path)
  manifest[[length(manifest) + 1]] <- data.frame(run_name = tag, config_path = cfg_path,
                                                 output_dir = cfg$paths$output_dir, stringsAsFactors = FALSE)
}
write.csv(do.call(rbind, manifest), file.path(opt$outroot, "run_manifest.csv"), row.names = FALSE)
cat(sprintf("Wrote %d neutral configs to %s\n", length(manifest), cfg_dir))
quit(status = 0)
