#!/usr/bin/env Rscript
# ==============================================================================
# Generate_FullSNP_Configs.R
#
# Writes the FINAL benchmark configs on COMPLETE SNP sets (no subsampling), for
# neutral (100 datasets) and selection (144 = 36 parameter combinations x 4 Ne,
# 10 replicates). Model, windows, filtering, convergence and testing settings
# are copied unchanged from the validated template; only the input AF/depth
# paths, metadata path (unchanged, same file for both sides), output directory
# and thread count differ.
#
# Usage:
#   Rscript Generate_FullSNP_Configs.R --template <any validated config> \
#       --outroot <consistent_final_full> --threads 10
# ==============================================================================

suppressWarnings(suppressMessages({
  library(yaml)
  library(optparse)
}))

option_list <- list(
  make_option("--template", type = "character", help = "Validated config (model/windows template)"),
  make_option("--sim-root", type = "character", help = "SimParSpace root directory"),
  make_option("--outroot", type = "character", help = "New output root"),
  make_option("--threads", type = "integer", default = 10, help = "compute.threads")
)
opt <- parse_args(OptionParser(option_list = option_list))
for (req in c("template", "sim-root", "outroot")) {
  if (is.null(opt[[req]])) stop("--", req, " is required", call. = FALSE)
}

root <- opt[["sim-root"]]
tpl <- yaml::read_yaml(opt$template)
meta <- file.path(root, "shell", "metadata_rslope", "metadata_10rep_rslope.csv")
if (!file.exists(meta)) stop("missing metadata: ", meta, call. = FALSE)

neut_cfg_dir <- file.path(opt$outroot, "neutral", "configs")
neut_res_dir <- file.path(opt$outroot, "neutral", "results")
sel_cfg_dir <- file.path(opt$outroot, "selection", "configs")
sel_res_dir <- file.path(opt$outroot, "selection", "results")
for (d in c(neut_cfg_dir, neut_res_dir, sel_cfg_dir, sel_res_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

write_one <- function(af, dep, out_dir, cfg_path) {
  cfg <- tpl
  cfg$paths$af_matrix <- af
  cfg$paths$metadata <- meta
  cfg$paths$weight_matrix <- dep
  cfg$paths$output_dir <- out_dir
  cfg$compute$threads <- opt$threads
  write_yaml(cfg, cfg_path)
}

# ---- neutral: 100 datasets, full SNP set ----
neut_depth <- file.path(root, "neutral", "depth", "depth_uniform50.tsv.gz")
if (!file.exists(neut_depth)) stop("missing full neutral depth: ", neut_depth, call. = FALSE)
nman <- list()
for (k in 1:100) {
  tag <- sprintf("dataset_%03d", k)
  af <- file.path(root, "neutral", "af_clean", tag, "AlleleFrequencies_Ne1000_control_selected.af.gz")
  if (!file.exists(af)) stop("missing full neutral AF: ", af, call. = FALSE)
  cfg_path <- file.path(neut_cfg_dir, paste0("config_", tag, ".yaml"))
  write_one(af, neut_depth, file.path(neut_res_dir, tag), cfg_path)
  nman[[k]] <- data.frame(run_name = tag, config_path = cfg_path,
                          output_dir = file.path(neut_res_dir, tag), stringsAsFactors = FALSE)
}
write.csv(do.call(rbind, nman), file.path(opt$outroot, "neutral", "run_manifest.csv"), row.names = FALSE)

# ---- selection: 36 combinations x 4 Ne, 10 replicates, full SNP set ----
sel_man <- list()
af_dirs <- sort(list.dirs(file.path(root, "shell", "af_clean"), full.names = FALSE, recursive = FALSE))
af_dirs <- af_dirs[grepl("^s[0-9]+_r[0-9a-z]+_af[0-9]+$", af_dirs)]
if (length(af_dirs) != 36) stop("expected 36 selection parameter directories, found ", length(af_dirs), call. = FALSE)
for (d in af_dirs) {
  dep_d <- file.path(root, "shell", "depth", "depth_uniform50.tsv.gz")
  if (!file.exists(dep_d)) stop("missing full selection depth: ", dep_d, call. = FALSE)
  for (ne in c(100, 500, 1000, 5000)) {
    af <- file.path(root, "shell", "af_clean", d, sprintf("AlleleFrequencies_Ne%d_control_selected.af.gz", ne))
    if (!file.exists(af)) stop("missing full selection AF: ", af, call. = FALSE)
    run_name <- sprintf("%s_Ne%d_10rep", d, ne)
    cfg_path <- file.path(sel_cfg_dir, paste0("config_", run_name, ".yaml"))
    write_one(af, dep_d, file.path(sel_res_dir, run_name), cfg_path)
    sel_man[[length(sel_man) + 1]] <- data.frame(run_name = run_name, config_path = cfg_path,
                                                 output_dir = file.path(sel_res_dir, run_name), stringsAsFactors = FALSE)
  }
}
write.csv(do.call(rbind, sel_man), file.path(opt$outroot, "selection", "run_manifest.csv"), row.names = FALSE)
cat(sprintf("Wrote %d neutral and %d selection full-SNP configs to %s\n", length(nman), length(sel_man), opt$outroot))
quit(status = 0)
