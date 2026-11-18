#!/usr/bin/env Rscript
# ==============================================================================
# Generate_Neutral_Configs.R
#
# Builds the COVARE inputs for the neutral (null) datasets produced by
# Run_Neutral_Simulations.sh:
#   neutral/metadata/metadata_<R>rep.csv     ID, Population, Replicate, Generation
#   neutral/depth/depth_uniform50.tsv.gz     uniform 50x weight matrix (as in the sweep)
#   neutral/configs/config_dataset_XXX.yaml  one COVARE config per dataset
#   neutral/run_manifest.csv
#
# The config mirrors the selection sweep (01_generate_configs.R): Generation * Population
# + (1 | Replicate), focal term Generation:Population, binomial with 50x depth, and the
# same four window definitions. "Population" (control vs selected) is the Treatment factor.
#
# One metadata/depth file is shared by all datasets. That is only valid if all datasets
# have identical sample columns and SNP coordinates (true because generation 0 comes from
# the same founder); this is VERIFIED here and the script stops otherwise.
#
# Usage:
#   Rscript Generate_Neutral_Configs.R [threads_per_run=4] [depth=50]
# Optional env: OUTROOT (default results/simulations/SimParSpace/neutral), NE (1000),
#   MODEL_TAG      (default "": baseline model; otherwise configs / results / manifest are written to
#                   configs_<tag>/, covare_results_<tag>/, run_manifest_<tag>.csv so alternative models
#                   are stored next to, never over, the baseline)
#   RANDOM_FORMULA (default "(1 | Replicate)", the pipeline's standard model). Metadata also carries
#                   GenScaled = Generation / max(Generation) so random slopes are well scaled, e.g.
#                   RANDOM_FORMULA="(1 + GenScaled | Population:Replicate)" MODEL_TAG=rslope
#   FIXED_FORMULA  (default "Generation * Population") and FOCAL_TERM (default "Generation:Population");
#                   e.g. FIXED_FORMULA="GenScaled * Population" FOCAL_TERM="GenScaled:Population"
#                   (an exact rescaling of Generation: same test, better-conditioned binomial fits)
#   SNP_SUBSET     (default 0 = off) n: ALSO write configs for a SNP-wise run restricted to n SNPs drawn at
#                   random (fixed seed, identical SNPs in every dataset) -> configs_<tag>_snpsub/,
#                   covare_results_<tag>_snpsub/, run_manifest_<tag>_snpsub.csv. The SNP-wise GLMMs are by
#                   far the slowest step; the window tests always use all SNPs.
# ==============================================================================

suppressWarnings(suppressMessages({
  library(data.table)
  library(yaml)
}))

args <- commandArgs(trailingOnly = TRUE)
threads_per_run <- if (length(args) >= 1) as.integer(args[1]) else 4L
depth_val <- if (length(args) >= 2) as.integer(args[2]) else 50L

script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE))))
project_root <- normalizePath(file.path(script_dir, "..", "..", ".."))   # .../datapaper
sim_base <- file.path(project_root, "results", "simulations", "SimParSpace")
outroot <- Sys.getenv("OUTROOT", file.path(sim_base, "neutral"))
ne <- as.integer(Sys.getenv("NE", "1000"))
af_name <- sprintf("AlleleFrequencies_Ne%d_control_selected.af.gz", ne)
model_tag <- Sys.getenv("MODEL_TAG", "")
random_formula <- Sys.getenv("RANDOM_FORMULA", "(1 | Replicate)")
fixed_formula <- Sys.getenv("FIXED_FORMULA", "Generation * Population")
focal_term <- Sys.getenv("FOCAL_TERM", "Generation:Population")
snp_subset <- as.integer(Sys.getenv("SNP_SUBSET", "0"))   # >0: ALSO write configs for a SNP-wise run on a random SNP subset
sfx <- if (nzchar(model_tag)) paste0("_", model_tag) else ""
cat(sprintf("Model tag: '%s'; fixed: %s; random: %s; focal term: %s; SNP subset: %d\n",
            model_tag, fixed_formula, random_formula, focal_term, snp_subset))

af_files <- sort(Sys.glob(file.path(outroot, "af_clean", "dataset_*", af_name)))
if (length(af_files) == 0) stop("No cleaned neutral AF matrices found under ", outroot, "/af_clean. Run Run_Neutral_Simulations.sh first.")
cat(sprintf("Found %d neutral datasets.\n", length(af_files)))

# ---- Reference header / coordinates from the first dataset -------------------
ref <- fread(af_files[1], sep = "\t", header = TRUE)
sample_cols <- setdiff(names(ref), c("CHROM", "POS"))
ref_coords <- ref[, .(CHROM, POS)]
cat(sprintf("Reference dataset: %d SNPs x %d samples\n", nrow(ref), length(sample_cols)))

# ---- Verify that all datasets share samples and coordinates ------------------
for (f in af_files[-1]) {
  hdr <- names(fread(f, sep = "\t", header = TRUE, nrows = 0))
  if (!identical(hdr, c("CHROM", "POS", sample_cols))) stop("Sample columns differ in ", f)
  co <- fread(f, sep = "\t", header = TRUE, select = c("CHROM", "POS"))
  if (!identical(co, ref_coords)) stop("SNP coordinates differ in ", f, "; a shared depth matrix would be invalid.")
}
cat("All datasets share identical sample columns and SNP coordinates.\n")

# ---- Metadata ----------------------------------------------------------------
m <- regmatches(sample_cols, regexec("^(control|selected)_rep([0-9]+)_generation_([0-9]+)$", sample_cols))
if (any(lengths(m) == 0)) stop("Unparseable sample names: ", paste(sample_cols[lengths(m) == 0], collapse = ", "))
parsed <- do.call(rbind, m)
meta <- data.table(ID = sample_cols, Population = parsed[, 2],
                   Replicate = as.integer(parsed[, 3]), Generation = as.integer(parsed[, 4]))
setorder(meta, Population, Replicate, Generation)
meta[, GenScaled := Generation / max(Generation)]   # for well-scaled random slopes; unused by the baseline model
n_rep <- max(meta$Replicate)

meta_dir <- file.path(outroot, "metadata"); depth_dir <- file.path(outroot, "depth"); cfg_dir <- file.path(outroot, paste0("configs", sfx))
for (d in c(meta_dir, depth_dir, cfg_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
meta_file <- file.path(meta_dir, sprintf("metadata_%drep.csv", n_rep))
fwrite(meta, meta_file)
cat(sprintf("Wrote %s (%d samples)\n", meta_file, nrow(meta)))

# ---- Uniform depth matrix (same layout as 00_prepare_metadata_depth.R) --------
depth_file <- file.path(depth_dir, sprintf("depth_uniform%d.tsv.gz", depth_val))
depth_mat <- matrix(depth_val, nrow = nrow(ref), ncol = length(sample_cols))
colnames(depth_mat) <- sample_cols
fwrite(cbind(ref_coords, as.data.table(depth_mat)), depth_file, sep = "\t", compress = "gzip")
cat(sprintf("Wrote %s\n", depth_file))

# ---- Configs (mirror of 01_generate_configs.R) --------------------------------
base_windows <- list(
  physical = list(list(size_bp = 20000, step_bp = 10000), list(size_bp = 50000, step_bp = 25000)),
  snp_count = list(list(n_snps = 250, step_snps = 125), list(n_snps = 5000, step_snps = 2500)),
  min_snps_per_window = 10
)

manifest <- list()
for (f in af_files) {
  tag <- basename(dirname(f))                       # dataset_XXX
  out_dir <- file.path(outroot, paste0("covare_results", sfx), tag)
  cfg <- list(
    paths = list(af_matrix = f, metadata = meta_file, weight_matrix = depth_file,
                 exclude_samples_file = "", output_dir = out_dir),
    samples = list(id_col = "ID", generation_col = "Generation", treatment_col = "Population",
                   replicate_col = "Replicate", exclude = list()),
    input_format = list(delimiter = "auto"),
    filtering = list(max_missing_frac = 0.0, min_mean_af = 0.0, max_mean_af = 1.0, min_maf = 0.0,
                     min_variance = 0.0, min_weight = 0, max_weight = 0,
                     max_zero_frac = 1.0,           # drift to 0 is real signal in simulations
                     remove_invariant = TRUE, remove_duplicated_positions = TRUE,
                     exclude_chroms = list(), exclude_regions_bed = ""),
    model = list(fixed_formula = fixed_formula, random_formula = random_formula,
                 focal_term = focal_term, family = "binomial",
                 use_weights_as_denominator = TRUE),
    windows = base_windows,
    pca = list(scale = FALSE, pc_selection = list(strategy = "cumulative_variance", n_pcs = 2, cum_var_threshold = 0.80)),
    multiple_testing = list(method = "BH"),
    compute = list(threads = threads_per_run, seed = 42),
    plotting = list(chrom_order_file = "", chroms = list("2L"), formats = list("png")),
    runtime = list(dry_run = FALSE, force_overwrite = FALSE)
  )
  cfg_path <- file.path(cfg_dir, paste0("config_", tag, ".yaml"))
  write_yaml(cfg, cfg_path)
  manifest[[length(manifest) + 1]] <- data.frame(run_name = tag, config_path = cfg_path, output_dir = out_dir)
}
manifest <- do.call(rbind, manifest)
write.csv(manifest, file.path(outroot, paste0("run_manifest", sfx, ".csv")), row.names = FALSE)
cat(sprintf("Wrote %d configs to %s and manifest %s\n", nrow(manifest), cfg_dir, file.path(outroot, paste0("run_manifest", sfx, ".csv"))))

# ---- Optional: SNP-wise run on a random SNP subset ----------------------------------------------
# The pipeline has no "include SNPs" option, so a small AF + depth matrix is written per dataset and
# a separate config (same model) points at it. SNPs are drawn once, with a fixed seed, among SNPs with
# generation-0 frequency in (0.05, 0.95) (generation 0 is identical in every dataset because all
# datasets share the founder), so the SAME SNPs are tested in every dataset and no SNP is selected on
# its later behaviour. Only stages 00-03 are needed for these configs (the COVARE run is
# driven by run_neutral_full_workflow.sh, step run_subset).
if (snp_subset > 0) {
  g0_cols <- grep("_generation_0$", sample_cols, value = TRUE)
  g0 <- rowMeans(as.matrix(ref[, ..g0_cols]))
  cand <- which(g0 > 0.05 & g0 < 0.95)
  set.seed(20260101)
  keep <- sort(sample(cand, min(snp_subset, length(cand))))
  cat(sprintf("SNP subset: %d of %d candidate SNPs (%d total)\n", length(keep), length(cand), nrow(ref)))
  sfx2 <- paste0(sfx, "_snpsub")
  cfg_dir2 <- file.path(outroot, paste0("configs", sfx2)); dir.create(cfg_dir2, recursive = TRUE, showWarnings = FALSE)
  sub_dir <- file.path(outroot, "af_snpsub"); dir.create(sub_dir, recursive = TRUE, showWarnings = FALSE)
  depth_sub <- file.path(depth_dir, sprintf("depth_uniform%d_snpsub%d.tsv.gz", depth_val, length(keep)))
  fwrite(cbind(ref_coords, as.data.table(depth_mat))[keep], depth_sub, sep = "\t", compress = "gzip")
  man2 <- list()
  for (f in af_files) {
    tag <- basename(dirname(f))
    f_sub <- file.path(sub_dir, tag, af_name); dir.create(dirname(f_sub), recursive = TRUE, showWarnings = FALSE)
    if (!file.exists(f_sub)) fwrite(fread(f, sep = "\t", header = TRUE)[keep], f_sub, sep = "\t", compress = "gzip")
    out_dir2 <- file.path(outroot, paste0("covare_results", sfx2), tag)
    cfg2 <- yaml::read_yaml(file.path(cfg_dir, paste0("config_", tag, ".yaml")))
    cfg2$paths$af_matrix <- f_sub; cfg2$paths$weight_matrix <- depth_sub; cfg2$paths$output_dir <- out_dir2
    cfg_path2 <- file.path(cfg_dir2, paste0("config_", tag, ".yaml"))
    write_yaml(cfg2, cfg_path2)
    man2[[length(man2) + 1]] <- data.frame(run_name = tag, config_path = cfg_path2, output_dir = out_dir2)
  }
  write.csv(do.call(rbind, man2), file.path(outroot, paste0("run_manifest", sfx2, ".csv")), row.names = FALSE)
  cat(sprintf("Wrote %d SNP-subset configs to %s\n", length(man2), cfg_dir2))
}
