#!/usr/bin/env Rscript
# ==============================================================================
# run_validate_input.R
#
# Stage 01: Input validation and preprocessing.
#
# Reads the allele-frequency matrix, metadata table, and optional weight
# matrix; detects delimiter/compression; identifies genomic and sample
# columns; validates allele-frequency values; matches and reorders metadata
# to the AF matrix; applies sample exclusions; applies identical sample
# subsetting to the weight matrix; sorts SNPs by chromosome/position; flags
# duplicated positions; computes missingness; and writes a full validation
# report plus the cleaned data as RDS for downstream stages.
#
# Usage:
#   Rscript run_validate_input.R --config <config.yaml> [--force]
#
# Exit codes: 0 success, 1 validation failure / malformed input.
# ==============================================================================

suppressWarnings(suppressMessages({
  library(optparse)
  library(data.table)
}))

script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE))))
source(file.path(script_dir, "lib_config.R"))
source(file.path(script_dir, "lib_io.R"))

option_list <- list(
  make_option("--config", type = "character", help = "Path to pipeline_config.yaml"),
  make_option("--force", action = "store_true", default = FALSE, help = "Force overwrite of existing outputs")
)
opt <- parse_args(OptionParser(option_list = option_list))
if (is.null(opt$config)) stop("Usage error: --config is required.", call. = FALSE)

cfg <- load_pipeline_config(opt$config)
out_dir <- file.path(cfg$paths$output_dir, "00_validation")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(cfg$paths$output_dir, "logs"), recursive = TRUE, showWarnings = FALSE)

log_lines <- character(0)
logmsg <- function(...) {
  msg <- sprintf(...)
  cat(msg, "\n")
  log_lines[[length(log_lines) + 1]] <<- msg
}

logmsg("=== COVARE :: Stage 01 - Input validation ===")
logmsg("Config file: %s", opt$config)

# ------------------------------------------------------------------------------
# 1. Read metadata (read first so its sample IDs can be used below to
#    positively identify allele-frequency-matrix sample columns, robustly
#    distinguishing them from optional non-sample annotation columns such
#    as REF/ALT/SNP-ID - see identify_columns() in lib_io.R)
# ------------------------------------------------------------------------------
logmsg("Reading metadata: %s", cfg$paths$metadata)
meta_raw <- read_metadata_file(cfg$paths$metadata, cfg$input_format$delimiter)

# samples.treatment_col may list MULTIPLE columns (e.g. c("bacterial",
# "viral")) to support experiments with more than one crossed treatment
# factor; every listed column is validated here exactly like the other
# required metadata columns.
treatment_cols <- cfg$samples$treatment_col
req_cols <- c(cfg$samples$id_col, cfg$samples$generation_col, treatment_cols, cfg$samples$replicate_col)
missing_meta_cols <- setdiff(req_cols, names(meta_raw))
if (length(missing_meta_cols) > 0) {
  stop("Config/Input error: metadata is missing required column(s): ", paste(missing_meta_cols, collapse = ", "), call. = FALSE)
}
logmsg("Treatment column(s): %s", paste(treatment_cols, collapse = ", "))


id_col <- cfg$samples$id_col

# Duplicated samples in metadata
dup_meta <- meta_raw[[id_col]][duplicated(meta_raw[[id_col]])]
if (length(dup_meta) > 0) {
  stop("Input error: duplicated sample IDs in metadata: ", paste(unique(dup_meta), collapse = ", "), call. = FALSE)
}

# Missing predictor values (treatment_cols may list multiple columns)
predictor_cols <- c(cfg$samples$generation_col, treatment_cols, cfg$samples$replicate_col)
na_rows <- meta_raw[rowSums(is.na(meta_raw[, predictor_cols, with = FALSE])) > 0, ]
if (nrow(na_rows) > 0) {
  stop("Input error: metadata contains missing predictor values for sample(s): ",
       paste(na_rows[[id_col]], collapse = ", "), call. = FALSE)
}


# ------------------------------------------------------------------------------
# 2. Read allele-frequency matrix
#
# Sample columns are positively identified using the metadata sample IDs
# just read above (see identify_columns() in lib_io.R): after excluding the
# recognized chromosome/position/SNP-ID/allele-annotation columns (by name,
# covering both a single combined "Alleles"/"Ref_Alt" column and separate
# "REF"/"ALT" columns), any REMAINING non-sample column - i.e. one that
# does not match a metadata sample ID - is dropped and reported below,
# rather than being silently misinterpreted as a per-sample allele
# frequency. This makes the pipeline robust to AF matrices carrying extra
# annotation columns (REF/ALT or otherwise) beyond CHROM/POS.
# ------------------------------------------------------------------------------
logmsg("Reading allele-frequency matrix: %s", cfg$paths$af_matrix)
af_raw <- read_matrix_file(cfg$paths$af_matrix, cfg$input_format$delimiter, "allele-frequency matrix")
af_cols <- identify_columns(af_raw, meta_sample_ids = meta_raw[[cfg$samples$id_col]])
logmsg("Identified chromosome column: %s ; position column: %s ; SNP-ID column: %s",
       af_cols$chrom_col, af_cols$pos_col, ifelse(is.na(af_cols$id_col), "<none>", af_cols$id_col))
if (!is.na(af_cols$allele_col)) {
  logmsg("Identified combined allele-annotation column: %s (excluded from sample columns).", af_cols$allele_col)
}
if (!is.na(af_cols$ref_col) || !is.na(af_cols$alt_col)) {
  logmsg("Identified separate Ref/Alt allele column(s): REF=%s ; ALT=%s (excluded from sample columns).",
         ifelse(is.na(af_cols$ref_col), "<none>", af_cols$ref_col),
         ifelse(is.na(af_cols$alt_col), "<none>", af_cols$alt_col))
}
if (length(af_cols$dropped_extra_cols) > 0) {
  logmsg("WARNING: %d AF-matrix column(s) are neither a recognized annotation column nor a metadata sample ID and were dropped: %s",
         length(af_cols$dropped_extra_cols), paste(af_cols$dropped_extra_cols, collapse = ", "))
}
logmsg("Detected %d sample columns in AF matrix.", length(af_cols$sample_cols))
if (length(af_cols$sample_cols) < 2) {
  stop("Input error: fewer than 2 sample columns detected in the allele-frequency matrix.", call. = FALSE)
}

# ------------------------------------------------------------------------------
# 3. Validate allele-frequency value ranges
# ------------------------------------------------------------------------------
af_values <- as.matrix(af_raw[, af_cols$sample_cols, with = FALSE])
n_out_of_range <- sum(af_values < 0 | af_values > 1, na.rm = TRUE)
if (n_out_of_range > 0) {
  stop(sprintf("Input error: %d allele-frequency values fall outside [0, 1].", n_out_of_range), call. = FALSE)
}
logmsg("Allele-frequency value range check passed (all values in [0, 1] or NA).")

# ------------------------------------------------------------------------------
# 4. Apply sample exclusions
# ------------------------------------------------------------------------------
exclude_from_file <- read_exclude_file(cfg$paths$exclude_samples_file)
exclude_from_cfg <- unlist(cfg$samples$exclude)
exclude_samples <- unique(c(exclude_from_cfg, exclude_from_file))
logmsg("Samples requested for exclusion (config + file): %d", length(exclude_samples))

af_sample_cols <- af_cols$sample_cols
meta_samples <- meta_raw[[id_col]]

samples_af_not_meta <- setdiff(af_sample_cols, meta_samples)
samples_meta_not_af <- setdiff(meta_samples, af_sample_cols)

if (length(samples_af_not_meta) > 0) {
  logmsg("WARNING: %d AF-matrix sample column(s) have no matching metadata row: %s",
         length(samples_af_not_meta), paste(samples_af_not_meta, collapse = ", "))
}
if (length(samples_meta_not_af) > 0) {
  logmsg("NOTE: %d metadata sample row(s) have no matching AF-matrix column (will be dropped): %s",
         length(samples_meta_not_af), paste(samples_meta_not_af, collapse = ", "))
}

retained_samples <- intersect(af_sample_cols, meta_samples)
retained_samples <- setdiff(retained_samples, exclude_samples)

if (length(retained_samples) < 2) {
  stop("Input error: fewer than 2 samples remain after matching metadata and applying exclusions.", call. = FALSE)
}

logmsg("Retained %d samples after matching AF matrix <-> metadata and applying exclusions.", length(retained_samples))

# Reorder metadata to match AF matrix column order (not original metadata row order)
meta_ordered <- meta_raw[match(retained_samples, meta_raw[[id_col]]), ]
stopifnot(identical(meta_ordered[[id_col]], retained_samples))

# Replicate-identifier check. If replicate labels are re-used across
# treatment levels (e.g. 1..N in every arm) and the random formula contains a
# bare (1 | replicate), samples from different arms sharing a label are
# treated as the SAME random-effect level. That is correct only when the label
# denotes a genuinely shared unit (paired/split design); for independent
# populations per arm the grouping should be unique per population, e.g.
# (1 | Treatment:Replicate). We only WARN - the model is never altered here.
local({
  rep_col <- cfg$samples$replicate_col
  rf <- cfg$model$random_formula %||% ""
  if (nzchar(trimws(rf)) && rep_col %in% names(meta_ordered)) {
    for (tc in treatment_cols) {
      n_arms <- tapply(as.character(meta_ordered[[tc]]), as.character(meta_ordered[[rep_col]]),
                       function(x) length(unique(x)))
      shared <- names(n_arms)[n_arms > 1]
      bare <- grepl(paste0("\\(\\s*1\\s*\\|\\s*", rep_col, "\\s*\\)"), rf)
      if (length(shared) > 0 && bare) {
        logmsg(paste0("WARNING: replicate label(s) [%s] occur in more than one level of '%s' and the random ",
                      "formula uses a bare (1 | %s). Those samples share ONE random effect. This is only valid if ",
                      "the label denotes a shared/paired unit; if populations are independent per '%s' level, use ",
                      "(1 | %s:%s) (or unique replicate IDs) so the random effect reflects independent populations."),
               paste(utils::head(shared, 10), collapse = ","), tc, rep_col, tc, tc, rep_col)
      }
    }
  }
})

# ------------------------------------------------------------------------------
# 5. Optional weight matrix: identical sample subset + coordinate matching
#
# Format contract (see README.md section 6.3): the weight/depth matrix must
# consist of a chromosome column, a position column, and then one weight
# column per sample IN THE SAME ORDER as the sample columns of the
# allele-frequency matrix (positional correspondence). If the file begins
# with a header row whose first field starts with "Chrom" (case-insensitive,
# e.g. "CHROM", "Chromosome"), that header row is skipped; any per-sample
# column names in that header are ignored (this supports weight/depth files
# that ship with malformed/uninformative per-sample headers, as long as the
# underlying sample columns are in AF-matrix column order).
#
# The weight/depth file is commonly derived from a larger or differently
# filtered SNP call set than the (possibly already filtered) allele-frequency
# matrix. Rather than requiring an exact 1:1 row correspondence, weight-matrix
# rows are matched to the AF matrix by CHROM:POSITION: rows with no
# corresponding AF-matrix SNP are dropped, and the retained rows are reordered
# to exactly match the AF matrix's row order. Every SNP in the AF matrix must
# have a matching CHROM:POSITION entry in the weight matrix, or validation
# fails with a clear error.
#
# Some datasets legitimately contain multiple rows sharing the same
# CHROM:POSITION (e.g. multi-allelic sites split across rows) in both the AF
# matrix and the weight matrix. To disambiguate these without treating them
# as unresolvable duplicates, matching additionally uses the occurrence rank
# of each CHROM:POSITION key within its own file (i.e. the 1st, 2nd, ... row
# seen at a given position in the AF matrix is matched to the 1st, 2nd, ...
# row seen at that same position in the weight matrix, in file order).
# ------------------------------------------------------------------------------
has_weights <- !is.null(cfg$paths$weight_matrix) && cfg$paths$weight_matrix != "" && file.exists(cfg$paths$weight_matrix)
weight_raw <- NULL
weight_cols <- NULL
if (has_weights) {
  logmsg("Reading weight/depth matrix: %s", cfg$paths$weight_matrix)
  weight_full <- read_weight_matrix_file(cfg$paths$weight_matrix, cfg$input_format$delimiter, af_cols$sample_cols, "weight matrix")
  weight_cols <- list(chrom_col = "CHROM_", pos_col = "POS_", sample_cols = af_cols$sample_cols)

  af_key0 <- paste(as.character(af_raw[[af_cols$chrom_col]]), as.numeric(af_raw[[af_cols$pos_col]]), sep = ":")
  weight_key0 <- paste(as.character(weight_full[["CHROM_"]]), as.numeric(weight_full[["POS_"]]), sep = ":")

  # Disambiguate rows sharing the same CHROM:POSITION using their occurrence
  # rank within each file (see note above).
  af_key <- paste(af_key0, ave(seq_along(af_key0), af_key0, FUN = seq_along), sep = "#")
  weight_key <- paste(weight_key0, ave(seq_along(weight_key0), weight_key0, FUN = seq_along), sep = "#")

  dup_w_key <- weight_key[duplicated(weight_key)]
  if (length(dup_w_key) > 0) {
    stop(sprintf(
      "Input error: weight matrix contains %d duplicated chromosome:position entries that could not be unambiguously matched to the allele-frequency matrix.",
      length(dup_w_key)
    ), call. = FALSE)
  }

  match_idx <- match(af_key, weight_key)
  n_unmatched <- sum(is.na(match_idx))
  if (n_unmatched > 0) {
    stop(sprintf(
      "Input error: %d of %d SNP(s) in the allele-frequency matrix have no matching chromosome:position entry in the weight matrix.",
      n_unmatched, length(af_key)
    ), call. = FALSE)
  }

  weight_raw <- weight_full[match_idx, ]
  n_dropped <- nrow(weight_full) - nrow(weight_raw)
  if (n_dropped > 0) {
    logmsg("NOTE: %d weight-matrix row(s) had no matching AF-matrix SNP and were dropped.", n_dropped)
  }
  logmsg("Weight matrix coordinate and sample consistency check passed (%d SNP(s) matched to AF matrix by chromosome:position).", nrow(weight_raw))
} else {
  logmsg("No weight/depth matrix supplied or file not found; proceeding without it.")
}


# ------------------------------------------------------------------------------
# 6. Sort SNPs by chromosome and position; flag duplicated positions
# ------------------------------------------------------------------------------
af_work <- copy(af_raw)
setnames(af_work, af_cols$chrom_col, "CHROM_", skip_absent = TRUE)
setnames(af_work, af_cols$pos_col, "POS_", skip_absent = TRUE)

# Keep only retained samples + coordinate columns (+ id/allele annotation
# column(s) if present - combined "Alleles"/"Ref_Alt" and/or separate
# REF/ALT - purely for passthrough/reference; not used as sample data by
# any downstream stage).
keep_extra <- c(af_cols$id_col, af_cols$allele_col, af_cols$ref_col, af_cols$alt_col)
keep_extra <- keep_extra[!is.na(keep_extra)]
af_work <- af_work[, c("CHROM_", "POS_", keep_extra, retained_samples), with = FALSE]

if (has_weights) {
  weight_work <- copy(weight_raw)
  setnames(weight_work, weight_cols$chrom_col, "CHROM_", skip_absent = TRUE)
  setnames(weight_work, weight_cols$pos_col, "POS_", skip_absent = TRUE)
  weight_work <- weight_work[, c("CHROM_", "POS_", retained_samples), with = FALSE]
}

ord <- order(af_work$CHROM_, af_work$POS_)
af_work <- af_work[ord, ]
if (has_weights) weight_work <- weight_work[ord, ]

dup_pos <- duplicated(af_work[, .(CHROM_, POS_)])
n_dup <- sum(dup_pos)
if (n_dup > 0) {
  logmsg("NOTE: %d duplicated chromosome:position entries detected (flagged; removal governed by filtering.remove_duplicated_positions).", n_dup)
}

# ------------------------------------------------------------------------------
# 7. Missingness per SNP and per sample
# ------------------------------------------------------------------------------
af_mat <- as.matrix(af_work[, retained_samples, with = FALSE])
missing_per_snp <- rowSums(is.na(af_mat))
missing_frac_per_snp <- missing_per_snp / length(retained_samples)
missing_per_sample <- colSums(is.na(af_mat))
missing_frac_per_sample <- missing_per_sample / nrow(af_mat)

missingness_snp_report <- data.table(
  CHROM = af_work$CHROM_, POS = af_work$POS_,
  n_missing = missing_per_snp, frac_missing = missing_frac_per_snp
)
missingness_sample_report <- data.table(
  Sample = retained_samples, n_missing = missing_per_sample, frac_missing = missing_frac_per_sample
)

fwrite(missingness_snp_report, file.path(out_dir, "missingness_per_snp.tsv"), sep = "\t")
fwrite(missingness_sample_report, file.path(out_dir, "missingness_per_sample.tsv"), sep = "\t")

logmsg("Missingness summary written. Mean SNP missing fraction: %.4f ; Mean sample missing fraction: %.4f",
       mean(missing_frac_per_snp), mean(missing_frac_per_sample))

# ------------------------------------------------------------------------------
# 8. Removed-record ledger
# ------------------------------------------------------------------------------
removed_samples <- data.table(
  sample = c(exclude_samples, samples_af_not_meta),
  reason = c(rep("excluded_by_config", length(exclude_samples)),
             rep("no_matching_metadata", length(samples_af_not_meta)))
)
fwrite(removed_samples, file.path(out_dir, "removed_samples.tsv"), sep = "\t")

# ------------------------------------------------------------------------------
# 9. Write validated objects for downstream stages
# ------------------------------------------------------------------------------
validated <- list(
  af = af_work,
  weight = if (has_weights) weight_work else NULL,
  metadata = meta_ordered,
  sample_cols = retained_samples,
  id_col = id_col,
  generation_col = cfg$samples$generation_col,
  treatment_col = cfg$samples$treatment_col,
  replicate_col = cfg$samples$replicate_col,
  dup_pos_flag = dup_pos,
  has_weights = has_weights
)
saveRDS(validated, file.path(out_dir, "validated_data.rds"))

writeLines(log_lines, file.path(out_dir, "validation_report.txt"))
logmsg("Validation stage complete. Output: %s", out_dir)

quit(status = 0)
