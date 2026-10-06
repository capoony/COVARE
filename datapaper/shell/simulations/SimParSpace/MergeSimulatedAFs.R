#!/usr/bin/env Rscript
# Merge simulated allele frequencies into a single matrix
# Similar format to: /media/inter/mkapun/projects/InfectionSelection/data/SNPcalled/All/AFs_PASS_only.af.gz

library(data.table)
library(R.utils)

# Command line arguments
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
    cat("Usage: Rscript MergeSimulatedAFs.R <input_dir> <output_file> [file_pattern] [regime_pattern]\n")
    cat("Example: Rscript MergeSimulatedAFs.R datapaper/results/simulations output.af.gz '_Ne100_' 'neutral|oligogenic'\n")
    quit(status = 1)
}

input_dir <- args[1]
output_file <- args[2]
file_pattern <- if (length(args) >= 3) args[3] else "_generation_.*\\.txt$"
regime_pattern <- if (length(args) >= 4) args[4] else NULL

cat("Merging allele frequency files from:", input_dir, "\n")
cat("Output file:", output_file, "\n")
cat("File pattern:", file_pattern, "\n")
if (!is.null(regime_pattern)) {
    cat("Regime filter:", regime_pattern, "\n")
}
cat("\n")

# Find all AF files matching file pattern
af_files <- list.files(input_dir, pattern = file_pattern, full.names = TRUE)

# Filter by regime if specified
if (!is.null(regime_pattern) && length(af_files) > 0) {
    regime_matches <- grepl(regime_pattern, af_files)
    af_files <- af_files[regime_matches]
}

if (length(af_files) == 0) {
    cat("ERROR: No allele frequency files found matching patterns\n")
    cat("  File pattern:", file_pattern, "\n")
    if (!is.null(regime_pattern)) cat("  Regime pattern:", regime_pattern, "\n")
    quit(status = 1)
}

cat("Found", length(af_files), "allele frequency files\n\n")

# Find and read fixation files
cat("Looking for fixation files...\n")
# Create fixation pattern by replacing generation pattern with fixations
# Input pattern like: "(_Ne10_rep.*_generation_.*\\.txt$)"
# Output should be: "(_Ne10_rep.*_fixations\\.txt$)"
fixation_pattern <- sub("generation_.*\\\\", "fixations\\\\", file_pattern)
fixation_pattern <- sub("generation_.*\\)", "fixations\\)", fixation_pattern)
fixation_files <- list.files(input_dir, pattern = fixation_pattern, full.names = TRUE)

# Filter by regime if specified
if (!is.null(regime_pattern) && length(fixation_files) > 0) {
    regime_matches <- grepl(regime_pattern, fixation_files)
    fixation_files <- fixation_files[regime_matches]
}

cat("Found", length(fixation_files), "fixation files\n")

# Read fixation data if available
fixation_data <- NULL
if (length(fixation_files) > 0) {
    cat("Reading fixation files...\n")
    fixation_list <- lapply(fixation_files, function(file) {
        # Extract sample info from filename
        # Format: {regime}_Ne{ne}_rep{rep}_fixations.txt
        basename_file <- basename(file)
        regime <- sub("_Ne.*", "", basename_file)
        replicate <- as.integer(sub(".*_rep([0-9]+)_.*", "\\1", basename_file))

        dt <- fread(file, header = TRUE)
        if (nrow(dt) > 0) {
            dt[, regime := regime]
            dt[, replicate := replicate]
            return(dt)
        }
        return(NULL)
    })

    # Combine all fixation data
    fixation_list <- fixation_list[!sapply(fixation_list, is.null)]
    if (length(fixation_list) > 0) {
        fixation_data <- rbindlist(fixation_list, fill = TRUE)
        cat("  Total fixations recorded:", nrow(fixation_data), "\n")
        cat("  Fixation data columns:", paste(names(fixation_data), collapse = ", "), "\n")
    }
}
cat("\n")

# Read all files and stack them (much faster than merging)
cat("Reading allele frequency files...\n")
all_samples <- character()
af_list <- lapply(af_files, function(file) {
    dt <- fread(file, header = TRUE)
    sample_name <- colnames(dt)[5] # Get sample name from column header

    # Track all sample names
    all_samples <<- c(all_samples, sample_name)

    # Skip files with no data (only header) - don't add to list
    if (nrow(dt) == 0) {
        return(NULL)
    }

    dt[, sample := sample_name] # Add sample column
    dt[, AF := dt[[5]]] # Rename AF column
    dt[, .(CHROM, POS, REF, ALT, sample, AF)]
})

# Remove NULL entries (empty files)
af_list <- af_list[!sapply(af_list, is.null)]

cat("Stacking files...\n")
stacked <- rbindlist(af_list)

cat("Pivoting to wide format...\n")
# Pivot from long to wide format, fill=0 for missing SNPs (lost by drift)
merged <- dcast(stacked, CHROM + POS + REF + ALT ~ sample, value.var = "AF", fill = 0, fun.aggregate = mean)

# Add columns for samples that had no data at all (all SNPs lost)
missing_samples <- setdiff(all_samples, names(merged))
if (length(missing_samples) > 0) {
    cat("Adding", length(missing_samples), "empty sample columns (all SNPs lost)...\n")
    for (samp in missing_samples) {
        merged[, (samp) := 0]
    }
}

# Replace NA with 0 (sites not segregating in some samples)
for (col in names(merged)) {
    if (col %in% c("CHROM", "POS", "REF", "ALT")) next
    set(merged, which(is.na(merged[[col]])), col, 0)
}

# Sort columns by regime, replicate, and generation
cat("Sorting columns by regime, replicate, and generation...\n")
sample_cols <- setdiff(names(merged), c("CHROM", "POS", "REF", "ALT"))

# Extract sorting keys from column names
sort_df <- data.frame(
    colname = sample_cols,
    stringsAsFactors = FALSE
)

# Parse regime, replicate, and generation from column names
# Format: {regime}_rep{X}_generation_{Y}
sort_df$regime <- sub("_rep.*", "", sort_df$colname)
sort_df$replicate <- as.integer(sub(".*_rep([0-9]+)_.*", "\\1", sort_df$colname))
sort_df$generation <- as.integer(sub(".*_generation_([0-9]+)", "\\1", sort_df$colname))

# Sort by replicate, then generation (within each regime)
sort_df <- sort_df[order(sort_df$regime, sort_df$replicate, sort_df$generation), ]

# Reorder columns in merged data
col_order <- c("CHROM", "POS", "REF", "ALT", sort_df$colname)
setcolorder(merged, col_order)

cat("Matrix dimensions before filtering:", nrow(merged), "SNPs x", ncol(merged) - 4, "samples\n")

# Filter out SNPs not present in generation 0 (standing variation only)
cat("Filtering SNPs not present in generation 0 (keeping only standing variation)...\n")
gen0_cols <- grep("_generation_0$", names(merged), value = TRUE)

if (length(gen0_cols) > 0) {
    # Keep SNPs where at least one generation 0 sample has AF > 0
    gen0_present <- rowSums(merged[, ..gen0_cols] > 0) > 0
    n_removed <- sum(!gen0_present)

    if (n_removed > 0) {
        cat("  Removing", n_removed, "SNPs not present in any generation 0 sample\n")
        merged <- merged[gen0_present]
    } else {
        cat("  All SNPs were present in generation 0\n")
    }
} else {
    cat("  WARNING: No generation 0 samples found, skipping filter\n")
}

cat("Final matrix dimensions:", nrow(merged), "SNPs x", ncol(merged) - 4, "samples\n")

# Apply fixation information if available
if (!is.null(fixation_data) && nrow(fixation_data) > 0) {
    cat("\nApplying fixation events (setting AF=1.0)...\n")

    # Get unique positions that fixed
    unique_positions <- unique(fixation_data[, .(CHROM, POS)])

    fixations_applied <- 0
    rows_matched <- 0

    for (i in 1:nrow(unique_positions)) {
        chrom <- as.character(unique_positions$CHROM[i])
        pos <- as.integer(unique_positions$POS[i])

        # Find the row in merged data
        row_idx <- which(merged$CHROM == chrom & merged$POS == pos)

        if (length(row_idx) > 0) {
            rows_matched <- rows_matched + 1

            # Get all fixation events for this position
            pos_fixations <- fixation_data[CHROM == chrom & POS == pos]

            # Process each replicate's fixation at this position
            for (j in 1:nrow(pos_fixations)) {
                regime <- as.character(pos_fixations$regime[j])
                rep <- as.integer(pos_fixations$replicate[j])
                fix_gen <- as.integer(pos_fixations$GENERATION[j])

                if (is.na(fix_gen)) next

                # Get all sample columns for this replicate
                sample_cols <- names(merged)[grepl(paste0("^", regime, "_rep", rep, "_generation_"), names(merged))]

                # Apply fixation to all generations >= fix_gen
                for (col in sample_cols) {
                    gen <- as.integer(sub(".*_generation_([0-9]+)", "\\1", col))
                    if (!is.na(gen) && gen >= fix_gen) {
                        set(merged, row_idx, col, 1.0)
                        fixations_applied <- fixations_applied + 1
                    }
                }
            }
        }
    }

    cat("  Unique positions with fixations:", nrow(unique_positions), "\n")
    cat("  Rows matched in merged data:", rows_matched, "\n")
    cat("  Applied", fixations_applied, "fixation events\n")
}

# Write output
cat("\nWriting output...\n")
fwrite(merged, file = gsub("\\.gz$", "", output_file), sep = "\t", quote = FALSE)

# Compress if output filename ends with .gz
if (grepl("\\.gz$", output_file)) {
    cat("Compressing...\n")
    gzip(gsub("\\.gz$", "", output_file), destname = output_file, overwrite = TRUE, remove = TRUE)
}

cat("\nDone! Output written to:", output_file, "\n")

# Summary statistics
cat("\nSummary:\n")
cat("  Total SNPs:", nrow(merged), "\n")
cat("  Total samples:", ncol(merged) - 4, "\n")
cat("  Sample names (first 10):\n")
sample_cols <- setdiff(names(merged), c("CHROM", "POS", "REF", "ALT"))
cat("   ", paste(head(sample_cols, 10), collapse = ", "), "\n")
if (length(sample_cols) > 10) {
    cat("    ... and", length(sample_cols) - 10, "more\n")
}
