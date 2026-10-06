# ==============================================================================
# lib_io.R
#
# Input/output helpers: delimiter and compression autodetection, reading the
# allele-frequency matrix, metadata table, and optional weight matrix, and
# identifying genomic-coordinate vs. sample columns.
# ==============================================================================

suppressWarnings(suppressMessages({
  library(data.table)
}))

#' Detect delimiter from file extension and, as fallback, file content.
#' @param path file path (may be gzipped)
#' @param configured "auto", "tab", or "comma"
#' @return "\t" or ","
detect_delimiter <- function(path, configured = "auto") {
  configured <- tolower(configured)
  if (configured == "tab") return("\t")
  if (configured == "comma") return(",")

  lower_path <- tolower(path)
  if (grepl("\\.csv(\\.gz)?$", lower_path)) return(",")
  if (grepl("\\.(tsv|txt)(\\.gz)?$", lower_path)) return("\t")

  # Fallback: peek at first line
  con <- if (grepl("\\.gz$", lower_path)) gzfile(path, "rt") else file(path, "rt")
  first_line <- tryCatch(readLines(con, n = 1), finally = close(con))
  n_tab <- lengths(regmatches(first_line, gregexpr("\t", first_line)))
  n_comma <- lengths(regmatches(first_line, gregexpr(",", first_line)))
  if (n_tab >= n_comma) "\t" else ","
}

#' Check a file exists and is readable; die with a clear message otherwise.
require_file <- function(path, description) {
  if (is.null(path) || is.na(path) || path == "") {
    stop(sprintf("Configuration error: no path provided for %s.", description), call. = FALSE)
  }
  if (!file.exists(path)) {
    stop(sprintf("Input error: %s file does not exist: %s", description, path), call. = FALSE)
  }
  invisible(TRUE)
}

#' Identify the genomic coordinate, SNP-ID, and optional Ref/Alt allele
#' column(s) in a data.table using flexible, case-insensitive name matching,
#' and determine which of the remaining columns are actual per-sample
#' allele-frequency columns.
#'
#' Format contract (see README.md section 6.1): column 1 = chromosome,
#' column 2 = position (by convention; also detected by name so synonyms
#' such as "Chromosome"/"Position" work regardless of position), optionally
#' followed by a SNP-ID column and/or allele annotation column(s) - either a
#' single combined column (e.g. "Alleles"/"Ref_Alt", such as "C/A") or two
#' separate columns (e.g. "REF" and "ALT", such as produced by
#' variant-calling pipelines) - and then one allele-frequency column per
#' sample.
#'
#' When `meta_sample_ids` is supplied (the sample IDs from the metadata
#' table), sample columns are POSITIVELY identified as those columns (after
#' excluding the recognized chromosome/position/ID/allele annotation
#' columns) whose name matches a metadata sample ID. This makes column
#' identification robust to ANY unexpected extra annotation column - not
#' just REF/ALT/Alleles under their conventional names - since a column
#' that is neither a recognized annotation column nor a known sample ID is
#' excluded from the sample-column set (and reported via
#' `dropped_extra_cols` for logging) rather than silently being treated as
#' a sample. Without `meta_sample_ids` (e.g. call sites that only need
#' genomic coordinates), sample columns fall back to "everything that is
#' not a recognized annotation column", as before.
#'
#' @param dt data.table (the allele-frequency matrix, as read from file)
#' @param meta_sample_ids optional character vector of sample IDs from the
#'   metadata table, used to positively identify sample columns
#' @return list(chrom_col, pos_col, id_col or NA, allele_col or NA,
#'   ref_col or NA, alt_col or NA, sample_cols, dropped_extra_cols)
identify_columns <- function(dt, meta_sample_ids = NULL) {
  nms <- names(dt)
  low <- tolower(nms)

  chrom_candidates <- c("chrom", "chromosome", "chr", "scaffold", "contig")
  pos_candidates <- c("pos", "position", "bp")
  id_candidates <- c("snp_id", "snpid", "id", "marker", "variant_id")
  allele_candidates <- c("alleles", "allele", "ref_alt")
  ref_candidates <- c("ref", "reference", "ref_allele", "refallele")
  alt_candidates <- c("alt", "alternate", "alt_allele", "altallele")

  chrom_col <- nms[match(TRUE, low %in% chrom_candidates)]
  pos_col <- nms[match(TRUE, low %in% pos_candidates)]
  id_col <- nms[match(TRUE, low %in% id_candidates)]
  allele_col <- nms[match(TRUE, low %in% allele_candidates)]
  ref_col <- nms[match(TRUE, low %in% ref_candidates)]
  alt_col <- nms[match(TRUE, low %in% alt_candidates)]

  # Positional fallback for chromosome/position, per the documented format
  # contract (column 1 = chromosome, column 2 = position), for files whose
  # header uses an entirely non-standard name for these columns.
  if (length(chrom_col) == 0 || is.na(chrom_col)) {
    if (ncol(dt) < 1) {
      stop("Input error: could not identify a chromosome column (expected one of: ",
           paste(chrom_candidates, collapse = ", "), ")", call. = FALSE)
    }
    chrom_col <- nms[1]
  }
  if (length(pos_col) == 0 || is.na(pos_col)) {
    remaining_first <- setdiff(nms, chrom_col)
    if (length(remaining_first) == 0) {
      stop("Input error: could not identify a position column (expected one of: ",
           paste(pos_candidates, collapse = ", "), ")", call. = FALSE)
    }
    # Column 2 of the file if chrom_col is column 1; otherwise the first
    # remaining column after chrom_col in file order.
    pos_col <- nms[nms != chrom_col][1]
  }

  non_sample_named <- c(chrom_col, pos_col)
  if (!is.na(id_col) && length(id_col) > 0) non_sample_named <- c(non_sample_named, id_col)
  if (!is.na(allele_col) && length(allele_col) > 0) non_sample_named <- c(non_sample_named, allele_col)
  if (!is.na(ref_col) && length(ref_col) > 0) non_sample_named <- c(non_sample_named, ref_col)
  if (!is.na(alt_col) && length(alt_col) > 0) non_sample_named <- c(non_sample_named, alt_col)

  candidate_cols <- setdiff(nms, non_sample_named)

  dropped_extra_cols <- character(0)
  if (!is.null(meta_sample_ids) && length(meta_sample_ids) > 0) {
    sample_cols <- candidate_cols[candidate_cols %in% meta_sample_ids]
    dropped_extra_cols <- setdiff(candidate_cols, meta_sample_ids)
  } else {
    sample_cols <- candidate_cols
  }

  list(
    chrom_col = chrom_col,
    pos_col = pos_col,
    id_col = if (length(id_col) > 0 && !is.na(id_col)) id_col else NA_character_,
    allele_col = if (length(allele_col) > 0 && !is.na(allele_col)) allele_col else NA_character_,
    ref_col = if (length(ref_col) > 0 && !is.na(ref_col)) ref_col else NA_character_,
    alt_col = if (length(alt_col) > 0 && !is.na(alt_col)) alt_col else NA_character_,
    sample_cols = sample_cols,
    dropped_extra_cols = dropped_extra_cols
  )
}

#' Read an allele-frequency or weight matrix (TSV/CSV, optionally gzipped).
#'
#' A bare "." is recognized as a missing-value marker in addition to "NA"
#' and the empty string (data.table's own defaults), since VCF-derived
#' allele-frequency/read-depth pipelines commonly encode missing values this
#' way (e.g. a REF/ALT-bearing AF matrix produced upstream of this
#' pipeline). Without this, any per-sample column containing even one "."
#' would otherwise be read as `character` rather than `numeric`, silently
#' breaking the downstream [0, 1] allele-frequency range check (string
#' comparison instead of numeric comparison) and every numeric computation
#' on that column.
#' @param path file path
#' @param delimiter "auto", "tab", or "comma"
#' @return data.table
read_matrix_file <- function(path, delimiter = "auto", description = "matrix") {
  require_file(path, description)
  sep <- detect_delimiter(path, delimiter)
  dt <- tryCatch(
    fread(path, sep = sep, header = TRUE, na.strings = c("NA", ".", "")),
    error = function(e) stop(sprintf("Failed to read %s (%s): %s", description, path, conditionMessage(e)), call. = FALSE)
  )
  if (nrow(dt) == 0) stop(sprintf("Input error: %s file is empty: %s", description, path), call. = FALSE)
  dt
}

#' Detect whether a (possibly gzipped) matrix file begins with a header row,
#' identified by its first field starting with "chrom" (case-insensitive,
#' e.g. "CHROM", "Chromosome", "chr..."). Used by read_weight_matrix_file()
#' to decide whether the first line must be skipped before reading the
#' positional weight/depth data.
#' @param path file path (may be gzipped)
#' @return TRUE if the first line looks like a chromosome-column header
has_chrom_header <- function(path) {
  lower_path <- tolower(path)
  con <- if (grepl("\\.gz$", lower_path)) gzfile(path, "rt") else file(path, "rt")
  first_line <- tryCatch(readLines(con, n = 1), finally = close(con))
  if (length(first_line) == 0 || !nzchar(first_line)) return(FALSE)
  first_field <- trimws(strsplit(first_line, "[\t,]")[[1]][1])
  grepl("^chrom", tolower(first_field))
}

#' Read the optional weight/depth matrix.
#'
#' Format contract: a weight/depth matrix must consist of exactly a
#' chromosome column and a position column, followed by one weight column
#' per sample, IN THE SAME ORDER as the sample columns of the
#' allele-frequency matrix (positional correspondence - any per-sample
#' column names present in the file are ignored for matching purposes; only
#' column position matters). If the file begins with a header row (first
#' field starting with "Chrom", case-insensitive, e.g. "CHROM",
#' "Chromosome"), that header row is skipped; the remaining data is then
#' read purely positionally: column 1 = chromosome, column 2 = position,
#' remaining columns = one per sample, in af_sample_cols order.
#'
#' This directly supports weight/depth files that ship with malformed or
#' uninformative per-sample headers (e.g. a header of just
#' "CHROM POS SAMPLES" for many underlying per-sample columns, where the
#' header's field count does not even match the data rows' field count -
#' precisely the case that defeats fread()'s automatic header detection),
#' as long as the underlying sample columns are already in the same order
#' as in the allele-frequency matrix.
#'
#' For backward compatibility with weight/depth files that additionally
#' carry one or more extra non-sample columns right after chromosome/
#' position (e.g. a single combined "Alleles" column such as "C/A", or
#' separate "REF"/"ALT" columns), if the column count is exactly N more than
#' expected (chromosome + position + sample columns), those N extra columns
#' (positions 3 .. 2+N, immediately after chromosome/position and before the
#' sample columns) are dropped automatically.
#'
#' @param path file path (may be gzipped)
#' @param delimiter "auto", "tab", or "comma"
#' @param af_sample_cols character vector of sample column names from the
#'   allele-frequency matrix, in file column order; assigned positionally to
#'   the weight matrix's data columns (after chromosome/position and any
#'   extra annotation columns).
#' @param description text used in error messages (default "weight matrix")
#' @return data.table with columns CHROM_, POS_, <af_sample_cols...>
read_weight_matrix_file <- function(path, delimiter = "auto", af_sample_cols, description = "weight matrix") {
  require_file(path, description)
  sep <- detect_delimiter(path, delimiter)
  skip_header <- has_chrom_header(path)

  dt <- tryCatch(
    fread(path, sep = sep, header = FALSE, skip = if (skip_header) 1 else 0),
    error = function(e) stop(sprintf("Failed to read %s (%s): %s", description, path, conditionMessage(e)), call. = FALSE)
  )
  if (nrow(dt) == 0) stop(sprintf("Input error: %s file is empty: %s", description, path), call. = FALSE)

  n_expected <- length(af_sample_cols) + 2
  n_extra <- ncol(dt) - n_expected
  if (n_extra > 0) {
    # Tolerate n_extra non-sample column(s) right after chromosome/position
    # (e.g. a combined "Alleles" column, or separate REF/ALT columns) for
    # backward/forward compatibility with such files.
    dt[, (paste0("V", 3:(2 + n_extra))) := NULL]
    setnames(dt, names(dt), paste0("V", seq_along(dt)))
  }
  if (ncol(dt) != n_expected) {
    stop(sprintf(
      "Input error: %s has %d column(s) but %d were expected (chromosome + position + %d sample column(s) matching the allele-frequency matrix, in the same order).",
      description, ncol(dt), n_expected, length(af_sample_cols)
    ), call. = FALSE)
  }
  setnames(dt, 1:2, c("CHROM_", "POS_"))
  setnames(dt, 3:ncol(dt), af_sample_cols)
  dt
}



#' Read the sample metadata table.
read_metadata_file <- function(path, delimiter = "auto") {
  require_file(path, "metadata")

  sep <- detect_delimiter(path, delimiter)
  dt <- tryCatch(
    fread(path, sep = sep, header = TRUE),
    error = function(e) stop(sprintf("Failed to read metadata (%s): %s", path, conditionMessage(e)), call. = FALSE)
  )
  if (nrow(dt) == 0) stop("Input error: metadata file is empty: ", path, call. = FALSE)
  dt
}

#' Read a list of excluded sample names (one per line), returning character(0)
#' if the file path is empty or the file does not exist optionally.
read_exclude_file <- function(path) {
  if (is.null(path) || is.na(path) || path == "") return(character(0))
  if (!file.exists(path)) {
    stop("Configuration error: exclude_samples_file does not exist: ", path, call. = FALSE)
  }
  lines <- readLines(path)
  trimws(lines[nzchar(trimws(lines))])
}
