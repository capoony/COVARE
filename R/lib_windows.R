# ==============================================================================
# lib_windows.R
#
# Enumeration of fixed physical (bp) and fixed SNP-count genomic windows.
# Windows never span chromosome/scaffold boundaries.
# ==============================================================================

suppressWarnings(suppressMessages(library(data.table)))

#' Enumerate physical (bp) windows for one chromosome's SNP positions.
#' @param chrom character; chromosome name (for annotation)
#' @param pos numeric vector of SNP positions on this chromosome (sorted)
#' @param size_bp window size in base pairs
#' @param step_bp step size in base pairs
#' @param min_snps minimum number of SNPs required to retain a window
#' @return data.table of window definitions with snp index ranges
enumerate_physical_windows <- function(chrom, pos, size_bp, step_bp, min_snps) {
  if (length(pos) == 0) return(NULL)
  chrom_min <- min(pos)
  chrom_max <- max(pos)
  starts <- seq(chrom_min, chrom_max, by = step_bp)
  wins <- list()
  for (s in starts) {
    e <- s + size_bp - 1
    idx <- which(pos >= s & pos <= e)
    if (length(idx) < min_snps) next
    wins[[length(wins) + 1]] <- data.table(
      CHROM = chrom,
      window_type = "physical",
      requested_size = size_bp,
      requested_step = step_bp,
      start = s,
      end = e,
      n_snps = length(idx),
      snp_idx_first = idx[1],
      snp_idx_last = idx[length(idx)]
    )
  }
  if (length(wins) == 0) return(NULL)
  rbindlist(wins)
}

#' Enumerate SNP-count windows for one chromosome's SNP positions.
#' @param chrom character
#' @param pos numeric vector of SNP positions (sorted, same order as indices)
#' @param n_snps window size in number of SNPs
#' @param step_snps step size in number of SNPs
#' @param min_snps minimum SNPs required (usually == n_snps unless at chrom end)
enumerate_snpcount_windows <- function(chrom, pos, n_snps, step_snps, min_snps) {
  total <- length(pos)
  if (total < min_snps) return(NULL)
  starts_idx <- seq(1, total, by = step_snps)
  wins <- list()
  for (si in starts_idx) {
    ei <- min(si + n_snps - 1, total)
    n_here <- ei - si + 1
    if (n_here < min_snps) next
    wins[[length(wins) + 1]] <- data.table(
      CHROM = chrom,
      window_type = "snp_count",
      requested_size = n_snps,
      requested_step = step_snps,
      start = pos[si],
      end = pos[ei],
      n_snps = n_here,
      snp_idx_first = si,
      snp_idx_last = ei
    )
  }
  if (length(wins) == 0) return(NULL)
  rbindlist(wins)
}

#' Build the complete window table across all chromosomes and all configured
#' window-size/step combinations (physical and SNP-count).
#'
#' @param af data.table with CHROM_ and POS_ columns (sorted by chromosome/position)
#' @param windows_cfg the cfg$windows list (physical, snp_count, min_snps_per_window)
#' @return data.table of all windows, each with a unique window_id, midpoint,
#'   observed physical span, and per-window SNP row-index ranges (relative to
#'   the full af table, for later subsetting).
build_all_windows <- function(af, windows_cfg) {
  min_snps <- windows_cfg$min_snps_per_window %||% 10
  chroms <- unique(af$CHROM_)

  all_wins <- list()

  for (chrom in chroms) {
    chrom_rows <- which(af$CHROM_ == chrom)
    pos <- af$POS_[chrom_rows]

    if (length(windows_cfg$physical) > 0) {
      for (wcfg in windows_cfg$physical) {
        w <- enumerate_physical_windows(chrom, pos, wcfg$size_bp, wcfg$step_bp, min_snps)
        if (!is.null(w)) {
          w$snp_idx_first <- chrom_rows[w$snp_idx_first]
          w$snp_idx_last <- chrom_rows[w$snp_idx_last]
          all_wins[[length(all_wins) + 1]] <- w
        }
      }
    }
    if (length(windows_cfg$snp_count) > 0) {
      for (wcfg in windows_cfg$snp_count) {
        w <- enumerate_snpcount_windows(chrom, pos, wcfg$n_snps, wcfg$step_snps, min_snps)
        if (!is.null(w)) {
          w$snp_idx_first <- chrom_rows[w$snp_idx_first]
          w$snp_idx_last <- chrom_rows[w$snp_idx_last]
          all_wins[[length(all_wins) + 1]] <- w
        }
      }
    }
  }

  if (length(all_wins) == 0) {
    stop("Window definition error: no windows could be constructed. Check window sizes vs. genomic span, and min_snps_per_window.", call. = FALSE)
  }

  wins <- rbindlist(all_wins)
  wins[, midpoint := (start + end) / 2]
  wins[, observed_span_bp := end - start + 1]
  wins[, window_id := sprintf("%s_%s_sz%s_st%s_%08d", CHROM, window_type, requested_size, requested_step, seq_len(.N)), by = .(CHROM, window_type, requested_size, requested_step)]
  setcolorder(wins, c("window_id", "CHROM", "window_type", "requested_size", "requested_step",
                       "start", "end", "midpoint", "observed_span_bp", "n_snps",
                       "snp_idx_first", "snp_idx_last"))
  wins
}

#' Compute per-window missingness, mean AF, and mean weight (if available)
#' summary statistics, appended as extra columns.
annotate_window_stats <- function(wins, af, weight, sample_cols) {
  af_mat <- as.matrix(af[, sample_cols, with = FALSE])
  w_mat <- if (!is.null(weight)) as.matrix(weight[, sample_cols, with = FALSE]) else NULL

  miss_frac <- numeric(nrow(wins))
  mean_af <- numeric(nrow(wins))
  mean_weight <- rep(NA_real_, nrow(wins))

  for (i in seq_len(nrow(wins))) {
    idx <- wins$snp_idx_first[i]:wins$snp_idx_last[i]
    sub <- af_mat[idx, , drop = FALSE]
    miss_frac[i] <- mean(is.na(sub))
    mean_af[i] <- mean(sub, na.rm = TRUE)
    if (!is.null(w_mat)) {
      mean_weight[i] <- mean(w_mat[idx, , drop = FALSE], na.rm = TRUE)
    }
  }

  wins$missingness <- miss_frac
  wins$mean_af <- mean_af
  wins$mean_weight <- mean_weight
  wins
}

`%||%` <- function(a, b) if (is.null(a)) b else a
