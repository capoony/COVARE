# ==============================================================================
# lib_fdr.R
#
# Multiple-testing correction helpers. Supports Benjamini-Hochberg (always
# available via base R) and Storey q-values (requires the Bioconductor
# 'qvalue' package; falls back to BH with a warning if unavailable).
# ==============================================================================

#' Adjust a vector of p-values using the configured method.
#' @param p numeric vector of raw p-values (may contain NA)
#' @param method "BH" or "qvalue"
#' @return numeric vector of adjusted p-values / q-values, same length as p
adjust_pvalues <- function(p, method = "BH") {
  method <- toupper(method)
  out <- rep(NA_real_, length(p))
  ok <- !is.na(p)
  if (sum(ok) == 0) return(out)

  if (method == "QVALUE") {
    if (requireNamespace("qvalue", quietly = TRUE)) {
      qv <- tryCatch(qvalue::qvalue(p[ok])$qvalues, error = function(e) NULL)
      if (!is.null(qv)) {
        out[ok] <- qv
        return(out)
      }
      warning("qvalue::qvalue() failed (possibly due to p-value distribution); falling back to BH.")
    } else {
      warning("Package 'qvalue' not installed; falling back to Benjamini-Hochberg (BH).")
    }
    out[ok] <- p.adjust(p[ok], method = "BH")
    return(out)
  }

  out[ok] <- p.adjust(p[ok], method = "BH")
  out
}
