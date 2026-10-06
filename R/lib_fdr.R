# ==============================================================================
# lib_fdr.R
#
# Multiple-testing correction helpers. Supports Benjamini-Hochberg (always
# available via base R), Storey q-values (requires the Bioconductor
# 'qvalue' package; falls back to BH with a warning if unavailable), and
# Bonferroni FWER control (base R p.adjust). The remaining base-R p.adjust
# families (holm, hochberg, hommel, BY, fdr) are also accepted, so any
# correction R itself provides can be selected from the config.
# ==============================================================================

# Case-insensitive whitelist of accepted method names -> p.adjust method
# strings. "BH" and "BY" keep their mixed case because p.adjust() matches
# method names case-sensitively (partial matching via pmatch()).
.adjust_method_map <- c(
  BH         = "BH",
  FDR        = "fdr",
  BONFERRONI = "bonferroni",
  HOLM       = "holm",
  HOCHBERG   = "hochberg",
  HOMMEL     = "hommel",
  BY         = "BY"
)

#' Adjust a vector of p-values using the configured method.
#' @param p numeric vector of raw p-values (may contain NA)
#' @param method "BH" (default), "qvalue", "bonferroni", or any other base-R
#'   p.adjust family name ("holm", "hochberg", "hommel", "BY", "fdr");
#'   case-insensitive.
#' @return numeric vector of adjusted p-values / q-values, same length as p
adjust_pvalues <- function(p, method = "BH") {
  method <- toupper(trimws(as.character(method)[1]))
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

  if (method %in% names(.adjust_method_map)) {
    out[ok] <- p.adjust(p[ok], method = .adjust_method_map[[method]])
    return(out)
  }

  warning("Unknown multiple-testing method '", method,
          "'; falling back to Benjamini-Hochberg (BH).")
  out[ok] <- p.adjust(p[ok], method = "BH")
  out
}
