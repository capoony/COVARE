# ==============================================================================
# lib_models.R
#
# Model dispatch for SNP-wise and PC-score statistical models.
#
# Family / random-effect dispatch logic (documented explicitly because the
# source document does not specify exact package choices):
#   - gaussian, no random effects            -> stats::glm / lm
#   - gaussian, with random effects           -> lme4::lmer
#   - binomial, no random effects             -> stats::glm
#   - binomial, with random effects           -> lme4::glmer
#   - quasibinomial                           -> stats::glm (quasibinomial has
#                                                 no mixed-model equivalent in
#                                                 lme4; if random effects are
#                                                 requested we fall back to
#                                                 glmmTMB with family=betabinomial
#                                                 is NOT used here - instead we
#                                                 warn and fit glm(quasibinomial)
#                                                 ignoring random effects, with a
#                                                 clear warning recorded in output)
#   - betabinomial                            -> glmmTMB::glmmTMB(family=betabinomial)
#er
# When a weight/depth matrix is supplied and use_weights_as_denominator=TRUE,
# binomial/betabinomial models use the proper count formulation
# cbind(successes, failures) ~ ... rather than treating the allele frequency
# as a directly-observed continuous proportion.
#
# MULTIPLE FOCAL TERMS: `focal_term` (config: model.focal_term) may be a
# single term name or a vector/list of term names, e.g.:
#   focal_term: "Generation:Treatment"
# or
#   focal_term: ["Generation", "Treatment", "Generation:Treatment"]
# In all cases a SINGLE model is fit (one fixed_formula / random_formula),
# and the estimate/std_error/statistic/p_value for EACH listed term is
# extracted from that same fit. Downstream stages (run_snpwise_models.R,
# run_pc_models.R) produce one output row per SNP/window x focal_term
# combination.
# ==============================================================================

suppressWarnings(suppressMessages({
  library(lme4)
  library(data.table)
}))

#' Build a model formula from fixed and random effect specifications.
build_formula <- function(response, fixed_formula, random_formula) {
  rhs <- fixed_formula
  if (!is.null(random_formula) && nzchar(trimws(random_formula))) {
    rhs <- paste(rhs, "+", random_formula)
  }
  as.formula(paste(response, "~", rhs))
}

#' Coerce the configured treatment and replicate columns to factors in a
#' model data.frame (in place, on the already row-subsetted data used for a
#' single model fit).
#'
#' Treatment and replicate variables are experimental design/grouping
#' factors, even when encoded numerically in the metadata (e.g. 0/1 for
#' viral/bacterial infection status, or integer replicate IDs). If left as
#' numeric, glm()/lmer()/glmer() would silently treat them as continuous
#' covariates (fitting a single linear slope) rather than as categorical
#' group effects, which is virtually never the intended model. This helper
#' is called (per-model, after subsetting to the non-missing rows used for
#' that particular fit) so that factor() only sees the levels actually
#' present in that subset.
#'
#' @param df data.frame used for a single model fit
#' @param treatment_cols character vector of one or more treatment column
#'   names (config: samples.treatment_col)
#' @param replicate_col single replicate column name (config:
#'   samples.replicate_col)
#' @return df with the listed columns (if present) coerced to factor
coerce_design_factors <- function(df, treatment_cols, replicate_col) {
  factor_cols <- unique(c(treatment_cols, replicate_col))
  factor_cols <- factor_cols[!is.null(factor_cols) & nzchar(factor_cols) & factor_cols %in% names(df)]
  for (col in factor_cols) {
    df[[col]] <- factor(df[[col]])
  }
  df
}


#' Verify that all variable names referenced in a formula string exist in
#' the metadata column names. Returns character(0) if OK, else the missing
#' variable names.
check_formula_terms <- function(formula_str, metadata_cols) {
  # Extract alphabetic/dot/underscore tokens, excluding R keywords and operators.
  tokens <- unique(regmatches(formula_str, gregexpr("[A-Za-z_.][A-Za-z0-9_.]*", formula_str))[[1]])
  reserved <- c("1", "0")
  candidate_vars <- setdiff(tokens, reserved)
  setdiff(candidate_vars, metadata_cols)
}

#' Extract per-focal-term coefficient statistics from a fitted-model
#' coefficient table.
#'
#' @param coefs the coefficient matrix from summary(fit)$coefficients
#' @param focal_terms character vector of one or more focal term names
#' @return data.table with one row per focal term: focal_term, estimate,
#'   std_error, statistic, p_value, term_failure_code
extract_focal_term_stats <- function(coefs, focal_terms) {
  rn <- rownames(coefs)
  rows <- lapply(focal_terms, function(ft) {
    match_idx <- which(rn == ft)
    if (length(match_idx) == 0) {
      # try fuzzy match ignoring factor-level suffixes / interaction ordering
      match_idx <- grep(paste0("^", gsub(":", ".*:.*", ft)), rn)
    }
    if (length(match_idx) == 0) {
      return(data.table(
        focal_term = ft, estimate = NA_real_, std_error = NA_real_,
        statistic = NA_real_, p_value = NA_real_,
        term_failure_code = "focal_term_not_found"
      ))
    }
    match_idx <- match_idx[1]
    estimate <- coefs[match_idx, 1]
    std_error <- coefs[match_idx, 2]
    statistic <- coefs[match_idx, 3]
    # p-value extraction depends on model class, because lme4::lmer()
    # coefficient tables have only 3 columns (Estimate, Std. Error, t value)
    # and do NOT include a p-value column (unlike glm/glmer/glmmTMB, which
    # report a 4th Wald/z p-value column). For lmer fits we therefore compute
    # a conservative Wald p-value from the normal approximation of the
    # t-statistic (2 * pnorm(-|t|)); this is a documented simplification since
    # lme4 deliberately omits denominator-degrees-of-freedom p-values and the
    # pipeline does not depend on the (unlisted) lmerTest package.
    p_value <- if (ncol(coefs) >= 4) coefs[match_idx, ncol(coefs)] else 2 * stats::pnorm(-abs(statistic))
    data.table(focal_term = ft, estimate = estimate, std_error = std_error,
               statistic = statistic, p_value = p_value, term_failure_code = NA_character_)
  })
  rbindlist(rows)
}

#' Build an empty (all-NA) per-focal-term stats table, used when a model
#' cannot be fit or has no usable coefficient table.
empty_focal_term_stats <- function(focal_terms, code) {
  data.table(
    focal_term = as.character(focal_terms),
    estimate = NA_real_, std_error = NA_real_, statistic = NA_real_,
    p_value = NA_real_, term_failure_code = code
  )
}

#' Fit one SNP-wise (or PC-wise) model and extract standard result rows for
#' every configured focal term.
#'
#' @param df data.frame with response column(s) and predictor columns
#' @param response_expr character; either a variable name (gaussian/PC) or
#'   "cbind(successes, failures)" for count-based binomial/betabinomial models.
#' @param fixed_formula character
#' @param random_formula character or ""
#' @param family one of "gaussian","binomial","quasibinomial","betabinomial"
#' @param focal_term character vector; one or more term names to extract from
#'   the fitted model (a single model is fit; every listed term's estimate/
#'   p-value is extracted from that same fit).
#' @param treatment_cols character vector of treatment column name(s) (config:
#'   samples.treatment_col) to coerce to factor before fitting, so that
#'   treatment is always modeled as a categorical grouping variable even
#'   when numerically encoded (e.g. 0/1). Optional; default NULL (no
#'   coercion), for backward compatibility with callers that don't pass it.
#' @param replicate_col single replicate column name (config:
#'   samples.replicate_col) to coerce to factor before fitting, so that
#'   replicate is always modeled as a categorical grouping/random-effect
#'   variable even when numerically encoded. Optional; default NULL.
#' @return a named list with fit-level fields (n_obs, converged, warning_msg,
#'   error_msg, model_family, failure_code) plus `term_stats`, a data.table
#'   with one row per focal term (focal_term, estimate, std_error, statistic,
#'   p_value, term_failure_code). For backward compatibility, the top-level
#'   `estimate`/`std_error`/`statistic`/`p_value` fields mirror the FIRST
#'   focal term.
fit_one_model <- function(df, response_expr, fixed_formula, random_formula, family, focal_term,
                           treatment_cols = NULL, replicate_col = NULL) {
  focal_terms <- as.character(focal_term)
  has_random <- nzchar(trimws(random_formula %||% ""))
  form <- build_formula(response_expr, fixed_formula, random_formula)
  form_fixed_only <- build_formula(response_expr, fixed_formula, "")

  # Always model treatment and replicate as categorical grouping factors,
  # even when encoded numerically in the metadata (e.g. 0/1 treatment
  # indicators, integer replicate IDs) - otherwise glm/glmer/lmer would
  # silently fit them as continuous slopes instead of group effects.
  if (!is.null(treatment_cols) || !is.null(replicate_col)) {
    df <- coerce_design_factors(df, treatment_cols, replicate_col)
  }


  result <- list(
    n_obs = nrow(df),
    converged = FALSE,
    warning_msg = NA_character_,
    error_msg = NA_character_,
    model_family = family,
    failure_code = NA_character_
  )

  add_backward_compat_fields <- function(result, term_stats) {
    result$term_stats <- term_stats
    result$estimate <- term_stats$estimate[1]
    result$std_error <- term_stats$std_error[1]
    result$statistic <- term_stats$statistic[1]
    result$p_value <- term_stats$p_value[1]
    result
  }

  fit <- NULL
  warn_msg <- NULL
  err_msg <- NULL

  fit_expr <- function() {
    if (family == "gaussian") {
      if (has_random) lme4::lmer(form, data = df, REML = FALSE) else stats::lm(form_fixed_only, data = df)
    } else if (family == "binomial") {
      if (has_random) lme4::glmer(form, data = df, family = binomial()) else stats::glm(form_fixed_only, data = df, family = binomial())
    } else if (family == "quasibinomial") {
      if (has_random) {
        warn_msg <<- "quasibinomial with random effects is not supported by lme4/glmmTMB; fitting fixed-effects-only quasibinomial GLM."
      }
      stats::glm(form_fixed_only, data = df, family = quasibinomial())
    } else if (family == "betabinomial") {
      if (!requireNamespace("glmmTMB", quietly = TRUE)) {
        stop("glmmTMB package required for betabinomial family but is not installed.")
      }
      glmmTMB::glmmTMB(form, data = df, family = glmmTMB::betabinomial())
    } else {
      stop(sprintf("Unknown model family: %s", family))
    }
  }

  fit <- withCallingHandlers(
    tryCatch(fit_expr(), error = function(e) { err_msg <<- conditionMessage(e); NULL }),
    warning = function(w) { warn_msg <<- paste(warn_msg, conditionMessage(w), sep = "; "); invokeRestart("muffleWarning") }
  )

  if (is.null(fit)) {
    result$failure_code <- "fit_error"
    result$error_msg <- err_msg
    return(add_backward_compat_fields(result, empty_focal_term_stats(focal_terms, "fit_error")))
  }

  result$warning_msg <- warn_msg

  # Convergence check
  conv_ok <- TRUE
  if (inherits(fit, "merMod")) {
    conv_ok <- length(fit@optinfo$conv$lme4$messages) == 0
  } else if (inherits(fit, "glmmTMB")) {
    conv_ok <- isTRUE(fit$fit$convergence == 0)
  }
  result$converged <- conv_ok
  if (!conv_ok) result$failure_code <- "did_not_converge"

  coefs <- tryCatch(summary(fit)$coefficients, error = function(e) NULL)
  if (is.null(coefs)) {
    result$failure_code <- ifelse(is.na(result$failure_code), "no_coefficients", result$failure_code)
    return(add_backward_compat_fields(result, empty_focal_term_stats(focal_terms, "no_coefficients")))
  }

  term_stats <- extract_focal_term_stats(coefs, focal_terms)
  add_backward_compat_fields(result, term_stats)
}

`%||%` <- function(a, b) if (is.null(a)) b else a
