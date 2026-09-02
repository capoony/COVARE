# ==============================================================================
# lib_models.R
#
# Model dispatch for SNP-wise and PC-score statistical models.
#
# Family / random-effect dispatch logic (documented explicitly because the
# source document does not specify exact package choices):
#   - gaussian, no random effects            -> stats::glm / lm
#   - gaussian, with random effects           -> lmerTest::lmer (Satterthwaite
#                                                 denominator-df approximation;
#                                                 see rationale below)
#   - binomial, no random effects             -> stats::glm
#   - binomial, with random effects           -> lme4::glmer (Satterthwaite/
#                                                 Kenward-Roger denominator-df
#                                                 corrections are undefined for
#                                                 GLMMs; a likelihood-ratio
#                                                 test is used instead - see
#                                                 lrt_term_p_value())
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
#
# When a weight/depth matrix is supplied and use_weights_as_denominator=TRUE,
# binomial/betabinomial models use the proper count formulation
# cbind(successes, failures) ~ ... rather than treating the allele frequency
# as a directly-observed continuous proportion.
#
# ------------------------------------------------------------------------------
# SMALL-SAMPLE INFERENCE FOR GAUSSIAN MIXED MODELS (Satterthwaite):
#
# Plain lme4::lmer() coefficient tables report only a Wald t-statistic
# computed against a NORMAL (z) reference distribution (i.e. implicitly
# infinite denominator degrees of freedom). For the very small sample sizes
# typical of Evolve-and-Resequence designs (e.g. n=6, 3 replicates x 2
# generations, giving only ~1-3 residual degrees of freedom), this is
# severely ANTI-CONSERVATIVE: a t-statistic with a legitimate (if still
# small) p-value of, say, ~1e-4 under a t-distribution with 2-3 df can be
# reported as an artefactually underflowed, "ridiculously small" p-value
# (e.g. 1e-100, or an exact double-precision 0) under the z-approximation.
# This is a well-documented limitation of lme4 for small samples (Bates,
# Kliegl, Vasishth & Baayen 2015; Luke 2017).
#
# To fix this WITHOUT resorting to an inconsistent per-row fallback (which
# would make results incomparable across SNPs/windows), every Gaussian
# mixed model in this pipeline is fit via lmerTest::lmer() rather than
# lme4::lmer(). lmerTest wraps the identical lme4 fit and additionally
# computes a Satterthwaite denominator-degrees-of-freedom approximation for
# every fixed-effect coefficient, yielding a t-test with a correctly-sized
# (much more conservative and accurate) p-value, applied UNIFORMLY to every
# fitted model regardless of convergence/singularity status. Satterthwaite
# (rather than Kenward-Roger) is used because it is fast enough to apply
# genome-wide to every SNP/window model (Kenward-Roger's O(p^3) small-sample
# bias correction is computationally infeasible at that scale), and, per
# Luke (2017), is nearly indistinguishable from Kenward-Roger in accuracy
# for realistic mixed-model designs. Gaussian mixed models are fit with
# REML = TRUE (the lme4/lmerTest default), because the Satterthwaite
# approximation (like Kenward-Roger) is derived under, and recommended
# for, REML variance-component estimation (ML estimates are downward-biased
# for small samples, which would make the resulting p-values, again,
# artefactually too small).
#
# IMPORTANT - singular fits: a "singular fit" (a random-effect variance
# component estimated at, or extremely close to, its zero boundary; see
# lme4::isSingular()) is a REAL, statistically valid outcome of small-sample
# mixed-model designs - NOT a numerical error - and is common with few
# groups/observations per random-effect level. It is flagged for
# transparency via the `is_singular` field / failure_code = "singular_fit",
# but its Satterthwaite-adjusted estimate/std_error/statistic/p_value/
# df_denom ARE STILL REPORTED (never NA'd out), because the Satterthwaite
# approximation correctly reacts to the boundary condition (by inflating
# the standard error and/or shrinking the denominator df) rather than
# requiring an ad-hoc fallback that would create differential missingness
# across SNPs/windows and make downstream results incomparable. Only
# genuine NON-CONVERGENCE (the optimizer itself failed to find a stable
# solution) still results in an NA'd-out estimate/std_error/statistic/
# p_value, since such a fit is not interpretable at all.
#
# For binomial GLMMs (lme4::glmer), Satterthwaite/Kenward-Roger denominator
# -df corrections are not defined (they are normal-theory LMM results), so
# the likelihood-ratio-test (LRT) approach (see lrt_term_p_value()) is
# retained for that family, applied uniformly regardless of singularity in
# the same spirit as above (only non-convergence NA's out the result).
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
  library(lmerTest)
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

#' Match a configured focal_term string (which may be either an exact
#' coefficient name, e.g. "Generation:TreatmentHot", or a "bare" formula
#' term name without factor-level suffixes, e.g. "Generation:Treatment") to
#' a rowname of the fitted-model coefficient table.
#'
#' @param rn character vector of coefficient names (rownames(coefs))
#' @param ft character; the configured focal_term string
#' @return the single matched coefficient name (character), or NA_character_
#'   if no match was found
match_focal_term_coef_name <- function(rn, ft) {
  match_idx <- which(rn == ft)
  if (length(match_idx) == 0) {
    # try fuzzy match ignoring factor-level suffixes / interaction ordering
    match_idx <- grep(paste0("^", gsub(":", ".*:.*", ft)), rn)
  }
  if (length(match_idx) == 0) return(NA_character_)
  rn[match_idx[1]]
}

#' Extract per-focal-term coefficient statistics from a fitted-model
#' coefficient table.
#'
#' Column identification is done BY NAME (not position), so this works
#' uniformly across every coefficient-table layout produced by the model
#' classes used in this pipeline:
#'   - stats::lm / stats::glm:        Estimate, Std. Error, t/z value, Pr(>|t|/|z|)
#'   - lme4::glmer:                   Estimate, Std. Error, z value, Pr(>|z|)
#'   - lmerTest::lmer (Satterthwaite): Estimate, Std. Error, df, t value, Pr(>|t|)
#'   - glmmTMB::glmmTMB:               Estimate, Std. Error, z value, Pr(>|z|)
#' The `df` column (present only for lmerTest::lmer fits) is captured as
#' `df_denom`, the Satterthwaite denominator degrees of freedom for that
#' coefficient - retained in the output so users can inspect/QC how much
#' information (how many effective residual df) each test was based on.
#'
#' @param coefs the coefficient matrix from summary(fit)$coefficients
#' @param focal_terms character vector of one or more focal term names
#' @return data.table with one row per focal term: focal_term,
#'   matched_coef_name, estimate, std_error, statistic, df_denom, p_value,
#'   term_failure_code. `matched_coef_name` is the actual coefficient
#'   (rowname) matched for this focal_term - needed downstream (see
#'   fit_one_model()'s LRT block) to correctly resolve which underlying
#'   formula TERM (as opposed to coefficient/factor-level) the LRT should
#'   drop, since e.g. focal_term "Generation:TreatmentHot" is a coefficient
#'   name but the corresponding formula term is "Generation:Treatment".
extract_focal_term_stats <- function(coefs, focal_terms) {
  rn <- rownames(coefs)
  cn <- colnames(coefs)

  find_col <- function(candidates) {
    idx <- which(cn %in% candidates)
    if (length(idx) == 0) NA_integer_ else idx[1]
  }
  est_col <- find_col("Estimate")
  se_col <- find_col("Std. Error")
  stat_col <- find_col(c("t value", "z value"))
  df_col <- find_col("df")
  pval_col <- find_col(c("Pr(>|t|)", "Pr(>|z|)"))

  # Defensive positional fallbacks, only used if the expected named columns
  # are not found at all (should not occur for any model class currently
  # dispatched by fit_one_model(), but guards against unexpected coefficient
  # table layouts rather than failing outright).
  if (is.na(est_col)) est_col <- 1
  if (is.na(se_col)) se_col <- 2
  if (is.na(stat_col)) stat_col <- min(3, ncol(coefs))

  rows <- lapply(focal_terms, function(ft) {
    matched_name <- match_focal_term_coef_name(rn, ft)
    if (is.na(matched_name)) {
      return(data.table(
        focal_term = ft, matched_coef_name = NA_character_,
        estimate = NA_real_, std_error = NA_real_,
        statistic = NA_real_, df_denom = NA_real_, p_value = NA_real_,
        term_failure_code = "focal_term_not_found"
      ))
    }
    match_idx <- which(rn == matched_name)[1]
    estimate <- coefs[match_idx, est_col]
    std_error <- coefs[match_idx, se_col]
    statistic <- coefs[match_idx, stat_col]
    df_denom <- if (!is.na(df_col)) coefs[match_idx, df_col] else NA_real_
    # p-value extraction: use the model's own reported p-value column
    # whenever present (this is the Satterthwaite p-value for
    # lmerTest::lmer fits, and the standard Wald p-value for
    # glm/glmer/glmmTMB/lm fits). Only fall back to a normal-approximation
    # Wald p-value (2 * pnorm(-|t|)) if no such column exists at all - this
    # should not occur for any model class used by this pipeline as of the
    # lmerTest switch (plain lme4::lmer(), which lacked a p-value column,
    # is no longer used for gaussian mixed models), but is retained as a
    # last-resort defensive fallback.
    p_value <- if (!is.na(pval_col)) coefs[match_idx, pval_col] else 2 * stats::pnorm(-abs(statistic))

    data.table(focal_term = ft, matched_coef_name = matched_name,
               estimate = estimate, std_error = std_error,
               statistic = statistic, df_denom = df_denom, p_value = p_value,
               term_failure_code = NA_character_)
  })
  rbindlist(rows)
}


#' Build an empty (all-NA) per-focal-term stats table, used when a model
#' cannot be fit or has no usable coefficient table.
#'
#' Includes raw_estimate/raw_std_error/raw_statistic/raw_p_value columns
#' (see fit_one_model()) mirroring the primary columns - both are NA here
#' since no coefficient table was ever obtained.
empty_focal_term_stats <- function(focal_terms, code) {
  data.table(
    focal_term = as.character(focal_terms), matched_coef_name = NA_character_,
    estimate = NA_real_, std_error = NA_real_, statistic = NA_real_,
    df_denom = NA_real_, p_value = NA_real_, term_failure_code = code,
    raw_estimate = NA_real_, raw_std_error = NA_real_,
    raw_statistic = NA_real_, raw_p_value = NA_real_
  )
}



#' Resolve a fitted-model COEFFICIENT name (as it appears in
#' rownames(summary(fit)$coefficients), e.g. "Generation:TreatmentHot" for a
#' factor interaction, or "Generation" for a numeric main effect) to the
#' underlying FORMULA TERM name (as it appears in
#' attr(terms(fit), "term.labels"), e.g. "Generation:Treatment") that must be
#' dropped from the fixed-effects formula to test that coefficient via a
#' likelihood-ratio test.
#'
#' This distinction matters because a single formula term (e.g.
#' "Generation:Treatment") expands to ONE COEFFICIENT PER NON-REFERENCE
#' FACTOR LEVEL when any of its component variables are categorical (e.g.
#' "Generation:TreatmentHot" if Treatment has levels "Hot"/"Cold" with "Cold"
#' as reference). config$model$focal_term commonly specifies the
#' coefficient name (matching what appears in the model summary/output
#' table), NOT the bare formula-term name - naively passing the coefficient
#' name to drop_term_from_fixed_formula() (which only matches against
#' term.labels) fails whenever a focal_term includes a factor-level suffix,
#' silently falling back to the (anti-conservative) Wald p-value instead of
#' performing the intended LRT. This function uses the model matrix's
#' "assign" attribute (the same internal mechanism R itself uses to map
#' coefficient columns to formula terms; see stats::model.matrix and
#' stats:::drop1.default) to perform this resolution robustly, rather than
#' string-matching heuristics.
#'
#' @param fit the fitted model object (merMod / lm / glm)
#' @param coef_name character; a single coefficient name (rowname of
#'   summary(fit)$coefficients)
#' @return character; the resolved formula term name, or NA_character_ if
#'   coef_name is the intercept or could not be resolved
resolve_coef_name_to_formula_term <- function(fit, coef_name) {
  mm <- tryCatch(stats::model.matrix(fit), error = function(e) NULL)
  if (is.null(mm)) return(NA_character_)
  col_idx <- which(colnames(mm) == coef_name)
  if (length(col_idx) == 0) return(NA_character_)
  assign_vec <- attr(mm, "assign")
  if (is.null(assign_vec)) return(NA_character_)
  term_idx <- assign_vec[col_idx[1]]
  if (is.na(term_idx) || term_idx == 0) return(NA_character_)  # 0 = intercept
  term_labels <- attr(stats::terms(fit), "term.labels")
  if (term_idx > length(term_labels)) return(NA_character_)
  term_labels[term_idx]
}

#' Remove a single named term (main effect or interaction, e.g. "Generation"
#' or "Generation:Treatment") from a fixed-effects formula string, returning
#' the reduced right-hand-side as a character string suitable for
#' build_formula(). Interaction term order (e.g. "Treatment:Generation" vs
#' "Generation:Treatment") is matched irrespective of the order the factors
#' are listed in.
#'
#' @param fixed_formula character; the full fixed-effects formula RHS
#' @param term character; a single focal term to drop
#' @return character; the reduced formula RHS ("1" if no terms remain)
drop_term_from_fixed_formula <- function(fixed_formula, term) {

  full_terms <- stats::terms(stats::as.formula(paste("~", fixed_formula)))
  term_labels <- attr(full_terms, "term.labels")
  match_idx <- which(term_labels == term)
  if (length(match_idx) == 0) {
    term_parts <- sort(strsplit(term, ":")[[1]])
    match_idx <- which(vapply(term_labels, function(tl) {
      identical(sort(strsplit(tl, ":")[[1]]), term_parts)
    }, logical(1)))
  }
  if (length(match_idx) == 0) {
    stop(sprintf("Term '%s' not found among fixed-effects terms: %s",
                  term, paste(term_labels, collapse = ", ")))
  }
  reduced_terms <- term_labels[-match_idx]
  if (length(reduced_terms) == 0) "1" else paste(reduced_terms, collapse = " + ")
}

#' Likelihood-ratio test (LRT) p-value for one focal term in a fitted
#' lme4::glmer() (binomial mixed) model, computed by refitting a reduced
#' model with that term dropped from the fixed-effects formula (keeping the
#' same random-effects structure) and comparing -2*log-likelihoods via a
#' chi-squared test.
#'
#' RATIONALE: lme4::glmer() coefficient tables report a Wald z-statistic
#' with NO small-sample denominator-degrees-of-freedom correction (unlike
#' Gaussian mixed models, for which lmerTest::lmer() provides a Satterthwaite
#' approximation - see the "SMALL-SAMPLE INFERENCE" note at the top of this
#' file - Satterthwaite/Kenward-Roger corrections are simply not defined for
#' GLMMs). For the very small samples typical of Evolve-and-Resequence
#' designs (e.g. n=6, 3 replicates x 2 generations), the resulting Wald
#' p-value can be anti-conservative to the point of numerically underflowing
#' to an artefactual EXACT ZERO - i.e. "ridiculously small" p-values in
#' Manhattan plots that are simply a modeling artefact, not evidence of
#' comparably extreme statistical significance.
#'
#' The likelihood-ratio test does not suffer from this problem because it
#' compares the actual fitted likelihoods of the full and reduced models
#' rather than relying on a large-sample normal approximation to the
#' sampling distribution of a single coefficient; it is the standard
#' significance-testing approach recommended for GLMMs where no
#' denominator-df correction is available.
#'
#' @param df data.frame used for the original (full) model fit
#' @param response_expr character response expression (e.g. ".y")
#' @param fixed_formula character; the FULL fixed-effects formula RHS
#' @param random_formula character; the random-effects formula RHS
#' @param coef_name character; the single COEFFICIENT name to test, as it
#'   appears in rownames(summary(full_fit)$coefficients) (e.g.
#'   "Generation:TreatmentHot"). This is resolved internally (via
#'   resolve_coef_name_to_formula_term()) to the underlying formula TERM
#'   (e.g. "Generation:Treatment") that must actually be dropped from
#'   fixed_formula - see resolve_coef_name_to_formula_term() for why these
#'   two are not always the same string.
#' @param full_fit the already-fitted merMod object for the full model
#' @param family character; the model family of the full fit. Only
#'   "binomial" is currently dispatched here (gaussian mixed models now use
#'   the Satterthwaite approximation via lmerTest::lmer() instead - see
#'   fit_one_model()); "binomial" refits the reduced model via
#'   lme4::glmer(family=binomial()).
#' @return a list with `statistic` (the LRT chi-squared statistic),
#'   `p_value`, and `lrt_failure_code` (NA_character_ if successful, else a
#'   short code explaining why the LRT could not be computed - in which
#'   case the caller should retain the existing Wald-based fallback
#'   estimate).
lrt_term_p_value <- function(df, response_expr, fixed_formula, random_formula, coef_name, full_fit,
                              family = "binomial") {
  formula_term <- resolve_coef_name_to_formula_term(full_fit, coef_name)
  if (is.na(formula_term)) {
    return(list(statistic = NA_real_, p_value = NA_real_, lrt_failure_code = "lrt_term_not_resolvable"))
  }

  reduced_rhs <- tryCatch(
    drop_term_from_fixed_formula(fixed_formula, formula_term),
    error = function(e) NA_character_
  )
  if (is.na(reduced_rhs)) {
    return(list(statistic = NA_real_, p_value = NA_real_, lrt_failure_code = "lrt_term_not_droppable"))
  }


  reduced_form <- build_formula(response_expr, reduced_rhs, random_formula)
  reduced_fit <- tryCatch(
    suppressWarnings(suppressMessages({
      if (family == "gaussian") {
        lme4::lmer(reduced_form, data = df, REML = FALSE)
      } else if (family == "binomial") {
        lme4::glmer(reduced_form, data = df, family = binomial())
      } else {
        stop(sprintf("LRT refit not supported for family: %s", family))
      }
    })),
    error = function(e) NULL
  )
  if (is.null(reduced_fit)) {
    return(list(statistic = NA_real_, p_value = NA_real_, lrt_failure_code = "lrt_refit_failed"))
  }


  ll_full <- tryCatch(stats::logLik(full_fit), error = function(e) NULL)
  ll_reduced <- tryCatch(stats::logLik(reduced_fit), error = function(e) NULL)
  if (is.null(ll_full) || is.null(ll_reduced)) {
    return(list(statistic = NA_real_, p_value = NA_real_, lrt_failure_code = "lrt_loglik_unavailable"))
  }

  df_diff <- attr(ll_full, "df") - attr(ll_reduced, "df")
  if (is.na(df_diff) || df_diff <= 0) {
    return(list(statistic = NA_real_, p_value = NA_real_, lrt_failure_code = "lrt_invalid_df"))
  }

  chisq <- 2 * (as.numeric(ll_full) - as.numeric(ll_reduced))
  if (is.na(chisq)) {
    return(list(statistic = NA_real_, p_value = NA_real_, lrt_failure_code = "lrt_invalid_statistic"))
  }
  # Numerical noise can occasionally yield a slightly negative chi-squared
  # statistic (e.g. when the reduced model happens to converge to a
  # marginally higher likelihood than the full model); clamp at zero rather
  # than treating this as a failure.
  chisq <- max(chisq, 0)

  p_value <- stats::pchisq(chisq, df = df_diff, lower.tail = FALSE)
  list(statistic = chisq, p_value = p_value, lrt_failure_code = NA_character_)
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
#'   error_msg, model_family, failure_code, is_singular) plus `term_stats`, a
#'   data.table with one row per focal term (focal_term, estimate, std_error,
#'   statistic, df_denom, p_value, term_failure_code). `converged` reflects
#'   ONLY optimizer convergence (a fit that converged but is singular still
#'   has `converged = TRUE`, with `is_singular = TRUE` reported separately -
#'   see the "SMALL-SAMPLE INFERENCE" note at the top of this file for why
#'   singular fits are NOT NA'd out). For backward compatibility, the
#'   top-level `estimate`/`std_error`/`statistic`/`p_value` fields mirror the
#'   FIRST focal term.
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
    failure_code = NA_character_,
    is_singular = FALSE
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
      # Gaussian mixed models are fit via lmerTest::lmer() (REML = TRUE,
      # the default for both lme4 and lmerTest) rather than plain
      # lme4::lmer(), so that every fixed-effect coefficient's p-value is
      # based on a Satterthwaite denominator-degrees-of-freedom
      # approximation instead of an anti-conservative large-sample normal
      # approximation - see the "SMALL-SAMPLE INFERENCE" note at the top of
      # this file for the full rationale. REML (rather than ML) is used
      # because the Satterthwaite approximation is derived under, and
      # recommended for, REML variance-component estimation.
      if (has_random) lmerTest::lmer(form, data = df) else stats::lm(form_fixed_only, data = df)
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

  # ----------------------------------------------------------------------
  # Reliability check: convergence AND singular-fit (boundary) detection.
  #
  # A mixed model can report `converged = TRUE` (the optimizer's internal
  # convergence checks pass) while still having a random-effect variance
  # component estimated at (or extremely close to) its boundary of zero,
  # i.e. a "singular fit" (Bates, Kliegl, Vasishth & Baayen 2015; see
  # lme4::isSingular()). With very few groups/observations per random-effect
  # level (e.g. 3 replicates x 2 generations = 6 total observations, as in
  # small Evolve-and-Resequence designs), this is common and EXPECTED.
  #
  # Unlike an earlier version of this pipeline, a singular fit is NO LONGER
  # treated as unreliable / NA'd out: it is a real, statistically valid
  # outcome of the small-sample design (not a numerical error), and the
  # Satterthwaite approximation (for gaussian mixed models) / LRT (for
  # binomial GLMMs) both correctly react to a variance-component boundary
  # by widening the effective uncertainty of the test (larger df_denom-
  # adjusted SE / more conservative LRT p-value) rather than by silently
  # reporting a spuriously tiny Wald p-value. Discarding singular-fit rows
  # entirely would create differential missingness across SNPs/windows
  # (exactly the "fallback that makes the data incomparable" concern this
  # design change addresses), so `is_singular` is now reported purely as a
  # transparent QC flag (also surfaced via failure_code = "singular_fit"
  # when the fit is ALSO non-convergent) alongside the (fully reported)
  # estimate/std_error/statistic/df_denom/p_value.
  #
  # Only genuine NON-CONVERGENCE (`conv_ok == FALSE`, i.e. the optimizer's
  # own convergence checks failed) still causes the fit's
  # estimate/std_error/statistic/p_value to be NA'd out, since such a fit
  # is not interpretable at all (as opposed to a singular-but-converged
  # fit, which IS interpretable, just with a variance component at its
  # boundary).
  # ----------------------------------------------------------------------
  conv_ok <- TRUE
  is_singular <- FALSE
  if (inherits(fit, "merMod")) {
    conv_ok <- length(fit@optinfo$conv$lme4$messages) == 0
    is_singular <- tryCatch(isTRUE(lme4::isSingular(fit, tol = 1e-4)), error = function(e) FALSE)
  } else if (inherits(fit, "glmmTMB")) {
    conv_ok <- isTRUE(fit$fit$convergence == 0)
  } else if (inherits(fit, "glm")) {
    conv_ok <- isTRUE(fit$converged)
  }

  reliable <- conv_ok
  result$converged <- conv_ok
  result$is_singular <- is_singular
  if (!conv_ok && is_singular) {
    result$failure_code <- "did_not_converge;singular_fit"
  } else if (!conv_ok) {
    result$failure_code <- "did_not_converge"
  } else if (is_singular) {
    # Informational only - NOT treated as a failure; estimate/p_value are
    # still reported (see note above).
    result$failure_code <- "singular_fit"
  }

  coefs <- tryCatch(summary(fit)$coefficients, error = function(e) NULL)
  if (is.null(coefs)) {
    result$failure_code <- ifelse(is.na(result$failure_code), "no_coefficients", result$failure_code)
    return(add_backward_compat_fields(result, empty_focal_term_stats(focal_terms, "no_coefficients")))
  }

  term_stats <- extract_focal_term_stats(coefs, focal_terms)
  # Add raw_* placeholder columns up-front (populated below, once the final
  # Wald/LRT/Satterthwaite estimate/std_error/statistic/p_value for each
  # focal term are known but BEFORE the !reliable NA-out step). These raw_*
  # columns preserve the as-fitted statistics even for non-converged fits,
  # for optional use in downstream figures that would otherwise show gaps
  # (see run_figures.R); they are NEVER used for multiple-testing
  # correction or candidate-region calling, which continue to rely
  # exclusively on the (NA'd-out-when-non-convergent) primary columns.
  term_stats[, `:=`(raw_estimate = NA_real_, raw_std_error = NA_real_,
                     raw_statistic = NA_real_, raw_p_value = NA_real_)]


  # ----------------------------------------------------------------------
  # For binomial GLMMs (lme4::glmer) ONLY, replace the Wald-based p-value
  # (see extract_focal_term_stats()) with a likelihood-ratio test (LRT)
  # p-value per focal term, obtained by refitting the model with that term
  # dropped from the fixed-effects formula (same random-effects structure)
  # and comparing -2*log-likelihoods via a chi-squared test. This is
  # performed regardless of singularity (only true non-convergence skips
  # it, since an LRT refit is not meaningful for a fit that never
  # stabilized) - see lrt_term_p_value() for the full rationale.
  #
  # Gaussian mixed models do NOT need this LRT step: lmerTest::lmer()
  # (used for ALL gaussian mixed-model fits - see fit_expr() above) already
  # provides a Satterthwaite-corrected p-value directly from
  # extract_focal_term_stats(), which is both more standard and
  # substantially cheaper than a per-term refit.
  # ----------------------------------------------------------------------
  if (conv_ok && inherits(fit, "merMod") && family == "binomial") {
    for (i in seq_len(nrow(term_stats))) {
      # Pass the MATCHED COEFFICIENT NAME (e.g. "Generation:TreatmentHot"),
      # not the raw config focal_term string, to lrt_term_p_value(). These
      # can differ (config$model$focal_term is typically written as the
      # coefficient name to match the Wald extraction in
      # extract_focal_term_stats()), and lrt_term_p_value() internally
      # resolves the coefficient name to the correct underlying formula
      # term to drop (see resolve_coef_name_to_formula_term()). Using the
      # matched coefficient name here (rather than the bare focal_term)
      # ensures the LRT is actually performed instead of silently failing
      # with "lrt_term_not_droppable" and falling back to the (anti-
      # conservative) Wald p-value whenever the focal term involves a
      # categorical factor level suffix (e.g. "Generation:TreatmentHot").
      coef_name <- term_stats$matched_coef_name[i]
      if (is.na(term_stats$term_failure_code[i]) && !is.na(coef_name)) {
        lrt <- tryCatch(
          lrt_term_p_value(df, response_expr, fixed_formula, random_formula, coef_name, fit, family = family),
          error = function(e) list(statistic = NA_real_, p_value = NA_real_,
                                    lrt_failure_code = "lrt_unexpected_error")
        )

        if (!is.na(lrt$p_value)) {
          # Keep the original Wald estimate/std_error (effect size/
          # direction), but report the LRT chi-squared statistic and
          # p-value, which are far more reliable at small sample sizes.
          term_stats$statistic[i] <- lrt$statistic
          term_stats$p_value[i] <- lrt$p_value
        }
        # If the LRT failed (lrt$p_value is NA), silently keep the
        # Wald-based fallback already in term_stats - no failure code is
        # recorded since the fallback is still reported.
      }
    }
  }


  # Snapshot the as-fitted (Wald/LRT/Satterthwaite, pre-NA-out)
  # estimate/std_error/statistic/p_value into raw_* columns BEFORE any
  # non-convergence-based NA-ing-out below, so downstream figures can
  # optionally fall back to these "unreliable-but-computed" values (see
  # run_figures.R) to avoid NA-driven gaps in Manhattan/trajectory plots,
  # without altering the primary estimate/std_error/statistic/p_value
  # columns used by multiple-testing correction and candidate-region
  # calling.
  term_stats[, `:=`(raw_estimate = estimate, raw_std_error = std_error,
                     raw_statistic = statistic, raw_p_value = p_value)]

  if (!reliable) {

    # Genuine non-convergence: do not report the (uninterpretable)
    # estimate/statistic/p-value - see note above. Singular-but-converged
    # fits are NOT covered by this branch (reliable == conv_ok, ignoring
    # is_singular) and keep their Satterthwaite/LRT estimate/p-value. The
    # failure code is preserved so users can identify and, if desired,
    # separately investigate these windows/SNPs (e.g. by simplifying the
    # random-effect structure). raw_* columns (above) still retain the
    # as-fitted values for optional plotting use.
    term_stats[, `:=`(
      estimate = NA_real_, std_error = NA_real_, statistic = NA_real_,
      df_denom = NA_real_, p_value = NA_real_,
      term_failure_code = ifelse(is.na(term_failure_code), result$failure_code, term_failure_code)
    )]
  }


  add_backward_compat_fields(result, term_stats)
}

`%||%` <- function(a, b) if (is.null(a)) b else a
