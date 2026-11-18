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
#   - betabinomial                            -> glmmTMB::glmmTMB(family =
#                                                 betabinomial()), with OR
#                                                 without random effects;
#                                                 the overdispersion-aware
#                                                 count model for Pool-seq
#                                                 allele counts (config:
#                                                 model.family "betabinomial")
#
# glmmTMB NORMALIZATION NOTE: for a glmmTMB fit, summary(fit)$coefficients,
# coef(fit) and vcov(fit) all come back as per-component LISTS ($cond / $zi /
# $disp) instead of the single matrix/vector returned by lm/glm/merMod, so
# indexing them with [row, col] fails. extract_coef_table() and
# extract_beta_vcov() below unwrap these to the CONDITIONAL-model components,
# which keeps focal-term extraction and the slope/contrast machinery
# identical across every model family.
#
# When a weight/depth matrix is supplied and use_weights_as_denominator=TRUE,
# binomial/betabinomial models use the proper count formulation
# cbind(successes, failures) ~ ... rather than treating the allele frequency
# as a directly-observed continuous proportion.
#
# When NO weight/depth matrix is available (or it is not used as the
# denominator), stage 03 (run_snpwise_models.R) does NOT fit binomial-type
# models to continuous frequencies. Instead it fits a GAUSSIAN model to the
# arcsine square-root transformed allele frequency, asin(sqrt(p)), which
# stabilizes the variance of proportions (variance is otherwise strongly
# skewed at low and high frequencies). See run_snpwise_models.R.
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
# Beta-binomial (glmmTMB) fits keep the Wald z-test from their own
# coefficient table: they are already overdispersion-aware (the extra
# dispersion parameter is what makes the normal approximation reasonable),
# and the LRT refit helper below is implemented for lme4/lme4-style refits
# only. glmmTMB's optimizer status is used for the converged/not-converged
# decision. A fit whose optimizer converged but whose Hessian is NOT
# positive definite has meaningless Wald SEs (SE ~ 0, z = +-Inf, p = 0), so,
# unlike a lme4 singular fit, it is treated as unreliable: estimate/SE/
# statistic/p-value and the raw_* snapshot are set to NA and
# failure_code = "non_pd_hessian" (see the glmmTMB branch in
# fit_one_model()).
#
# P-VALUE TYPES (see README): (1) coefficient-level focal_term tests - ONE
# coefficient (first match for multi-level factors; `p_value_method` records
# the reference distribution, incl. "wald_z_lrt_failed" when a requested LRT
# failed); (2) omnibus multi-df tests of whole terms, compute_omnibus_tests();
# (3) slope/contrast tests, test_linear_contrast(): exact Satterthwaite df via
# lmerTest::contest1D() for Gaussian mixed models, t(df.residual) for lm,
# asymptotic z for glm/glmer/glmmTMB. These are separate output tables and
# separate multiple-testing families.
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

#' Extract the fixed-effect coefficient table from a fitted model, uniformly
#' across every model class dispatched by fit_one_model() (stats::lm /
#' stats::glm / lme4::glmer / lmerTest::lmer / glmmTMB::glmmTMB).
#'
#' glmmTMB is the one class whose `summary(fit)$coefficients` is NOT a
#' matrix but a NAMED LIST of per-component matrices (`cond`, `zi`, `disp`),
#' which would break the [row, col] indexing used by
#' extract_focal_term_stats(). The CONDITIONAL-model component is unwrapped
#' here (betabinomial fits have no zero-inflation component, and the
#' dispersion parameter is a scalar, not a fixed-effect coefficient row), so
#' callers always receive a plain coefficient matrix.
#'
#' @param fit a fitted model object as returned by fit_one_model()'s
#'   internal fit_expr()
#' @return the fixed-effects coefficient matrix (rows = coefficient names,
#'   columns = Estimate / Std. Error / t-or-z value / p value), or NULL if
#'   no coefficient table could be obtained.
extract_coef_table <- function(fit) {
  coefs <- tryCatch(summary(fit)$coefficients, error = function(e) NULL)
  if (is.null(coefs)) return(NULL)
  if (is.list(coefs) && !is.data.frame(coefs)) {
    # glmmTMB: list(cond = <matrix>, zi = ..., disp = ...)
    coefs <- if (!is.null(coefs$cond)) coefs$cond else if (length(coefs) > 0) coefs[[1]] else NULL
  }
  if (is.null(coefs) || !(is.matrix(coefs) || is.data.frame(coefs))) return(NULL)
  coefs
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
#' @param coefs the coefficient matrix returned by extract_coef_table()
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
        term_failure_code = "focal_term_not_found", p_value_method = NA_character_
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
    # Reference distribution actually behind this p-value (reported so that
    # coefficient-level p-values are never ambiguous downstream).
    p_method <- if (!is.na(df_col)) "satterthwaite_t" else if (identical(cn[stat_col], "t value")) "wald_t" else "wald_z"

    data.table(focal_term = ft, matched_coef_name = matched_name,
               estimate = estimate, std_error = std_error,
               statistic = statistic, df_denom = df_denom, p_value = p_value,
               term_failure_code = NA_character_, p_value_method = p_method)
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
    p_value_method = NA_character_,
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


#' ==============================================================================
#' GENERIC TREATMENT-SPECIFIC TEMPORAL SLOPE CONTRASTS
#'
#' The functions below implement a completely generic framework for testing
#' arbitrary linear combinations of treatment-specific temporal slopes from
#' an already-fitted model (SNP-wise OR PC-score model - the SAME code is
#' used for both, from the SAME fitted model object, with no refitting).
#'
#' None of this code has any built-in knowledge of concrete treatment names,
#' the number of treatment levels, or of any specific contrast (e.g.
#' "bacterial_response"): every contrast is an arbitrary named list of
#' {treatment_level: weight} pairs supplied via config$model$contrasts (see
#' lib_config.R:normalize_model_contrasts()), and every treatment level is
#' whatever value(s) are observed in config$samples$treatment_col.
#'
#' Approach: for a model with fixed_formula containing a numeric time
#' variable entering LINEARLY (main effect + interaction with a categorical
#' treatment variable, e.g. "Generation * Treatment" - the documented,
#' supported design), the treatment-level-specific temporal slope is
#' recovered as a finite difference of the (fixed-effects-only) design
#' matrix between time = 1 and time = 0, holding the treatment variable at
#' that level and all other covariates fixed. This yields, for each
#' treatment level, a length-p row vector (p = number of fixed-effect
#' coefficients) such that slope_level = row_level %*% beta. Because this
#' vector lives in the SAME coefficient basis as the model's own
#' vcov(fit), arbitrary weighted sums of these rows (i.e. the contrast
#' vectors) can be tested via the standard linear-combination formula
#' estimate = L %*% beta, variance = L %*% V %*% t(L), using the FULL
#' variance-covariance matrix - never treating slopes as independent.
#' ==============================================================================

#' Validate that every treatment level referenced by the configured
#' contrasts is actually present among the observed treatment levels (e.g.
#' the unique values of the metadata treatment column). Intended to be
#' called ONCE per pipeline run (not per SNP/window) immediately after
#' loading metadata, so that an invalid contrast configuration fails fast
#' with an informative error rather than silently producing all-NA contrast
#' rows for every SNP/window.
#'
#' @param contrasts named list of named numeric weight vectors (config:
#'   model.contrasts, as normalized by normalize_model_contrasts())
#' @param observed_levels character vector of treatment levels actually
#'   observed in the metadata treatment column
validate_contrasts_against_levels <- function(contrasts, observed_levels) {
  if (is.null(contrasts) || length(contrasts) == 0) return(invisible(NULL))
  observed_levels <- as.character(observed_levels)
  for (nm in names(contrasts)) {
    lvls <- names(contrasts[[nm]])
    bad <- setdiff(lvls, observed_levels)
    if (length(bad) > 0) {
      stop("Config error: model.contrasts entry '", nm, "' references treatment level(s) not present ",
           "in the metadata treatment column: ", paste(bad, collapse = ", "), ". Observed levels: ",
           paste(observed_levels, collapse = ", "), ".", call. = FALSE)
    }
  }
  invisible(NULL)
}

#' Build a (treatment level) x (fixed-effect coefficient) matrix S such that
#' S[level, ] %*% beta = the estimated temporal slope (d(linear predictor) /
#' d(time_variable)) for that treatment level, via finite-difference
#' evaluation of the fixed-effects-only model matrix at time_variable = 0
#' and time_variable = 1 (exact whenever time_variable enters the fixed
#' formula linearly, as required/documented for this pipeline's supported
#' "time * treatment" designs).
#'
#' Fully generic: uses only the fitted model's own terms/model.matrix/
#' model.frame, the configured time_variable/treatment_variable NAMES, and
#' the treatment levels actually observed in that fit's model frame - no
#' concrete treatment or time-variable name is hard-coded.
#'
#' @param fit a fitted model object (lm/glm/merMod/lmerModLmerTest/glmmTMB) as
#'   returned by fit_one_model()'s internal fit_expr()
#' @param time_variable character; name of the numeric time/generation column
#' @param treatment_variable character; name of the categorical treatment column
#' @return a numeric matrix (n_levels x n_coef), rownames = treatment
#'   levels, colnames = fixed-effect coefficient names (matching
#'   names(coef(fit))/names(lme4::fixef(fit))), or NULL if time_variable /
#'   treatment_variable are not both usable predictors of this particular fit.
build_treatment_slope_matrix <- function(fit, time_variable, treatment_variable) {
  mf <- tryCatch(stats::model.frame(fit), error = function(e) NULL)
  if (is.null(mf) || !(time_variable %in% names(mf)) || !(treatment_variable %in% names(mf))) {
    return(NULL)
  }
  if (!is.factor(mf[[treatment_variable]])) return(NULL)
  treat_levels <- levels(mf[[treatment_variable]])
  if (length(treat_levels) == 0) return(NULL)

  fixed_terms <- tryCatch(stats::delete.response(stats::terms(fit)), error = function(e) NULL)
  mm_full <- tryCatch(stats::model.matrix(fit), error = function(e) NULL)
  if (is.null(fixed_terms) || is.null(mm_full)) return(NULL)
  coef_names <- colnames(mm_full)
  contrasts_list <- attr(mm_full, "contrasts")
  base_row <- mf[1, , drop = FALSE]

  rows <- lapply(treat_levels, function(lvl) {
    r0 <- base_row; r1 <- base_row
    r0[[treatment_variable]] <- factor(lvl, levels = treat_levels)
    r1[[treatment_variable]] <- factor(lvl, levels = treat_levels)
    r0[[time_variable]] <- 0
    r1[[time_variable]] <- 1
    mm0 <- tryCatch(stats::model.matrix(fixed_terms, data = r0, contrasts.arg = contrasts_list), error = function(e) NULL)
    mm1 <- tryCatch(stats::model.matrix(fixed_terms, data = r1, contrasts.arg = contrasts_list), error = function(e) NULL)
    if (is.null(mm0) || is.null(mm1)) return(rep(NA_real_, length(coef_names)))
    as.numeric(mm1 - mm0)
  })
  S <- do.call(rbind, rows)
  rownames(S) <- treat_levels
  colnames(S) <- coef_names
  S
}

#' Extract the fixed-effect coefficient vector and its full
#' variance-covariance matrix from a fitted model, uniformly across
#' lm/glm/merMod/lmerModLmerTest/glmmTMB.
extract_beta_vcov <- function(fit) {
  beta <- if (inherits(fit, "merMod")) {
    lme4::fixef(fit)
  } else if (inherits(fit, "glmmTMB")) {
    # coef(glmmTMB_fit) returns a per-component LIST ($cond/$zi/$disp), not a
    # named numeric vector; the CONDITIONAL fixed-effect vector is the one
    # that matches summary(fit)$coefficients$cond and vcov(fit)$cond.
    glmmTMB::fixef(fit)$cond
  } else {
    stats::coef(fit)
  }
  V <- tryCatch({
    v <- stats::vcov(fit)
    # vcov.glmmTMB() likewise returns a list-like object of per-component
    # covariance matrices; as.matrix() on that list would yield a 1x1 list
    # matrix, so unwrap $cond first.
    if (is.list(v) && !is.data.frame(v)) v$cond else v
  }, error = function(e) NULL)
  if (!is.null(V)) V <- tryCatch(as.matrix(V), error = function(e) NULL)
  list(beta = beta, vcov = V)
}

#' Extract the per-coefficient Satterthwaite denominator-df vector from a
#' lmerTest::lmer() fit's coefficient table (the "df" column), if present.
#' Returns NULL for model classes without a df column (glm/lm/glmer/glmmTMB), in
#' which case contrast p-values fall back to a normal (z) reference
#' distribution - see test_linear_contrast().
extract_coef_df_map <- function(fit) {
  coefs <- extract_coef_table(fit)
  if (is.null(coefs) || !("df" %in% colnames(coefs))) return(NULL)
  df_vec <- coefs[, "df"]
  names(df_vec) <- rownames(coefs)
  df_vec
}

#' Test an arbitrary linear combination (contrast) of fixed-effect
#' coefficients, using the FULL variance-covariance matrix (never treating
#' the combined quantities as independent):
#'   estimate  = L %*% beta
#'   variance  = L %*% V %*% t(L)
#'   SE        = sqrt(variance)
#'   statistic = estimate / SE
#' Reference distribution (two-sided p-value), by model class of `fit`:
#'   - lmerTest::lmer fit: t with the exact Satterthwaite df of the linear
#'     combination, from lmerTest::contest1D() (NOT the minimum of the
#'     per-coefficient dfs, which can be wrong for combinations of
#'     coefficients tied to different variance components);
#'   - stats::lm fit: t with residual df;
#'   - glm / glmer / glmmTMB fits: normal (z) reference (asymptotic Wald;
#'     no finite-sample denominator df is defined);
#'   - fit = NULL (legacy direct calls): minimum per-coefficient df from
#'     `coef_df` if given, else z.
#'
#' @param L named numeric vector (or unnamed, matched positionally to
#'   names(beta) if names(beta) has the same length) of contrast weights on
#'   the fixed-effect coefficient basis
#' @param beta named numeric coefficient vector
#' @param V p x p variance-covariance matrix, same coefficient order as beta
#' @param coef_df optional named numeric vector of per-coefficient
#'   denominator df (see extract_coef_df_map()); NULL => z reference
#' @param tol numeric; loadings with |weight| <= tol are considered zero
#'   when selecting the df-contributing coefficients (legacy path only)
#' @param fit optional fitted model; selects the reference distribution
#'   (see above)
#' @return a list: estimate, std_error, statistic, df_denom (NA if z-based),
#'   p_value, failure_code (NA_character_ on success)
test_linear_contrast <- function(L, beta, V, coef_df = NULL, tol = 1e-8, fit = NULL) {
  fail <- function(code, estimate = NA_real_, se = NA_real_) {
    list(estimate = estimate, std_error = se, statistic = NA_real_,
         df_denom = NA_real_, p_value = NA_real_, failure_code = code)
  }
  if (is.null(V) || is.null(beta)) return(fail("contrast_unavailable"))
  nm <- names(beta)
  if (is.null(nm)) return(fail("contrast_unavailable"))
  if (is.null(names(L))) {
    if (length(L) != length(nm)) return(fail("contrast_vector_mismatch"))
    names(L) <- nm
  }
  if (!all(nm %in% names(L))) return(fail("contrast_vector_mismatch"))
  L <- L[nm]  # reorder to match beta/V exactly, drop any extras
  if (anyNA(L)) return(fail("contrast_vector_mismatch"))

  estimate <- tryCatch(as.numeric(L %*% beta), error = function(e) NA_real_)
  if (is.na(estimate)) return(fail("contrast_estimate_failed"))

  var_est <- tryCatch(as.numeric(matrix(L, nrow = 1) %*% V %*% matrix(L, ncol = 1)), error = function(e) NA_real_)
  if (is.na(var_est) || !is.finite(var_est) || var_est < 0) return(fail("contrast_variance_invalid", estimate))

  se <- sqrt(var_est)
  if (!is.finite(se) || se <= 0) return(fail("contrast_se_invalid", estimate, se))

  statistic <- estimate / se
  df_used <- NA_real_
  if (inherits(fit, "lmerModLmerTest")) {
    # Exact Satterthwaite df for THIS linear combination (not a heuristic
    # based on single-coefficient dfs).
    ct <- tryCatch(lmerTest::contest1D(fit, as.numeric(L), ddf = "Satterthwaite"),
                   error = function(e) NULL)
    if (is.null(ct) || !is.finite(ct[["df"]]) || ct[["df"]] <= 0) {
      return(fail("contrast_df_failed", estimate, se))
    }
    df_used <- ct[["df"]]
  } else if (inherits(fit, "lm") && !inherits(fit, "glm")) {
    # OLS: exact t reference with residual df.
    df_used <- stats::df.residual(fit)
  } else if (is.null(fit) && !is.null(coef_df)) {
    # Legacy path (no fit supplied): minimum per-coefficient df among the
    # active coefficients. Only an approximation; kept for backward
    # compatibility of direct callers.
    active <- abs(L) > tol
    if (any(active)) {
      df_candidates <- coef_df[nm[active]]
      df_candidates <- df_candidates[is.finite(df_candidates)]
      if (length(df_candidates) > 0) df_used <- min(df_candidates)
    }
  }
  p_value <- if (is.finite(df_used) && df_used > 0) {
    2 * stats::pt(-abs(statistic), df = df_used)
  } else {
    2 * stats::pnorm(-abs(statistic))
  }
  list(estimate = estimate, std_error = se, statistic = statistic,
       df_denom = df_used, p_value = p_value, failure_code = NA_character_)
}


#' ==============================================================================
#' OMNIBUS (MULTI-DF) TERM TESTS
#'
#' A factor term with k > 2 levels (e.g. Generation:Treatment with three
#' treatments) is represented by k-1 coefficients. extract_focal_term_stats()
#' reports ONE of them (the first matching coefficient: a single-df contrast
#' against the reference level), which is NOT a test of the whole term. This
#' function tests the whole term jointly (all k-1 coefficients), for every
#' focal term that spans more than one coefficient:
#'   - lmerTest::lmer : Type III F-test, Satterthwaite denominator df
#'                      (lmerTest::anova(type = 3));
#'   - lm             : Type III F-test (car::Anova);
#'   - glm            : Type III likelihood-ratio chi-square (car::Anova);
#'   - lme4::glmer    : likelihood-ratio chi-square (term dropped, refit;
#'                      same procedure as the coefficient-level binomial
#'                      GLMM test, lrt_term_p_value());
#'   - glmmTMB        : Type III Wald chi-square (car::Anova), consistent with
#'                      the Wald coefficient tests used for this family.
#' NOTE: for terms marginal to a higher-order interaction (e.g. the Generation
#' main effect in Generation * Treatment) Type III tests depend on the coding
#' of the other factors (treatment contrasts test the effect at the reference
#' level); the omnibus test is unambiguous for the highest-order term, which
#' is the usual focal term.
#'
#' @return data.table(focal_term, formula_term, test, statistic, df_num,
#'   df_denom, p_value, failure_code); zero rows if no focal term is multi-df.
compute_omnibus_tests <- function(fit, focal_terms, matched_coef_names,
                                  df = NULL, response_expr = NULL,
                                  fixed_formula = NULL, random_formula = NULL) {
  empty <- data.table(focal_term = character(0), formula_term = character(0),
                      test = character(0), statistic = numeric(0), df_num = numeric(0),
                      df_denom = numeric(0), p_value = numeric(0), failure_code = character(0))
  if (is.null(fit)) return(empty)
  mm <- tryCatch(stats::model.matrix(fit), error = function(e) NULL)
  if (is.null(mm)) return(empty)
  assign_vec <- attr(mm, "assign")
  term_labels <- tryCatch(attr(stats::terms(fit), "term.labels"), error = function(e) NULL)
  if (is.null(assign_vec) || is.null(term_labels)) return(empty)

  rows <- list()
  for (i in seq_along(focal_terms)) {
    cn <- matched_coef_names[i]
    if (is.na(cn)) next
    ft <- resolve_coef_name_to_formula_term(fit, cn)
    if (is.na(ft)) next
    term_idx <- match(ft, term_labels)
    if (sum(assign_vec == term_idx, na.rm = TRUE) < 2) next  # single-df: coefficient test is the test

    out <- list(focal_term = focal_terms[i], formula_term = ft, test = NA_character_,
                statistic = NA_real_, df_num = NA_real_, df_denom = NA_real_,
                p_value = NA_real_, failure_code = NA_character_)
    res <- tryCatch({
      if (inherits(fit, "lmerModLmerTest")) {
        a <- stats::anova(fit, type = 3)
        r <- a[ft, ]
        list(test = "F_type3_satterthwaite", statistic = r[["F value"]], df_num = r[["NumDF"]],
             df_denom = r[["DenDF"]], p_value = r[["Pr(>F)"]])
      } else if (inherits(fit, "glm")) {
        a <- car::Anova(fit, type = 3)
        r <- a[ft, ]
        list(test = "LR_chisq_type3", statistic = r[["LR Chisq"]], df_num = r[["Df"]],
             df_denom = NA_real_, p_value = r[["Pr(>Chisq)"]])
      } else if (inherits(fit, "lm")) {
        a <- car::Anova(fit, type = 3)
        r <- a[ft, ]
        list(test = "F_type3", statistic = r[["F value"]], df_num = r[["Df"]],
             df_denom = stats::df.residual(fit), p_value = r[["Pr(>F)"]])
      } else if (inherits(fit, "glmerMod")) {
        l <- lrt_term_p_value(df, response_expr, fixed_formula, random_formula, cn, fit, family = "binomial")
        if (!is.na(l$lrt_failure_code)) stop(l$lrt_failure_code)
        list(test = "LR_chisq", statistic = l$statistic, df_num = sum(assign_vec == term_idx),
             df_denom = NA_real_, p_value = l$p_value)
      } else if (inherits(fit, "glmmTMB")) {
        a <- car::Anova(fit, type = 3)
        r <- a[ft, ]
        list(test = "Wald_chisq_type3", statistic = r[["Chisq"]], df_num = r[["Df"]],
             df_denom = NA_real_, p_value = r[["Pr(>Chisq)"]])
      } else {
        stop("omnibus_unsupported_model_class")
      }
    }, error = function(e) list(failure_code = paste0("omnibus_failed:", conditionMessage(e))))
    for (nm in names(res)) out[[nm]] <- res[[nm]]
    rows[[length(rows) + 1]] <- as.data.table(out)
  }
  if (length(rows) == 0) empty else rbindlist(rows, fill = TRUE)
}

#' Empty (zero-row) slope/contrast result tables with the correct columns,
#' used when contrasts are not configured or a fit is entirely unusable.
empty_slope_stats <- function() {
  data.table(level = character(0), estimate = numeric(0), std_error = numeric(0),
             statistic = numeric(0), df_denom = numeric(0), p_value = numeric(0),
             failure_code = character(0))
}
empty_contrast_stats <- function(contrast_names = character(0), code = NA_character_) {
  if (length(contrast_names) == 0) {
    return(data.table(contrast = character(0), estimate = numeric(0), std_error = numeric(0),
                       statistic = numeric(0), df_denom = numeric(0), p_value = numeric(0),
                       failure_code = character(0)))
  }
  data.table(contrast = contrast_names, estimate = NA_real_, std_error = NA_real_,
             statistic = NA_real_, df_denom = NA_real_, p_value = NA_real_,
             failure_code = code)
}

#' Compute, from a SINGLE already-fitted model, (a) the treatment-specific
#' temporal slope for every observed treatment level, and (b) every
#' configured contrast (arbitrary linear combination of those slopes),
#' using the shared test_linear_contrast() machinery throughout. This is
#' the ONE shared implementation used by both the SNP-wise (see
#' run_snpwise_models.R) and PCA-window (see run_pc_models.R) analyses - no
#' refitting occurs here, and no treatment/contrast names are hard-coded.
#'
#' @param fit the fitted model object (as fit by fit_one_model()'s fit_expr())
#' @param time_variable character or NULL; config: model.time_variable.
#'   NULL/empty => contrasts disabled (legacy behaviour), returns empty tables.
#' @param treatment_variable character or NULL; config: model.treatment_variable
#' @param contrasts named list of named numeric weight vectors (config:
#'   model.contrasts, normalized) or NULL/empty => contrasts disabled
#' @return list(slopes = data.table(level, estimate, std_error, statistic,
#'   df_denom, p_value, failure_code), contrasts = data.table(contrast,
#'   estimate, std_error, statistic, df_denom, p_value, failure_code))
compute_slope_contrasts <- function(fit, time_variable, treatment_variable, contrasts,
                                     unavailable_code = "fit_error") {
  if (is.null(time_variable) || !nzchar(time_variable) ||
      is.null(treatment_variable) || !nzchar(treatment_variable) ||
      is.null(contrasts) || length(contrasts) == 0) {
    return(list(slopes = empty_slope_stats(), contrasts = empty_contrast_stats()))
  }

  contrast_names <- names(contrasts)

  if (is.null(fit)) {
    return(list(slopes = empty_slope_stats(), contrasts = empty_contrast_stats(contrast_names, unavailable_code)))
  }

  S <- tryCatch(build_treatment_slope_matrix(fit, time_variable, treatment_variable), error = function(e) NULL)
  be <- tryCatch(extract_beta_vcov(fit), error = function(e) NULL)
  if (is.null(S) || is.null(be) || is.null(be$vcov)) {
    return(list(slopes = empty_slope_stats(), contrasts = empty_contrast_stats(contrast_names, "contrast_unavailable")))
  }
  coef_df <- extract_coef_df_map(fit)
  levs <- rownames(S)

  slope_rows <- lapply(levs, function(lvl) {
    L <- S[lvl, ]
    names(L) <- colnames(S)
    r <- test_linear_contrast(L, be$beta, be$vcov, coef_df, fit = fit)
    data.table(level = lvl, estimate = r$estimate, std_error = r$std_error,
               statistic = r$statistic, df_denom = r$df_denom, p_value = r$p_value,
               failure_code = r$failure_code)
  })
  slopes_dt <- rbindlist(slope_rows)

  contrast_rows <- lapply(contrast_names, function(nm) {
    w <- contrasts[[nm]]
    missing_levels <- setdiff(names(w), levs)
    if (length(missing_levels) > 0) {
      return(data.table(contrast = nm, estimate = NA_real_, std_error = NA_real_,
                         statistic = NA_real_, df_denom = NA_real_, p_value = NA_real_,
                         failure_code = paste0("contrast_level_missing:", paste(missing_levels, collapse = ","))))
    }
    L <- colSums(sweep(S[names(w), , drop = FALSE], 1, w, `*`))
    r <- test_linear_contrast(L, be$beta, be$vcov, coef_df, fit = fit)
    data.table(contrast = nm, estimate = r$estimate, std_error = r$std_error,
               statistic = r$statistic, df_denom = r$df_denom, p_value = r$p_value,
               failure_code = r$failure_code)
  })
  contrasts_dt <- rbindlist(contrast_rows)

  list(slopes = slopes_dt, contrasts = contrasts_dt)
}

#' Fit one SNP-wise (or PC-wise) model and extract standard result rows for
#' every configured focal term.
#'
#' @param df data.frame with response column(s) and predictor columns
#' @param response_expr character; either a variable name (gaussian/PC) or
#'   "cbind(successes, failures)" for count-based binomial/betabinomial models.
#' @param fixed_formula character
#' @param random_formula character or ""
#' @param family one of "gaussian","binomial","betabinomial"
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
#' @param time_variable character or NULL (config: model.time_variable).
#'   When supplied together with treatment_variable and contrasts, the
#'   generic treatment-specific temporal slope contrast framework (see
#'   compute_slope_contrasts() above) is evaluated ONCE from this SAME
#'   fitted model (no refitting) and returned as result$slopes /
#'   result$contrasts. NULL (the default) preserves exactly the legacy
#'   behaviour (no slopes/contrasts computed).
#' @param treatment_variable character or NULL (config: model.treatment_variable)
#' @param contrasts named list of named numeric weight vectors (config:
#'   model.contrasts, normalized) or NULL (default; contrasts disabled)
#' @return a named list with fit-level fields (n_obs, converged, warning_msg,
#'   error_msg, model_family, failure_code, is_singular) plus `term_stats`, a
#'   data.table with one row per focal term (focal_term, estimate, std_error,
#'   statistic, df_denom, p_value, term_failure_code), and, when contrasts
#'   are configured, `slopes` (one row per treatment level) and `contrasts`
#'   (one row per configured contrast) data.tables - see
#'   compute_slope_contrasts(). `converged` reflects ONLY optimizer
#'   convergence (a fit that converged but is singular still has `converged
#'   = TRUE`, with `is_singular = TRUE` reported separately - see the
#'   "SMALL-SAMPLE INFERENCE" note at the top of this file for why singular
#'   fits are NOT NA'd out). For backward compatibility, the top-level
#'   `estimate`/`std_error`/`statistic`/`p_value` fields mirror the FIRST
#'   focal term.
fit_one_model <- function(df, response_expr, fixed_formula, random_formula, family, focal_term,
                           treatment_cols = NULL, replicate_col = NULL,
                           time_variable = NULL, treatment_variable = NULL, contrasts = NULL) {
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

  contrasts_requested <- !is.null(time_variable) && nzchar(time_variable %||% "") &&
    !is.null(treatment_variable) && nzchar(treatment_variable %||% "") &&
    !is.null(contrasts) && length(contrasts) > 0

  add_backward_compat_fields <- function(result, term_stats, fit_for_contrasts = NULL,
                                          unavailable_code = "fit_error") {
    result$term_stats <- term_stats
    result$estimate <- term_stats$estimate[1]
    result$std_error <- term_stats$std_error[1]
    result$statistic <- term_stats$statistic[1]
    result$p_value <- term_stats$p_value[1]
    if (contrasts_requested) {
      sc <- compute_slope_contrasts(fit_for_contrasts, time_variable, treatment_variable, contrasts,
                                     unavailable_code = unavailable_code)
      result$slopes <- sc$slopes
      result$contrasts <- sc$contrasts
    } else {
      result$slopes <- empty_slope_stats()
      result$contrasts <- empty_contrast_stats()
    }
    result$omnibus <- compute_omnibus_tests(NULL, character(0), character(0))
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
    } else if (family == "betabinomial") {
      # Beta-binomial (overdispersed binomial) count model. glmmTMB handles
      # the random-effects structure itself (or none, if random_formula is
      # empty), so `form` is passed unchanged. Works with the proper
      # cbind(successes, failures) count response built by stage 03 when a
      # weight/depth matrix is available (use_weights_as_denominator: true).
      if (!requireNamespace("glmmTMB", quietly = TRUE)) {
        stop("glmmTMB package required for betabinomial family but is not installed.")
      }
      glmmTMB::glmmTMB(form, data = df, family = glmmTMB::betabinomial())
    } else {
      stop(sprintf("Unknown model family: %s (supported: gaussian, binomial, betabinomial).", family))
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
  #
  # IMPLEMENTATION NOTE (why the boundary notice must be excluded from
  # `conv_ok`): lme4 reports the boundary/singular case as an informational
  # MESSAGE ("boundary (singular) fit: see help('isSingular')"), which it
  # stores in fit@optinfo$conv$lme4$messages. Testing `length(messages) == 0`
  # therefore classified every boundary fit as "did not converge", which (a)
  # contradicted this convention, (b) removed ~58% of all window x PC fits in
  # the 2-replicate Martins 2014 design from the primary result columns and
  # from every contrast, and (c) left the "singular-but-converged" consumers
  # (run_multiple_testing.R::back_fill_pvalues(), run_figures.R::fill_raw_
  # pvalue_fallback()) with nothing to act on. See the detection block below.
  # ----------------------------------------------------------------------
  # ----------------------------------------------------------------------
  # Convergence / singular-fit detection - see the long explanatory block
  # above. Iteration-order note: lme4 reports a random-effect variance
  # component estimated at its boundary (zero) as the INFORMATIONAL message
  #
  #   "boundary (singular) fit: see help('isSingular')"
  #
  # which it stores in fit@optinfo$conv$lme4$messages (and prints as a
  # message, i.e. it does NOT go through the warning handler above, which
  # is why such fits used to end up with a blank warning_msg). Such a fit
  # DID converge: the optimizer found a stable solution, it is just a
  # boundary solution of a small-sample design. Counting this notice as
  # "did not converge" (as an earlier version of this pipeline did, by
  # testing length(...$messages) == 0) NA'd out ~58% of all window x PC
  # fits in a 2-replicate design, contradicted this file's own documented
  # convention, and starved every consumer that relies on
  # "singular-but-converged" rows being present (contrast tables without
  # raw_* columns, back_fill_pvalues() in run_multiple_testing.R, and the
  # fill_raw_pvalue_fallback() path in run_figures.R) - producing the
  # "gaps" in the contrast figures. The boundary notice is therefore
  # excluded from the convergence test below and handled via
  # is_singular / failure_code = "singular_fit" instead.
  # ----------------------------------------------------------------------
  conv_ok <- TRUE
  is_singular <- FALSE
  # wald_unreliable: TRUE when the optimizer converged but the Wald
  # standard errors are not trustworthy (glmmTMB non-positive-definite
  # Hessian). See the glmmTMB branch below.
  wald_unreliable <- FALSE
  if (inherits(fit, "merMod")) {
    conv_msgs <- unlist(fit@optinfo$conv$lme4$messages, use.names = FALSE)
    conv_msgs <- conv_msgs[!is.na(conv_msgs) & nzchar(conv_msgs)]
    boundary_idx <- grepl("^boundary \\(singular\\) fit", conv_msgs)
    # Three categories are kept distinct (consistent rule for SNP-wise and PC
    # branches, neutral and selected datasets):
    #   1. singular fit      - boundary variance estimate; informational, retained.
    #   2. conditioning      - "Model is nearly unidentifiable ... very large
    #                          eigenvalue" (lme4 checkConv on the Hessian scale).
    #                          The optimizer finished; estimates are retained and
    #                          flagged via warning_msg / failure_code.
    #   3. genuine failure   - any other optimizer message (e.g. "Model failed to
    #                          converge with max|grad| ..."): estimates are NA'd.
    conditioning_idx <- grepl("nearly unidentifiable|very large eigenvalue", conv_msgs)
    conv_ok <- length(conv_msgs[!boundary_idx & !conditioning_idx]) == 0
    if (any(boundary_idx)) {
      # Keep the informational notice visible in the QC output (it used to
      # be silently dropped, since it is emitted as a message rather than a
      # warning): recorded in warning_msg, alongside is_singular and
      # failure_code = "singular_fit".
      boundary_note <- paste0(
        "boundary (singular) fit: random-effect variance component estimated at zero",
        if (conv_ok) " (informational; fit converged and is retained)" else " (fit ALSO failed to converge)"
      )
      warn_msg <- if (is.null(warn_msg) || !nzchar(warn_msg)) boundary_note else paste(warn_msg, boundary_note, sep = "; ")
      result$warning_msg <- warn_msg
    }
    if (any(conditioning_idx) && conv_ok) {
      cond_note <- "conditioning warning: optimizer finished but Hessian is ill-conditioned (nearly unidentifiable); estimate retained and flagged"
      warn_msg <- if (is.null(warn_msg) || !nzchar(warn_msg)) cond_note else paste(warn_msg, cond_note, sep = "; ")
      result$warning_msg <- warn_msg
    }
    is_singular <- tryCatch(isTRUE(lme4::isSingular(fit, tol = 1e-4)), error = function(e) FALSE)
  } else if (inherits(fit, "glmmTMB")) {
    conv_ok <- isTRUE(fit$fit$convergence == 0)
    # glmmTMB reports a non-positive-definite Hessian (common when a
    # random-effect variance sits at its zero boundary - the glmmTMB
    # analogue of a singular lme4 fit) WITHOUT flagging fit$fit$convergence,
    # i.e. the optimizer itself converged. Per the singular-fit convention
    # documented above, such a fit is RETAINED (estimate/SE/p-value still
    # reported) and only flagged in warning_msg for transparency, rather
    # than being NA'd out.
    #
    # EXCEPTION (beta-binomial Wald tests): unlike a lme4 singular fit, a
    # non-positive-definite Hessian means the Wald standard errors are
    # numerically meaningless (SE ~ 0 / NaN, z = +-Inf, p = 0 or NaN).
    # Retaining those rows produced spurious "most significant SNPs
    # genome-wide" (p == 0, -log10(p) in the millions) that blew up the
    # Manhattan y-axis, entered the Bonferroni family and the candidate-
    # region calling. Because the beta-binomial p-value IS the Wald z-test
    # (no LRT / Satterthwaite fallback, see header), there is no valid
    # p-value to report for such a fit, so it is flagged `wald_unreliable`
    # and its estimate/SE/statistic/p-value (and raw_* snapshot) are set
    # to NA below, with failure_code = "non_pd_hessian". `converged`
    # still reflects the optimizer status only.
    if (isFALSE(fit$sdr$pdHess)) {
      pd_note <- paste0(
        "glmmTMB: non-positive-definite Hessian (random-effect variance likely ",
        "at its boundary); Wald SEs/p-values unreliable and set to NA"
      )
      warn_msg <- if (is.null(warn_msg) || !nzchar(warn_msg)) pd_note else paste(warn_msg, pd_note, sep = "; ")
      result$warning_msg <- warn_msg
      wald_unreliable <- TRUE
    }
  } else if (inherits(fit, "glm")) {
    conv_ok <- isTRUE(fit$converged)
  }

  # Informational overdispersion diagnostic (Pearson chi-square / residual df)
  # for binomial-family fits. Values >> 1 mean extra-binomial variance, i.e.
  # Wald/LRT p-values of the binomial model are anti-conservative; use
  # model.family = "betabinomial" in that case. No test is altered.
  result$dispersion_ratio <- NA_real_
  if (family == "binomial" && (inherits(fit, "glm") || inherits(fit, "glmerMod"))) {
    result$dispersion_ratio <- tryCatch({
      pr <- stats::residuals(fit, type = "pearson")
      rdf <- if (inherits(fit, "glm")) stats::df.residual(fit) else
        stats::nobs(fit) - length(lme4::fixef(fit)) - length(lme4::getME(fit, "theta"))
      if (rdf > 0) sum(pr^2) / rdf else NA_real_
    }, error = function(e) NA_real_)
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
  if (wald_unreliable && conv_ok) {
    result$failure_code <- "non_pd_hessian"
  }

  coefs <- extract_coef_table(fit)
  if (is.null(coefs)) {
    result$failure_code <- ifelse(is.na(result$failure_code), "no_coefficients", result$failure_code)
    return(add_backward_compat_fields(result, empty_focal_term_stats(focal_terms, "no_coefficients"),
                                       unavailable_code = "no_coefficients"))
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
  # GAUSSIAN LMM (lmerTest::lmer, REML): the focal term is tested by the SAME
  # likelihood-ratio procedure as the binomial GLMM, so SNP-wise and PC-score
  # analyses share one testing rule. Both the full and reduced models are
  # refitted with ML (REML = FALSE) so their log-likelihoods are comparable;
  # the Satterthwaite p-value from the REML fit is retained in
  # `satterthwaite_p_value` for reference but is no longer the reported p-value.
  if (conv_ok && inherits(fit, "merMod") && family == "gaussian") {
    full_ml <- tryCatch(
      suppressWarnings(suppressMessages(lme4::lmer(form, data = df, REML = FALSE))),
      error = function(e) NULL
    )
    for (i in seq_len(nrow(term_stats))) {
      term_stats$satterthwaite_p_value[i] <- term_stats$p_value[i]
      coef_name <- term_stats$matched_coef_name[i]
      if (is.null(full_ml)) {
        term_stats$p_value_method[i] <- "satterthwaite_t_ml_refit_failed"
        term_stats$p_value[i] <- NA_real_
        term_stats$term_failure_code[i] <- "ml_refit_failed"
        next
      }
      if (is.na(term_stats$term_failure_code[i]) && !is.na(coef_name)) {
        lrt <- tryCatch(
          lrt_term_p_value(df, response_expr, fixed_formula, random_formula, coef_name, full_ml,
                           family = "gaussian"),
          error = function(e) list(statistic = NA_real_, p_value = NA_real_,
                                    lrt_failure_code = "lrt_unexpected_error")
        )
        if (!is.na(lrt$p_value)) {
          term_stats$statistic[i] <- lrt$statistic
          term_stats$p_value[i] <- lrt$p_value
          term_stats$p_value_method[i] <- "lrt_chisq_ml"
        } else {
          term_stats$p_value_method[i] <- "satterthwaite_t_lrt_failed"
          lrt_failed_msg <- paste0("LRT failed (", lrt$lrt_failure_code, ") for ", coef_name,
                                   "; Satterthwaite t p-value reported")
          warn_msg <- if (is.null(warn_msg) || !nzchar(warn_msg)) lrt_failed_msg else paste(warn_msg, lrt_failed_msg, sep = "; ")
          result$warning_msg <- warn_msg
        }
      }
    }
  }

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
          term_stats$p_value_method[i] <- "lrt_chisq"
        } else {
          # LRT failed: the Wald z p-value is kept (backward compatible) but
          # is now FLAGGED instead of silently substituted.
          term_stats$p_value_method[i] <- "wald_z_lrt_failed"
          lrt_failed_msg <- paste0("LRT failed (", lrt$lrt_failure_code, ") for ", coef_name, "; Wald z p-value reported")
          warn_msg <- if (is.null(warn_msg) || !nzchar(warn_msg)) lrt_failed_msg else paste(warn_msg, lrt_failed_msg, sep = "; ")
          result$warning_msg <- warn_msg
        }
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

  if (wald_unreliable) {
    # Non-PD Hessian: the as-fitted Wald values are numerically meaningless
    # (see note in the glmmTMB branch above), so they are NOT preserved in
    # raw_* either - otherwise back_fill_pvalues() (run_multiple_testing.R)
    # and fill_raw_pvalue_fallback() (run_figures.R), which refill NA
    # p-values of converged fits from raw_p_value, would silently
    # reintroduce them.
    term_stats[, `:=`(raw_estimate = NA_real_, raw_std_error = NA_real_,
                       raw_statistic = NA_real_, raw_p_value = NA_real_)]
  }

  if (!reliable || wald_unreliable) {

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

  # Slope/contrast estimation re-uses the SAME fitted model object (no
  # refit). Like term_stats, contrasts are only computed from a genuinely
  # converged fit (`reliable`); a non-converged fit yields NA contrast rows
  # with an informative failure_code, exactly mirroring the term_stats
  # handling above.
  out <- add_backward_compat_fields(result, term_stats,
                              fit_for_contrasts = if (reliable && !wald_unreliable) fit else NULL,
                              unavailable_code = result$failure_code %||% "did_not_converge")
  # Omnibus (multi-df) tests of whole focal terms; additive output, only for
  # converged, reliable fits (zero rows otherwise).
  if (reliable && !wald_unreliable) {
    out$omnibus <- compute_omnibus_tests(fit, term_stats$focal_term, term_stats$matched_coef_name,
                                         df = df, response_expr = response_expr,
                                         fixed_formula = fixed_formula, random_formula = random_formula)
  }
  out
}

`%||%` <- function(a, b) if (is.null(a)) b else a
