#!/usr/bin/env Rscript
# ==============================================================================
# test_lib_models.R
#
# Regression tests for the statistical core in lib_models.R, checked against
# established R implementations (lmerTest::contest1D / anova, car::Anova /
# linearHypothesis, stats::lm / anova, lme4 LRT via anova()).
#
# Usage:  Rscript R/tests/test_lib_models.R
# Exit status 0 only if every check passes.
# ==============================================================================

suppressWarnings(suppressMessages({
  library(data.table)
  library(lme4)
  library(lmerTest)
  library(car)
}))

args <- commandArgs(trailingOnly = FALSE)
script_dir <- dirname(normalizePath(sub("--file=", "", grep("--file=", args, value = TRUE))))
source(file.path(script_dir, "..", "lib_models.R"))

n_fail <- 0L
check <- function(name, ok) {
  ok <- isTRUE(ok)
  cat(sprintf("[%s] %s\n", if (ok) "PASS" else "FAIL", name))
  if (!ok) n_fail <<- n_fail + 1L
}
near <- function(a, b, tol = 1e-6) isTRUE(all.equal(as.numeric(a), as.numeric(b), tolerance = tol))

set.seed(42)
d <- expand.grid(Generation = 0:3, Treatment = c("A", "B", "C"), Replicate = factor(1:5))
d$y <- with(d, 0.3 + 0.1 * Generation + 0.05 * (Treatment == "B") + 0.1 * (Treatment == "C") +
              0.02 * Generation * (Treatment == "B") + 0.08 * Generation * (Treatment == "C")) +
  rnorm(nrow(d), 0, 0.1)

# ---- 1. lm contrasts use t(df.residual), not z --------------------------
fit_lm <- lm(y ~ Generation * Treatment, data = d)
S <- build_treatment_slope_matrix(fit_lm, "Generation", "Treatment")
be <- extract_beta_vcov(fit_lm)
r <- test_linear_contrast(S["C", ] - S["A", ], be$beta, be$vcov, extract_coef_df_map(fit_lm), fit = fit_lm)
lh <- car::linearHypothesis(fit_lm, "Generation:TreatmentC = 0")
check("lm contrast: df_denom == df.residual", near(r$df_denom, df.residual(fit_lm)))
check("lm contrast: p equals summary(lm) t-test (slope C - slope A == interaction C)",
      near(r$p_value, summary(fit_lm)$coefficients["Generation:TreatmentC", "Pr(>|t|)"]))
check("lm contrast: p equals car::linearHypothesis F-test", near(r$p_value, lh[["Pr(>F)"]][2]))
fit_small <- lm(y ~ Generation * Treatment, data = d[d$Replicate == 1, ])
Ss <- build_treatment_slope_matrix(fit_small, "Generation", "Treatment")
bs <- extract_beta_vcov(fit_small)
rs <- test_linear_contrast(Ss["B", ], bs$beta, bs$vcov, NULL, fit = fit_small)
check("lm contrast (small n): p is NOT the z-approximation",
      rs$p_value > 2 * pnorm(-abs(rs$statistic)) && near(rs$df_denom, df.residual(fit_small)))

# ---- 2. lmerTest contrasts == contest1D ---------------------------------
set.seed(42)
d2 <- expand.grid(Generation = 0:5, Treatment = c("A", "B"), Rep = factor(1:8))
d2$y <- with(d2, 0.3 + 0.05 * Generation + 0.1 * (Treatment == "B") + 0.03 * Generation * (Treatment == "B")) +
  rnorm(nrow(d2), 0, 0.1)
fit_lmer <- suppressMessages(lmer(y ~ Generation * Treatment + (1 + Generation | Rep), data = d2))
be2 <- extract_beta_vcov(fit_lmer)
Lw <- setNames(rep(0, length(be2$beta)), names(be2$beta)); Lw["(Intercept)"] <- 0.5; Lw["Generation"] <- 0.5
ref <- lmerTest::contest1D(fit_lmer, unname(Lw))
r2 <- test_linear_contrast(Lw, be2$beta, be2$vcov, extract_coef_df_map(fit_lmer), fit = fit_lmer)
check("lmer contrast: estimate/SE/df/p equal contest1D",
      near(r2$estimate, ref$Estimate) && near(r2$std_error, ref[["Std. Error"]]) &&
        near(r2$df_denom, ref$df) && near(r2$p_value, ref[["Pr(>|t|)"]]))
old_df <- min(extract_coef_df_map(fit_lmer)[c("(Intercept)", "Generation")])
check("lmer contrast: exact df differs from old min-df heuristic here (regression guard)",
      abs(ref$df - old_df) > 0.5)

fit_lmer3 <- suppressMessages(lmer(y ~ Generation * Treatment + (1 | Replicate), data = d))
sc <- compute_slope_contrasts(fit_lmer3, "Generation", "Treatment",
                              list(C_vs_A = c(A = -1, C = 1), B_vs_C = c(B = 1, C = -1)))
mkL <- function(w) { L <- setNames(rep(0, 6), names(fixef(fit_lmer3))); L[names(w)] <- w; unname(L) }
ref_c <- lmerTest::contest1D(fit_lmer3, mkL(c("Generation:TreatmentC" = 1)))
ref_b <- lmerTest::contest1D(fit_lmer3, mkL(c("Generation:TreatmentB" = 1, "Generation:TreatmentC" = -1)))
ref_s <- lmerTest::contest1D(fit_lmer3, mkL(c("Generation" = 1, "Generation:TreatmentB" = 1)))
check("compute_slope_contrasts (lmer): C_vs_A equals contest1D",
      near(sc$contrasts[contrast == "C_vs_A"]$p_value, ref_c[["Pr(>|t|)"]]) &&
        near(sc$contrasts[contrast == "C_vs_A"]$df_denom, ref_c$df))
check("compute_slope_contrasts (lmer): arbitrary B_vs_C equals contest1D",
      near(sc$contrasts[contrast == "B_vs_C"]$estimate, ref_b$Estimate) &&
        near(sc$contrasts[contrast == "B_vs_C"]$p_value, ref_b[["Pr(>|t|)"]]))
check("slope for treatment B equals contest1D(Generation + Generation:TreatmentB)",
      near(sc$slopes[level == "B"]$estimate, ref_s$Estimate) &&
        near(sc$slopes[level == "B"]$std_error, ref_s[["Std. Error"]]) &&
        near(sc$slopes[level == "B"]$p_value, ref_s[["Pr(>|t|)"]]))

# ---- 3. glm contrasts stay z-based (asymptotic Wald) ----------------------
set.seed(7)
dg <- expand.grid(Generation = 0:3, Treatment = c("A", "B", "C"), Replicate = factor(1:6))
dg$succ <- rbinom(nrow(dg), 40, plogis(-0.5 + 0.3 * dg$Generation + 0.3 * dg$Generation * (dg$Treatment == "C")))
dg$fail <- 40 - dg$succ
fit_glm <- glm(cbind(succ, fail) ~ Generation * Treatment, data = dg, family = binomial())
Sg <- build_treatment_slope_matrix(fit_glm, "Generation", "Treatment"); bg <- extract_beta_vcov(fit_glm)
rg <- test_linear_contrast(Sg["C", ] - Sg["A", ], bg$beta, bg$vcov, NULL, fit = fit_glm)
check("glm contrast: z reference equals summary(glm) Wald p of interaction C",
      is.na(rg$df_denom) && near(rg$p_value, summary(fit_glm)$coefficients["Generation:TreatmentC", "Pr(>|z|)"]))

# ---- 4. Omnibus tests vs established implementations ----------------------
focal <- "Generation:Treatment"
ts_l <- extract_focal_term_stats(extract_coef_table(fit_lmer3), focal)
om <- compute_omnibus_tests(fit_lmer3, focal, ts_l$matched_coef_name)
ref_a <- anova(fit_lmer3, type = 3)["Generation:Treatment", ]
check("omnibus lmer: F, df, p equal lmerTest::anova(type=3)",
      nrow(om) == 1 && near(om$statistic, ref_a[["F value"]]) && near(om$df_num, 2) &&
        near(om$df_denom, ref_a[["DenDF"]]) && near(om$p_value, ref_a[["Pr(>F)"]]))
check("omnibus differs from the first-coefficient test", !near(om$p_value, ts_l$p_value))

ts_m <- extract_focal_term_stats(extract_coef_table(fit_lm), focal)
om_m <- compute_omnibus_tests(fit_lm, focal, ts_m$matched_coef_name)
check("omnibus lm: equals anova(reduced, full) F-test",
      near(om_m$p_value, anova(lm(y ~ Generation + Treatment, data = d), fit_lm)[["Pr(>F)"]][2]))

ts_g <- extract_focal_term_stats(extract_coef_table(fit_glm), focal)
om_g <- compute_omnibus_tests(fit_glm, focal, ts_g$matched_coef_name)
red_g <- glm(cbind(succ, fail) ~ Generation + Treatment, data = dg, family = binomial())
check("omnibus glm: equals LR test anova(reduced, full, test='Chisq')",
      near(om_g$p_value, anova(red_g, fit_glm, test = "Chisq")[["Pr(>Chi)"]][2]))

fit_glmer <- suppressMessages(glmer(cbind(succ, fail) ~ Generation * Treatment + (1 | Replicate),
                                    data = dg, family = binomial()))
ts_gm <- extract_focal_term_stats(extract_coef_table(fit_glmer), focal)
om_gm <- compute_omnibus_tests(fit_glmer, focal, ts_gm$matched_coef_name, df = dg,
                               response_expr = "cbind(succ, fail)", fixed_formula = "Generation * Treatment",
                               random_formula = "(1 | Replicate)")
red_gm <- suppressMessages(glmer(cbind(succ, fail) ~ Generation + Treatment + (1 | Replicate),
                                 data = dg, family = binomial()))
check("omnibus glmer: 2-df LRT equals anova(reduced, full)",
      near(om_gm$p_value, anova(fit_glmer, red_gm)[["Pr(>Chisq)"]][2], 1e-5) && near(om_gm$df_num, 2))

d_two <- d[d$Treatment != "C", ]
fit_two <- suppressMessages(lmer(y ~ Generation * Treatment + (1 | Replicate), data = d_two))
ts_two <- extract_focal_term_stats(extract_coef_table(fit_two), focal)
check("omnibus: no row for single-df (2-level) terms",
      nrow(compute_omnibus_tests(fit_two, focal, ts_two$matched_coef_name)) == 0)

# ---- 5. fit_one_model end-to-end -----------------------------------------
res <- fit_one_model(d, "y", "Generation * Treatment", "(1 | Replicate)", "gaussian", focal,
                     treatment_cols = "Treatment", replicate_col = "Replicate",
                     time_variable = "Generation", treatment_variable = "Treatment",
                     contrasts = list(C_vs_A = c(A = -1, C = 1)))
check("fit_one_model (lmer): omnibus table present and p_value_method = lrt_chisq_ml",
      nrow(res$omnibus) == 1 && res$term_stats$p_value_method == "lrt_chisq_ml")
check("fit_one_model: coefficient-level output unchanged (first matching coefficient)",
      res$term_stats$matched_coef_name == "Generation:TreatmentB")

res_b <- fit_one_model(dg, "cbind(succ, fail)", "Generation * Treatment", "(1 | Replicate)", "binomial", focal,
                       treatment_cols = "Treatment", replicate_col = "Replicate")
check("fit_one_model (glmer): p_value_method = lrt_chisq", res_b$term_stats$p_value_method == "lrt_chisq")

set.seed(3)
dg2 <- dg
dg2$succ <- rbinom(nrow(dg2), 40, plogis(rnorm(nrow(dg2), 0, 1.5))); dg2$fail <- 40 - dg2$succ
res_od <- fit_one_model(dg2, "cbind(succ, fail)", "Generation * Treatment", "", "binomial", focal)
pearson <- sum(residuals(glm(cbind(succ, fail) ~ Generation * Treatment, data = dg2, family = binomial()),
                          type = "pearson")^2) / (nrow(dg2) - 6)
check("overdispersion ratio equals Pearson chi2 / residual df and flags overdispersion",
      near(res_od$dispersion_ratio, pearson) && res_od$dispersion_ratio > 2)

orig_lrt <- lrt_term_p_value
lrt_term_p_value <- function(...) list(statistic = NA_real_, p_value = NA_real_, lrt_failure_code = "lrt_refit_failed")
res_f <- fit_one_model(dg, "cbind(succ, fail)", "Generation * Treatment", "(1 | Replicate)", "binomial", focal,
                       treatment_cols = "Treatment", replicate_col = "Replicate")
lrt_term_p_value <- orig_lrt
check("LRT failure: Wald fallback is flagged in p_value_method and warning_msg",
      res_f$term_stats$p_value_method == "wald_z_lrt_failed" && grepl("LRT failed", res_f$warning_msg))

cat(sprintf("\n%d check(s) failed.\n", n_fail))
quit(status = if (n_fail == 0) 0 else 1)

