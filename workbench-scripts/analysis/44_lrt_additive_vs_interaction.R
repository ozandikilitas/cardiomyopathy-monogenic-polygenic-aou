# 44_lrt_additive_vs_interaction.R
# Purpose: Likelihood-ratio tests of additive versus interaction Cox models per outcome.
# Reported in: Tables S5 and S10c
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/44_lrt_additive_vs_interaction.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(tidyverse); library(data.table); library(survival); library(rms)
})

source("tools/aou_report.R")
source("tools/surv_helpers.R")

EPS <- 1e-6
ALPHA <- 0.05

cohort_pgs <- load_primary_cohort() |>
  rename(pgs_pct = percentile_MostSimilarPop_PGS_HF) |>
  filter(!is.na(pgs_pct))

report("primary (QC-applied) cohort with a PGS:", nrow(cohort_pgs),
       "| carriers:", sum(cohort_pgs$carrier))

specs <- tribble(
  ~outcome,             ~age_col,  ~label,
  "has_hf",             "age_hf",  "ACHF",
  "has_nonischemic_hf", "age_hf",  "NIHF",
  "has_cmp",            "age_cmp", "NICM")

res <- pmap_dfr(specs, function(outcome, age_col, label) {
  d <- build_surv(cohort_pgs, outcome, age_col) |>
    filter(!is.na(sex_at_birth), stop - entry > EPS)

  kn   <- attr(rcspline.eval(d$pgs_pct, nk = 3, inclx = TRUE), "knots")
  Ball <- rcspline.eval(d$pgs_pct, knots = kn, inclx = TRUE)
  nb   <- ncol(Ball)
  bn   <- paste0("s", seq_len(nb))
  for (j in seq_len(nb)) d[[bn[j]]] <- Ball[, j]
  rhs <- paste(bn, collapse = " + ")

  add <- coxph(as.formula(sprintf(
    "Surv(entry, stop, status == 1) ~ carrier + %s + sex_at_birth", rhs)), data = d)
  int <- coxph(as.formula(sprintf(
    "Surv(entry, stop, status == 1) ~ carrier * (%s) + sex_at_birth", rhs)), data = d)

  a <- anova(add, int)

  ll_add <- as.numeric(logLik(add))
  ll_int <- as.numeric(logLik(int))
  df_diff <- length(coef(int)) - length(coef(add))
  chisq   <- 2 * (ll_int - ll_add)
  p_lrt   <- a[2, "Pr(>|Chi|)"]

  dz <- d |> filter(!is.na(Z_PGS))
  add_c <- coxph(Surv(entry, stop, status == 1) ~ carrier + Z_PGS + sex_at_birth, data = dz)
  int_c <- coxph(Surv(entry, stop, status == 1) ~ carrier * Z_PGS + sex_at_birth, data = dz)
  p_cont <- anova(add_c, int_c)[2, "Pr(>|Chi|)"]

  tibble(outcome = label,
         loglik_additive    = ll_add,
         loglik_interaction = ll_int,
         df = df_diff,
         lrt_chisq = chisq,
         p_lrt = p_lrt,
         p_interaction_continuous = p_cont,
         fig4_branch = if_else(p_lrt < ALPHA & p_cont < ALPHA,
                               "interaction-cognizant", "additive"),
         n_events = sum(d$status == 1),
         n_carrier_events = sum(d$status == 1 & d$carrier == 1))
})

F40 <- "outputs/40_fig4__interaction_direction_and_departure.csv"
if (file.exists(F40)) {
  p40 <- readr::read_csv(F40, show_col_types = FALSE) |>
    filter(ancestry == "Overall") |>
    select(outcome, p_interaction_40 = p_interaction,
           departure_ratio_40 = departure_ratio,
           departure_lo_40 = departure_lo, departure_hi_40 = departure_hi)
  res <- res |> left_join(p40, by = "outcome") |>
    mutate(p_matches_40 = abs(p_lrt - p_interaction_40) < 1e-8,
           departure_ci_excludes_1 = departure_lo_40 > 1 | departure_hi_40 < 1,
           agreement = case_when(
             p_lrt < ALPHA & p_interaction_continuous < ALPHA &
               departure_ci_excludes_1 ~ "all three criteria significant",
             p_lrt >= ALPHA & p_interaction_continuous >= ALPHA &
               !departure_ci_excludes_1 ~ "no criterion significant",
             TRUE ~ "CRITERIA DISAGREE - do not render without a decision"))
  for (i in seq_len(nrow(res))) {
    if (!isTRUE(res$p_matches_40[i]))
      report("  MISMATCH", res$outcome[i], ": p_lrt", signif(res$p_lrt[i], 6),
             "vs 40's p_interaction", signif(res$p_interaction_40[i], 6),
             "- the two scripts have drifted, do not use either until resolved")
  }
  report("cross-check against 40 Overall rows: matched",
         sum(res$p_matches_40, na.rm = TRUE), "of", nrow(res))
} else {
  report("WARNING", F40, "absent - the 40 cross-check was skipped, not passed")
}

report_table(res, "likelihood ratio test additive vs interaction Cox per outcome")
write_gated_csv(res, "outputs/44_lrt__additive_vs_interaction_by_outcome.csv")

report("READ THIS: fig4_branch applies the prespecified decision rule - BOTH the 2-df",
       "spline LRT and the 1-df continuous carrier x Z_PGS test must clear alpha =",
       ALPHA, "before an outcome is rendered interaction-cognizant. Either test",
       "alone is not sufficient. Outcomes not meeting it are drawn additive, with",
       "no sub-additive departure claim, whatever the departure CI says.")
for (i in seq_len(nrow(res)))
  report("  ", res$outcome[i], ": p_lrt =", signif(res$p_lrt[i], 3),
         "| p_continuous =", signif(res$p_interaction_continuous[i], 3),
         "|", if ("agreement" %in% names(res)) res$agreement[i] else "",
         "->", res$fig4_branch[i])
report("done")
