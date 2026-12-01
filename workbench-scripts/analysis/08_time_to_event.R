# 08_time_to_event.R
# Purpose: Cause-specific Cox hazard ratios, Kaplan-Meier versus Aalen-Johansen comparison, and ancestry-stratified hazard ratios (six ancestry groups; carrier rows only where carrier events reach 20).
# Reported in: Tables S5g, S6a and S10a; Supplementary Fig. S4
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/08_time_to_event.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(survival)
  library(splines)
})

source("tools/aou_report.R")

source("tools/surv_helpers.R")

cohort <- load_primary_cohort()

specs <- tribble(
  ~outcome,             ~age_col,  ~label,
  "has_hf",             "age_hf",  "ACHF",
  "has_nonischemic_hf", "age_hf",  "NIHF",
  "has_cmp",            "age_cmp", "NICM"
)

hr_row <- function(fit, term, outcome, model) {
  s <- summary(fit)$coefficients
  if (!(term %in% rownames(s))) return(NULL)
  tibble(outcome = outcome, model = model, term = term,
         HR = round(exp(s[term, "coef"]), 2),
         lo = round(exp(s[term, "coef"] - 1.96 * s[term, "se(coef)"]), 2),
         hi = round(exp(s[term, "coef"] + 1.96 * s[term, "se(coef)"]), 2),
         p  = signif(s[term, "Pr(>|z|)"], 3))
}

cox_results <- pmap_dfr(specs, function(outcome, age_col, label) {
  d <- build_surv(cohort, outcome, age_col)

  fit <- coxph(Surv(entry, stop, status == 1) ~ carrier + Z_PGS + sex_at_birth, data = d)

  fit_int <- coxph(Surv(entry, stop, status == 1) ~ carrier * Z_PGS + sex_at_birth, data = d)
  p_int <- anova(fit, fit_int)[2, "Pr(>|Chi|)"]

  bind_rows(
    hr_row(fit, "carrier", label, "cause-specific Cox"),
    hr_row(fit, "Z_PGS",   label, "cause-specific Cox")
  ) |>
    bind_rows(tibble(outcome = label, model = "carrier x PGS interaction",
                     term = "p_interaction", HR = NA, lo = NA, hi = NA,
                     p = signif(p_int, 3)))
})

report_table(cox_results, "CAUSE-SPECIFIC COX: HAZARD RATIOS")

cif_results <- pmap_dfr(specs, function(outcome, age_col, label) {
  d <- build_surv(cohort, outcome, age_col) |> filter(carrier == 1)

  d_ms <- d |> mutate(st = factor(status, levels = c(0, 1, 2),
                                  labels = c("censored", "disease", "death")))
  fit_cr <- survfit(Surv(entry, stop, st) ~ 1, data = d_ms, id = person_id)
  s_cr <- summary(fit_cr, times = c(50, 60, 70), extend = TRUE)
  j <- which(fit_cr$states == "disease")
  cif <- s_cr$pstate[, j]

  fit_km <- survfit(Surv(entry, stop, status == 1) ~ 1, data = d)
  s_km <- summary(fit_km, times = c(50, 60, 70), extend = TRUE)

  tibble(outcome = label, age = c(50, 60, 70),
         km_pct  = round(100 * (1 - s_km$surv), 1),
         cif_pct = round(100 * cif, 1)) |>
    mutate(absolute_difference = round(km_pct - cif_pct, 1))
})

report_table(cif_results, "COMPETING RISK OF DEATH: KM vs AALEN-JOHANSEN, CARRIERS")

anc_results <- pmap_dfr(specs, function(outcome, age_col, label) {
  d_all <- build_surv(cohort, outcome, age_col)
  map_dfr(c("eur", "afr", "amr", "eas", "sas", "mid"), function(a) {
    d <- d_all |> filter(genetic_ancestry == a)
    n_ev <- sum(d$status == 1)
    if (n_ev < MIN_CELL) return(NULL)
    n_cev <- sum(d$status == 1 & d$carrier == 1)
    fit <- coxph(Surv(entry, stop, status == 1) ~ carrier + Z_PGS + sex_at_birth, data = d)
    bind_rows(if (n_cev >= MIN_CELL) hr_row(fit, "carrier", label, a), hr_row(fit, "Z_PGS", label, a)) |>
      mutate(n_events = n_ev)
  })
})

agg_ok(anc_results)
report_table(anc_results, "ANCESTRY-STRATIFIED HAZARD RATIOS")

age_dx <- pmap_dfr(specs, function(outcome, age_col, label) {
  d <- cohort |> filter(coalesce(.data[[outcome]], FALSE), !is.na(.data[[age_col]]))
  d |>
    group_by(carrier) |>
    summarise(n = n(),
              median_age_dx = round(median(.data[[age_col]], na.rm = TRUE), 1),
              q25 = round(quantile(.data[[age_col]], .25, na.rm = TRUE), 1),
              q75 = round(quantile(.data[[age_col]], .75, na.rm = TRUE), 1),
              .groups = "drop") |>
    mutate(outcome = label, .before = 1)
})

agg_ok(age_dx)
report_table(age_dx, "AGE AT FIRST DIAGNOSIS BY CARRIER STATUS")

report("done")
