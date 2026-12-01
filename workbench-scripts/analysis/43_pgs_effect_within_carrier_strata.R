# 43_pgs_effect_within_carrier_strata.R
# Purpose: Per-SD polygenic score hazard ratios within carrier strata, with the 1-df interaction test.
# Reported in: Table S10b
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/43_pgs_effect_within_carrier_strata.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(tidyverse); library(data.table); library(survival)
})

source("tools/aou_report.R")
source("tools/surv_helpers.R")

cohort <- load_primary_cohort()
report("primary (QC-applied) cohort:", nrow(cohort), "| carriers:", sum(cohort$carrier))

specs <- tribble(
  ~outcome,             ~age_col,  ~label,
  "has_hf",             "age_hf",  "ACHF",
  "has_nonischemic_hf", "age_hf",  "NIHF",
  "has_cmp",            "age_cmp", "NICM")

per_sd <- function(d, cv, label) {
  ds <- d |> filter(carrier == cv)
  n_events <- sum(ds$status == 1)
  if (n_events < MIN_CELL) {
    report("  SUPPRESS", label, "carrier =", cv, ": events below", MIN_CELL)
    return(tibble(outcome = label, carrier = cv,
                  HR_per_SD_PGS = NA_real_, lo = NA_real_, hi = NA_real_,
                  p = NA_real_, n_events = n_events))
  }
  fit <- coxph(Surv(entry, stop, status == 1) ~ Z_PGS + sex_at_birth, data = ds)
  s <- summary(fit)$coefficients
  tibble(outcome = label, carrier = cv,
         HR_per_SD_PGS = exp(s["Z_PGS", "coef"]),
         lo = exp(s["Z_PGS", "coef"] - 1.96 * s["Z_PGS", "se(coef)"]),
         hi = exp(s["Z_PGS", "coef"] + 1.96 * s["Z_PGS", "se(coef)"]),
         p  = s["Z_PGS", "Pr(>|z|)"],
         n_events = n_events)
}

res <- pmap_dfr(specs, function(outcome, age_col, label) {
  d <- build_surv(cohort, outcome, age_col) |> filter(!is.na(Z_PGS))

  add <- coxph(Surv(entry, stop, status == 1) ~ carrier + Z_PGS + sex_at_birth, data = d)
  int <- coxph(Surv(entry, stop, status == 1) ~ carrier * Z_PGS + sex_at_birth, data = d)
  p_lrt <- anova(add, int)[2, "Pr(>|Chi|)"]
  si <- summary(int)$coefficients
  it <- grep("carrier:Z_PGS|Z_PGS:carrier", rownames(si), value = TRUE)[1]

  rows <- bind_rows(per_sd(d, 1, label), per_sd(d, 0, label))
  ratio <- rows$HR_per_SD_PGS[rows$carrier == 1] / rows$HR_per_SD_PGS[rows$carrier == 0]

  rows |>
    mutate(HR_ratio_carrier_vs_noncarrier = ratio,
           p_interaction_lrt  = p_lrt,
           p_interaction_wald = if (is.na(it)) NA_real_ else si[it, "Pr(>|z|)"],
           HR_interaction_term = if (is.na(it)) NA_real_ else exp(si[it, "coef"]))
})

report_table(res, "per-SD PGS hazard ratio within carrier strata plus continuous interaction test")
write_gated_csv(res, "outputs/43_pgs_effect__per_sd_within_carrier_strata.csv")

report("READ THIS: HR_per_SD_PGS is the effect of one SD of the population-matched",
       "PGS within that carrier stratum, adjusted for sex on the age time scale.",
       "p_interaction_lrt is the carrier x Z_PGS likelihood-ratio test from the",
       "SAME model 08_time_to_event.R fits; it is a single 1-df test",
       "on the continuous scale and is NOT the same test as the 2-df spline",
       "omnibus p reported by 40/42.")
report("done")
