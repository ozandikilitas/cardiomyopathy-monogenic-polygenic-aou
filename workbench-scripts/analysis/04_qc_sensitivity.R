# 04_qc_sensitivity.R
# Purpose: Analysis sets (primary, QC-strict, relatedness-excluded) and carrier estimates by analysis set.
# Reported in: Table S5a
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/04_qc_sensitivity.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(rms)
  library(survival)
})

source("tools/aou_report.R")

AUX <- Sys.getenv("AOU_AUX_DIR", unset = "aou_aux")

cohort <- readRDS("cache/cohort.rds")

qc_flagged  <- fread(file.path(AUX, "qc/flagged_samples.tsv"), select = "s")$s
rel_flagged <- fread(file.path(AUX, "relatedness/samples_relatedness_flagged_samples.tsv"),
                     select = "sample_id")$sample_id

cohort <- cohort |>
  mutate(qc_fail  = person_id %in% qc_flagged,
         rel_fail = person_id %in% rel_flagged,
         in_primary     = !qc_fail,
         in_unrelated   = !qc_fail & !rel_fail)

cohort_sets <- list(
  all_samples = cohort,
  primary      = cohort |> filter(in_primary),
  unrelated    = cohort |> filter(in_unrelated)
)

exclusions <- tibble(
  list = c("QC metric failure", "Relatedness", "Either", "Both"),
  n_in_cohort = c(sum(cohort$qc_fail),
                  sum(cohort$rel_fail),
                  sum(cohort$qc_fail | cohort$rel_fail),
                  sum(cohort$qc_fail & cohort$rel_fail))
) |>
  mutate(pct_of_cohort = round(100 * n_in_cohort / nrow(cohort), 2))

agg_ok(exclusions)
report_table(exclusions, "AoU QC EXCLUSIONS WITHIN THE ANALYTIC COHORT")

sizes <- tibble(analysis_set = names(cohort_sets),
                n = map_int(cohort_sets, nrow),
                n_carriers = map_int(cohort_sets, ~ sum(.x$carrier, na.rm = TRUE))) |>
  mutate(pct_of_submitted = round(100 * n / nrow(cohort), 1))
agg_ok(sizes)
report_table(sizes, "ANALYSIS SETS")

carrier_by_rel <- cohort |>
  group_by(relatedness_flagged = rel_fail) |>
  summarise(n = n(), n_carriers = sum(carrier, na.rm = TRUE), .groups = "drop") |>
  mutate(carrier_pct = round(100 * n_carriers / n, 3))

agg_ok(carrier_by_rel)
report_table(carrier_by_rel, "CARRIER PREVALENCE BY RELATEDNESS FLAG")

tst <- prop.test(carrier_by_rel$n_carriers, carrier_by_rel$n)
report("relatedness-flagged vs not, carrier prevalence: chisq =", round(tst$statistic, 2),
       ", p =", format.pval(tst$p.value, digits = 3))

prev_est <- function(df, label) {
  fit <- glm(carrier ~ 1, data = df, family = binomial())
  co  <- coef(summary(fit))["(Intercept)", c("Estimate", "Std. Error")]
  z   <- qnorm(0.975)
  tibble(cohort = label, n = nrow(df), n_carriers = sum(df$carrier),
         prevalence_pct = round(100 * plogis(co[1]), 3),
         lo = round(100 * plogis(co[1] - z * co[2]), 3),
         hi = round(100 * plogis(co[1] + z * co[2]), 3))
}

prevalence <- imap_dfr(cohort_sets, ~ prev_est(.x, .y))
agg_ok(prevalence)
report_table(prevalence, "CARRIER PREVALENCE BY ANALYSIS SET")

outcomes <- c(has_hf = "ACHF", has_nonischemic_hf = "NIHF",
              has_cmp = "NICM", has_arm = "Arrhythmia")

carrier_or <- function(df, y, label) {
  d <- df |> filter(!is.na(.data[[y]]), !is.na(enroll_age), !is.na(sex_at_birth))
  assign("dd", datadist(d), envir = .GlobalEnv)
  options(datadist = "dd")
  fit <- lrm(as.formula(sprintf("%s ~ rcs(enroll_age, 3) + sex_at_birth + carrier", y)),
             data = d, x = TRUE, y = TRUE)
  est <- unname(coef(fit)["carrier"])
  se  <- unname(sqrt(vcov(fit)["carrier", "carrier"]))
  tibble(outcome = outcomes[[y]], cohort = label,
         n_cases = sum(d[[y]], na.rm = TRUE),
         OR = round(exp(est), 2),
         lo = round(exp(est - 1.96 * se), 2),
         hi = round(exp(est + 1.96 * se), 2))
}

or_tbl <- map_dfr(names(outcomes), function(y) {
  imap_dfr(cohort_sets, ~ carrier_or(.x, y, .y))
})

agg_ok(or_tbl)
report_table(or_tbl, "CARRIER ORs BY ANALYSIS SET")

km_penetrance <- function(df, outcome, age_col, label, ages = c(50, 60, 70)) {
  d <- df |>
    mutate(event = as.integer(.data[[outcome]]),
           event_age = coalesce(.data[[age_col]], FU_age)) |>
    filter(event_age > enroll_age, carrier == 1) |>
    mutate(event = if_else(event_age > 90, 0L, event),
           event_age = pmin(event_age, 90))

  fit <- survfit(Surv(enroll_age, event_age, event) ~ 1, data = d)
  s <- summary(fit, times = ages, extend = TRUE)
  tibble(outcome = outcomes[[outcome]], cohort = label,
         age = s$time, n_at_risk = s$n.risk,
         cum_inc_pct = round(100 * (1 - s$surv), 1),
         lo = round(100 * (1 - s$upper), 1),
         hi = round(100 * (1 - s$lower), 1))
}

km_specs <- tribble(
  ~outcome,             ~age_col,
  "has_hf",             "age_hf",
  "has_nonischemic_hf", "age_hf",
  "has_cmp",            "age_cmp"
)

km_tbl <- pmap_dfr(km_specs, function(outcome, age_col) {
  imap_dfr(cohort_sets, ~ km_penetrance(.x, outcome, age_col, .y))
})

agg_ok(km_tbl)
report_table(km_tbl, "KM PENETRANCE AMONG CARRIERS BY ANALYSIS SET")

report("done")
