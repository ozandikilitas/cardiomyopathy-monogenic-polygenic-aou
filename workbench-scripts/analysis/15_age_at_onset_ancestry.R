# 15_age_at_onset_ancestry.R
# Purpose: Age at 10% cumulative probability and delayed-entry diagnosis-rate contrasts by ancestry.
# Reported in: Tables S7a and S7b
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/15_age_at_onset_ancestry.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(survival)
})

source("tools/aou_report.R")

AUX <- Sys.getenv("AOU_AUX_DIR", unset = "aou_aux")
qc_flagged <- fread(file.path(AUX, "qc/flagged_samples.tsv"), select = "s")$s

cohort <- readRDS("cache/cohort.rds") |> filter(!person_id %in% qc_flagged)

ANC <- c("eur", "afr", "amr")

build_surv <- function(df, outcome, age_col) {
  df |>
    mutate(
      entry     = first_ehr_age,
      dx_age    = .data[[age_col]],
      is_case   = coalesce(.data[[outcome]], FALSE),
      dx_valid    = !is.na(dx_age)     & dx_age     > entry,
      death_valid = !is.na(death_age)  & death_age  > entry,
      dx_first    = dx_valid & (!death_valid | dx_age <= death_age),
      status = case_when(
        dx_first &  is_case ~ 1L,
        dx_first & !is_case ~ 0L,
        death_valid         ~ 2L,
        TRUE                ~ 0L),
      stop = case_when(
        dx_first    ~ dx_age,
        status == 2L ~ death_age,
        TRUE         ~ FU_age)
    ) |>
    filter(!is.na(entry), !is.na(stop), stop > entry) |>
    mutate(status = if_else(stop > 90, 0L, status),
           stop   = pmin(stop, 90))
}

specs <- tribble(
  ~outcome,             ~age_col,  ~label,
  "has_hf",             "age_hf",  "ACHF",
  "has_nonischemic_hf", "age_hf",  "NIHF",
  "has_cmp",            "age_cmp", "NICM"
)

prevalent <- pmap_dfr(specs, function(outcome, age_col, label) {
  cohort |>
    filter(genetic_ancestry %in% ANC, coalesce(.data[[outcome]], FALSE),
           !is.na(.data[[age_col]])) |>
    group_by(genetic_ancestry) |>
    summarise(n_cases = n(),
              n_before_first_ehr = sum(.data[[age_col]] <= first_ehr_age, na.rm = TRUE),
              .groups = "drop") |>
    mutate(outcome = label, .before = 1)
}) |> filter(n_cases >= MIN_CELL)

prevalent <- prevalent |>
  mutate(pct_prevalent = pct(n_before_first_ehr, n_cases, 1))

report_table(prevalent, "CASES ALREADY DIAGNOSED BEFORE FIRST EHR CONTACT, BY ANCESTRY")

onset <- pmap_dfr(specs, function(outcome, age_col, label) {
  d_all <- build_surv(cohort, outcome, age_col) |> filter(genetic_ancestry %in% ANC)

  map_dfr(ANC, function(a) {
    d <- d_all |> filter(genetic_ancestry == a)
    n_ev <- sum(d$status == 1)
    if (n_ev < MIN_CELL) return(tibble())

    fit <- survfit(Surv(entry, stop, status == 1) ~ 1, data = d)
    s <- summary(fit, times = c(50, 60, 70), extend = TRUE)
    q10 <- quantile(fit, probs = 0.10)

    naive <- cohort |>
      filter(genetic_ancestry == a, coalesce(.data[[outcome]], FALSE),
             !is.na(.data[[age_col]])) |>
      pull(.data[[age_col]])

    tibble(outcome = label, ancestry = a, n_events = n_ev,
           naive_median_age_among_cases = round(median(naive, na.rm = TRUE), 1),
           age_at_10pct_incidence = round(unname(q10$quantile), 1),
           q10_lo = round(unname(q10$lower), 1),
           q10_hi = round(unname(q10$upper), 1),
           cum_inc_pct_age50 = round(100 * (1 - s$surv[1]), 2),
           cum_inc_pct_age60 = round(100 * (1 - s$surv[2]), 2),
           cum_inc_pct_age70 = round(100 * (1 - s$surv[3]), 2))
  })
})

agg_ok(onset)
report_table(onset, "AGE AT ONSET ON THE AGE TIME SCALE vs NAIVE MEDIAN, BY ANCESTRY")

hr <- pmap_dfr(specs, function(outcome, age_col, label) {
  d <- build_surv(cohort, outcome, age_col) |>
    filter(genetic_ancestry %in% ANC) |>
    mutate(anc = relevel(factor(genetic_ancestry), ref = "eur"))

  fit_all <- coxph(Surv(entry, stop, status == 1) ~ anc + sex_at_birth, data = d)
  s <- summary(fit_all)$coefficients
  terms <- grep("^anc", rownames(s), value = TRUE)

  map_dfr(terms, function(t) {
    tibble(outcome = label, population = "whole cohort",
           ancestry = sub("^anc", "", t),
           HR_vs_eur = round(exp(s[t, "coef"]), 3),
           lo = round(exp(s[t, "coef"] - 1.96 * s[t, "se(coef)"]), 3),
           hi = round(exp(s[t, "coef"] + 1.96 * s[t, "se(coef)"]), 3),
           p = signif(s[t, "Pr(>|z|)"], 3))
  })
})

report_table(hr, "DIAGNOSIS RATE AT A GIVEN AGE vs EUROPEAN ANCESTRY")

hr_carriers <- pmap_dfr(specs, function(outcome, age_col, label) {
  d <- build_surv(cohort, outcome, age_col) |>
    filter(genetic_ancestry %in% ANC, carrier == 1) |>
    mutate(anc = relevel(factor(genetic_ancestry), ref = "eur"))

  if (sum(d$status == 1) < MIN_CELL) {
    report("carriers-only model skipped for", label, "- too few events to disclose")
    return(tibble())
  }
  fit <- tryCatch(coxph(Surv(entry, stop, status == 1) ~ anc + sex_at_birth, data = d),
                  error = function(e) NULL)
  if (is.null(fit)) return(tibble())
  s <- summary(fit)$coefficients
  terms <- grep("^anc", rownames(s), value = TRUE)

  map_dfr(terms, function(t) {
    tibble(outcome = label, population = "carriers only",
           ancestry = sub("^anc", "", t),
           HR_vs_eur = round(exp(s[t, "coef"]), 3),
           lo = round(exp(s[t, "coef"] - 1.96 * s[t, "se(coef)"]), 3),
           hi = round(exp(s[t, "coef"] + 1.96 * s[t, "se(coef)"]), 3),
           p = signif(s[t, "Pr(>|z|)"], 3))
  })
})

if (nrow(hr_carriers)) {
  report_table(hr_carriers, "DIAGNOSIS RATE AT A GIVEN AGE, CARRIERS ONLY")
}

report("done")
