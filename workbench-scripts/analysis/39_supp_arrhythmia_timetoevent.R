# 39_supp_arrhythmia_timetoevent.R
# Purpose: Arrhythmia hazard ratios and cumulative probabilities by disease-gene class and subtype.
# Reported in: Supplementary Fig. S5; Source Data, Fig. S5
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/39_supp_arrhythmia_timetoevent.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(survival)
})

source("tools/aou_report.R")
source("tools/surv_helpers.R")

AGES <- c(30, 50, 70)
EPS  <- 1e-6

cohort <- load_primary_cohort()

SPLIT <- "cache/arrhythmia_split.rds"
if (!file.exists(SPLIT))
  stop("no ", SPLIT, " - run analysis/06_arrhythmia_split.R first")

split_df <- readRDS(SPLIT) |>
  select(person_id, has_tachy, has_brady, age_tachy, age_brady,
         has_vtach, has_svt, has_arrest, age_vtach, age_svt, age_arrest)

cohort <- cohort |> left_join(split_df, by = "person_id") |>
  mutate(across(c(has_tachy, has_brady, has_vtach, has_svt, has_arrest),
                ~ coalesce(.x, FALSE)))

report("primary (QC-applied) cohort:", nrow(cohort), "| carriers:", sum(cohort$carrier))

specs <- tribble(
  ~outcome,     ~age_col,     ~label,
  "has_arm",    "age_arm",    "Arrhythmia (any)",
  "has_tachy",  "age_tachy",  "Tachyarrhythmia",
  "has_brady",  "age_brady",  "Conduction disease",
  "has_vtach",  "age_vtach",  "Ventricular tachyarrhythmia",
  "has_svt",    "age_svt",    "Supraventricular tachyarrhythmia",
  "has_arrest", "age_arrest", "Cardiac arrest (sensitivity)"
)
stopifnot(all(c(specs$outcome, specs$age_col) %in% names(cohort)))

CLASSES <- c("Any CM" = "carrier", "DCM" = "DCM_carrier",
             "HCM" = "HCM_carrier", "ACM" = "ACM_carrier")
stopifnot(all(CLASSES %in% names(cohort)))

class_subset <- function(flag) cohort |> filter(.data[[flag]] == 1 | carrier == 0)

prep <- function(df, outcome, age_col, tag) {
  d <- build_surv(df, outcome, age_col) |> filter(!is.na(sex_at_birth))
  n0 <- nrow(d)
  d  <- d |> filter(stop - entry > EPS)
  if (nrow(d) < n0)
    report("  zero-length intervals dropped", tag, ":", suppress(n0 - nrow(d)))
  d
}

penetrance_at <- function(d, ages = AGES, tag = "") {
  if (nrow(d) == 0 || sum(d$status == 1) == 0)
    return(tibble(age = ages, penetrance_pct = NA_real_, lo = NA_real_, hi = NA_real_,
                  n_events_by_age = 0L, n_at_risk = 0L))
  sf <- survfit(Surv(entry, stop, status == 1) ~ 1, data = d)
  s  <- summary(sf, times = ages, extend = TRUE)
  out <- tibble(age = ages,
                penetrance_pct = (1 - s$surv) * 100,
                lo = (1 - s$upper) * 100,
                hi = (1 - s$lower) * 100,
                n_events_by_age = map_int(ages, ~ sum(d$status == 1 & d$stop <= .x)),
                n_at_risk = as.integer(s$n.risk))
  bad <- out$n_events_by_age < MIN_CELL | out$n_at_risk < MIN_CELL
  for (i in which(bad))
    report("  SUPPRESS penetrance", tag, "@age", out$age[i], ":",
           if (out$n_events_by_age[i] < MIN_CELL) "events" else "at-risk",
           "below", MIN_CELL)
  out |> mutate(across(c(penetrance_pct, lo, hi), ~ if_else(bad, NA_real_, .x)))
}

arm_hr <- pmap_dfr(specs, function(outcome, age_col, label) {
  map_dfr(names(CLASSES), function(cl) {
    flag <- CLASSES[[cl]]
    d <- prep(class_subset(flag), outcome, age_col, paste(cl, label))
    n_class <- sum(d[[flag]] == 1, na.rm = TRUE)
    n_cases <- sum(d$status == 1 & d[[flag]] == 1, na.rm = TRUE)

    if (n_cases < MIN_CELL) {
      report("  SUPPRESS HR", cl, "x", label, ": events among class carriers below", MIN_CELL)
      return(tibble(outcome = label, variant_class = cl,
                    HR = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_,
                    n_class_carriers = n_class, n_class_cases = n_cases))
    }
    fit <- coxph(as.formula(sprintf(
      "Surv(entry, stop, status == 1) ~ %s + sex_at_birth", flag)), data = d)
    s <- summary(fit)$coefficients
    tibble(outcome = label, variant_class = cl,
           HR = exp(s[flag, "coef"]),
           lo = exp(s[flag, "coef"] - 1.96 * s[flag, "se(coef)"]),
           hi = exp(s[flag, "coef"] + 1.96 * s[flag, "se(coef)"]),
           p  = s[flag, "Pr(>|z|)"],
           n_class_carriers = n_class, n_class_cases = n_cases)
  })
})

arm_pen <- pmap_dfr(specs, function(outcome, age_col, label) {
  map_dfr(names(CLASSES), function(cl) {
    flag <- CLASSES[[cl]]
    d <- prep(class_subset(flag), outcome, age_col, paste(cl, label, "pen"))
    bind_rows(
      penetrance_at(d |> filter(.data[[flag]] == 1),
                    tag = paste(cl, label, "carriers")) |> mutate(group = "carrier"),
      penetrance_at(d |> filter(carrier == 0),
                    tag = paste(cl, label, "non-carriers")) |> mutate(group = "non-carrier")
    ) |> mutate(outcome = label, variant_class = cl, .before = 1)
  })
})

arm_panel <- arm_hr |>
  select(outcome, variant_class, HR, lo, hi, p, n_class_carriers, n_class_cases) |>
  left_join(
    arm_pen |> filter(group == "carrier") |>
      select(outcome, variant_class, age, penetrance_pct, lo, hi) |>
      pivot_wider(names_from = age, values_from = c(penetrance_pct, lo, hi),
                  names_glue = "pen{age}_{.value}"),
    by = c("outcome", "variant_class"))

report_table(arm_hr,    "SUPP arrhythmia HR by variant class and subtype, cause-specific Cox")
report_table(arm_pen,   "SUPP arrhythmia penetrance by age 30 50 70 by class and subtype")
report_table(arm_panel, "SUPP arrhythmia panel table HR plus penetrance by age")

write_gated_csv(arm_panel,
  "outputs/39_supp_arrhythmia__hr_and_penetrance_by_class_and_subtype.csv")
write_gated_csv(arm_pen,
  "outputs/39_supp_arrhythmia__penetrance_by_age_long.csv")

report("39_supp_arrhythmia_timetoevent.R done.",
       "Tachy and brady OVERLAP and do not sum to Arrhythmia (any) - codes that are",
       "neither are excluded from both by design. Do not present them as a partition.")
