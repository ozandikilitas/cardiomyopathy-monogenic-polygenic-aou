# 07_penetrance_sensitivity.R
# Purpose: Age-specific penetrance among carriers under alternative entry, event and censoring rules, and the number
#          of prevalent events that the incident-only design excludes.
# Reported in: Table S5c
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/07_penetrance_sensitivity.R
#
# Five estimators of age-specific penetrance among carriers:
#
#   A as_published        entry at enrolment; incident events only; censor at
#                         min(last EHR record, 90)          <- primary analysis
#   B entry_at_first_ehr  entry at first coded record, so disease diagnosed
#                         before AoU enrolment but during EHR observation counts
#                         as an event rather than an exclusion
#   C unconditional       entry at age 18; every case counted at its diagnosis
#                         age; no conditioning on disease-free status <- upper bound
#   D truncate_at_cdr     as published, but censor at the CDR data cutoff rather
#                         than each participant's last visit
#   E all_ehr_linked      as published, but without the >1-year EHR span
#                         restriction

.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(survival)
})

source("tools/aou_report.R")

BACKUP <- Sys.getenv("CMP_BACKUP_DIR", unset = "cohort_inputs")
AUX <- Sys.getenv("AOU_AUX_DIR", unset = "aou_aux")

cohort <- readRDS("cache/cohort.rds")

# Primary analysis set: QC-flagged samples excluded.
qc_flagged <- fread(file.path(AUX, "qc/flagged_samples.tsv"), select = "s")$s
cohort <- cohort |> filter(!person_id %in% qc_flagged)

# -----------------------------------------------------------------------------
# Scheme E needs the wider cohort: everyone with any coded record, i.e. without
# the (last_ehr_age - first_ehr_age) > 1 filter.
# -----------------------------------------------------------------------------
e <- new.env()
load(file.path(BACKUP, "phenotyping_intermediate_space.RData"), envir = e)

geno <- fread("cache/genotype_matrix.csv", sep = "\t",
              select = c("person_id", "genetic_ancestry", "carrier"))

cohort_all <- readRDS("cache/final_phen_df_full.rds") |>
  distinct(person_id, .keep_all = TRUE) |>
  inner_join(geno, by = "person_id") |>
  filter(!person_id %in% qc_flagged) |>
  mutate(across(starts_with("prev_"), ~ replace_na(.x, FALSE)))

report("cohort (>1y EHR span, QC-clean):", nrow(cohort),
       "| all EHR-linked, QC-clean:", nrow(cohort_all))

# The CDR data cutoff, approximated by the latest coded event anywhere in the
# release. Everyone is treated as under observation until this date under
# scheme D, which is exactly what "right-truncate at last available data
# update" means.
cdr_cutoff <- max(cohort_all$last_ehr_date, na.rm = TRUE)
report("CDR cutoff (latest coded event in release):", format(cdr_cutoff, "%Y-%m-%d"))

cohort     <- cohort     |> mutate(cdr_age = as.numeric(difftime(cdr_cutoff, date_of_birth, units = "days") / 365.25))
cohort_all <- cohort_all |> mutate(cdr_age = as.numeric(difftime(cdr_cutoff, date_of_birth, units = "days") / 365.25))

# -----------------------------------------------------------------------------
# One KM fit under a given entry / event / censoring rule.
# -----------------------------------------------------------------------------
km <- function(df, outcome, age_col, scheme, label, ages = c(50, 60, 70)) {
  d <- df |>
    filter(carrier == 1) |>
    mutate(event     = as.integer(.data[[outcome]]),
           event_age = .data[[age_col]])

  d <- switch(
    scheme,
    as_published = d |>
      mutate(entry = enroll_age,
             stop  = coalesce(event_age, FU_age)) |>
      filter(stop > entry),
    entry_at_first_ehr = d |>
      mutate(entry = first_ehr_age,
             stop  = coalesce(event_age, FU_age)) |>
      filter(stop > entry),
    unconditional = d |>
      mutate(entry = 18,
             stop  = coalesce(event_age, FU_age)) |>
      filter(stop > entry),
    truncate_at_cdr = d |>
      mutate(entry = enroll_age,
             stop  = coalesce(event_age, cdr_age)) |>
      filter(stop > entry),
    stop("unknown scheme")
  )

  d <- d |>
    mutate(event = if_else(stop > 90, 0L, coalesce(event, 0L)),
           stop  = pmin(stop, 90)) |>
    filter(!is.na(entry), !is.na(stop), stop > entry)

  fit <- survfit(Surv(entry, stop, event) ~ 1, data = d)
  s <- summary(fit, times = ages, extend = TRUE)

  tibble(outcome = label, scheme = scheme, age = s$time,
         n_at_risk = s$n.risk,
         cum_inc_pct = round(100 * (1 - s$surv), 1),
         lo = round(100 * (1 - s$upper), 1),
         hi = round(100 * (1 - s$lower), 1))
}

specs <- tribble(
  ~outcome,             ~age_col,   ~label,
  "has_hf",             "age_hf",   "ACHF",
  "has_nonischemic_hf", "age_hf",   "NIHF",
  "has_cmp",            "age_cmp",  "NICM"
)

schemes <- c("as_published", "entry_at_first_ehr", "unconditional", "truncate_at_cdr")

res <- pmap_dfr(specs, function(outcome, age_col, label) {
  map_dfr(schemes, ~ km(cohort, outcome, age_col, .x, label)) |>
    bind_rows(km(cohort_all, outcome, age_col, "as_published", label) |>
                mutate(scheme = "all_ehr_linked"))
})

agg_ok(res)
report_table(res |> filter(age == 50), "PENETRANCE AT AGE 50 BY SCHEME")
report_table(res |> filter(age == 70), "PENETRANCE AT AGE 70 BY SCHEME")

# -----------------------------------------------------------------------------
# Carriers with each event, split into prevalent at enrolment (excluded by the
# incident-only design) and incident after enrolment.
# -----------------------------------------------------------------------------
carriers <- cohort |> filter(carrier == 1)

discarded <- specs |>
  pmap_dfr(function(outcome, age_col, label) {
    d <- carriers |> mutate(event_age = .data[[age_col]])
    tibble(outcome = label,
           n_carriers = nrow(d),
           n_with_event = sum(!is.na(d$event_age)),
           n_prevalent_at_enrolment = sum(!is.na(d$event_age) & d$event_age <= d$enroll_age),
           n_incident_after_enrolment = sum(!is.na(d$event_age) & d$event_age > d$enroll_age)) |>
      mutate(pct_of_events_discarded = round(100 * n_prevalent_at_enrolment / n_with_event, 1))
  })

agg_ok(discarded)
report_table(discarded, "EVENTS EXCLUDED BY THE INCIDENT-ONLY DESIGN")

report("done")
