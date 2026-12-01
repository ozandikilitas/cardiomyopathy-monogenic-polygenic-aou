# 20_fig3_binned_incidence.R
# Purpose: Binned cumulative-incidence coordinates by age, ancestry and outcome.
# Reported in: Source Data, Fig. 3
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/20_fig3_binned_incidence.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(survival)
})

source("tools/aou_report.R")

AUX <- Sys.getenv("AOU_AUX_DIR", unset = "aou_aux")

cohort <- readRDS("cache/cohort.rds")

qc_flagged <- fread(file.path(AUX, "qc/flagged_samples.tsv"), select = "s")$s
cohort <- cohort |> filter(!person_id %in% qc_flagged)

cdr_cutoff <- max(cohort$last_ehr_date, na.rm = TRUE)
report("CDR cutoff derived from the analytic cohort:", format(cdr_cutoff, "%Y-%m-%d"))
if (format(cdr_cutoff, "%Y-%m-%d") != "2023-10-01") {
  stop("CDR cutoff does not match the 2023-10-01 that 07_penetrance_sensitivity.R used; ",
       "rebuild it from the all-EHR-linked frame instead of the analytic cohort")
}
report("CDR cutoff matches 07_penetrance_sensitivity.R: PASS")

cohort <- cohort |>
  mutate(cdr_age = as.numeric(difftime(cdr_cutoff, date_of_birth, units = "days") / 365.25))

build_scheme <- function(df, outcome, age_col, scheme) {
  d <- df |>
    filter(carrier == 1) |>
    mutate(event     = as.integer(.data[[outcome]]),
           event_age = .data[[age_col]])

  d <- switch(
    scheme,
    as_published = d |>
      mutate(entry = enroll_age,     stop = coalesce(event_age, FU_age)),
    entry_at_first_ehr = d |>
      mutate(entry = first_ehr_age,  stop = coalesce(event_age, FU_age)),
    truncate_at_cdr = d |>
      mutate(entry = enroll_age,     stop = coalesce(event_age, cdr_age)),
    stop("unknown scheme")
  )

  d |>
    filter(stop > entry) |>
    mutate(event = if_else(stop > 90, 0L, coalesce(event, 0L)),
           stop  = pmin(stop, 90)) |>
    filter(!is.na(entry), !is.na(stop), stop > entry)
}

AGE_GRID <- seq(35, 90, by = 5)

grid_ci <- function(d, outcome_label, scheme, stratum) {
  if (nrow(d) == 0 || sum(d$event) == 0) return(tibble())

  fit <- survfit(Surv(entry, stop, event) ~ 1, data = d)
  s <- summary(fit, times = AGE_GRID, extend = TRUE)

  tibble(
    outcome      = outcome_label,
    scheme       = scheme,
    stratum      = stratum,
    age          = s$time,
    n_at_risk    = s$n.risk,
    n_events_cum = cumsum(s$n.event),
    ci_raw       = 100 * (1 - s$surv),
    cum_inc_pct  = round(100 * (1 - s$surv), 2),
    lo           = round(100 * (1 - s$upper), 2),
    hi           = round(100 * (1 - s$lower), 2)
  )
}

SPECS <- tribble(
  ~outcome,             ~age_col,   ~label,
  "has_hf",             "age_hf",   "ACHF",
  "has_nonischemic_hf", "age_hf",   "NIHF",
  "has_cmp",            "age_cmp",  "NICM"
)

SCHEMES <- c("as_published", "entry_at_first_ehr", "truncate_at_cdr")
ANC     <- c("eur", "afr", "amr")

all_bins <- pmap_dfr(SPECS, function(outcome, age_col, label) {
  map_dfr(SCHEMES, function(sc) {
    d <- build_scheme(cohort, outcome, age_col, sc)
    bind_rows(
      grid_ci(d, label, sc, "overall"),
      map_dfr(ANC, function(a) grid_ci(d |> filter(genetic_ancestry == a), label, sc, a))
    )
  })
})

REFERENCE <- tribble(
  ~outcome, ~scheme,              ~age, ~expected,
  "ACHF",   "as_published",         50,      24.6,
  "ACHF",   "entry_at_first_ehr",   50,      27.1,
  "ACHF",   "truncate_at_cdr",      50,      19.3,
  "ACHF",   "as_published",         70,      56.8,
  "ACHF",   "truncate_at_cdr",      70,      48.0,
  "NICM",   "as_published",         50,      30.7,
  "NICM",   "truncate_at_cdr",      50,      23.7,
  "NICM",   "as_published",         70,      52.8,
  "NICM",   "truncate_at_cdr",      70,      43.5,
  "NIHF",   "as_published",         50,      17.5,
  "NIHF",   "truncate_at_cdr",      50,      13.3
)

verify <- REFERENCE |>
  left_join(all_bins |> filter(stratum == "overall") |>
              select(outcome, scheme, age, ci_raw, cum_inc_pct),
            by = c("outcome", "scheme", "age")) |>
  mutate(published_precision = round(ci_raw, 1),
         abs_diff = abs(published_precision - expected),
         agrees   = !is.na(abs_diff) & abs_diff < 1e-8) |>
  select(outcome, scheme, age, expected, published_precision, cum_inc_pct,
         abs_diff, agrees)

if (all(verify$agrees)) {
  report("VERIFY vs reference values: all", nrow(verify),
         "reference points reproduce EXACTLY at the published 1-dp precision: PASS")
} else {
  report("VERIFY vs reference values: FAIL -",
         sum(!verify$agrees), "of", nrow(verify), "reference points disagree;",
         "max abs diff", round(max(verify$abs_diff, na.rm = TRUE), 2), "pp.",
         "The binned grid does not reproduce the published curve - do not use.")
}
report_table(verify, "FIG3 verification of binned grid against reference values")
report("grid vs reference values (from an earlier cohort build; agreement not expected) agrees:", all(verify$agrees))

releasable <- all_bins |>
  filter(n_at_risk >= MIN_CELL, n_events_cum >= MIN_CELL)

coverage <- all_bins |>
  group_by(scheme, stratum) |>
  summarise(n_bins_computed = n(), .groups = "drop") |>
  left_join(releasable |> group_by(scheme, stratum) |>
              summarise(n_bins_releasable = n(),
                        age_min_releasable = min(age),
                        age_max_releasable = max(age), .groups = "drop"),
            by = c("scheme", "stratum")) |>
  mutate(n_bins_releasable = replace_na(n_bins_releasable, 0L))

report("bin survival after the two MIN_CELL gates, by scheme and stratum:")
for (i in seq_len(nrow(coverage))) {
  report("  ", coverage$scheme[i], "/", coverage$stratum[i], ":",
         coverage$n_bins_releasable[i], "of", coverage$n_bins_computed[i],
         "bins releasable",
         if (coverage$n_bins_releasable[i] > 0)
           paste0("(ages ", coverage$age_min_releasable[i], "-",
                  coverage$age_max_releasable[i], ")") else "")
}
report_table(coverage, "FIG3 releasable bin coverage by scheme and stratum")

anc_ok <- coverage |> filter(stratum %in% ANC, n_bins_releasable > 0) |>
  count(scheme, name = "n_strata")
report("schemes supporting an ancestry-stratified panel:",
       if (nrow(anc_ok)) paste(sprintf("%s (%d of 3 groups)", anc_ok$scheme, anc_ok$n_strata),
                               collapse = "  ") else "NONE")

fig3 <- releasable |>
  select(-ci_raw) |>
  arrange(outcome, scheme, stratum, age)

agg_ok(fig3)
report("releasable coordinates:", nrow(fig3), "rows across",
       length(unique(fig3$outcome)), "outcomes x", length(unique(fig3$scheme)),
       "schemes; age grid", min(AGE_GRID), "-", max(AGE_GRID), "by 5")
report_table(fig3, "FIG3 binned cumulative incidence coordinates")

report("done")
