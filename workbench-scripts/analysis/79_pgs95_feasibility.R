# 79_pgs95_feasibility.R
# Purpose: release feasibility of Aalen-Johansen cumulative incidence for carriers above the 95th PGS
#          percentile (events by age and n at risk at 50/70, suppressed <20).
# Reported in: Methods
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/79_pgs95_feasibility.R
.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({ library(tidyverse); library(survival) })
source("tools/aou_report.R"); source("tools/surv_helpers.R")
cohort <- load_primary_cohort()
specs <- tribble(~label, ~outcome, ~age_col, ~pgs,
  "ACHF", "has_hf", "age_hf", "HF", "NIHF", "has_nonischemic_hf", "age_hf", "HF",
  "NICM", "has_cmp", "age_cmp", "HF", "HCM", "has_hcm", "age_hcm", "HCM", "DCM", "has_dcm", "age_dcm", "DCM")
res <- pmap_dfr(specs, function(label, outcome, age_col, pgs) {
  d <- build_surv(cohort, outcome, age_col) |>
    mutate(pct = .data[[paste0("percentile_MostSimilarPop_PGS_", pgs)]]) |>
    filter(carrier == 1, !is.na(pct), pct >= 95, stop - entry > 1e-6)
  map_dfr(c(50, 70), function(a) tibble(outcome = label, age = a,
    events_by_age = suppress(sum(d$status == 1 & d$stop <= a)),
    n_at_risk = suppress(sum(d$entry < a & d$stop >= a)),
    releasable = sum(d$status == 1 & d$stop <= a) >= MIN_CELL & sum(d$entry < a & d$stop >= a) >= MIN_CELL))
})
report_table(res, "Carriers with PGS >=95th: AJ release feasibility at ages 50 and 70")
