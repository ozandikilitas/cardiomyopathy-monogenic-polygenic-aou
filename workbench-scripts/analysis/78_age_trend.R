# 78_age_trend.R
# Purpose: per-decade carrier x age and PGS x age trend in the hazard ratio, on attained age.
# Reported in: Table S12; text
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/78_age_trend.R
# agec is fixed per 1-year attained-age grid cell (cell midpoint), so it is a function of attained age
# only (within 0.5 y of exact age). The 5-year-piece fit with agec at each person's own episode midpoint
# (as in 60_interaction_ancestry_censoring.R; that agec depends on exit time) is shown for comparison.
# Aggregate HRs only.
.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({ library(tidyverse); library(survival) })
source("tools/aou_report.R"); source("tools/surv_helpers.R")
cohort <- load_primary_cohort()
specs <- tribble(~label, ~outcome, ~age_col, ~pgs,
  "ACHF", "has_hf",             "age_hf",  "HF",
  "NIHF", "has_nonischemic_hf", "age_hf",  "HF",
  "NICM", "has_cmp",            "age_cmp", "HF",
  "HCM",  "has_hcm",            "age_hcm", "HCM",
  "DCM",  "has_dcm",            "age_dcm", "DCM")
prep <- function(df, outcome, age_col, pgs = "HF") {
  build_surv(df, outcome, age_col) |>
    mutate(Z_PGS = .data[[paste0("Z_MostSimilarPop_PGS_", pgs)]],
           ev = as.integer(status == 1)) |>
    filter(!is.na(sex_at_birth), !is.na(Z_PGS), stop - entry > 1e-6)
}
ci <- function(fit, term) {
  b <- coef(fit)[term]; se <- sqrt(diag(vcov(fit)))[term]
  tibble(term = term, HR = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se),
         p = 2 * pnorm(-abs(b / se)))
}
r3 <- function(x) signif(x, 3)
fit_trend <- function(s, version) {
  map_dfr(c("carrier-only", "joint (+PGS x age)"), function(m) {
    rhs <- if (m == "carrier-only") "carrier + carrier:agec + sex_at_birth"
           else "carrier + carrier:agec + Z_PGS + Z_PGS:agec + sex_at_birth"
    f <- coxph(as.formula(paste("Surv(t0, t1, ev) ~", rhs)), data = s)
    pt <- if (m == "carrier-only") NULL else
      bind_rows(ci(f, "Z_PGS"), ci(f, grep("^(Z_PGS:agec|agec:Z_PGS)$", names(coef(f)), value = TRUE)))
    bind_rows(ci(f, "carrier"), ci(f, grep("^(carrier:agec|agec:carrier)$", names(coef(f)), value = TRUE)), pt) |>
      mutate(effect = if_else(str_detect(term, "Z_PGS"), "PGS per SD", "carrier"),
             quantity = if_else(str_detect(term, "agec"), "HR ratio per decade", "HR at age 50"),
             model = m, version = version) |> select(-term)
  })
}
res <- pmap_dfr(specs, function(label, outcome, age_col, pgs) {
  d <- prep(cohort, outcome, age_col, pgs) |> mutate(t0 = entry, t1 = stop)
  ne <- sum(d$ev[d$carrier == 1])
  if (ne < MIN_CELL) return(tibble(outcome = label))
  s5 <- survSplit(Surv(t0, t1, ev) ~ carrier + Z_PGS + sex_at_birth, data = d,
                  cut = seq(25, 85, 5), start = "t0", end = "t1") |>
    mutate(agec = ((t0 + t1) / 2 - 50) / 10)
  a <- fit_trend(s5, "published: 5-y pieces, individual midpoint"); rm(s5); gc()
  s1 <- survSplit(Surv(t0, t1, ev) ~ carrier + Z_PGS + sex_at_birth, data = d,
                  cut = 1:89, start = "t0", end = "t1") |>
    mutate(agec = ((floor(t0) + 0.5) - 50) / 10)
  b <- fit_trend(s1, "refit: 1-y attained-age cells, fixed cell midpoint"); rm(s1); gc()
  report(label, "done")
  bind_rows(a, b) |> mutate(outcome = label, .before = 1)
}) |> mutate(across(c(HR, lo, hi), r3), p = signif(p, 2))
report_table(res, "per-decade carrier x age trend: published vs attained-age refit")
