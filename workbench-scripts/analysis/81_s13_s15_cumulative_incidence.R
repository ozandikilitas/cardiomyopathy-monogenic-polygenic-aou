# 81_s13_s15_cumulative_incidence.R
# Purpose: Aalen-Johansen cumulative incidence by carrier x PGS group, each group estimated from the
#          first age at which its delayed-entry risk set reaches 20 (age_n20), and the absolute-risk
#          interaction contrast.
# Reported in: Tables S13, S15
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/81_s13_s15_cumulative_incidence.R
# Outputs:
#  (1) S13 cells with 95% CIs for every outcome x group (ages 40-80);
#  (2) absolute-risk differences and interaction contrast at 50/70 under the same rule (same estimator
#      and variance as 60_interaction_ancestry_censoring.R: disjoint groups, variance = sum of AJ
#      variances), next to the script-60 estimates.
# Aggregate only; cells gated at >= 20 events and >= 20 at risk.
.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({ library(tidyverse); library(survival) })
source("tools/aou_report.R"); source("tools/surv_helpers.R")
st <- function(...) invisible(NULL)   # progress log (no-op)
st("start")
cohort <- load_primary_cohort()
AGES <- c(40, 50, 60, 70, 80)
specs <- tribble(~label, ~outcome, ~age_col, ~pgs,
  "ACHF", "has_hf", "age_hf", "HF", "NIHF", "has_nonischemic_hf", "age_hf", "HF",
  "NICM", "has_cmp", "age_cmp", "HF", "HCM", "has_hcm", "age_hcm", "HCM",
  "DCM", "has_dcm", "age_dcm", "DCM")
prep <- function(df, outcome, age_col, pgs) {           # = 60_interaction_ancestry_censoring.R prep()
  build_surv(df, outcome, age_col) |>
    mutate(pct_PGS = .data[[paste0("percentile_MostSimilarPop_PGS_", pgs)]],
           Z_PGS = .data[[paste0("Z_MostSimilarPop_PGS_", pgs)]]) |>
    filter(!is.na(sex_at_birth), !is.na(Z_PGS), stop - entry > 1e-6)
}
pgs_grp <- function(p) cut(p, c(-Inf, 20, 80, Inf), labels = c("PGS<20th", "PGS20-80th", "PGS>80th"), right = FALSE)

# AJ for one group from its first age with >= 20 at risk; returns cif/se/lo/hi at `ages` plus gating counts
aj_n20 <- function(d, ages) {
  d <- d |> mutate(row_id = row_number())
  f0 <- survfit(Surv(entry, stop, factor(status, 0:2)) ~ 1, data = d, id = row_id)
  a20 <- suppressWarnings(min(f0$time[f0$n.risk[, 1] >= MIN_CELL]))
  r <- d |> filter(stop > a20) |> mutate(entry = pmax(entry, a20), row_id = row_number())
  f <- survfit(Surv(entry, stop, factor(status, 0:2)) ~ 1, data = r, id = row_id)
  sm <- summary(f, times = ages, extend = TRUE); s <- which(f$states == "1")
  tibble(age = ages, cif = sm$pstate[, s], se = sm$std.err[, s], lo = sm$lower[, s], hi = sm$upper[, s],
         n_risk = sm$n.risk[, 1],
         n_events = vapply(ages, function(a) sum(r$status == 1 & r$stop <= a), integer(1)))
}

# (1) S13 cells with CIs
s13 <- pmap_dfr(specs, function(label, outcome, age_col, pgs) {
  d <- prep(cohort, outcome, age_col, pgs) |> filter(!is.na(pct_PGS)) |>
    mutate(grp = paste(if_else(carrier == 1, "carrier", "non-carrier"), pgs_grp(pct_PGS)))
  out <- map_dfr(sort(unique(d$grp)), function(g) aj_n20(d[d$grp == g, ], AGES) |> mutate(grp = g, .before = 1))
  st(label, " S13 done")
  out |> mutate(bad = n_events < MIN_CELL | n_risk < MIN_CELL,
                across(c(cif, lo, hi), ~ if_else(bad, NA_real_, round(100 * .x, 2))),
                n_events = suppress(n_events), n_risk = suppress(n_risk), outcome = label, .before = 1) |>
    select(-bad, -se)
})
report_table(s13, "S13 AJ cumulative incidence with 95% CI, each group from first age with 20 at risk")

# (2) S15 interaction contrast, ref = non-carrier PGS20-80th
W <- list(RD_carrier = c(c1p0 = 1, c0p0 = -1), RD_pgs = c(c0p1 = 1, c0p0 = -1),
          RD_both = c(c1p1 = 1, c0p0 = -1), IC = c(c1p1 = 1, c1p0 = -1, c0p1 = -1, c0p0 = 1))
ic <- map_dfr(c("NICM", "ACHF", "NIHF"), function(lab) {
  sp <- specs |> filter(label == lab)
  d0 <- prep(cohort, sp$outcome, sp$age_col, sp$pgs) |> filter(!is.na(pct_PGS)) |>
    mutate(g = pgs_grp(pct_PGS)) |> filter(g != "PGS<20th") |>
    mutate(grp = paste0("c", carrier, if_else(g == "PGS>80th", "p1", "p0")))
  a <- map_dfr(sort(unique(d0$grp)), function(g) aj_n20(d0[d0$grp == g, ], c(50, 70)) |> mutate(grp = g, .before = 1))
  st(lab, " IC done")
  map_dfr(c(50, 70), function(ag) {
    x <- a |> filter(age == ag)
    map_dfr(names(W), function(k) {
      w <- W[[k]]; xi <- x[match(names(w), x$grp), ]
      ok <- all(xi$n_events >= MIN_CELL & xi$n_risk >= MIN_CELL)
      e <- sum(w * xi$cif); se <- sqrt(sum(xi$se^2))
      tibble(outcome = lab, age = ag, contrast = k,
             est = if (ok) round(100 * e, 2) else NA_real_,
             lo = if (ok) round(100 * (e - 1.96 * se), 2) else NA_real_,
             hi = if (ok) round(100 * (e + 1.96 * se), 2) else NA_real_)
    })
  })
})
pub <- read_csv("outputs/60_interaction_ancestry_censoring__absolute_risk_differences_and_interaction_contrast_percentag.csv",
                comment = "#", show_col_types = FALSE) |> rename(est_pub = est, lo_pub = lo, hi_pub = hi)
report_table(ic |> left_join(pub, by = c("outcome", "age", "contrast")),
             "S15 interaction contrast with the S13 risk-set rule vs script 60")
st("COMPLETE")
