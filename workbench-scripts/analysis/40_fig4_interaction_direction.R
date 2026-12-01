# 40_fig4_interaction_direction.R
# Purpose: Direction of the carrier by PGS interaction (departure ratio) for the Fig. 4 strata.
# Reported in: Fig. 4 interaction direction (main text)
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/40_fig4_interaction_direction.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(tidyverse); library(data.table); library(survival); library(rms)
})

source("tools/aou_report.R")
source("tools/surv_helpers.R")

PGS_LO <- 50; PGS_HI <- 95; EPS <- 1e-6

cohort_pgs <- load_primary_cohort() |>
  rename(pgs_pct = percentile_MostSimilarPop_PGS_HF) |>
  filter(!is.na(pgs_pct))

specs <- tribble(
  ~outcome,             ~age_col,  ~label,
  "has_hf",             "age_hf",  "ACHF",
  "has_nonischemic_hf", "age_hf",  "NIHF",
  "has_cmp",            "age_cmp", "NICM")

STRATA <- c(overall = "Overall", eur = "European",
            amr = "Admixed American", afr = "African")

one <- function(stratum_key, stratum_label, outcome, age_col, label) {
  d <- cohort_pgs
  if (stratum_key != "overall") d <- d |> filter(genetic_ancestry == stratum_key)
  d <- build_surv(d, outcome, age_col) |>
    filter(!is.na(sex_at_birth), stop - entry > EPS)

  n_cases_carrier <- sum(d$status == 1 & d$carrier == 1)
  if (n_cases_carrier < MIN_CELL) {
    report("  SUPPRESS", stratum_label, "/", label, ": carrier events below", MIN_CELL)
    return(NULL)
  }

  kn   <- attr(rcspline.eval(d$pgs_pct, nk = 3, inclx = TRUE), "knots")
  Ball <- rcspline.eval(c(d$pgs_pct, PGS_LO, PGS_HI), knots = kn, inclx = TRUE)
  nb   <- ncol(Ball); n <- nrow(d)
  Bc   <- Ball[n + 1:2, , drop = FALSE]
  bn   <- paste0("s", seq_len(nb))
  for (j in seq_len(nb)) d[[bn[j]]] <- Ball[seq_len(n), j]
  rhs <- paste(bn, collapse = " + ")

  add <- coxph(as.formula(sprintf(
    "Surv(entry, stop, status == 1) ~ carrier + %s + sex_at_birth", rhs)), data = d)
  int <- try(coxph(as.formula(sprintf(
    "Surv(entry, stop, status == 1) ~ carrier * (%s) + sex_at_birth", rhs)),
    data = d), silent = TRUE)
  if (inherits(int, "try-error")) {
    report("  INTERACTION MODEL FAILED", stratum_label, "/", label); return(NULL)
  }
  p_int <- anova(add, int)[2, "Pr(>|Chi|)"]

  bet <- coef(int); V <- vcov(int); nm <- names(bet)

  dv <- function(cv, j) {
    v <- setNames(rep(0, length(bet)), nm)
    v["carrier"] <- cv
    for (k in seq_len(nb)) {
      v[bn[k]] <- as.numeric(Bc[j, k] - Bc[1, k])
      it <- paste0("carrier:", bn[k])
      if (it %in% nm) v[it] <- cv * as.numeric(Bc[j, k])
    }
    v
  }
  est <- function(v) {
    e <- sum(v * bet); s <- sqrt(as.numeric(t(v) %*% V %*% v)); c(e, s)
  }

  e_carr <- est(dv(1, 1))
  e_pgs  <- est(dv(0, 2))
  e_both <- est(dv(1, 2))

  vd  <- dv(1, 2) - dv(1, 1) - dv(0, 2)
  e_d <- est(vd)

  tibble(outcome = label, ancestry = stratum_label,
         HR_carrier_only = exp(e_carr[1]),
         HR_pgs_only     = exp(e_pgs[1]),
         HR_both         = exp(e_both[1]),
         HR_both_if_multiplicative = exp(e_carr[1] + e_pgs[1]),
         departure_ratio = exp(e_d[1]),
         departure_lo    = exp(e_d[1] - 1.96 * e_d[2]),
         departure_hi    = exp(e_d[1] + 1.96 * e_d[2]),
         direction = if_else(e_d[1] > 0, "super-additive", "sub-additive"),
         p_interaction = p_int,
         n_carrier_events = n_cases_carrier)
}

res <- pmap_dfr(specs, function(outcome, age_col, label) {
  map_dfr(names(STRATA), function(k) one(k, STRATA[[k]], outcome, age_col, label))
})

report_table(res, "FIG4 carrier x PGS interaction direction, hazard scale")
write_gated_csv(res, "outputs/40_fig4__interaction_direction_and_departure.csv")

report("READ THIS: departure_ratio > 1 = super-additive, < 1 = sub-additive.",
       "Where its 95% CI spans 1 the direction is NOT established, whatever the",
       "interaction p says - the p is an omnibus 2-df test over the whole spline,",
       "the departure is the specific 95th-vs-50th contrast the figure shows.")
report("done")
