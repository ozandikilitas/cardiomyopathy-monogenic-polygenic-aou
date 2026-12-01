# 42_subtype_interaction_direction.R
# Purpose: Subtype carrier by matched-PGS interaction and its direction on the hazard scale.
# Reported in: Tables S9b and S10c
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/42_subtype_interaction_direction.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(tidyverse); library(data.table); library(survival); library(rms)
})

source("tools/aou_report.R")
source("tools/surv_helpers.R")

PGS_LO <- 50; PGS_HI <- 95; EPS <- 1e-6

cohort <- load_primary_cohort()
report("primary (QC-applied) cohort:", nrow(cohort), "| any-CM carriers:", sum(cohort$carrier))

specs <- tribble(
  ~class, ~outcome_label, ~outcome_col, ~age_col,  ~carrier_col,  ~pgs_col,
  "DCM",  "DCM",          "has_dcm",    "age_dcm", "DCM_carrier", "percentile_MostSimilarPop_PGS_DCM",
  "HCM",  "HCM",          "has_hcm",    "age_hcm", "HCM_carrier", "percentile_MostSimilarPop_PGS_HCM",
  "DCM",  "NICM",         "has_cmp",    "age_cmp", "DCM_carrier", "percentile_MostSimilarPop_PGS_DCM",
  "HCM",  "NICM",         "has_cmp",    "age_cmp", "HCM_carrier", "percentile_MostSimilarPop_PGS_HCM")

stopifnot(all(c(specs$outcome_col, specs$age_col, specs$carrier_col,
                specs$pgs_col) %in% names(cohort)))

STRATA <- c(overall = "Overall", eur = "European",
            amr = "Admixed American", afr = "African")

one <- function(stratum_key, stratum_label,
                class, outcome_label, outcome_col, age_col, carrier_col, pgs_col) {

  tag <- paste0(class, " carriers x PGS_", class, " on ", outcome_label,
                " / ", stratum_label)

  d <- cohort |>
    filter(.data[[carrier_col]] == 1 | carrier == 0) |>
    rename(pgs_pct = all_of(pgs_col)) |>
    filter(!is.na(pgs_pct))

  if (stratum_key != "overall") d <- d |> filter(genetic_ancestry == stratum_key)

  d <- build_surv(d, outcome_col, age_col) |>
    filter(!is.na(sex_at_birth), stop - entry > EPS) |>
    mutate(cls = as.integer(.data[[carrier_col]] > 0))

  n_carrier_events <- sum(d$status == 1 & d$cls == 1)
  if (n_carrier_events < MIN_CELL) {
    report("  SUPPRESS", tag, ": carrier events below", MIN_CELL)
    return(NULL)
  }

  kn   <- attr(rcspline.eval(d$pgs_pct, nk = 3, inclx = TRUE), "knots")
  Ball <- rcspline.eval(c(d$pgs_pct, PGS_LO, PGS_HI), knots = kn, inclx = TRUE)
  nb   <- ncol(Ball); n <- nrow(d)
  Bc   <- Ball[n + 1:2, , drop = FALSE]
  bn   <- paste0("s", seq_len(nb))
  for (j in seq_len(nb)) d[[bn[j]]] <- Ball[seq_len(n), j]
  rhs <- paste(bn, collapse = " + ")

  add <- try(coxph(as.formula(sprintf(
    "Surv(entry, stop, status == 1) ~ cls + %s + sex_at_birth", rhs)), data = d),
    silent = TRUE)
  int <- try(coxph(as.formula(sprintf(
    "Surv(entry, stop, status == 1) ~ cls * (%s) + sex_at_birth", rhs)), data = d),
    silent = TRUE)
  if (inherits(add, "try-error") || inherits(int, "try-error")) {
    report("  MODEL FAILED", tag); return(NULL)
  }
  p_int <- anova(add, int)[2, "Pr(>|Chi|)"]

  bet <- coef(int); V <- vcov(int); nm <- names(bet)

  dv <- function(cv, j) {
    v <- setNames(rep(0, length(bet)), nm)
    v["cls"] <- cv
    for (k in seq_len(nb)) {
      v[bn[k]] <- as.numeric(Bc[j, k] - Bc[1, k])
      it <- paste0("cls:", bn[k])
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

  tibble(class = class,
         outcome = outcome_label,
         pgs = paste0("PGS_", class),
         ancestry = stratum_label,
         HR_carrier_only = exp(e_carr[1]),
         HR_pgs_only     = exp(e_pgs[1]),
         HR_both         = exp(e_both[1]),
         HR_both_if_multiplicative = exp(e_carr[1] + e_pgs[1]),
         departure_ratio = exp(e_d[1]),
         departure_lo    = exp(e_d[1] - 1.96 * e_d[2]),
         departure_hi    = exp(e_d[1] + 1.96 * e_d[2]),
         direction = if_else(e_d[1] > 0, "super-additive", "sub-additive"),
         p_interaction = p_int,
         n_carrier_events = n_carrier_events)
}

res <- pmap_dfr(specs, function(class, outcome_label, outcome_col, age_col,
                                carrier_col, pgs_col) {
  map_dfr(names(STRATA), function(k)
    one(k, STRATA[[k]], class, outcome_label, outcome_col, age_col,
        carrier_col, pgs_col))
})

ALPHA <- 0.05
res <- res |>
  mutate(departure_ci_excludes_1 = departure_lo > 1 | departure_hi < 1,
         interaction_supported = p_interaction < ALPHA & departure_ci_excludes_1)

report_table(res, "subtype carrier x matched PGS interaction direction, hazard scale")
write_gated_csv(res, "outputs/42_subtype__interaction_direction_and_departure.csv")

report("READ THIS: rows with outcome == class (DCM/HCM) are the matched-subtype",
       "analysis; rows with outcome == NICM are the same carrier flag and score",
       "against the pooled NICM outcome, for comparability with 40. Departure",
       "ratio > 1 = super-additive, < 1 = sub-additive; where its 95% CI spans 1",
       "the direction is NOT established, whatever p_interaction says - p is the",
       "omnibus 2-df test over the whole spline, the departure is the specific",
       "95th-vs-50th contrast.")
report("Reference arm excludes off-class carriers (the class_subset rule of",
       "39_supp_arrhythmia_timetoevent.R); off-class carriers are not in the reference.")
report("RULE: interaction_supported requires the omnibus",
       "p_interaction AND the departure CI to agree. Rows where it is FALSE must",
       "not be written up as showing sub- or super-additivity, however suggestive",
       "the departure ratio looks. Qualifying rows:",
       if (any(res$interaction_supported))
         paste(res$class[res$interaction_supported],
               res$outcome[res$interaction_supported],
               res$ancestry[res$interaction_supported], collapse = "; ")
       else "NONE")
report("done")
