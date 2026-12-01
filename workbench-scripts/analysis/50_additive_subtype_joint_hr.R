# 50_additive_subtype_joint_hr.R
# Purpose: Additive-model subtype joint hazard ratios with 95% CIs (DCM and HCM carriers with matched subtype PGS).
# Reported in: Table S9b
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/50_additive_subtype_joint_hr.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(survival)
  library(rms)
})

source("tools/aou_report.R")
source("tools/surv_helpers.R")

PGS_LO <- 50
PGS_HI <- 95
EPS    <- 1e-6
ALPHA  <- 0.05

STRATA <- c(overall = "Overall", eur = "European",
            amr = "Admixed American", afr = "African")

cohort0 <- load_primary_cohort()
report("primary (QC-applied) cohort:", nrow(cohort0),
       "| any-CM carriers:", sum(cohort0$carrier))

twin <- function(df, label, clean_path, echo = TRUE) {
  if (echo) report_table(df, label)
  else { p <- save_table(df, label); report("  [saved]", p, "(", nrow(df), "rows, not echoed)") }
  write_gated_csv(df, clean_path)
  report("  [clean]", clean_path)
  invisible(df)
}
anchors <- list()
add_anchor <- function(item, quantity, got, expected, tol) {
  anchors[[length(anchors) + 1]] <<- tibble(
    item = item, quantity = quantity,
    got = signif(got, 6), expected = signif(expected, 6), tol = tol,
    agrees = !is.na(got) & !is.na(expected) & abs(got - expected) < tol)
  invisible(NULL)
}

joint_fit <- function(cohort, stratum_key, stratum_label,
                      class_label, outcome_label, pgs_label,
                      carrier_col, pgs_col, outcome_col, age_col) {

  tag <- paste0(class_label, " carriers x ", pgs_label, " on ", outcome_label,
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
    report("  SUPPRESS", tag, ": carrier events below", MIN_CELL); return(NULL)
  }

  kn   <- attr(rcspline.eval(d$pgs_pct, nk = 3, inclx = TRUE), "knots")
  Ball <- rcspline.eval(c(d$pgs_pct, PGS_LO, PGS_HI), knots = kn, inclx = TRUE)
  nb   <- ncol(Ball); n <- nrow(d)
  Bc   <- Ball[n + 1:2, , drop = FALSE]
  bn   <- paste0("s", seq_len(nb))
  for (j in seq_len(nb)) d[[bn[j]]] <- Ball[seq_len(n), j]
  rhs <- paste(bn, collapse = " + ")

  add <- try(coxph(as.formula(sprintf(
    "Surv(entry, stop, status == 1) ~ cls + %s + sex_at_birth", rhs)), data = d), silent = TRUE)
  int <- try(coxph(as.formula(sprintf(
    "Surv(entry, stop, status == 1) ~ cls * (%s) + sex_at_birth", rhs)), data = d), silent = TRUE)
  if (inherits(add, "try-error") || inherits(int, "try-error")) {
    report("  MODEL FAILED", tag); return(NULL)
  }
  p_int <- anova(add, int)[2, "Pr(>|Chi|)"]

  bet <- coef(int); V <- vcov(int); nm <- names(bet)
  dv <- function(cv, j) {
    v <- setNames(rep(0, length(bet)), nm); v["cls"] <- cv
    for (k in seq_len(nb)) {
      v[bn[k]] <- as.numeric(Bc[j, k] - Bc[1, k])
      it <- paste0("cls:", bn[k]); if (it %in% nm) v[it] <- cv * as.numeric(Bc[j, k])
    }
    v
  }
  est <- function(v) c(sum(v * bet), sqrt(as.numeric(t(v) %*% V %*% v)))
  e_carr <- est(dv(1, 1)); e_pgs <- est(dv(0, 2)); e_both <- est(dv(1, 2))
  vd <- dv(1, 2) - dv(1, 1) - dv(0, 2); e_d <- est(vd)

  ba <- coef(add); Va <- vcov(add); nma <- names(ba)
  dva <- function(cv, use_pgs) {
    v <- setNames(rep(0, length(ba)), nma); v["cls"] <- cv
    if (use_pgs) for (k in seq_len(nb)) v[bn[k]] <- as.numeric(Bc[2, k] - Bc[1, k])
    v
  }
  esta <- function(v) c(sum(v * ba), sqrt(as.numeric(t(v) %*% Va %*% v)))
  a_carr <- esta(dva(1, FALSE))
  a_pgs  <- esta(dva(0, TRUE))
  a_both <- esta(dva(1, TRUE))
  ci <- function(e) c(exp(e[1] - 1.96 * e[2]), exp(e[1] + 1.96 * e[2]))
  ca_carr <- ci(a_carr); ca_pgs <- ci(a_pgs); ca_both <- ci(a_both)

  tibble(class = class_label, outcome = outcome_label, pgs = pgs_label,
         ancestry = stratum_label,
         HR_carrier_only_additive = exp(a_carr[1]),
         HR_carrier_only_additive_lo = ca_carr[1], HR_carrier_only_additive_hi = ca_carr[2],
         HR_pgs_only_additive = exp(a_pgs[1]),
         HR_pgs_only_additive_lo = ca_pgs[1], HR_pgs_only_additive_hi = ca_pgs[2],
         HR_both_additive = exp(a_both[1]),
         HR_both_additive_lo = ca_both[1], HR_both_additive_hi = ca_both[2],
         HR_carrier_only_interaction = exp(e_carr[1]),
         HR_pgs_only_interaction     = exp(e_pgs[1]),
         HR_both_interaction         = exp(e_both[1]),
         HR_both_if_multiplicative   = exp(e_carr[1] + e_pgs[1]),
         departure_ratio = exp(e_d[1]),
         departure_lo = exp(e_d[1] - 1.96 * e_d[2]),
         departure_hi = exp(e_d[1] + 1.96 * e_d[2]),
         p_interaction = p_int,
         n_carrier_events = n_carrier_events)
}

specs <- tribble(
  ~class, ~outcome_label, ~outcome_col, ~age_col,  ~carrier_col,  ~pgs_col,
  "DCM",  "DCM",          "has_dcm",    "age_dcm", "DCM_carrier", "percentile_MostSimilarPop_PGS_DCM",
  "HCM",  "HCM",          "has_hcm",    "age_hcm", "HCM_carrier", "percentile_MostSimilarPop_PGS_HCM")
stopifnot(all(c(specs$outcome_col, specs$age_col, specs$carrier_col, specs$pgs_col) %in% names(cohort0)))

res_full <- pmap_dfr(specs, function(class, outcome_label, outcome_col, age_col, carrier_col, pgs_col) {
  map_dfr(names(STRATA), function(k)
    joint_fit(cohort0, k, STRATA[[k]],
              class_label = class, outcome_label = outcome_label,
              pgs_label = paste0("PGS_", class),
              carrier_col = carrier_col, pgs_col = pgs_col,
              outcome_col = outcome_col, age_col = age_col))
})
stopifnot(nrow(res_full) > 0)

deliverable <- res_full |>
  select(class, outcome, pgs, ancestry,
         HR_carrier_only_additive, HR_carrier_only_additive_lo, HR_carrier_only_additive_hi,
         HR_pgs_only_additive, HR_pgs_only_additive_lo, HR_pgs_only_additive_hi,
         HR_both_additive, HR_both_additive_lo, HR_both_additive_hi,
         HR_both_interaction, HR_both_if_multiplicative, departure_ratio, p_interaction)

twin(deliverable, "Additive-model subtype joint HRs with 95% CIs (DCM/HCM matched scores)",
     "outputs/50_additive_subtype_joint_hr_subtype_joint_hr_additive_ci.csv", echo = FALSE)

for (i in seq_len(nrow(res_full))) {
  r <- res_full[i, ]
  report(sprintf(
    "  %-3s x %-7s / %-17s | ADDITIVE carrier %.2f (%.2f-%.2f)  PGS %.2f (%.2f-%.2f)  BOTH %.2f (%.2f-%.2f) | interaction both %.2f | mult-null %.2f | p_int %.3f",
    r$class, r$pgs, r$ancestry,
    r$HR_carrier_only_additive, r$HR_carrier_only_additive_lo, r$HR_carrier_only_additive_hi,
    r$HR_pgs_only_additive, r$HR_pgs_only_additive_lo, r$HR_pgs_only_additive_hi,
    r$HR_both_additive, r$HR_both_additive_lo, r$HR_both_additive_hi,
    r$HR_both_interaction, r$HR_both_if_multiplicative, r$p_interaction))
}

report("=== ANCHOR CHECKS ===")
A_42 <- paste0("outputs/42_subtype_interaction_direction__",
               "subtype_carrier_x_matched_pgs_interaction_direction_hazard_s.csv")
if (file.exists(A_42)) {
  a42 <- read_csv(A_42, skip = 4, show_col_types = FALSE) |>
    filter(outcome == class, ancestry == "Overall") |>
    transmute(class, e_both = as.numeric(HR_both))
  g <- res_full |> filter(outcome == class, ancestry == "Overall") |>
    transmute(class, g_both = HR_both_interaction)
  j <- inner_join(a42, g, by = "class")
  for (i in seq_len(nrow(j)))
    add_anchor("interaction HR_both vs 42_", j$class[i], j$g_both[i], j$e_both[i], 0.02)
  report("  interaction-model anchors read from", A_42, "| rows:", nrow(j))
} else report("  interaction anchors skipped: no", A_42)

ov <- res_full |> filter(outcome == class, ancestry == "Overall")
for (i in seq_len(nrow(ov))) {
  exp_both <- if (ov$class[i] == "DCM") 8.8 else 76
  add_anchor("additive HR_both sanity (SOFT, wide)", paste(ov$class[i], "Overall"),
             ov$HR_both_additive[i], exp_both, if (ov$class[i] == "DCM") 3 else 30)
}

anchor_tbl <- bind_rows(anchors)
if (nrow(anchor_tbl)) {
  for (i in seq_len(nrow(anchor_tbl)))
    report("  ANCHOR", anchor_tbl$item[i], "|", anchor_tbl$quantity[i],
           ": got", anchor_tbl$got[i], "| expected", anchor_tbl$expected[i],
           "|", if (isTRUE(anchor_tbl$agrees[i])) "MATCH" else "MISMATCH")
  twin(anchor_tbl, "Anchor checks against 42_", "outputs/50_additive_subtype_joint_hr_anchor_checks.csv", echo = FALSE)
  hard <- anchor_tbl |> filter(str_detect(item, "interaction HR_both"))
  if (nrow(hard) && !all(hard$agrees))
    stop("HARD ANCHOR MISMATCH — this run does not reproduce 42_'s interaction ",
         "HR_both; the output is written but must not be used.")
  report("hard anchors: ", sum(hard$agrees), " of ", nrow(hard), " PASS")
} else report("NO anchors ran (42_ output absent); output unverified — do not use it.")

report("50_additive_subtype_joint_hr.R done — additive-model subtype joint HRs with CIs.")
