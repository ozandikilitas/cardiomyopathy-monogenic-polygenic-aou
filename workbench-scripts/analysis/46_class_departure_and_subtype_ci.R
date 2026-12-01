# 46_class_departure_and_subtype_ci.R
# Purpose: Sarcomeric gene class by PGS departure ratio and confidence intervals for subtype joint hazard ratios.
# Reported in: Table S8c
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/46_class_departure_and_subtype_ci.R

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
  if (echo) {
    report_table(df, label)
  } else {
    p <- save_table(df, label)
    report("  [saved]", p, "(", nrow(df), "rows, not echoed)")
  }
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

departure_fit <- function(cohort, stratum_key, stratum_label,
                          class_label, outcome_label, pgs_label,
                          carrier_col, pgs_col, outcome_col, age_col,
                          want_continuous = FALSE) {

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

  sa <- summary(add)$coefficients
  main_HR <- unname(exp(sa["cls", "coef"]))
  main_p  <- unname(sa["cls", "Pr(>|z|)"])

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

  ci <- function(e) c(exp(e[1] - 1.96 * e[2]), exp(e[1] + 1.96 * e[2]))
  c_carr <- ci(e_carr); c_pgs <- ci(e_pgs); c_both <- ci(e_both)

  p_cont <- NA_real_
  if (want_continuous) {
    dz <- d |> filter(!is.na(Z_PGS))
    if (sum(dz$status == 1 & dz$cls == 1) >= MIN_CELL) {
      a2 <- try(coxph(Surv(entry, stop, status == 1) ~ cls + Z_PGS + sex_at_birth,
                      data = dz), silent = TRUE)
      i2 <- try(coxph(Surv(entry, stop, status == 1) ~ cls * Z_PGS + sex_at_birth,
                      data = dz), silent = TRUE)
      if (!inherits(a2, "try-error") && !inherits(i2, "try-error"))
        p_cont <- anova(a2, i2)[2, "Pr(>|Chi|)"]
    } else {
      report("  note", tag, ": 1-df continuous test not run, carrier events with a",
             "non-missing Z_PGS below", MIN_CELL)
    }
  }

  tibble(class = class_label,
         outcome = outcome_label,
         pgs = pgs_label,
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
         n_carrier_events = n_carrier_events,
         HR_carrier_only_lo = c_carr[1], HR_carrier_only_hi = c_carr[2],
         HR_pgs_only_lo     = c_pgs[1],  HR_pgs_only_hi     = c_pgs[2],
         HR_both_lo         = c_both[1], HR_both_hi         = c_both[2],
         main_effect_HR = main_HR, main_effect_p = main_p,
         p_interaction_continuous = p_cont)
}

report("=== Sarcomeric class x PGS_HF departure, NICM ===")

SARCOMERIC <- c("MYH7", "MYBPC3", "TNNT2", "TNNI3", "TPM1", "MYL2", "MYL3",
                "ACTC1", "TNNC1")
sarc_cols <- paste0(SARCOMERIC, "_carrier")
sarc_cols <- sarc_cols[sarc_cols %in% names(cohort0)]
report("Sarcomeric: carrier columns found:", length(sarc_cols), "of",
       length(SARCOMERIC), "-", paste(sarc_cols, collapse = " "))
stopifnot(length(sarc_cols) > 0)

cohort0$class_Sarcomeric <-
  as.integer(rowSums(cohort0[, sarc_cols, drop = FALSE], na.rm = TRUE) > 0)
report("Sarcomeric: sarcomeric-class carriers in the primary cohort:",
       suppress(sum(cohort0$class_Sarcomeric)))

class_dep_full <- map_dfr(names(STRATA), function(k)
  departure_fit(cohort0, k, STRATA[[k]],
                class_label = "Sarcomeric", outcome_label = "NICM",
                pgs_label = "PGS_HF",
                carrier_col = "class_Sarcomeric",
                pgs_col = "percentile_MostSimilarPop_PGS_HF",
                outcome_col = "has_cmp", age_col = "age_cmp",
                want_continuous = TRUE))

stopifnot(nrow(class_dep_full) > 0)

class_dep_full <- class_dep_full |>
  mutate(departure_ci_excludes_1 = departure_lo > 1 | departure_hi < 1)

class_dep <- class_dep_full |>
  select(class, outcome, pgs, ancestry,
         HR_carrier_only, HR_pgs_only, HR_both, HR_both_if_multiplicative,
         departure_ratio, departure_lo, departure_hi, direction,
         p_interaction, n_carrier_events, departure_ci_excludes_1)

agg_ok(class_dep)
twin(class_dep, "sarcomeric gene class x PGS HF departure NICM",
     "outputs/46_class_departure_and_subtype_ci_sarcomeric_departure.csv")

for (i in seq_len(nrow(class_dep))) {
  ok <- class_dep$p_interaction[i] < ALPHA && class_dep$departure_ci_excludes_1[i]
  report("SARCOMERIC DIRECTION |", class_dep$ancestry[i], ": departure",
         sprintf("%.3f (95%% CI %.3f-%.3f)", class_dep$departure_ratio[i],
                 class_dep$departure_lo[i], class_dep$departure_hi[i]),
         "| p_interaction", signif(class_dep$p_interaction[i], 3),
         "|", if (ok) paste0("DIRECTION ESTABLISHED: ", class_dep$direction[i])
              else paste0("direction NOT established (nominal sign: ",
                          class_dep$direction[i], ")"))
}
for (i in seq_len(nrow(class_dep_full)))
  report("SARCOMERIC MAIN EFFECT (additive model, the 45_ gene-class estimand) |",
         class_dep_full$ancestry[i], ": HR",
         sprintf("%.4f", class_dep_full$main_effect_HR[i]),
         "| p", signif(class_dep_full$main_effect_p[i], 3),
         "| p_continuous (1-df class x Z_PGS)",
         signif(class_dep_full$p_interaction_continuous[i], 3))

report("Sarcomeric: the departure ratio is the 95th-vs-50th percentile contrast;",
       "p_interaction is the omnibus 2-df spline test, which is the same test",
       "45_ reports as p_lrt_spline_interaction in its gene-class table. Both must clear", ALPHA,
       "before the direction word may be written up.")
report("Sarcomeric: this is a GENE class (09_'s sarcomeric set), not a disease",
       "subtype - the reference arm is non-carriers of ANY CM gene, and",
       "off-class carriers are excluded rather than left in the reference.")

report("=== 95% CIs for the 42_ subtype-joint HRs ===")

specs <- tribble(
  ~class, ~outcome_label, ~outcome_col, ~age_col,  ~carrier_col,  ~pgs_col,
  "DCM",  "DCM",          "has_dcm",    "age_dcm", "DCM_carrier", "percentile_MostSimilarPop_PGS_DCM",
  "HCM",  "HCM",          "has_hcm",    "age_hcm", "HCM_carrier", "percentile_MostSimilarPop_PGS_HCM",
  "DCM",  "NICM",         "has_cmp",    "age_cmp", "DCM_carrier", "percentile_MostSimilarPop_PGS_DCM",
  "HCM",  "NICM",         "has_cmp",    "age_cmp", "HCM_carrier", "percentile_MostSimilarPop_PGS_HCM")

stopifnot(all(c(specs$outcome_col, specs$age_col, specs$carrier_col,
                specs$pgs_col) %in% names(cohort0)))

subtype_ci_full <- pmap_dfr(specs, function(class, outcome_label, outcome_col,
                                          age_col, carrier_col, pgs_col) {
  map_dfr(names(STRATA), function(k)
    departure_fit(cohort0, k, STRATA[[k]],
                  class_label = class, outcome_label = outcome_label,
                  pgs_label = paste0("PGS_", class),
                  carrier_col = carrier_col, pgs_col = pgs_col,
                  outcome_col = outcome_col, age_col = age_col,
                  want_continuous = FALSE))
})

stopifnot(nrow(subtype_ci_full) > 0)

subtype_ci_full <- subtype_ci_full |>
  mutate(departure_ci_excludes_1 = departure_lo > 1 | departure_hi < 1,
         interaction_supported = p_interaction < ALPHA & departure_ci_excludes_1)

subtype_ci <- subtype_ci_full |>
  select(class, outcome, pgs, ancestry,
         HR_carrier_only, HR_pgs_only, HR_both, HR_both_if_multiplicative,
         departure_ratio, departure_lo, departure_hi, direction,
         p_interaction, n_carrier_events, departure_ci_excludes_1,
         interaction_supported,
         HR_carrier_only_lo, HR_carrier_only_hi,
         HR_pgs_only_lo, HR_pgs_only_hi,
         HR_both_lo, HR_both_hi)

agg_ok(subtype_ci)
twin(subtype_ci, "subtype joint hazard ratios with 95 percent CIs",
     "outputs/46_class_departure_and_subtype_ci_subtype_joint_hr_ci.csv", echo = FALSE)

for (i in seq_len(nrow(subtype_ci))) {
  report(sprintf(
    "  subtype CI | %-3s carrier x PGS_%-3s on %-4s / %-17s | carrier %.2f (%.2f-%.2f) | PGS %.2f (%.2f-%.2f) | BOTH %.2f (%.2f-%.2f) | departure %.3f (%.3f-%.3f) %s",
    subtype_ci$class[i], subtype_ci$class[i], subtype_ci$outcome[i], subtype_ci$ancestry[i],
    subtype_ci$HR_carrier_only[i], subtype_ci$HR_carrier_only_lo[i], subtype_ci$HR_carrier_only_hi[i],
    subtype_ci$HR_pgs_only[i], subtype_ci$HR_pgs_only_lo[i], subtype_ci$HR_pgs_only_hi[i],
    subtype_ci$HR_both[i], subtype_ci$HR_both_lo[i], subtype_ci$HR_both_hi[i],
    subtype_ci$departure_ratio[i], subtype_ci$departure_lo[i], subtype_ci$departure_hi[i],
    subtype_ci$direction[i]))
}

s18_matched <- subtype_ci |> filter(outcome == class, ancestry == "Overall")
for (i in seq_len(nrow(s18_matched))) {
  cl <- s18_matched$class[i]
  ord <- with(s18_matched[i, ],
              if (HR_both > HR_carrier_only && HR_carrier_only > HR_pgs_only)
                "both > carrier > PGS"
              else if (HR_both < HR_carrier_only) "both < carrier (sub-additive ordering)"
              else "other")
  report("SUBTYPE CI ORDERING |", cl, "Overall matched:", ord,
         "| departure", sprintf("%.3f", s18_matched$departure_ratio[i]),
         "| CI excludes 1:", s18_matched$departure_ci_excludes_1[i],
         "| interaction_supported:", s18_matched$interaction_supported[i])
}
report("Subtype CI: the three CIs are delta-method intervals on the same",
       "linear-predictor contrasts 42_ already point-estimates, taken from the",
       "interaction model's vcov - the same matrix that produced the departure",
       "CI. HR_carrier_only is therefore the contrast AT THE 50th PERCENTILE,",
       "not a marginal carrier main effect, and must not be quoted as one.")
report("Subtype CI: rows with outcome == class are the matched-subtype rows;",
       "rows with outcome == NICM are the same carrier flag and score against",
       "pooled NICM, carried so the table joins onto 42_'s row-for-row.")

report("=== ANCHOR CHECKS ===")

A_D <- "outputs/45_hazard_scale_sensitivities__carrier_hr_by_gene_class_with_class_x_pgs_interaction.csv"
if (file.exists(A_D)) {
  a_d <- read_csv(A_D, skip = 4, show_col_types = FALSE) |>
    filter(class == "Sarcomeric", outcome == "NICM")
  g_d <- class_dep_full |> filter(ancestry == "Overall")
  if (nrow(a_d) == 1 && nrow(g_d) == 1) {
    add_anchor("sarcomeric main-effect HR vs 45_ gene class", "Sarcomeric NICM Overall",
               g_d$main_effect_HR[1], as.numeric(a_d$HR[1]), 0.01)
    add_anchor("sarcomeric p_lrt (omnibus spline) vs 45_ gene class", "-log10 p, Sarcomeric NICM",
               -log10(g_d$p_interaction[1]),
               -log10(as.numeric(a_d$p_lrt_spline_interaction[1])), 0.01)
    add_anchor("sarcomeric p_continuous (1-df) vs 45_ gene class", "-log10 p, Sarcomeric NICM",
               -log10(g_d$p_interaction_continuous[1]),
               -log10(as.numeric(a_d$p_interaction_continuous[1])), 0.01)
    report("  gene-class anchor read from", A_D)
  } else {
    report("  anchors A1-A3 skipped: expected 1 Sarcomeric/NICM row in", A_D,
           "and 1 Overall row here; got", nrow(a_d), "and", nrow(g_d))
  }
} else report("  anchors A1-A3 skipped: no", A_D)

A_42 <- paste0("outputs/42_subtype_interaction_direction__",
               "subtype_carrier_x_matched_pgs_interaction_direction_hazard_s.csv")
if (file.exists(A_42)) {
  a42 <- read_csv(A_42, skip = 4, show_col_types = FALSE)
  j <- a42 |>
    transmute(class, outcome, ancestry,
              e_carr = as.numeric(HR_carrier_only),
              e_pgs  = as.numeric(HR_pgs_only),
              e_both = as.numeric(HR_both),
              e_dep  = as.numeric(departure_ratio)) |>
    inner_join(subtype_ci |> transmute(class, outcome, ancestry,
                                     g_carr = HR_carrier_only,
                                     g_pgs  = HR_pgs_only,
                                     g_both = HR_both,
                                     g_dep  = departure_ratio),
               by = c("class", "outcome", "ancestry"))

  add_anchor("subtype CI row set vs 42_", "rows joined / rows in 42_",
             nrow(j), nrow(a42), 0.5)
  add_anchor("subtype CI row set vs 42_", "rows joined / rows fitted here",
             nrow(j), nrow(subtype_ci), 0.5)

  for (i in seq_len(nrow(j))) {
    q <- paste(j$class[i], j$outcome[i], j$ancestry[i])
    add_anchor("subtype CI HR_carrier_only vs 42_", q, j$g_carr[i], j$e_carr[i], 0.01)
    add_anchor("subtype CI HR_pgs_only vs 42_",     q, j$g_pgs[i],  j$e_pgs[i],  0.01)
    add_anchor("subtype CI HR_both vs 42_",         q, j$g_both[i], j$e_both[i], 0.01)
    add_anchor("subtype CI departure_ratio vs 42_", q, j$g_dep[i],  j$e_dep[i],  0.005)
  }
  report("  subtype CI anchors read from", A_42, "| rows joined:", nrow(j))
} else report("  anchors A4 skipped: no", A_42)

anchor_tbl <- bind_rows(anchors)
if (nrow(anchor_tbl)) {
  for (i in seq_len(nrow(anchor_tbl)))
    report("  ANCHOR", anchor_tbl$item[i], "|", anchor_tbl$quantity[i],
           ": got", anchor_tbl$got[i], "| expected", anchor_tbl$expected[i],
           "|", if (isTRUE(anchor_tbl$agrees[i])) "MATCH" else "MISMATCH")
  agg_ok(anchor_tbl)
  twin(anchor_tbl, "ANCHOR CHECKS against 42 and 45 gene class",
       "outputs/46_class_departure_and_subtype_ci_anchor_checks.csv", echo = FALSE)
  report("ANCHOR CHECKS:", sum(anchor_tbl$agrees), "of", nrow(anchor_tbl), "agree")
  if (!all(anchor_tbl$agrees))
    stop("ANCHOR MISMATCH - the tables above are written but this script does ",
         "not reproduce 42_/45_. Do not merge until this is explained.")
  report("ANCHOR CHECKS: all", nrow(anchor_tbl), "PASS")
} else {
  report("NO ANCHORS RAN - neither the 42_ nor the 45_ gene-class output was found. The",
         "tables are written but unverified; do not merge on them.")
}

report("46_class_departure_and_subtype_ci.R done - sarcomeric departure and subtype-joint CIs.")
