# 38_fig2_fig4_timetoevent_unified.R
# Purpose: Carrier hazard ratios and cumulative probabilities by disease-gene class, and joint carrier by PGS hazard ratios by ancestry, on the shared survival frame of tools/surv_helpers.R.
# Reported in: Fig. 2 and Fig. 4 estimates; Source Data, Figs 2 and 4
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/38_fig2_fig4_timetoevent_unified.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(survival)
  library(rms)
})

source("tools/aou_report.R")
source("tools/surv_helpers.R")

AGES   <- c(30, 50, 70)
PGS_LO <- 50
PGS_HI <- 95

cohort <- load_primary_cohort()
report("primary (QC-applied) cohort:", nrow(cohort), "| carriers:", sum(cohort$carrier))

specs <- tribble(
  ~outcome,             ~age_col,  ~label,
  "has_hf",             "age_hf",  "ACHF",
  "has_nonischemic_hf", "age_hf",  "NIHF",
  "has_cmp",            "age_cmp", "NICM"
)

report("outcomes in this run:", paste(specs$label, collapse = " "),
       "| arrhythmia is in 39_supp_arrhythmia_timetoevent.R, not here")

CLASSES <- c("Any CM" = "carrier",
             "DCM"    = "DCM_carrier",
             "HCM"    = "HCM_carrier",
             "ACM"    = "ACM_carrier")
stopifnot(all(CLASSES %in% names(cohort)))

class_subset <- function(flag) cohort |> filter(.data[[flag]] == 1 | carrier == 0)

EPS <- 1e-6

prep <- function(df, outcome, age_col, tag) {
  d <- build_surv(df, outcome, age_col) |> filter(!is.na(sex_at_birth))
  n0 <- nrow(d)
  d  <- d |> filter(stop - entry > EPS)
  if (nrow(d) < n0)
    report("  zero-length intervals dropped", tag, ":", suppress(n0 - nrow(d)))
  d
}

hr_from <- function(fit, term) {
  s <- summary(fit)$coefficients
  if (!(term %in% rownames(s))) return(NULL)
  list(HR = exp(s[term, "coef"]),
       lo = exp(s[term, "coef"] - 1.96 * s[term, "se(coef)"]),
       hi = exp(s[term, "coef"] + 1.96 * s[term, "se(coef)"]),
       p  = s[term, "Pr(>|z|)"])
}

fig2_hr <- pmap_dfr(specs, function(outcome, age_col, label) {
  map_dfr(names(CLASSES), function(cl) {
    flag <- CLASSES[[cl]]
    d <- prep(class_subset(flag), outcome, age_col, paste(cl, label))

    n_class       <- sum(d[[flag]] == 1, na.rm = TRUE)
    n_class_cases <- sum(d$status == 1 & d[[flag]] == 1, na.rm = TRUE)

    if (n_class_cases < MIN_CELL) {
      report("  SUPPRESS Fig2 HR", cl, "x", label,
             ": events among class carriers below", MIN_CELL)
      return(tibble(outcome = label, variant_class = cl, adj = "sex",
                    HR = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_,
                    n_class_carriers = n_class, n_class_cases = n_class_cases))
    }

    f <- as.formula(sprintf("Surv(entry, stop, status == 1) ~ %s + sex_at_birth", flag))
    a <- hr_from(coxph(f, data = d), flag)

    rows <- tibble(outcome = label, variant_class = cl, adj = "sex",
                   HR = a$HR, lo = a$lo, hi = a$hi, p = a$p,
                   n_class_carriers = n_class, n_class_cases = n_class_cases)

    dp <- d |> filter(!is.na(Z_PGS))
    n_cases_p <- sum(dp$status == 1 & dp[[flag]] == 1, na.rm = TRUE)
    if (n_cases_p >= MIN_CELL) {
      fp <- as.formula(sprintf(
        "Surv(entry, stop, status == 1) ~ %s + Z_PGS + sex_at_birth", flag))
      b <- hr_from(coxph(fp, data = dp), flag)
      rows <- bind_rows(rows,
        tibble(outcome = label, variant_class = cl, adj = "sex+Z_PGS",
               HR = b$HR, lo = b$lo, hi = b$hi, p = b$p,
               n_class_carriers = sum(dp[[flag]] == 1, na.rm = TRUE),
               n_class_cases = n_cases_p))
    }
    rows
  })
})

A1 <- "outputs/08_time_to_event__cause_specific_cox_hazard_ratios.csv"
if (file.exists(A1)) {
  anchor1 <- read_csv(A1, skip = 4, show_col_types = FALSE) |>
    filter(term == "carrier") |>
    transmute(outcome, expected_HR = as.numeric(HR))
  chk1 <- anchor1 |>
    left_join(fig2_hr |> filter(variant_class == "Any CM", adj == "sex+Z_PGS") |>
                transmute(outcome, got = round(HR, 2)), by = "outcome") |>
    mutate(agrees = !is.na(got) & abs(got - expected_HR) < 0.015)
  for (i in seq_len(nrow(chk1))) {
    report("  ANCHOR1 Any CM /", chk1$outcome[i], ": got", chk1$got[i],
           "| 08 says", chk1$expected_HR[i],
           "|", if (isTRUE(chk1$agrees[i])) "MATCH" else "MISMATCH")
  }
  if (!all(chk1$agrees, na.rm = TRUE)) {
    report("ANCHOR1 FAIL - the shared build_surv() does not reproduce 08.",
           "Do not use until this is understood.")
  } else {
    report("ANCHOR1: all Any-CM HRs reproduce 08_time_to_event.R: PASS")
  }
} else {
  report("ANCHOR1 SKIPPED - no", A1)
}

A2 <- "outputs/24_fig2_forest__fig2_carrier_or_by_variant_class.csv"
if (!file.exists(A2)) A2 <- "outputs/fig2_carrier_or_by_class.csv"
if (file.exists(A2)) {
  a2 <- suppressWarnings(read_csv(A2, skip = 4, show_col_types = FALSE))
  if (!"variant_class" %in% names(a2))
    a2 <- suppressWarnings(read_csv(A2, show_col_types = FALSE))
  a2 <- a2 |> transmute(outcome = as.character(outcome),
                        variant_class = as.character(variant_class),
                        or_carriers = suppressWarnings(as.numeric(n_class_carriers)))
  chk2 <- fig2_hr |> filter(adj == "sex") |>
    transmute(outcome = as.character(outcome),
              variant_class = as.character(variant_class),
              tte_carriers = n_class_carriers) |>
    left_join(a2, by = c("outcome", "variant_class")) |>
    mutate(retained_pct = round(100 * tte_carriers / or_carriers, 1))
  for (i in seq_len(nrow(chk2))) {
    if (is.na(chk2$or_carriers[i])) next
    report("  ANCHOR2", chk2$variant_class[i], "/", chk2$outcome[i],
           ": time-to-event retains", chk2$retained_pct[i], "% of the Fig. 2 odds-ratio table's class carriers",
           if (isTRUE(chk2$retained_pct[i] < 90)) " <-- CHECK" else "")
  }
} else {
  report("ANCHOR2 SKIPPED - no Fig 2 OR table found to compare counts against")
}

penetrance_at <- function(d, ages = AGES, tag = "") {
  if (nrow(d) == 0 || sum(d$status == 1) == 0) {
    return(tibble(age = ages, penetrance_pct = NA_real_, lo = NA_real_, hi = NA_real_,
                  n_events_by_age = 0L, n_at_risk = 0L))
  }
  sf <- survfit(Surv(entry, stop, status == 1) ~ 1, data = d)
  s  <- summary(sf, times = ages, extend = TRUE)

  out <- tibble(
    age = ages,
    penetrance_pct = (1 - s$surv) * 100,
    lo = (1 - s$upper) * 100,
    hi = (1 - s$lower) * 100,
    n_events_by_age = map_int(ages, ~ sum(d$status == 1 & d$stop <= .x)),
    n_at_risk = as.integer(s$n.risk))

  bad <- out$n_events_by_age < MIN_CELL | out$n_at_risk < MIN_CELL
  for (i in which(bad)) {
    report("  SUPPRESS penetrance", tag, "@age", out$age[i], ":",
           if (out$n_events_by_age[i] < MIN_CELL) "events" else "at-risk",
           "below", MIN_CELL)
  }
  out |> mutate(across(c(penetrance_pct, lo, hi), ~ if_else(bad, NA_real_, .x)))
}

fig2_pen <- pmap_dfr(specs, function(outcome, age_col, label) {
  map_dfr(names(CLASSES), function(cl) {
    flag <- CLASSES[[cl]]
    d <- prep(class_subset(flag), outcome, age_col, paste(cl, label, "pen"))
    bind_rows(
      penetrance_at(d |> filter(.data[[flag]] == 1),
                    tag = paste(cl, label, "carriers")) |> mutate(group = "carrier"),
      penetrance_at(d |> filter(carrier == 0),
                    tag = paste(cl, label, "non-carriers")) |> mutate(group = "non-carrier")
    ) |>
      mutate(outcome = label, variant_class = cl, .before = 1)
  })
})

cohort_pgs <- cohort |>
  rename(pgs_pct = percentile_MostSimilarPop_PGS_HF) |>
  filter(!is.na(pgs_pct))
report("cohort with PGS (QC-applied):", nrow(cohort_pgs),
       "| carriers:", sum(cohort_pgs$carrier))

STRATA <- c(overall = "Overall", eur = "European",
            amr = "Admixed American", afr = "African",
            eas = "East Asian", sas = "South Asian", mid = "Middle Eastern")

CELLS <- tribble(
  ~risk_cell,             ~carrier_val, ~pgs_val,
  "PGS (-) Carrier (-)",  0,            PGS_LO,
  "PGS (+) Carrier (-)",  0,            PGS_HI,
  "PGS (-) Carrier (+)",  1,            PGS_LO,
  "PGS (+) Carrier (+)",  1,            PGS_HI
)

fig4_stratum <- function(stratum_key, stratum_label, outcome, age_col, label) {
  d <- cohort_pgs
  if (stratum_key != "overall") d <- d |> filter(genetic_ancestry == stratum_key)
  d <- prep(d, outcome, age_col, paste("Fig4", stratum_label, label))

  n_cases_carrier    <- sum(d$status == 1 & d$carrier == 1)
  n_cases_noncarrier <- sum(d$status == 1 & d$carrier == 0)

  blank <- function(m) CELLS |>
    transmute(outcome = label, ancestry = stratum_label, model = m, risk_cell,
              carrier_val, pgs_val,
              n_cases = if_else(carrier_val == 1, n_cases_carrier, n_cases_noncarrier),
              HR = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_,
              p_interaction = NA_real_)
  out <- bind_rows(blank("interaction"), blank("additive"))

  if (n_cases_carrier < MIN_CELL)
    report("  SUPPRESS Fig4", stratum_label, "/", label,
           ": carrier events below", MIN_CELL, "- carrier cells dropped")
  if (n_cases_noncarrier < MIN_CELL) return(out)

  kn   <- attr(rcspline.eval(d$pgs_pct, nk = 3, inclx = TRUE), "knots")
  Ball <- rcspline.eval(c(d$pgs_pct, PGS_LO, PGS_HI), knots = kn, inclx = TRUE)
  nb   <- ncol(Ball)
  nrow_d <- nrow(d)
  Bc   <- Ball[nrow_d + 1:2, , drop = FALSE]
  bn   <- paste0("s", seq_len(nb))
  for (j in seq_len(nb)) d[[bn[j]]] <- Ball[seq_len(nrow_d), j]
  rhs <- paste(bn, collapse = " + ")

  fit <- try(coxph(as.formula(sprintf(
    "Surv(entry, stop, status == 1) ~ carrier + %s + sex_at_birth", rhs)),
    data = d), silent = TRUE)
  if (inherits(fit, "try-error")) {
    report("  MODEL FAILED", stratum_label, "/", label); return(out)
  }

  fit_i <- try(coxph(as.formula(sprintf(
    "Surv(entry, stop, status == 1) ~ carrier * (%s) + sex_at_birth", rhs)),
    data = d), silent = TRUE)
  if (!inherits(fit_i, "try-error"))
    out$p_interaction <- anova(fit, fit_i)[2, "Pr(>|Chi|)"]

  fill <- function(model_name, mfit) {
    bet <- coef(mfit); V <- vcov(mfit); nm <- names(bet)
    rows <- which(out$model == model_name)
    for (i in seq_len(nrow(CELLS))) {
      r  <- rows[i]
      cv <- CELLS$carrier_val[i]; pv <- CELLS$pgs_val[i]
      if (cv == 1 && n_cases_carrier < MIN_CELL) next

      if (cv == 0 && pv == PGS_LO) {
        out$HR[r] <<- 1; out$lo[r] <<- 1; out$hi[r] <<- 1
        next
      }

      j    <- if (pv == PGS_HI) 2L else 1L
      dvec <- setNames(rep(0, length(bet)), nm)
      if ("carrier" %in% nm) dvec["carrier"] <- cv
      for (k in seq_len(nb)) {
        if (bn[k] %in% nm) dvec[bn[k]] <- as.numeric(Bc[j, k] - Bc[1, k])
        it <- paste0("carrier:", bn[k])
        if (it %in% nm) dvec[it] <- cv * as.numeric(Bc[j, k])
      }

      est <- sum(dvec * bet)
      se  <- sqrt(as.numeric(t(dvec) %*% V %*% dvec))
      out$HR[r] <<- exp(est)
      out$lo[r] <<- exp(est - 1.96 * se)
      out$hi[r] <<- exp(est + 1.96 * se)
      out$p[r]  <<- 2 * pnorm(-abs(est / se))
    }
  }

  fill("additive", fit)
  if (!inherits(fit_i, "try-error")) {
    fill("interaction", fit_i)
  } else {
    report("  INTERACTION MODEL FAILED", stratum_label, "/", label,
           "- interaction rows left blank; the additive rows still stand")
  }
  out
}

fig4_hr <- pmap_dfr(specs, function(outcome, age_col, label) {
  map_dfr(names(STRATA), function(k)
    fig4_stratum(k, STRATA[[k]], outcome, age_col, label))
})

fig4_pen <- pmap_dfr(specs, function(outcome, age_col, label) {
  d <- prep(cohort_pgs, outcome, age_col, paste("Fig4 pooled pen", label)) |>
    mutate(risk_group = case_when(
      carrier == 0 & pgs_pct <  PGS_HI ~ "PGS (-) Carrier (-)",
      carrier == 0 & pgs_pct >= PGS_HI ~ "PGS (+) Carrier (-)",
      carrier == 1 & pgs_pct <  PGS_HI ~ "PGS (-) Carrier (+)",
      carrier == 1 & pgs_pct >= PGS_HI ~ "PGS (+) Carrier (+)"))
  map_dfr(CELLS$risk_cell, function(rg) {
    g <- d |> filter(risk_group == rg)
    penetrance_at(g, tag = paste("Fig4", rg, label)) |>
      mutate(outcome = label, risk_cell = rg,
             pgs_grouping = "high = >=95th percentile, low = rest", .before = 1)
  })
})

ph <- pmap_dfr(specs, function(outcome, age_col, label) {
  d <- prep(cohort, outcome, age_col, paste("PH", label))
  z <- cox.zph(coxph(Surv(entry, stop, status == 1) ~ carrier + Z_PGS + sex_at_birth,
                     data = d))
  as_tibble(z$table, rownames = "term") |>
    mutate(outcome = label, .before = 1) |>
    rename(chisq_stat = chisq, df_zph = df, p_zph = p)
})
report("PH is NON-GATING: a low p means the HR is reported as",
       "an average hazard ratio over the observed age range, not that the design changes.")

fig2_panel <- fig2_hr |>
  filter(adj == "sex") |>
  select(outcome, variant_class, HR, lo, hi, p, n_class_carriers, n_class_cases) |>
  left_join(
    fig2_pen |> filter(group == "carrier") |>
      select(outcome, variant_class, age, penetrance_pct, lo, hi) |>
      pivot_wider(names_from = age,
                  values_from = c(penetrance_pct, lo, hi),
                  names_glue = "pen{age}_{.value}"),
    by = c("outcome", "variant_class"))

report_table(fig2_hr,    "FIG2 carrier HR by variant class, both adjustment sets (cause-specific Cox)")
report_table(fig2_pen,   "FIG2 penetrance by age 30 50 70 by variant class (delayed-entry KM)")
report_table(fig2_panel, "FIG2 panel table HR plus penetrance by age, sex adjustment")
report_table(fig4_hr,    "FIG4 joint carrier x PGS HR by ancestry, 95th vs 50th percentile")
report_table(fig4_pen,   "FIG4 joint penetrance by age pooled across ancestry, risk groups")
report_table(ph,         "PH diagnostics cox zph for the carrier and PGS terms")

write_gated_csv(fig2_panel, "outputs/38_fig2_timetoevent__carrier_hr_and_penetrance_by_class.csv")
write_gated_csv(fig4_hr,    "outputs/38_fig4_timetoevent__joint_hr_by_ancestry.csv")
write_gated_csv(fig4_pen,   "outputs/38_fig4_timetoevent__joint_penetrance_by_age_pooled.csv")
write_gated_csv(ph,         "outputs/38_time_to_event__ph_diagnostics_coxzph.csv")

report("38_fig2_fig4_timetoevent_unified.R done.",
       "CHECK BEFORE USE: (1) ANCHOR1 says PASS; (2) the Arrhythmia line above;",
       "(3) every suppression logged is one you expected.")
