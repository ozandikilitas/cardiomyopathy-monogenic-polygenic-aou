# 60_interaction_ancestry_censoring.R
# Purpose: Carrier x PGS interaction decomposition, ancestry-specific Harrell's C, return-of-results calendar
#          censoring and MYBPC3/MYH7 variant sensitivity, plus age-band carrier HRs and Aalen-Johansen estimates.
# Reported in: Tables S5i, S11 (sensitivity block), S14 and S16
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/60_interaction_ancestry_censoring.R
#
# Primary analytic cohort (no self-report restriction; DCM defined by ICD-10-CM I42.0,
# DCM entry at first coded record like every outcome; the 2015-10-01 entry rule and
# prevalent-case exclusion are sensitivity options of build_surv(), not used here),
# via tools/surv_helpers.R build_surv(): age time scale, delayed entry at first
# coded record, death = competing event (status 2), cap at 90.
#
#   age bands      age-band-specific carrier HRs (<40/40-49/50-59/60-69/>=70) + carrier x
#                  age trend, carrier-only and joint with PGS; LRT vs proportional.
#   AJ incidence   Aalen-Johansen cumulative incidence by carrier x PGS group at fixed ages.
#   interaction    NICM carrier x PGS interaction excluding sarcomeric carriers; sarcomeric x
#                  subtype-PGS interaction for HCM (PGS004910) and DCM (PGS004862).
#   Harrell's C    ancestry-specific Harrell's C (95% CI) and delta-C, all six ancestries.
#   return of      calendar censoring before AoU hereditary-disease result return
#   results        (first returned 2022-12-13; censor 2022-12-01) + carriers first coded after.
#   risk contrast  absolute-risk interaction contrast from AJ curves (analytic CI; groups are
#                  independent); script 81 builds Table S15 and compares against this output.
#   Tables S12, S13 and S15 are built from scripts 78/80 and 81.
# Every released cell >= 20 events / at-risk, else suppressed.

.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({ library(tidyverse); library(survival) })
source("tools/aou_report.R"); source("tools/surv_helpers.R")
set.seed(20261011)

cohort <- load_primary_cohort()
SARC <- c("MYH7", "MYBPC3", "TNNT2", "TNNI3", "TPM1", "MYL2", "MYL3", "ACTC1", "TNNC1")   # = 09_gene_class.R
cohort$sarc <- as.integer(rowSums(cohort[paste0(SARC, "_carrier")] > 0, na.rm = TRUE) > 0)
stopifnot(all(cohort$sarc <= cohort$carrier))
report("cohort:", nrow(cohort), "| carriers:", sum(cohort$carrier), "| sarcomeric carriers:", suppress(sum(cohort$sarc)))

ANC <- c("eur", "afr", "amr", "eas", "sas", "mid")
AGES <- c(40, 50, 60, 70, 80)
specs <- tribble(~label, ~outcome, ~age_col, ~pgs,
  "ACHF", "has_hf",             "age_hf",  "HF",
  "NIHF", "has_nonischemic_hf", "age_hf",  "HF",
  "NICM", "has_cmp",            "age_cmp", "HF",
  "HCM",  "has_hcm",            "age_hcm", "HCM",
  "DCM",  "has_dcm",            "age_dcm", "DCM")

prep <- function(df, outcome, age_col, pgs = "HF") {
  build_surv(df, outcome, age_col) |>
    mutate(Z_PGS = .data[[paste0("Z_MostSimilarPop_PGS_", pgs)]],
           pct_PGS = .data[[paste0("percentile_MostSimilarPop_PGS_", pgs)]],
           ev = as.integer(status == 1)) |>
    filter(!is.na(sex_at_birth), !is.na(Z_PGS), stop - entry > 1e-6)
}
ci <- function(fit, term) {
  b <- coef(fit)[term]; se <- sqrt(diag(vcov(fit)))[term]
  tibble(term = term, HR = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se),
         p = 2 * pnorm(-abs(b / se)))
}
r3 <- function(x) signif(x, 3)

# ---- age-band carrier HRs --------------------------------------------------
BANDS <- c(0, 40, 50, 60, 70, Inf)
band_lab <- c("<40", "40-49", "50-59", "60-69", ">=70")
age_band <- pmap_dfr(specs, function(label, outcome, age_col, pgs) {
  d <- prep(cohort, outcome, age_col, pgs)
  d <- d |> mutate(t0 = entry, t1 = stop)
  s <- survSplit(Surv(t0, t1, ev) ~ carrier + Z_PGS + sex_at_birth, data = d,
                 cut = BANDS[2:5], start = "t0", end = "t1", episode = "ep") |>
    mutate(band = factor(band_lab[ep], levels = band_lab))
  ev_cb <- s |> filter(ev == 1) |> count(band, carrier) |> complete(band, carrier = 0:1, fill = list(n = 0))
  ok <- ev_cb |> group_by(band) |> summarise(ok = all(n >= MIN_CELL), .groups = "drop")
  sk <- s |> filter(band %in% ok$band[ok$ok]) |> droplevels()
  out <- map_dfr(c("carrier-only", "joint (+PGS x band)"), function(m) {
    rhs  <- if (m == "carrier-only") "carrier:band + sex_at_birth" else "carrier:band + Z_PGS:band + sex_at_birth"
    rhs0 <- if (m == "carrier-only") "carrier + sex_at_birth" else "carrier + Z_PGS:band + sex_at_birth"
    f1 <- coxph(as.formula(paste("Surv(t0, t1, ev) ~", rhs)), data = sk)
    f0 <- coxph(as.formula(paste("Surv(t0, t1, ev) ~", rhs0)), data = sk)
    p_lrt <- anova(f0, f1)[2, "Pr(>|Chi|)"]
    # carrier HR per band; in the joint model also the per-SD PGS HR per band
    terms <- grep("^carrier:band|^band.*:carrier|^Z_PGS:band|^band.*:Z_PGS", names(coef(f1)), value = TRUE)
    map_dfr(terms, ~ ci(f1, .x)) |>
      mutate(effect = if_else(str_detect(term, "Z_PGS"), "PGS per SD", "carrier"),
             band = str_remove_all(term, "carrier:band|Z_PGS:band|band|:carrier|:Z_PGS"),
             model = m, p_nonprop_lrt = p_lrt) |>
      select(-term)
  })
  # carrier x age trend (per decade, centred at 50) on 5-year episodes
  s5 <- survSplit(Surv(t0, t1, ev) ~ carrier + Z_PGS + sex_at_birth, data = d,
                  cut = seq(25, 85, 5), start = "t0", end = "t1") |>
    mutate(agec = ((t0 + t1) / 2 - 50) / 10)
  tr <- map_dfr(c("carrier-only", "joint (+PGS x age)"), function(m) {
    rhs <- if (m == "carrier-only") "carrier + carrier:agec + sex_at_birth"
           else "carrier + carrier:agec + Z_PGS + Z_PGS:agec + sex_at_birth"
    f <- coxph(as.formula(paste("Surv(t0, t1, ev) ~", rhs)), data = s5)
    pt <- if (m == "carrier-only") NULL else
      bind_rows(ci(f, "Z_PGS"), ci(f, grep("^(Z_PGS:agec|agec:Z_PGS)$", names(coef(f)), value = TRUE)))
    bind_rows(ci(f, "carrier"), ci(f, "carrier:agec"), pt) |>
      mutate(effect = if_else(str_detect(term, "Z_PGS"), "PGS per SD", "carrier"),
             band = if_else(str_detect(term, "agec"), "HR ratio per decade", "HR at age 50"), model = m,
             p_nonprop_lrt = NA_real_) |> select(-term)
  })
  bind_rows(out, tr) |>
    left_join(ev_cb |> pivot_wider(names_from = carrier, values_from = n, names_prefix = "events_c") |>
                mutate(band = as.character(band)), by = "band") |>
    mutate(outcome = label, .before = 1) |>
    mutate(across(c(HR, lo, hi), r3), across(starts_with("events_c"), suppress))
})
report_table(age_band, "Age-band-specific carrier HRs (age time scale)")

# ---- Aalen-Johansen by carrier x PGS group ------------------------------------
pgs_grp <- function(p) cut(p, c(-Inf, 20, 80, Inf), labels = c("PGS<20th", "PGS20-80th", "PGS>80th"), right = FALSE)
aj_at <- function(d, ages = AGES) {
  fit <- survfit(Surv(entry, stop, factor(status, 0:2)) ~ grp, data = d, id = row_id)
  sm <- summary(fit, times = ages, extend = TRUE)
  st <- which(fit$states == "1")
  tibble(grp = str_remove(as.character(sm$strata), "grp="), age = sm$time,
         cif = sm$pstate[, st], lo = sm$lower[, st], hi = sm$upper[, st], n_risk = sm$n.risk[, 1])
}
aj <- pmap_dfr(specs, function(label, outcome, age_col, pgs) {
  d <- prep(cohort, outcome, age_col, pgs) |> filter(!is.na(pct_PGS)) |>
    mutate(grp = paste(if_else(carrier == 1, "carrier", "non-carrier"), pgs_grp(pct_PGS)),
           row_id = row_number())
  ev_by <- expand_grid(grp = unique(d$grp), age = AGES) |>
    mutate(n_events = map2_int(grp, age, ~ sum(d$grp == .x & d$status == 1 & d$stop <= .y)))
  aj_at(d) |> left_join(ev_by, by = c("grp", "age")) |>
    mutate(bad = n_events < MIN_CELL | n_risk < MIN_CELL,
           across(c(cif, lo, hi), ~ if_else(bad, NA_real_, round(100 * .x, 2))),
           n_events = suppress(n_events), n_risk = suppress(n_risk), outcome = label, .before = 1) |>
    select(-bad)
})
report_table(aj, "Aalen-Johansen cumulative incidence (%) by carrier x PGS group, death competing")

# absolute-risk interaction contrast at 50/70: carrier x PGS>80th vs non-carrier PGS20-80th.
# The four groups are disjoint samples, so their AJ estimates are independent and the
# variance of any signed sum is the sum of the AJ variances (no bootstrap needed;
# a single AJ fit on ~210k rows takes ~2 min, so 200 replicates would take ~20 h).
ic <- map_dfr(c("NICM", "ACHF", "NIHF"), function(lab) {
  sp <- specs |> filter(label == lab)
  d0 <- prep(cohort, sp$outcome, sp$age_col, sp$pgs) |> filter(!is.na(pct_PGS)) |>
    mutate(g = pgs_grp(pct_PGS)) |> filter(g != "PGS<20th") |>
    mutate(grp = paste0("c", carrier, if_else(g == "PGS>80th", "p1", "p0")), row_id = row_number())
  fit <- survfit(Surv(entry, stop, factor(status, 0:2)) ~ grp, data = d0, id = row_id)
  sm <- summary(fit, times = c(50, 70), extend = TRUE); st <- which(fit$states == "1")
  a <- tibble(grp = str_remove(as.character(sm$strata), "grp="), age = sm$time,
              cif = sm$pstate[, st], se = sm$std.err[, st])
  ev <- expand_grid(grp = unique(d0$grp), age = c(50, 70)) |>
    mutate(n_events = map2_int(grp, age, ~ sum(d0$grp == .x & d0$status == 1 & d0$stop <= .y)))
  a <- a |> left_join(ev, by = c("grp", "age"))
  W <- list(RD_carrier = c(c1p0 = 1, c0p0 = -1), RD_pgs = c(c0p1 = 1, c0p0 = -1),
            RD_both = c(c1p1 = 1, c0p0 = -1), IC = c(c1p1 = 1, c1p0 = -1, c0p1 = -1, c0p0 = 1))
  map_dfr(c(50, 70), function(ag) {
    x <- a |> filter(age == ag)
    map_dfr(names(W), function(k) {
      w <- W[[k]]; xi <- x[match(names(w), x$grp), ]
      ok <- all(xi$n_events >= MIN_CELL)
      e <- sum(w * xi$cif); se <- sqrt(sum(xi$se^2))
      tibble(outcome = lab, age = ag, contrast = k,
             est = if (ok) round(100 * e, 2) else NA_real_,
             lo = if (ok) round(100 * (e - 1.96 * se), 2) else NA_real_,
             hi = if (ok) round(100 * (e + 1.96 * se), 2) else NA_real_)
    })
  })
})
report_table(ic, "Absolute risk differences and interaction contrast (percentage points; ref = non-carrier PGS20-80th; analytic 95% CI)")

# ---- carrier x PGS interaction decomposition ---------------------------------
inter <- function(d, flag, lab, set) {
  d$x <- d[[flag]]
  n1 <- sum(d$ev == 1 & d$x == 1)
  if (n1 < MIN_CELL) return(tibble(analysis = set, outcome = lab, carrier_events = suppress(n1)))
  f <- coxph(Surv(entry, stop, ev) ~ x * Z_PGS + sex_at_birth, data = d)
  bind_rows(ci(f, "x"), ci(f, "Z_PGS"), ci(f, "x:Z_PGS")) |>
    mutate(term = recode(term, x = "carrier", `x:Z_PGS` = "carrier x PGS"),
           analysis = set, outcome = lab, carrier_events = suppress(n1), .before = 1) |>
    mutate(across(c(HR, lo, hi), r3))
}
dec <- bind_rows(
  inter(prep(cohort, "has_cmp", "age_cmp", "HF"), "carrier", "NICM", "all carriers (reference)"),
  inter(prep(cohort |> filter(sarc == 0), "has_cmp", "age_cmp", "HF"), "carrier", "NICM", "excluding sarcomeric carriers"),
  inter(prep(cohort |> filter(sarc == 1 | carrier == 0), "has_cmp", "age_cmp", "HF"), "sarc", "NICM", "sarcomeric vs non-carriers"),
  inter(prep(cohort |> filter(sarc == 1 | carrier == 0), "has_hcm", "age_hcm", "HCM"), "sarc", "HCM", "sarcomeric vs non-carriers, HCM PGS"),
  inter(prep(cohort |> filter(sarc == 1 | carrier == 0), "has_dcm", "age_dcm", "DCM"), "sarc", "DCM", "sarcomeric vs non-carriers, DCM PGS"),
  inter(prep(cohort |> filter(sarc == 1 | carrier == 0), "has_hcm", "age_hcm", "HF"), "sarc", "HCM", "sarcomeric vs non-carriers, HF PGS"),
  inter(prep(cohort |> filter(sarc == 1 | carrier == 0), "has_dcm", "age_dcm", "HF"), "sarc", "DCM", "sarcomeric vs non-carriers, HF PGS"),
  inter(prep(cohort, "has_hcm", "age_hcm", "HCM"), "carrier", "HCM", "all carriers, HCM PGS"),
  inter(prep(cohort, "has_dcm", "age_dcm", "DCM"), "carrier", "DCM", "all carriers, DCM PGS"))
report_table(dec, "Carrier x PGS interaction decomposition (per-SD PGS)")

# ---- ancestry-specific C-statistics -----------------------------------------
cstat <- pmap_dfr(specs, function(label, outcome, age_col, pgs) {
  d <- prep(cohort, outcome, age_col, pgs)
  map_dfr(c("all", ANC), function(a) {
    da <- if (a == "all") d else d |> filter(genetic_ancestry == a)
    ne <- sum(da$ev); nc <- sum(da$ev == 1 & da$carrier == 1)
    if (ne < MIN_CELL) return(tibble(outcome = label, ancestry = a, n_events = suppress(ne)))
    fc <- if (nc >= MIN_CELL) coxph(Surv(entry, stop, ev) ~ carrier, data = da) else NULL
    fp <- coxph(Surv(entry, stop, ev) ~ Z_PGS, data = da)
    fj <- if (nc >= MIN_CELL) coxph(Surv(entry, stop, ev) ~ carrier + Z_PGS, data = da) else NULL
    one <- function(f, m) if (is.null(f)) NULL else {
      cc <- concordance(f); se <- sqrt(cc$var)
      tibble(model = m, C = cc$concordance, lo = cc$concordance - 1.96 * se, hi = cc$concordance + 1.96 * se)
    }
    dC <- if (!is.null(fj)) {
      cc <- concordance(fp, fj); k <- c(-1, 1); dd <- sum(k * cc$concordance); se <- sqrt(drop(t(k) %*% cc$var %*% k))
      tibble(model = "delta C (joint - PGS only)", C = dd, lo = dd - 1.96 * se, hi = dd + 1.96 * se)
    }
    bind_rows(one(fc, "carrier only"), one(fp, "PGS only"), one(fj, "carrier + PGS"), dC) |>
      mutate(outcome = label, ancestry = a, n_events = suppress(ne), carrier_events = suppress(nc), .before = 1) |>
      mutate(across(c(C, lo, hi), ~ round(.x, 3)))
  })
})
report_table(cstat, "Harrell's C by ancestry (genetic predictors only, age time scale, 95% CI)")

# ---- return-of-results calendar censoring -----------------------------------
ROR_CUT <- as.POSIXct("2022-12-01", tz = "UTC"); ROR_START <- as.POSIXct("2022-12-13", tz = "UTC")
cohort <- cohort |> mutate(
  ror_cut_age   = as.numeric(difftime(ROR_CUT,   date_of_birth, units = "days")) / 365.25,
  ror_start_age = as.numeric(difftime(ROR_START, date_of_birth, units = "days")) / 365.25)
ror <- pmap_dfr(specs, function(label, outcome, age_col, pgs) {
  d <- prep(cohort, outcome, age_col, pgs)
  n_after <- sum(d$carrier == 1 & d$ev == 1 & d$stop >= d$ror_start_age)
  dc <- d |> mutate(ev = if_else(stop > ror_cut_age, 0L, ev), stop = pmin(stop, ror_cut_age)) |>
    filter(stop - entry > 1e-6)
  fit2 <- function(dd, set) bind_rows(
    ci(coxph(Surv(entry, stop, ev) ~ carrier + sex_at_birth, data = dd), "carrier") |> mutate(model = "carrier-only"),
    ci(coxph(Surv(entry, stop, ev) ~ carrier + Z_PGS + sex_at_birth, data = dd), "carrier") |> mutate(model = "joint")) |>
    mutate(set = set, carrier_events = suppress(sum(dd$ev == 1 & dd$carrier == 1)))
  bind_rows(fit2(d, "primary"), fit2(dc, "censored 2022-12-01 (before AoU result return)")) |>
    mutate(outcome = label, carrier_cases_first_coded_after_2022_12_13 = suppress(n_after), .before = 1) |>
    mutate(across(c(HR, lo, hi), r3)) |> select(-term)
})
report_table(ror, "Return-of-results calendar sensitivity")

# ---- sensitivity: African-enriched MYBPC3 / MYH7 variants as non-carriers ----
# 11-47333189-C-G (MYBPC3) and 14-23424842-C-T (MYH7); carriers of these with no
# other P/LP variant are recoded as non-carriers (00d_ttn_reclass.R, sens_mybpc3_myh7_only).
sens <- pmap_dfr(specs, function(label, outcome, age_col, pgs) {
  map_dfr(c("all", "afr"), function(a) {
    base <- if (a == "all") cohort else cohort |> filter(genetic_ancestry == a)
    map_dfr(c("primary", "MYBPC3/MYH7 variants recoded non-carrier"), function(set) {
      df <- if (set == "primary") base else base |> mutate(carrier = if_else(sens_mybpc3_myh7_only == 1, 0L, as.integer(carrier)))
      d <- prep(df, outcome, age_col, pgs)
      nc <- sum(d$ev == 1 & d$carrier == 1)
      if (nc < MIN_CELL) return(tibble(outcome = label, ancestry = a, set = set, carrier_events = suppress(nc)))
      bind_rows(
        ci(coxph(Surv(entry, stop, ev) ~ carrier + sex_at_birth, data = d), "carrier") |> mutate(model = "carrier-only"),
        ci(coxph(Surv(entry, stop, ev) ~ carrier + Z_PGS + sex_at_birth, data = d), "carrier") |> mutate(model = "joint")) |>
        mutate(outcome = label, ancestry = a, set = set, carrier_events = suppress(nc), .before = 1) |>
        mutate(across(c(HR, lo, hi), r3)) |> select(-term)
    })
  })
})
report_table(sens, "Sensitivity: MYBPC3 11-47333189-C-G / MYH7 14-23424842-C-T carriers recoded as non-carriers")
report("done")
source("tools/coarsen_60.R")  # complementary suppression of non-primary counts
