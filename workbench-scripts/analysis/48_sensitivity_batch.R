# 48_sensitivity_batch.R
# Purpose: Batch of hazard-scale sensitivity analyses: relatedness, SCN5A-only carriers, DCM definition (the broader definition, ICD-9-CM 425.4 or ICD-10-CM I42.0, in the full cohort and in the ICD-10-CM window, and I42.0 alone in the ICD-10-CM window), cardiometabolic adjustment, penetrance with the all-EHR-linked cohort and CDR truncation combined, multiple testing.
# Reported in: Tables S5c, S5d, S5e and S8c
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/48_sensitivity_batch.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(tibble)
  library(stringr); library(readr)
  library(survival); library(rms); library(data.table); library(readxl)
})

source("tools/aou_report.R")
source("tools/surv_helpers.R")

MIN_EVENTS <- MIN_CELL
EPS        <- 1e-6
PGS_LO     <- 50
PGS_HI     <- 95
ALPHA      <- 0.05

BACKUP <- Sys.getenv("CMP_BACKUP_DIR", unset = "cohort_inputs")
AUX    <- Sys.getenv("AOU_AUX_DIR", unset = "aou_aux")
V      <- "variants"

.results <- new.env(parent = emptyenv())
.results$log <- list()

note_item <- function(id, status, detail = "") {
  .results$log[[length(.results$log) + 1]] <-
    tibble(item = id, status = status, detail = substr(detail, 1, 400))
  report(sprintf("[%s] %s %s", id, status, detail))
}

run_item <- function(id, fn) {
  report("---- ", id, " ----")
  out <- try(fn(), silent = TRUE)
  if (inherits(out, "try-error")) {
    note_item(id, "FAILED", trimws(as.character(out)))
    return(invisible(NULL))
  }
  note_item(id, "OK")
  invisible(out)
}

check_anchor <- function(label, observed, expected, tol) {
  if (length(observed) != length(expected))
    stop(sprintf("ANCHOR FAIL %s: got %d values, expected %d",
                 label, length(observed), length(expected)))
  bad <- which(!is.finite(observed) | abs(observed - expected) > tol)
  if (length(bad))
    stop(sprintf("ANCHOR FAIL %s: observed %s vs expected %s (tol %s)",
                 label, paste(round(observed[bad], 4), collapse = "/"),
                 paste(expected[bad], collapse = "/"), tol))
  report("  anchor ok: ", label, " [", paste(round(observed, 4), collapse = " "), "]")
  invisible(TRUE)
}

.soft <- list()
soft_anchor <- function(label, observed, expected, tol) {
  ok <- all(is.finite(observed) & is.finite(expected) & abs(observed - expected) <= tol)
  .soft[[length(.soft) + 1]] <<- tibble(
    check = label, observed = paste(round(observed, 4), collapse = " "),
    expected = paste(round(expected, 4), collapse = " "), tol = tol,
    agrees = ok)
  report("  soft anchor ", if (ok) "ok: " else "DRIFT: ", label,
         " observed [", paste(round(observed, 4), collapse = " "),
         "] vs expected [", paste(round(expected, 4), collapse = " "), "]")
  invisible(ok)
}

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

cohort <- load_primary_cohort()
report("primary (QC-applied) cohort: ", nrow(cohort), " | carriers: ", sum(cohort$carrier))

OUTCOMES <- tribble(
  ~label,  ~outcome,              ~age_col,
  "ACHF",  "has_hf",              "age_hf",
  "NIHF",  "has_nonischemic_hf",  "age_hf",
  "NICM",  "has_cmp",             "age_cmp"
)

COLS <- list(carrier = "carrier", ancestry = "genetic_ancestry", sex = "sex_at_birth",
             enroll_age = "enroll_age", first_ehr = "first_ehr_age", fu_age = "FU_age",
             death_age = "death_age",
             pgs_pct = "percentile_MostSimilarPop_PGS_HF",
             pgs_z = "Z_MostSimilarPop_PGS_HF")

assert_cols <- function(df, needed, what) {
  miss <- setdiff(needed, names(df))
  if (length(miss)) stop(sprintf("COLUMN CONTRACT (%s): missing %s", what, paste(miss, collapse = ", ")))
  invisible(TRUE)
}
assert_cols(cohort, unlist(COLS, use.names = FALSE), "COLS")
assert_cols(cohort, unique(c(OUTCOMES$outcome, OUTCOMES$age_col)), "OUTCOMES")

ANC3    <- c("eur", "afr", "amr")
ANC_LAB <- c(eur = "European", afr = "African", amr = "Admixed American",
             eas = "East Asian", sas = "South Asian", mid = "Middle Eastern")
anc_label <- function(x) { y <- unname(ANC_LAB[as.character(x)]); ifelse(is.na(y), as.character(x), y) }

prep <- function(df, outcome, age_col, tag = "") {
  d  <- build_surv(df, outcome, age_col) |> filter(!is.na(.data[[COLS$sex]]))
  n0 <- nrow(d)
  d  <- d |> filter(stop - entry > EPS)
  if (nrow(d) < n0) report("  zero-length intervals dropped ", tag, ": ", suppress(n0 - nrow(d)))
  d
}

hr_row <- function(fit, term) {
  s <- summary(fit)$coefficients
  if (!term %in% rownames(s))
    return(tibble(HR = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_))
  se_col <- if ("robust se" %in% colnames(s)) "robust se" else "se(coef)"
  b <- s[term, "coef"]; se <- s[term, se_col]
  tibble(HR = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se),
         p = s[term, "Pr(>|z|)"])
}

carrier_hr <- function(df, outcome, age_col, term = COLS$carrier, tag = "") {
  d <- prep(df, outcome, age_col, tag)
  n_ev <- sum(d$status == 1L & d[[term]] == 1)
  if (n_ev < MIN_EVENTS)
    return(tibble(HR = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_,
                  n_events = sum(d$status == 1L), n_exposed_events = n_ev))
  f <- coxph(as.formula(sprintf("Surv(entry, stop, status == 1) ~ %s + %s", term, COLS$sex)),
             data = d)
  bind_cols(hr_row(f, term),
            tibble(n_events = sum(d$status == 1L), n_exposed_events = n_ev))
}

pmap_outcomes <- function(f) pmap_dfr(OUTCOMES, function(label, outcome, age_col) f(label, outcome, age_col))

spline_basis <- function(x, at) {
  kn   <- attr(rcspline.eval(x, nk = 3, inclx = TRUE), "knots")
  Ball <- rcspline.eval(c(x, at), knots = kn, inclx = TRUE)
  n    <- length(x)
  list(B = Ball[seq_len(n), , drop = FALSE],
       Bat = Ball[n + seq_along(at), , drop = FALSE],
       nb = ncol(Ball), bn = paste0("s", seq_len(ncol(Ball))))
}

km07 <- function(df, outcome, age_col, scheme, carrier_val = 1, cdr_col = NULL,
                 floor_age = 20) {
  d <- df
  if (!is.null(carrier_val)) d <- d |> filter(.data[[COLS$carrier]] == carrier_val)
  d <- d |> mutate(event = as.integer(.data[[outcome]]), event_age = .data[[age_col]])
  d <- switch(scheme,
    as_published       = d |> mutate(entry = .data[[COLS$enroll_age]],
                                     stop = coalesce(event_age, .data[[COLS$fu_age]])),
    entry_at_first_ehr = d |> mutate(entry = .data[[COLS$first_ehr]],
                                     stop = coalesce(event_age, .data[[COLS$fu_age]])),
    unconditional      = d |> mutate(entry = 18,
                                     stop = coalesce(event_age, .data[[COLS$fu_age]])),
    truncate_at_cdr    = d |> mutate(entry = .data[[COLS$enroll_age]],
                                     stop = coalesce(event_age, .data[[cdr_col]])),
    floor_pmax         = d |> mutate(entry = pmax(.data[[COLS$first_ehr]], floor_age),
                                     stop = coalesce(event_age, .data[[COLS$fu_age]])),
    stop("unknown scheme: ", scheme))
  d |>
    filter(stop > entry) |>
    mutate(event = if_else(stop > 90, 0L, coalesce(event, 0L)), stop = pmin(stop, 90)) |>
    filter(!is.na(entry), !is.na(stop), stop > entry)
}

cuminc_at <- function(fit, ages) {
  s <- summary(fit, times = ages, extend = TRUE)
  tibble(age = ages, cum_inc_pct = 100 * (1 - s$surv),
         lo = 100 * (1 - s$upper), hi = 100 * (1 - s$lower),
         n_at_risk = as.integer(s$n.risk))
}

age_at_cuminc <- function(fit, p = 0.10) {
  q <- quantile(fit, probs = p, conf.int = TRUE)
  c(est = unname(as.numeric(q$quantile)),
    lo  = unname(as.numeric(q$lower)),
    hi  = unname(as.numeric(q$upper)))
}

.cache <- new.env(parent = emptyenv())

qc_flagged <- local({
  data.table::fread(file.path(AUX, "qc/flagged_samples.tsv"), select = "s")$s
})

rdata_env <- function() {
  if (is.null(.cache$rd)) {
    e <- new.env()
    load(file.path(BACKUP, "phenotyping_intermediate_space.RData"), envir = e)
    .cache$rd <- e
  }
  .cache$rd
}

geno_full <- function() {
  if (is.null(.cache$geno)) {
    hdr <- names(fread("cache/genotype_matrix.csv", sep = "\t", nrows = 1))
    keep <- grep("^[0-9]+-", hdr, value = TRUE, invert = TRUE)
    .cache$geno <- fread("cache/genotype_matrix.csv", sep = "\t",
                         select = keep) |>
      as_tibble() |>
      filter(!person_id %in% qc_flagged)
  }
  .cache$geno
}

arrh_split <- function() {
  p <- "cache/arrhythmia_split.rds"
  if (!file.exists(p)) stop("no ", p, " - run analysis/06_arrhythmia_split.R first")
  readRDS(p)
}

cohort_all <- function() {
  if (is.null(.cache$call)) {
    e <- rdata_env()
    geno <- geno_full() |> select(person_id, genetic_ancestry, carrier)
    ca <- readRDS("cache/final_phen_df_full.rds") |>
      distinct(person_id, .keep_all = TRUE) |>
      inner_join(geno, by = "person_id") |>
      filter(!person_id %in% qc_flagged) |>
      mutate(across(starts_with("prev_"), ~ replace_na(.x, FALSE)))
    .cache$call <- ca
  }
  .cache$call
}

add_cdr_age <- function(df, cutoff) {
  df |> mutate(cdr_age = as.numeric(difftime(cutoff, date_of_birth, units = "days") / 365.25))
}

run_item("qc_relatedness", function() {
  rel_path <- file.path(AUX, "relatedness/samples_relatedness_flagged_samples.tsv")
  if (!file.exists(rel_path))
    stop("qc_relatedness REQUIRES ", rel_path, " (04_qc_sensitivity.R's relatedness list)")
  rel_flagged <- fread(rel_path, select = "sample_id")$sample_id

  cohort_pre_qc <- readRDS("cache/cohort.rds")
  sets <- list(
    all_samples     = cohort_pre_qc,
    primary          = cohort,
    related_excluded = cohort |> filter(!person_id %in% rel_flagged)
  )
  res <- imap_dfr(sets, function(d0, set_name) {
    pmap_outcomes(function(label, outcome, age_col)
      bind_cols(tibble(analysis_set = set_name, outcome = label),
                carrier_hr(d0, outcome, age_col, tag = paste(set_name, label))))
  })
  a <- res |> filter(analysis_set == "primary") |> arrange(match(outcome, OUTCOMES$label))
  check_anchor("qc_relatedness primary carrier HR (sex-adjusted, no PGS term)", a$HR, c(2.42, 2.69, 4.38), 0.02)
  twin(res, "carrier HR by analysis set hazard scale",
       "outputs/48_sensitivity_batch_qc_sensitivity_hr.csv")
})

scn5a_only_flag <- function(df) {
  gene_cols  <- grep("_carrier$", names(df), value = TRUE)
  other_gene <- setdiff(gene_cols, c("SCN5A_carrier", "DCM_carrier", "HCM_carrier", "ACM_carrier"))
  df |> mutate(scn5a_only = as.integer(SCN5A_carrier == 1 &
                                         rowSums(across(all_of(other_gene)), na.rm = TRUE) == 0))
}

run_item("scn5a_only", function() {
  d0 <- scn5a_only_flag(cohort)
  report("  SCN5A-only carriers: ", suppress(sum(d0$scn5a_only, na.rm = TRUE)))
  res <- bind_rows(
    pmap_outcomes(function(label, outcome, age_col)
      bind_cols(tibble(set = "full_cohort", outcome = label),
                carrier_hr(d0, outcome, age_col, tag = paste("full", label)))),
    pmap_outcomes(function(label, outcome, age_col)
      bind_cols(tibble(set = "scn5a_only_excluded", outcome = label),
                carrier_hr(filter(d0, scn5a_only == 0), outcome, age_col,
                           tag = paste("ex-scn5a", label))))
  )
  a <- res |> filter(set == "full_cohort") |> arrange(match(outcome, OUTCOMES$label))
  check_anchor("scn5a_only full-cohort carrier HR (sex-adjusted, no PGS term)", a$HR, c(2.42, 2.69, 4.38), 0.02)
  b <- res |> filter(set == "scn5a_only_excluded") |> arrange(match(outcome, OUTCOMES$label))
  soft_anchor("scn5a_only excluded-set HRs sit at or above the full-cohort HRs",
              as.numeric(all(b$HR >= a$HR - 0.01)), 1, 0)
  twin(res, "carrier HR with and without SCN5A only carriers",
       "outputs/48_sensitivity_batch_scn5a_exclusion_hr.csv")
})

run_item("dcm_definition", function() {
  assert_cols(cohort, c("has_dcm", "age_dcm", "Z_MostSimilarPop_PGS_DCM",
                        "date_of_birth", "last_ehr_date"), "dcm_definition")
  TRANSITION <- as.Date("2015-10-01")
  e <- rdata_env()
  dcm_occ <- get("dcm_omop_df", envir = e) |>
    transmute(person_id = as.numeric(person_id),
              code = trimws(as.character(source_concept_code)),
              dt = as.Date(substr(as.character(condition_start_datetime), 1, 10)))
  i420 <- dcm_occ |> filter(code == "I42.0", !is.na(dt)) |>
    group_by(person_id) |> summarise(first_i420 = min(dt), .groups = "drop")

  d0 <- cohort |>
    left_join(i420, by = "person_id") |>
    mutate(has_dcm_i420 = !is.na(first_i420),
           age_dcm_i420 = as.numeric(difftime(first_i420, date_of_birth, units = "days") / 365.25),
           icd10_window = as.Date(last_ehr_date) >= TRANSITION,
           Z_PGS_DCM    = Z_MostSimilarPop_PGS_DCM)
  if (!isTRUE(all.equal(sum(d0$has_dcm_i420 & !as.logical(d0$has_dcm_any)), 0)))
    report("  NOTE: ", suppress(sum(d0$has_dcm_i420 & !as.logical(d0$has_dcm_any))),
           " participants carry I42.0 but are not has_dcm - check the DCM code map")

  ARMS <- list(
    list(arm = "1_broad_full_cohort",   o = "has_dcm_any",   a = "age_dcm_any",       win = FALSE),
    list(arm = "2_broad_icd10_window",  o = "has_dcm_any",   a = "age_dcm_any",       win = TRUE),
    list(arm = "3_i420_only_icd10_window",  o = "has_dcm_i420",  a = "age_dcm_i420",  win = TRUE)
  )
  res <- map_dfr(ARMS, function(A) {
    d <- if (A$win) filter(d0, icd10_window) else d0
    d <- prep(d, A$o, A$a, A$arm) |> filter(!is.na(Z_PGS_DCM))
    n_ev <- sum(d$status == 1L); n_cev <- sum(d$status == 1L & d[[COLS$carrier]] == 1)
    if (n_cev < MIN_EVENTS) {
      report("  SUPPRESS ", A$arm, ": carrier events below ", MIN_EVENTS)
      return(tibble(arm = A$arm, n_events = n_ev, n_carrier_events = n_cev))
    }
    f <- coxph(as.formula(sprintf("Surv(entry, stop, status == 1) ~ %s + Z_PGS_DCM + %s",
                                  COLS$carrier, COLS$sex)), data = d)
    bind_cols(tibble(arm = A$arm),
              hr_row(f, COLS$carrier) |>
                rename(carrier_HR = HR, carrier_lo = lo, carrier_hi = hi, carrier_p = p),
              hr_row(f, "Z_PGS_DCM") |>
                rename(pgs_dcm_HR_per_SD = HR, pgs_lo = lo, pgs_hi = hi, pgs_p = p),
              tibble(n_events = n_ev, n_carrier_events = n_cev))
  })
  if ("carrier_HR" %in% names(res) &&
      all(c("2_broad_icd10_window", "3_i420_only_icd10_window") %in% res$arm))
    soft_anchor("dcm_definition definition effect: arm 3 carrier HR >= arm 2",
                as.numeric(isTRUE(res$carrier_HR[res$arm == "3_i420_only_icd10_window"] >=
                                    res$carrier_HR[res$arm == "2_broad_icd10_window"])), 1, 0)
  twin(res, "DCM definition sensitivity carrier and PGS DCM per SD HR",
       "outputs/48_sensitivity_batch_dcm_definition_hr.csv")
})

run_item("pgs_dcm_by_ancestry", function() {
  assert_cols(cohort, c("Z_MostSimilarPop_PGS_DCM", "has_dcm", "age_dcm"), "pgs_dcm_by_ancestry")
  res <- map_dfr(c("Overall", ANC3), function(a) {
    d0 <- if (a == "Overall") cohort else filter(cohort, .data[[COLS$ancestry]] == a)
    d <- prep(d0, "has_dcm", "age_dcm", paste("pgs_dcm_by_ancestry", a)) |>
      mutate(Z_PGS_DCM = Z_MostSimilarPop_PGS_DCM) |> filter(!is.na(Z_PGS_DCM))
    n_ev <- sum(d$status == 1L)
    if (n_ev < MIN_EVENTS) {
      report("  SUPPRESS pgs_dcm_by_ancestry ", a, ": events below ", MIN_EVENTS)
      return(tibble(ancestry = a, n_events = n_ev, suppressed = TRUE))
    }
    f <- coxph(as.formula(sprintf("Surv(entry, stop, status == 1) ~ Z_PGS_DCM + %s", COLS$sex)),
               data = d)
    bind_cols(tibble(ancestry = if (a == "Overall") a else anc_label(a)),
              hr_row(f, "Z_PGS_DCM"), tibble(n_events = n_ev, suppressed = FALSE))
  })
  twin(res, "PGS DCM per SD hazard ratio by ancestry",
       "outputs/48_sensitivity_batch_pgs_dcm_by_ancestry_hr.csv")
})

COMORB <- c("prev_htn", "prev_dm", "prev_hld", "prev_cad", "prev_valve")
covars_for <- function(label) if (label == "NIHF") setdiff(COMORB, "prev_cad") else COMORB

run_item("cardiometabolic_incident_only", function() {
  assert_cols(cohort, COMORB, "cardiometabolic_incident_only comorbidity flags")
  res <- pmap_outcomes(function(label, outcome, age_col) {
    cvs <- covars_for(label)
    d <- km07(cohort, outcome, age_col, "as_published", carrier_val = NULL) |>
      mutate(Z_PGS = .data[[COLS$pgs_z]]) |>
      filter(!is.na(Z_PGS), !is.na(.data[[COLS$sex]]))
    n_ev  <- sum(d$event == 1L)
    n_cev <- sum(d$event == 1L & d[[COLS$carrier]] == 1)
    if (n_cev < MIN_EVENTS) {
      report("  SUPPRESS cardiometabolic_incident_only ", label, ": carrier events below ", MIN_EVENTS)
      return(tibble(outcome = label, n_events = n_ev, n_carrier_events = n_cev))
    }
    f0 <- coxph(as.formula(sprintf("Surv(entry, stop, event == 1) ~ %s + Z_PGS + %s",
                                   COLS$carrier, COLS$sex)), data = d)
    f1 <- coxph(as.formula(sprintf("Surv(entry, stop, event == 1) ~ %s + Z_PGS + %s + %s",
                                   COLS$carrier, COLS$sex, paste(cvs, collapse = " + "))),
                data = d)
    lb <- function(f, t) unname(coef(f)[t])
    tibble(outcome = label,
           covariate_set = paste(cvs, collapse = "+"),
           n_events = n_ev, n_carrier_events = n_cev,
           carrier_HR_unadj = hr_row(f0, COLS$carrier)$HR,
           carrier_lo_unadj = hr_row(f0, COLS$carrier)$lo,
           carrier_hi_unadj = hr_row(f0, COLS$carrier)$hi,
           carrier_HR_adj   = hr_row(f1, COLS$carrier)$HR,
           carrier_lo_adj   = hr_row(f1, COLS$carrier)$lo,
           carrier_hi_adj   = hr_row(f1, COLS$carrier)$hi,
           carrier_pct_change_logHR =
             100 * (lb(f1, COLS$carrier) - lb(f0, COLS$carrier)) / lb(f0, COLS$carrier),
           pgs_HR_unadj = hr_row(f0, "Z_PGS")$HR,
           pgs_lo_unadj = hr_row(f0, "Z_PGS")$lo,
           pgs_hi_unadj = hr_row(f0, "Z_PGS")$hi,
           pgs_HR_adj   = hr_row(f1, "Z_PGS")$HR,
           pgs_lo_adj   = hr_row(f1, "Z_PGS")$lo,
           pgs_hi_adj   = hr_row(f1, "Z_PGS")$hi,
           pgs_pct_change_logHR =
             100 * (lb(f1, "Z_PGS") - lb(f0, "Z_PGS")) / lb(f0, "Z_PGS"))
  })
  r <- res |> arrange(match(outcome, OUTCOMES$label))
  if (all(abs(r$carrier_HR_unadj - c(2.42, 2.69, 4.38)) < 0.02, na.rm = TRUE))
    stop("ANCHOR FAIL cardiometabolic_incident_only: unadjusted HRs equal the primary delayed-entry values; ",
         "the incident-only restriction did not apply")
  report("  anchor ok: cardiometabolic_incident_only incident-only differs from the primary delayed-entry fit")
  twin(res, "cardiometabolic adjustment on the incident only subset",
       "outputs/48_sensitivity_batch_cardiometabolic_incident_only_hr.csv")
})

run_item("age_at_onset", function() {
  strata <- c(sort(unique(as.character(cohort[[COLS$ancestry]]))), "overall")
  res <- pmap_dfr(OUTCOMES, function(label, outcome, age_col) {
    map_dfr(strata, function(a) {
      d0 <- if (a == "overall") cohort else filter(cohort, .data[[COLS$ancestry]] == a)
      d  <- prep(d0, outcome, age_col, paste("age_at_onset", label, a))
      n_ev <- sum(d$status == 1L)
      if (n_ev < MIN_EVENTS) {
        report("  SUPPRESSED age_at_onset ", label, " / ", a, ": cases ", suppress(n_ev))
        return(tibble(outcome = label, ancestry = a, n_cases = n_ev, suppressed = TRUE))
      }
      fit <- survfit(Surv(entry, stop, status == 1) ~ 1, data = d)
      q50 <- quantile(fit, probs = 0.5, conf.int = TRUE)
      a10 <- age_at_cuminc(fit, 0.10)
      tibble(outcome = label, ancestry = a, n_cases = n_ev, suppressed = FALSE,
             median_age = unname(as.numeric(q50$quantile)),
             median_lo  = unname(as.numeric(q50$lower)),
             median_hi  = unname(as.numeric(q50$upper)),
             age_at_10pct = a10[["est"]], age10_lo = a10[["lo"]], age10_hi = a10[["hi"]])
    })
  })
  a <- res |> filter(outcome == "ACHF", ancestry %in% ANC3) |>
    arrange(match(ancestry, ANC3))
  check_anchor("age_at_onset ACHF age at 10% incidence eur/afr/amr", a$age_at_10pct,
               c(58.7, 43.3, 48.5), 0.6)
  twin(res, "age at first diagnosis by ancestry with CIs",
       "outputs/48_sensitivity_batch_age_at_onset_by_ancestry.csv")
})

pool_ancestry_exact <- function(anc, carrier) {
  anc <- as.character(anc)
  big <- names(sort(table(anc), decreasing = TRUE))[1]
  repeat {
    tab <- table(anc, carrier)
    smalls <- setdiff(rownames(tab)[apply(tab, 1, min) < MIN_CELL], big)
    if (!length(smalls)) break
    anc[anc %in% smalls] <- big
  }
  lab <- if (big == "eur") "European or other ancestries"
         else paste0(anc_label(big), " or other ancestries")
  ifelse(anc == big, lab, anc_label(anc))
}

run_item("table1_columns", function() {
  gen <- geno_full() |>
    transmute(person_id, genetic_ancestry, carrier = as.integer(carrier > 0))
  ehr <- cohort |> transmute(person_id, genetic_ancestry, carrier = as.integer(carrier > 0))

  n_gen <- nrow(gen); n_ehr <- nrow(ehr)
  report("  genotyped cohort (QC-clean): ", n_gen, " | EHR-linked: ", n_ehr)

  prev_ci <- function(k, n) { p <- k / n; se <- sqrt(p * (1 - p) / n)
    c(100 * p, 100 * max(0, p - 1.96 * se), 100 * min(1, p + 1.96 * se)) }
  g <- prev_ci(sum(gen$carrier), n_gen)
  cols_tbl <- bind_rows(
    tibble(arm = "genotyped", n_column = n_gen,
           n_carriers = NA_integer_,
           n_noncarriers = NA_integer_,
           carrier_prevalence_pct = g[1], carrier_prev_lo = g[2], carrier_prev_hi = g[3]),
    tibble(arm = "ehr_linked", n_column = n_ehr,
           n_carriers = sum(ehr$carrier), n_noncarriers = n_ehr - sum(ehr$carrier),
           carrier_prevalence_pct = 100 * mean(ehr$carrier),
           carrier_prev_lo = prev_ci(sum(ehr$carrier), n_ehr)[2],
           carrier_prev_hi = prev_ci(sum(ehr$carrier), n_ehr)[3])
  )

  anc_rows <- function(d, arm, counts_ok) {
    d <- d |> mutate(anc = pool_ancestry_exact(genetic_ancestry, carrier))
    tot <- nrow(d)
    out <- d |>
      group_by(ancestry = anc) |>
      summarise(n_stratum = n(), k = sum(carrier), .groups = "drop") |>
      mutate(arm = arm,
             pct_of_column = 100 * n_stratum / tot,
             carrier_prevalence_pct = 100 * k / n_stratum,
             carrier_prev_lo = 100 * pmax(0, k / n_stratum -
                                            1.96 * sqrt((k / n_stratum) * (1 - k / n_stratum) / n_stratum)),
             carrier_prev_hi = 100 * pmin(1, k / n_stratum +
                                            1.96 * sqrt((k / n_stratum) * (1 - k / n_stratum) / n_stratum)),
             n_carriers = if (counts_ok) k else NA_integer_,
             n_noncarriers = if (counts_ok) n_stratum - k else NA_integer_) |>
      select(arm, ancestry, n_stratum, n_carriers, n_noncarriers, pct_of_column,
             carrier_prevalence_pct, carrier_prev_lo, carrier_prev_hi)
    if (sum(out$n_stratum) != tot)
      stop("table1_columns DISCLOSURE: ", arm, " ancestry parts do not sum to the column total")
    out
  }
  anc_tbl <- bind_rows(anc_rows(gen, "genotyped", counts_ok = FALSE),
                       anc_rows(ehr, "ehr_linked", counts_ok = TRUE))

  e <- rdata_env()
  covered <- length(intersect(gen$person_id,
                              unique(as.numeric(readRDS("cache/final_phen_df_full.rds")$person_id))))
  report("  demographics coverage of the genotyped cohort: ",
         sprintf("%.1f%%", 100 * covered / n_gen),
         " - demographic and EHR-derived rows are NOT estimable for the genotyped column")

  ehr_rows <- cohort |>
    group_by(carrier = as.integer(carrier > 0)) |>
    summarise(n_column = n(),
              pct_female = 100 * mean(str_detect(tolower(as.character(.data[[COLS$sex]])), "^f"),
                                      na.rm = TRUE),
              q25_enroll_age = quantile(enroll_age, 0.25, na.rm = TRUE),
              q50_enroll_age = quantile(enroll_age, 0.50, na.rm = TRUE),
              q75_enroll_age = quantile(enroll_age, 0.75, na.rm = TRUE),
              q50_ehr_length_yr = quantile(EHR_length, 0.50, na.rm = TRUE),
              q50_followup_yr = quantile(FU_years, 0.50, na.rm = TRUE),
              pct_prev_htn = 100 * mean(prev_htn, na.rm = TRUE),
              pct_prev_dm  = 100 * mean(prev_dm, na.rm = TRUE),
              pct_prev_hld = 100 * mean(prev_hld, na.rm = TRUE),
              pct_prev_cad = 100 * mean(prev_cad, na.rm = TRUE),
              pct_has_hf   = 100 * mean(has_hf, na.rm = TRUE),
              pct_has_cmp  = 100 * mean(has_cmp, na.rm = TRUE),
              .groups = "drop") |>
    mutate(arm = "ehr_linked", .before = 1)

  report("  bounded Table 1 cells re-base to the pooled 'European or other ",
         "ancestries' row of the ancestry table, NOT to an exact European count: ",
         "returning both would resolve the non-European remainder by subtraction")

  twin(cols_tbl, "Table 1 column totals and carrier prevalence",
       "outputs/48_sensitivity_batch_table1_columns.csv")
  twin(anc_tbl, "Table 1 genetic ancestry rows pooled to sum exactly",
       "outputs/48_sensitivity_batch_table1_ancestry.csv")
  twin(ehr_rows, "Table 1 EHR derived rows EHR linked columns only",
       "outputs/48_sensitivity_batch_table1_ehr_rows.csv")
})

run_item("nicm_pgs_curve", function() {
  GRID <- seq(0, 100, by = 2)
  AT   <- c(GRID, PGS_LO)
  REF  <- length(GRID) + 1L
  spec <- OUTCOMES |> filter(label == "NICM")
  STRATA <- c(overall = "Overall", eur = "European",
              amr = "Admixed American", afr = "African")

  res <- map_dfr(names(STRATA), function(k) {
    d <- cohort
    if (k != "overall") d <- d |> filter(.data[[COLS$ancestry]] == k)
    d <- d |> mutate(pgs_pct = .data[[COLS$pgs_pct]]) |> filter(!is.na(pgs_pct))
    d <- prep(d, spec$outcome, spec$age_col, paste("nicm_pgs_curve", STRATA[[k]]))
    n_c <- sum(d$status == 1L & d[[COLS$carrier]] == 1)
    n_n <- sum(d$status == 1L & d[[COLS$carrier]] == 0)
    if (n_c < MIN_EVENTS) report("  SUPPRESS nicm_pgs_curve ", STRATA[[k]], " / Carrier: events below ", MIN_EVENTS)
    if (n_n < MIN_EVENTS) report("  SUPPRESS nicm_pgs_curve ", STRATA[[k]], " / Non-carrier: events below ", MIN_EVENTS)
    if (n_c < MIN_EVENTS && n_n < MIN_EVENTS) return(tibble())

    bs <- spline_basis(d$pgs_pct, at = AT)
    for (j in seq_len(bs$nb)) d[[bs$bn[j]]] <- bs$B[, j]
    fit <- try(coxph(as.formula(sprintf(
      "Surv(entry, stop, status == 1) ~ %s * (%s) + %s",
      COLS$carrier, paste(bs$bn, collapse = " + "), COLS$sex)), data = d), silent = TRUE)
    if (inherits(fit, "try-error")) { report("  MODEL FAILED ", STRATA[[k]]); return(tibble()) }

    bet <- coef(fit); Vc <- vcov(fit); nm <- names(bet)
    cell <- function(cv, gi) {
      v <- setNames(rep(0, length(bet)), nm)
      if (COLS$carrier %in% nm) v[COLS$carrier] <- cv
      for (kk in seq_len(bs$nb)) {
        if (bs$bn[kk] %in% nm) v[bs$bn[kk]] <- as.numeric(bs$Bat[gi, kk] - bs$Bat[REF, kk])
        it <- paste0(COLS$carrier, ":", bs$bn[kk])
        if (it %in% nm) v[it] <- cv * as.numeric(bs$Bat[gi, kk])
      }
      est <- sum(v * bet); se <- sqrt(as.numeric(t(v) %*% Vc %*% v))
      c(exp(est), exp(est - 1.96 * se), exp(est + 1.96 * se))
    }
    expand_grid(cv = c(if (n_n >= MIN_EVENTS) 0, if (n_c >= MIN_EVENTS) 1),
                gi = seq_along(GRID)) |>
      mutate(r = map2(cv, gi, ~ cell(.x, .y))) |>
      transmute(outcome = "NICM", ancestry = unname(STRATA[[k]]),
                carrier = if_else(cv == 1, "Carrier", "Non-carrier"),
                pgs_percentile = GRID[gi],
                HR = map_dbl(r, 1), lo = map_dbl(r, 2), hi = map_dbl(r, 3))
  }) |>
    mutate(across(c(HR, lo, hi), ~ round(.x, 4))) |>
    arrange(outcome, ancestry, carrier, pgs_percentile)

  a <- res |> filter(ancestry == "Overall", carrier == "Carrier", pgs_percentile == PGS_LO)
  check_anchor("nicm_pgs_curve NICM interaction-model carrier HR at the 50th percentile",
               a$HR, 5.11, 0.06)
  report("  curves: ", nrow(distinct(res, ancestry, carrier)), " | rows: ", nrow(res))
  twin(res, "NICM interaction form HR vs PGS percentile",
       "outputs/48_sensitivity_batch_figS2_nicm_interaction.csv", echo = FALSE)
})

run_item("ttn_reconciliation", function() {
  vcf <- fread(cmd = paste("zcat", shQuote(file.path(V, "final_plp_variant_curation_gene.vcf.gz"))),
               skip = "#CHROM", sep = "\t") |>
    as_tibble() |> rename(CHROM = `#CHROM`) |>
    mutate(gene = str_match(INFO, "GENE=([^;]+)")[, 2]) |>
    select(variant = ID, CHROM, POS, gene)
  ttn <- vcf |> filter(gene == "TTN")
  n_curated <- nrow(ttn)

  rd <- function(sheet) read_excel(file.path(V, "SAVI_report_manual curation.xlsx"), sheet = sheet) |>
    rename_with(~ str_replace_all(.x, "[^A-Za-z0-9_]", "_"))
  fp <- rd("Final P_LP variants")
  idc <- names(fp)[str_detect(names(fp), "CHR.POS.REF.ALT")][1]
  gnc <- names(fp)[str_detect(names(fp), "CAVA_GENE")][1]
  loc <- names(fp)[str_detect(names(fp), "CAVA_LOCATION")][1]
  ttn_ann <- tibble(variant = fp[[idc]], gene = fp[[gnc]], location = fp[[loc]]) |>
    filter(gene == "TTN") |>
    mutate(exon = as.integer(str_match(location, "^Ex(\\d+)")[, 2]),
           exon = coalesce(exon, as.integer(str_match(location, "^In(\\d+)")[, 2])),
           region = case_when(is.na(exon) ~ "unassigned",
                              exon >= 251 & exon <= 358 ~ "A-band (Ex251-358)",
                              TRUE ~ "non-A-band"))
  region_tbl <- ttn_ann |> count(region, name = "n_variants")
  ab  <- sum(region_tbl$n_variants[region_tbl$region == "A-band (Ex251-358)"])
  nab <- sum(region_tbl$n_variants[region_tbl$region == "non-A-band"])

  gcols <- names(fread("cache/genotype_matrix.csv", sep = "\t", nrows = 1))
  pos_cols <- tibble(col = grep("^2-[0-9]+-", gcols, value = TRUE)) |>
    mutate(pos = as.numeric(str_split_i(col, "-", 2))) |>
    filter(pos >= 178525989, pos <= 178830802)

  present  <- intersect(ttn$variant, gcols)
  in_window <- ttn |> mutate(pos = as.numeric(POS)) |>
    filter(pos >= 178525989, pos <= 178830802)
  absent   <- setdiff(ttn$variant, gcols)
  absent_tbl <- ttn |> filter(variant %in% absent) |>
    mutate(pos = as.numeric(POS),
           bucket = case_when(
             !(pos >= 178525989 & pos <= 178830802) ~ "outside the 09_ positional window",
             pos %in% pos_cols$pos ~ "position present, representation differs (ref/alt)",
             TRUE ~ "position absent from the genotype matrix (not called)"))

  gt <- fread("cache/genotype_matrix.csv", sep = "\t",
              select = unique(c("person_id", present))) |>
    filter(!person_id %in% qc_flagged)
  gt_analytic <- gt |> filter(person_id %in% cohort$person_id)
  with_carrier <- sum(vapply(present, function(v) sum(gt[[v]] > 0, na.rm = TRUE) > 0, logical(1)))
  with_carrier_analytic <- sum(vapply(present,
    function(v) sum(gt_analytic[[v]] > 0, na.rm = TRUE) > 0, logical(1)))

  res <- bind_rows(
    tibble(bucket = "curated P/LP TTN variants", n_variants = n_curated),
    tibble(bucket = "curated and in the 09_ positional window", n_variants = nrow(in_window)),
    tibble(bucket = "present as a genotype-matrix column", n_variants = length(present)),
    absent_tbl |> count(bucket, name = "n_variants"),
    tibble(bucket = "present with >= 1 carrier, genotyped cohort",
           n_variants = with_carrier),
    tibble(bucket = "present with 0 carriers, genotyped cohort",
           n_variants = length(present) - with_carrier),
    tibble(bucket = "present with >= 1 carrier, ANALYTIC cohort",
           n_variants = with_carrier_analytic),
    tibble(bucket = "present with 0 carriers, analytic cohort",
           n_variants = length(present) - with_carrier_analytic),
    region_tbl |> transmute(bucket = paste("curated,", region), n_variants)
  )
  acc <- length(present) + nrow(absent_tbl)
  if (acc != n_curated)
    stop("ttn_reconciliation reconciliation does not close: present + absent = ", acc, " vs curated ", n_curated)
  report("  reconciliation closes: present + absent = curated = ", n_curated)
  twin(res, "TTN variant reconciliation counts only",
       "outputs/48_sensitivity_batch_ttn_reconciliation.csv")
})

run_item("acm_threshold", function() {
  assert_cols(cohort, "ACM_carrier", "acm_threshold")
  ages <- c(45, 50, 55, 60, 65, 70)
  res <- pmap_dfr(OUTCOMES, function(label, outcome, age_col) {
    d <- prep(filter(cohort, ACM_carrier == 1), outcome, age_col, paste("acm_threshold", label))
    cum <- vapply(ages, function(a) sum(d$status == 1L & d$stop <= a), integer(1))
    ev  <- sort(d$stop[d$status == 1L])
    crossing <- if (length(ev) >= MIN_EVENTS) ev[MIN_EVENTS] else NA_real_
    tibble(outcome = label, age = ages,
           clears_threshold = if_else(cum >= MIN_EVENTS, ">=20", "<20"),
           age_reaching_20_events = round(crossing, 1))
  })
  twin(res, "ACM carrier cumulative event threshold by age",
       "outputs/48_sensitivity_batch_acm_threshold_probe.csv")
})

run_item("va_ca_composite", function() {
  sp <- arrh_split() |>
    select(person_id, has_vtach, has_arrest, age_vtach, age_arrest)
  d0 <- cohort |> left_join(sp, by = "person_id") |>
    mutate(across(c(has_vtach, has_arrest), ~ coalesce(.x, FALSE)),
           has_va_ca = has_vtach | has_arrest,
           age_va_ca = pmin(age_vtach, age_arrest, na.rm = TRUE))
  CLASSES <- c("Any CM" = "carrier", "DCM" = "DCM_carrier",
               "HCM" = "HCM_carrier", "ACM" = "ACM_carrier")
  assert_cols(d0, unname(CLASSES), "va_ca_composite gene-class flags")

  by_class <- function(outcome, age_col, label) {
    map_dfr(names(CLASSES), function(cl) {
      flag <- CLASSES[[cl]]
      d <- prep(filter(d0, .data[[flag]] == 1 | .data[[COLS$carrier]] == 0),
                outcome, age_col, paste(cl, label))
      n_class <- sum(d[[flag]] == 1, na.rm = TRUE)
      n_cases <- sum(d$status == 1L & d[[flag]] == 1, na.rm = TRUE)
      if (n_cases < MIN_EVENTS) {
        report("  SUPPRESS ", cl, " x ", label, ": events among class carriers below ", MIN_EVENTS)
        return(tibble(outcome = label, variant_class = cl, HR = NA_real_, lo = NA_real_,
                      hi = NA_real_, p = NA_real_, n_class_carriers = n_class,
                      n_class_cases = n_cases))
      }
      f <- coxph(as.formula(sprintf("Surv(entry, stop, status == 1) ~ %s + %s", flag, COLS$sex)),
                 data = d)
      pen <- d |> filter(.data[[flag]] == 1)
      sf  <- survfit(Surv(entry, stop, status == 1) ~ 1, data = pen)
      ci  <- cuminc_at(sf, c(50, 70)) |>
        mutate(n_events_by_age = map_int(age, ~ sum(pen$status == 1L & pen$stop <= .x)),
               across(c(cum_inc_pct, lo, hi),
                      ~ if_else(n_events_by_age < MIN_EVENTS | n_at_risk < MIN_EVENTS, NA_real_, .x)))
      bind_cols(tibble(outcome = label, variant_class = cl), hr_row(f, flag),
                tibble(n_class_carriers = n_class, n_class_cases = n_cases,
                       pen50 = ci$cum_inc_pct[1], pen50_lo = ci$lo[1], pen50_hi = ci$hi[1],
                       pen70 = ci$cum_inc_pct[2], pen70_lo = ci$lo[2], pen70_hi = ci$hi[2]))
    })
  }

  vt  <- by_class("has_vtach", "age_vtach", "Ventricular tachyarrhythmia")
  cmp <- by_class("has_va_ca", "age_va_ca", "Ventricular tachyarrhythmia or cardiac arrest")
  a <- vt |> arrange(match(variant_class, c("Any CM", "DCM", "HCM", "ACM")))
  check_anchor("va_ca_composite ventricular-only carrier HR by class (reproduces 39_)",
               a$HR, c(3.85, 3.64, 4.61, 3.59), 0.05)
  b <- cmp |> arrange(match(variant_class, c("Any CM", "DCM", "HCM", "ACM")))
  soft_anchor("va_ca_composite composite HRs sit at or slightly above ventricular-only",
              as.numeric(all(b$HR >= a$HR - 0.1, na.rm = TRUE)), 1, 0)
  res <- bind_rows(vt, cmp)
  twin(res, "ventricular arrhythmia or cardiac arrest composite carrier HR by class",
       "outputs/48_sensitivity_batch_va_or_ca_composite.csv")
})

run_item("penetrance_combined", function() {
  ca <- cohort_all()
  cdr_cutoff <- max(ca$last_ehr_date, na.rm = TRUE)
  report("  CDR cutoff (latest coded event in release): ", format(cdr_cutoff, "%Y-%m-%d"))
  ca  <- add_cdr_age(ca, cdr_cutoff)
  coh <- add_cdr_age(cohort, cdr_cutoff)

  arms <- tribble(
    ~scheme,                             ~df,  ~sch,
    "as_published",                      "c",  "as_published",
    "entry_at_first_ehr",                "c",  "entry_at_first_ehr",
    "unconditional",                     "c",  "unconditional",
    "truncate_at_cdr",                   "c",  "truncate_at_cdr",
    "all_ehr_linked",                    "a",  "as_published",
    "all_ehr_linked_and_cdr_truncated",  "a",  "truncate_at_cdr"
  )
  res <- pmap_dfr(OUTCOMES, function(label, outcome, age_col) {
    pmap_dfr(arms, function(scheme, df, sch) {
      d <- km07(if (df == "a") ca else coh, outcome, age_col, sch,
                carrier_val = 1, cdr_col = "cdr_age")
      fit <- survfit(Surv(entry, stop, event) ~ 1, data = d)
      cuminc_at(fit, c(50, 70)) |>
        mutate(outcome = label, scheme = scheme, .before = 1)
    })
  })

  A <- "outputs/07_penetrance_sensitivity__penetrance_at_age_50_by_scheme.csv"
  if (file.exists(A)) {
    ref <- read_csv(A, skip = 4, show_col_types = FALSE) |>
      transmute(outcome, scheme, expected = as.numeric(cum_inc_pct))
    chk <- res |> filter(age == 50) |> inner_join(ref, by = c("outcome", "scheme"))
    check_anchor("penetrance_combined the five single-change arms reproduce 07_'s age-50 table",
                 chk$cum_inc_pct, chk$expected, 0.15)
  } else {
    stop("penetrance_combined REQUIRES ", A, " to anchor the single-change arms - it is absent")
  }
  new50 <- res |> filter(scheme == "all_ehr_linked_and_cdr_truncated", age == 50)
  soft_anchor("penetrance_combined combined arm falls at or below the all_ehr_linked arm",
              as.numeric(all(new50$cum_inc_pct <=
                               res$cum_inc_pct[res$scheme == "all_ehr_linked" & res$age == 50] + 0.5)),
              1, 0)
  twin(res, "penetrance with all EHR linked participants and CDR truncation applied together",
       "outputs/48_sensitivity_batch_combined_entry_changes.csv")
})

run_item("nicm_competing_risks", function() {
  spec <- OUTCOMES |> filter(label == "NICM")
  d <- cohort |> mutate(pgs_pct = .data[[COLS$pgs_pct]]) |> filter(!is.na(pgs_pct))
  d <- prep(d, spec$outcome, spec$age_col, "nicm_competing_risks")
  bs <- spline_basis(d$pgs_pct, at = c(PGS_LO, PGS_HI))
  for (j in seq_len(bs$nb)) d[[bs$bn[j]]] <- bs$B[, j]
  rhs <- paste(bs$bn, collapse = " + ")

  add <- coxph(as.formula(sprintf("Surv(entry, stop, status == 1) ~ %s + %s + %s",
                                  COLS$carrier, rhs, COLS$sex)), data = d)
  int <- coxph(as.formula(sprintf("Surv(entry, stop, status == 1) ~ %s * (%s) + %s",
                                  COLS$carrier, rhs, COLS$sex)), data = d)
  p_cs <- anova(add, int)[2, "Pr(>|Chi|)"]
  check_anchor("nicm_competing_risks cause-specific spline LRT p", p_cs, 7.5e-4, 4e-4)

  strat_cs <- function(cv) {
    ds <- d |> filter(.data[[COLS$carrier]] == cv, !is.na(Z_PGS))
    n_ev <- sum(ds$status == 1L)
    if (n_ev < MIN_EVENTS) return(tibble(HR = NA_real_, lo = NA_real_, hi = NA_real_,
                                         p = NA_real_, n_events = n_ev))
    f <- coxph(as.formula(sprintf("Surv(entry, stop, status == 1) ~ Z_PGS + %s", COLS$sex)),
               data = ds)
    bind_cols(hr_row(f, "Z_PGS"), tibble(n_events = n_ev))
  }

  aj <- map_dfr(c(0, 1), function(cv) {
    ds <- d |> filter(.data[[COLS$carrier]] == cv) |>
      mutate(ev = factor(status, levels = 0:2, labels = c("censor", "nicm", "death")))
    if (sum(ds$status == 1L) < MIN_EVENTS)
      return(tibble(carrier = cv, age = c(50, 70), aj_risk_pct = NA_real_))
    sf <- try(survfit(Surv(entry, stop, ev) ~ 1, data = ds, id = person_id), silent = TRUE)
    if (inherits(sf, "try-error")) {
      report("  Aalen-Johansen FAILED for carrier=", cv, ": ", trimws(as.character(sf)))
      return(tibble(carrier = cv, age = c(50, 70), aj_risk_pct = NA_real_))
    }
    s  <- summary(sf, times = c(50, 70), extend = TRUE)
    j  <- which(colnames(s$pstate) == "nicm")
    if (!length(j)) return(tibble(carrier = cv, age = c(50, 70), aj_risk_pct = NA_real_))
    tibble(carrier = cv, age = c(50, 70), aj_risk_pct = 100 * s$pstate[, j])
  })

  n_comp <- sum(d$status == 2L)
  n_etime <- length(unique(d$stop[d$status == 1L]))
  fg_cells <- as.numeric(n_comp) * as.numeric(n_etime)
  fg_rows <- tibble()
  p_fg <- NA_real_
  fg_grid <- NA_real_
  if (fg_cells > 8e6) {
    fg_grid <- 0.25
    report("  Fine-Gray: the exact subdistribution risk set would expand to about ",
           signif(fg_cells, 3), " rows, beyond this VM. Re-attempting on a ",
           fg_grid, "-year age grid; the cause-specific arm is unaffected.")
  }
  {
    dfg <- d |>
      select(person_id, entry, stop, status, all_of(c(COLS$carrier, COLS$sex, "Z_PGS")),
             all_of(bs$bn))
    if (!is.na(fg_grid)) {
      dfg <- dfg |>
        mutate(entry = floor(entry / fg_grid) * fg_grid,
               stop  = ceiling(stop / fg_grid) * fg_grid) |>
        filter(stop > entry)
      report("  Fine-Gray on the ", fg_grid, "-year grid: ",
             length(unique(dfg$stop[dfg$status == 1L])), " distinct event times")
    }
    dfg <- dfg |>
      filter(!is.na(Z_PGS), !is.na(.data[[COLS$sex]])) |>
      mutate(ev = factor(status, levels = 0:2, labels = c("censor", "nicm", "death")))
    fgres <- try({
      fg <- finegray(Surv(entry, stop, ev) ~ ., data = dfg, etype = "nicm", id = person_id)
      addg <- coxph(as.formula(sprintf("Surv(fgstart, fgstop, fgstatus) ~ %s + %s + %s",
                                       COLS$carrier, rhs, COLS$sex)),
                    weights = fgwt, data = fg, cluster = person_id, robust = TRUE)
      intg <- coxph(as.formula(sprintf("Surv(fgstart, fgstop, fgstatus) ~ %s * (%s) + %s",
                                       COLS$carrier, rhs, COLS$sex)),
                    weights = fgwt, data = fg, cluster = person_id, robust = TRUE)
      it <- grep(paste0("^", COLS$carrier, ":"), names(coef(intg)), value = TRUE)
      if (!length(it)) stop("no interaction terms in the Fine-Gray fit")
      b <- coef(intg)[it]; Vb <- vcov(intg)[it, it, drop = FALSE]
      wald <- as.numeric(t(b) %*% solve(Vb) %*% b)
      p_fg <- pchisq(wald, df = length(it), lower.tail = FALSE)
      list(fg = fg, wald = wald, df = length(it), p = p_fg)
    }, silent = TRUE)
    if (inherits(fgres, "try-error")) {
      report("  Fine-Gray FAILED: ", gsub("[\r\n]+", " ", trimws(as.character(fgres))),
             " - the cause-specific arm and the Aalen-Johansen contrasts still stand")
    } else {
      fg <- fgres$fg
      p_fg <- fgres$p
      report("  Fine-Gray interaction Wald chisq = ", round(fgres$wald, 3),
             " on ", fgres$df, " df")
      arm_lab <- if (is.na(fg_grid)) "fine_gray" else
        paste0("fine_gray_", fg_grid, "y_age_grid")
      fg_rows <- map_dfr(c(0, 1), function(cv) {
        ds <- fg |> filter(.data[[COLS$carrier]] == cv)
        f <- coxph(as.formula(sprintf("Surv(fgstart, fgstop, fgstatus) ~ Z_PGS + %s", COLS$sex)),
                   weights = fgwt, data = ds, cluster = person_id, robust = TRUE)
        bind_cols(tibble(arm = arm_lab, carrier = cv, interaction_p = p_fg), hr_row(f, "Z_PGS"),
                  tibble(n_events = as.integer(sum(ds$fgstatus == 1))))
      })
      report("  Fine-Gray fitted (", arm_lab, "); subdistribution interaction p = ",
             signif(p_fg, 3))
    }
  }

  res <- bind_rows(
    bind_cols(tibble(arm = "cause_specific", carrier = 0, interaction_p = p_cs), strat_cs(0)),
    bind_cols(tibble(arm = "cause_specific", carrier = 1, interaction_p = p_cs), strat_cs(1)),
    fg_rows
  ) |>
    mutate(interaction_test = if_else(arm == "cause_specific",
                                      "2-df spline LRT",
                                      "2-df Wald on the interaction block, robust variance")) |>
    left_join(aj |> pivot_wider(names_from = age, values_from = aj_risk_pct,
                                names_prefix = "aj_risk_pct_age"),
              by = "carrier")
  twin(res, "NICM interaction under competing risks",
       "outputs/48_sensitivity_batch_nicm_competing_risks.csv")
})

run_item("pgs_within_strata_by_ancestry", function() {
  res <- pmap_dfr(OUTCOMES, function(label, outcome, age_col) {
    map_dfr(c("Overall", ANC3), function(a) {
      d0 <- if (a == "Overall") cohort else filter(cohort, .data[[COLS$ancestry]] == a)
      d  <- prep(d0, outcome, age_col, paste("pgs_within_strata_by_ancestry", label, a)) |> filter(!is.na(Z_PGS))
      lab <- if (a == "Overall") a else anc_label(a)
      p_lrt <- NA_real_
      if (sum(d$status == 1L & d[[COLS$carrier]] == 1) >= MIN_EVENTS) {
        f_add <- coxph(as.formula(sprintf("Surv(entry, stop, status == 1) ~ %s + Z_PGS + %s",
                                          COLS$carrier, COLS$sex)), data = d)
        f_int <- coxph(as.formula(sprintf("Surv(entry, stop, status == 1) ~ %s * Z_PGS + %s",
                                          COLS$carrier, COLS$sex)), data = d)
        p_lrt <- anova(f_add, f_int)[2, "Pr(>|Chi|)"]
      }
      map_dfr(c(0, 1), function(cv) {
        ds <- d |> filter(.data[[COLS$carrier]] == cv)
        n_ev <- sum(ds$status == 1L)
        if (n_ev < MIN_EVENTS) {
          report("  SUPPRESSED pgs_within_strata_by_ancestry ", label, " / ", lab, " / carrier=", cv,
                 ": events ", suppress(n_ev))
          return(tibble(outcome = label, ancestry = lab, carrier = cv,
                        n_events = n_ev, suppressed = TRUE, p_interaction_lrt = p_lrt))
        }
        f <- coxph(as.formula(sprintf("Surv(entry, stop, status == 1) ~ Z_PGS + %s", COLS$sex)),
                   data = ds)
        bind_cols(tibble(outcome = label, ancestry = lab, carrier = cv),
                  hr_row(f, "Z_PGS") |> rename(HR_per_SD_PGS = HR),
                  tibble(n_events = n_ev, suppressed = FALSE, p_interaction_lrt = p_lrt))
      })
    })
  })
  a <- res |> filter(outcome == "NICM", ancestry == "Overall") |> arrange(carrier)
  check_anchor("pgs_within_strata_by_ancestry NICM pooled per-SD PGS HR (non-carrier, carrier)",
               a$HR_per_SD_PGS, c(1.2743, 1.0459), 0.02)
  check_anchor("pgs_within_strata_by_ancestry NICM pooled 1-df interaction LRT p", a$p_interaction_lrt[1], 3.83e-4, 1e-4)
  twin(res, "per SD PGS hazard ratio within carrier strata by ancestry",
       "outputs/48_sensitivity_batch_pgs_within_strata_by_ancestry.csv")
})

FLOOR <- 20

run_item("entry_arms", function() {
  need <- c("first_ehr_age_ge_18", "first_ehr_age_ge_20")
  have_adult <- all(need %in% names(cohort))
  if (!have_adult)
    report("  ADULT-18 ARM NOT RUN: ", paste(need, collapse = " / "),
           " are absent and cannot be derived from the workbench cache; ",
           "the first-adult-record arm is run by 50_pull_first_adult_ehr.py and 51_join_first_adult_ehr.R. ",
           "max(first_ehr_age, floor) is NOT substituted.")

  pops <- list(all = function(d) d,
               carriers = function(d) filter(d, .data[[COLS$carrier]] == 1))

  estA <- function(d0, outcome, age_col, tag) {
    d <- prep(d0, outcome, age_col, tag)
    if (sum(d$status == 1L) < MIN_EVENTS) return(NULL)
    fit <- survfit(Surv(entry, stop, status == 1) ~ 1, data = d)
    list(fit = fit, ages = cuminc_at(fit, c(50, 60, 70)))
  }
  estB <- function(d0, outcome, age_col, scheme) {
    d <- km07(d0, outcome, age_col, scheme, carrier_val = NULL)
    if (sum(d$event == 1L) < MIN_EVENTS) return(NULL)
    fit <- survfit(Surv(entry, stop, event) ~ 1, data = d)
    list(fit = fit, ages = cuminc_at(fit, c(50, 60, 70)))
  }

  ARMS <- tibble(
    arm = c("main", "main", "incident_only", "floor20_pmax_verification"),
    estimator = c("delayed_entry_cause_specific", "km_penetrance",
                  "km_penetrance", "km_penetrance"),
    scheme = c(NA, "entry_at_first_ehr", "as_published", "floor_pmax"))

  res <- pmap_dfr(OUTCOMES, function(label, outcome, age_col) {
    imap_dfr(pops, function(pfn, pop) {
      pmap_dfr(ARMS, function(arm, estimator, scheme) {
        map_dfr(c("Overall", ANC3), function(anc) {
          d0 <- if (anc == "Overall") cohort else filter(cohort, .data[[COLS$ancestry]] == anc)
          d0 <- pfn(d0)
          tag <- paste(label, pop, arm, anc)
          r <- if (estimator == "delayed_entry_cause_specific")
                 estA(d0, outcome, age_col, tag) else estB(d0, outcome, age_col, scheme)
          lab <- if (anc == "Overall") anc else anc_label(anc)
          if (is.null(r)) {
            report("  SUPPRESSED entry_arms ", tag, ": events below ", MIN_EVENTS)
            return(tibble(outcome = label, population = pop, arm = arm,
                          estimator = estimator, ancestry = lab, suppressed = TRUE))
          }
          a10 <- age_at_cuminc(r$fit, 0.10)
          tibble(outcome = label, population = pop, arm = arm, estimator = estimator,
                 ancestry = lab, suppressed = FALSE,
                 age_at_10pct = a10[["est"]], age10_lo = a10[["lo"]], age10_hi = a10[["hi"]],
                 cum_inc_50 = r$ages$cum_inc_pct[1], ci50_lo = r$ages$lo[1], ci50_hi = r$ages$hi[1],
                 cum_inc_60 = r$ages$cum_inc_pct[2], ci60_lo = r$ages$lo[2], ci60_hi = r$ages$hi[2],
                 cum_inc_70 = r$ages$cum_inc_pct[3], ci70_lo = r$ages$lo[3], ci70_hi = r$ages$hi[3])
        })
      })
    })
  })

  pick <- function(pop, armv, est, col) {
    r <- res[!is.na(res$population) & res$population == pop & res$arm == armv &
               res$estimator == est & res$ancestry == "Overall", , drop = FALSE]
    r <- r[order(match(r$outcome, OUTCOMES$label)), , drop = FALSE]
    if (!col %in% names(r)) return(rep(NA_real_, nrow(r)))
    r[[col]]
  }
  a1 <- res |> filter(population == "all", arm == "main",
                      estimator == "delayed_entry_cause_specific", outcome == "ACHF",
                      ancestry %in% anc_label(ANC3)) |>
    arrange(match(ancestry, anc_label(ANC3)))
  check_anchor("entry_arms whole-cohort ACHF age at 10% (15_)", a1$age_at_10pct,
               c(58.7, 43.3, 48.5), 0.6)
  check_anchor("entry_arms carriers, main arm vs 07_ entry_at_first_ehr",
               pick("carriers", "main", "km_penetrance", "cum_inc_50"),
               c(27.1, 23.2, 31.6), 1.0)
  check_anchor("entry_arms carriers, incident-only vs 07_ as_published",
               pick("carriers", "incident_only", "km_penetrance", "cum_inc_50"),
               c(24.6, 17.5, 30.7), 1.5)
  check_anchor("entry_arms carriers, age-20 floor verification",
               pick("carriers", "floor20_pmax_verification", "km_penetrance", "cum_inc_50"),
               c(24.9, 20.9, 25.2), 1.0)

  contrast <- pmap_dfr(OUTCOMES, function(label, outcome, age_col) {
    imap_dfr(pops, function(pfn, pop) {
      pmap_dfr(ARMS, function(arm, estimator, scheme) {
        d0 <- pfn(filter(cohort, .data[[COLS$ancestry]] %in% c("eur", "afr")))
        d <- if (estimator == "delayed_entry_cause_specific")
               prep(d0, outcome, age_col, paste("contrast", label, pop, arm)) |>
                 mutate(ev = as.integer(status == 1L))
             else km07(d0, outcome, age_col, scheme, carrier_val = NULL) |>
                 mutate(ev = as.integer(event == 1L))
        d <- d |> mutate(anc = factor(.data[[COLS$ancestry]], levels = c("eur", "afr")))
        if (sum(d$ev) < MIN_EVENTS || sum(d$ev & d$anc == "afr") < MIN_EVENTS)
          return(tibble(outcome = label, population = pop, arm = arm,
                        estimator = estimator, suppressed = TRUE))
        f <- coxph(as.formula(sprintf("Surv(entry, stop, ev == 1) ~ anc + %s", COLS$sex)),
                   data = d)
        bind_cols(tibble(outcome = label, population = pop, arm = arm, estimator = estimator),
                  hr_row(f, "ancafr") |>
                    rename(HR_afr_vs_eur = HR), tibble(suppressed = FALSE))
      })
    })
  })

  twin(res, "penetrance and age at onset by arm and ancestry",
       "outputs/48_sensitivity_batch_arms_by_ancestry.csv", echo = FALSE)
  twin(contrast, "African vs European hazard ratio by arm",
       "outputs/48_sensitivity_batch_ancestry_contrast_by_arm.csv")
  if (!have_adult)
    note_item("entry_arms_adult18", "BLOCKED",
              "needs first coded record at age >= 18 from BigQuery; no approximation substituted")
})

run_item("early_events", function() {
  e <- rdata_env()
  occ <- function(obj) get(obj, envir = e) |>
    transmute(person_id = as.numeric(person_id),
              dt = as.Date(substr(as.character(condition_start_datetime), 1, 10)),
              type_id = condition_type_concept_id,
              status_id = condition_status_concept_id,
              visit = as.character(visit_occurrence_concept_name),
              code = trimws(as.character(source_concept_code)))

  TRAIL <- tribble(~label, ~outcome,  ~age_col,  ~obj,
                   "ACHF", "has_hf",  "age_hf",  "hf_omop_df",
                   "NICM", "has_cmp", "age_cmp", "cmp_omop_df")

  cat("\n=== EARLY-EVENT REVIEW (run log only) ===\n")
  cat("Events first coded before age 30, by ancestry and carrier status.\n")
  cat("The columns to weigh are n_codes (1 = distrust), n_dates, the gap\n")
  cat("between the first two codes, the visit setting of the index code (an\n")
  cat("inpatient 'rule out cardiomyopathy' is coded as established under ICD-10-CM\n")
  cat("SII.H and is the main false-positive route at young ages), and whether the\n")
  cat("index code IS the first-ever EHR record (entry age = event age gives\n")
  cat("near-zero person-time with an event).\n\n")

  for (i in seq_len(nrow(TRAIL))) {
    lab <- TRAIL$label[i]
    o <- occ(TRAIL$obj[i])
    early <- cohort |>
      mutate(arm = if_else(carrier == 1, "carrier", "non-carrier"),
             ev = as.integer(.data[[TRAIL$outcome[i]]]),
             ev_age = .data[[TRAIL$age_col[i]]]) |>
      filter(ev == 1, !is.na(ev_age), ev_age < 30) |>
      select(person_id, arm, genetic_ancestry, ev_age, first_ehr_age, date_of_birth,
             enroll_age)
    det <- o |> filter(person_id %in% early$person_id) |>
      group_by(person_id) |>
      arrange(dt, .by_group = TRUE) |>
      summarise(n_codes = n(), n_dates = n_distinct(dt),
                first_dt = min(dt),
                gap_first_to_second_days = if (n() >= 2) as.numeric(sort(dt)[2] - sort(dt)[1]) else NA_real_,
                type_first3 = paste(head(type_id, 3), collapse = "|"),
                status_first3 = paste(head(status_id, 3), collapse = "|"),
                visit_index = first(visit),
                code_index = first(code),
                .groups = "drop")
    tab <- early |> left_join(det, by = "person_id") |>
      mutate(index_age = as.numeric(difftime(first_dt, date_of_birth, units = "days") / 365.25),
             prior_observation_days = round(365.25 * (ev_age - first_ehr_age)),
             index_is_first_ever_record = abs(ev_age - first_ehr_age) < 0.01) |>
      select(-person_id, -date_of_birth, -first_dt)
    cat("\n----- ", lab, ": events before age 30 -----\n", sep = "")
    print(as.data.frame(tab |> arrange(arm, genetic_ancestry, ev_age)))
  }

  cat("\nNOT AVAILABLE from the workbench cache, and needed for a fuller review\n")
  cat("of these events - each would take one OMOP pull:\n")
  cat("  * Tier A corroboration: transplant / LVAD / ICD / CRT-D / pacemaker /\n")
  cat("    endomyocardial biopsy procedure codes (procedure_occurrence)\n")
  cat("  * Tier B corroboration: loop diuretic, sacubitril/valsartan, digoxin, MRA,\n")
  cat("    beta blocker, ivabradine, hydralazine+ISDN, SGLT2i (drug_exposure)\n")
  cat("  * alternative etiology: Q20-Q28, G71.0x, I40.x/I41/B33.22, O90.3, I42.7\n")
  cat("    (condition_occurrence outside this study's concept sets)\n")
  cat("=== end early_events ===\n\n")
  report("early_events complete - detail written to the run log only")
  invisible(NULL)
})

run_item("multiple_testing", function() {
  files <- list.files("analysis", pattern = "\\.R$", full.names = TRUE)
  hits <- map_dfr(files, function(f) {
    ln <- readLines(f, warn = FALSE)
    i <- grep("carrier\\s*\\*|class_[A-Za-z_]+\\s*\\*|\\*\\s*rcs\\(|:\\s*Z_PGS|p_interaction", ln)
    if (!length(i)) return(tibble())
    tibble(script = basename(f), n_interaction_lines = length(i))
  })
  prov <- list.files("outputs", pattern = "__.*\\.csv$", full.names = TRUE)
  pvals <- unlist(map(prov, function(f) {
    h <- try(suppressWarnings(read_csv(f, skip = 4, show_col_types = FALSE,
                                       progress = FALSE)), silent = TRUE)
    if (inherits(h, "try-error")) return(numeric(0))
    cc <- grep("p_interaction|p_lrt", names(h), value = TRUE)
    if (!length(cc)) return(numeric(0))
    v <- suppressWarnings(as.numeric(unlist(h[cc])))
    v[!is.na(v)]
  }))
  n_tests <- length(unique(signif(pvals, 6)))
  report("  interaction p-values found in the provenance twins: ", length(pvals),
         " | distinct tests after de-duplication: ", n_tests)

  fam <- tibble(scripts_with_interaction_terms = nrow(hits),
                interaction_code_sites = sum(hits$n_interaction_lines),
                distinct_interaction_tests_shipped = n_tests,
                reported_family_size = 12,
                bonferroni_at_reported = 0.05 / 12,
                bonferroni_at_shipped_tests = 0.05 / max(1, n_tests),
                bonferroni_at_code_sites = 0.05 / max(1, sum(hits$n_interaction_lines)),
                sarcomeric_nicm_p = 4.7e-5) |>
    mutate(survives_reported = sarcomeric_nicm_p < bonferroni_at_reported,
           survives_shipped_tests = sarcomeric_nicm_p < bonferroni_at_shipped_tests,
           survives_code_sites = sarcomeric_nicm_p < bonferroni_at_code_sites)
  twin(fam, "multiple testing family size and corrected thresholds",
       "outputs/48_sensitivity_batch_multiple_testing_family.csv")
  twin(hits |> rename(interaction_code_sites = n_interaction_lines),
       "interaction code sites by script",
       "outputs/48_sensitivity_batch_interaction_sites_by_script.csv")

  schemes <- c("as_published", "entry_at_first_ehr", "unconditional", "truncate_at_cdr")
  ca <- cohort_all()
  coh <- add_cdr_age(cohort, max(ca$last_ehr_date, na.rm = TRUE))
  asserts <- pmap_dfr(OUTCOMES, function(label, outcome, age_col) {
    d0 <- prep(cohort, outcome, age_col, paste("assert", label))
    base <- tibble(outcome = label, scheme = "delayed_entry_build_surv",
                   entry_lt_exit_all = all(d0$entry < d0$stop),
                   event_within_interval = all(d0$stop[d0$status == 1L] > d0$entry[d0$status == 1L]),
                   no_person_time_before_entry = all(d0$stop > d0$entry),
                   n_events_total = sum(d0$status == 1L),
                   n_events_at_or_before_enrollment =
                     sum(d0$status == 1L & d0$stop <= d0[[COLS$enroll_age]], na.rm = TRUE))
    rest <- map_dfr(schemes, function(s) {
      d <- km07(coh, outcome, age_col, s, carrier_val = NULL, cdr_col = "cdr_age")
      tibble(outcome = label, scheme = s,
             entry_lt_exit_all = all(d$entry < d$stop),
             event_within_interval = all(d$stop[d$event == 1L] > d$entry[d$event == 1L]),
             no_person_time_before_entry = all(d$stop > d$entry),
             n_events_total = sum(d$event == 1L),
             n_events_at_or_before_enrollment =
               sum(d$event == 1L & d$stop <= d[[COLS$enroll_age]], na.rm = TRUE))
    })
    bind_rows(base, rest)
  })
  twin(asserts, "delayed entry implementation assertions",
       "outputs/48_sensitivity_batch_delayed_entry_assertions.csv")

  carriers <- cohort |> filter(.data[[COLS$carrier]] == 1)
  excl <- pmap_dfr(OUTCOMES, function(label, outcome, age_col) {
    d <- carriers |> mutate(is_case = coalesce(.data[[outcome]], FALSE),
                            ev_age = .data[[age_col]])
    n_ev <- sum(d$is_case & !is.na(d$ev_age))
    n_prev <- sum(d$is_case & !is.na(d$ev_age) & d$ev_age <= d[[COLS$enroll_age]])
    tibble(outcome = label,
           n_carrier_events_any_time = n_ev,
           n_carrier_events_prevalent_at_enrolment = n_prev,
           n_carrier_events_incident_after_enrolment = n_ev - n_prev,
           pct_of_events_discarded = round(100 * n_prev / n_ev, 1),
           note = "case = outcome FLAG, not merely a non-missing age column")
  })
  a <- excl |> filter(outcome == "ACHF")
  soft_anchor("multiple_testing the 73% figure reproduces on the ACHF carrier row",
              a$pct_of_events_discarded, 73.1, 0.5)
  twin(excl, "events excluded by the incident only design",
       "outputs/48_sensitivity_batch_events_excluded_corrected.csv")
})

if (length(.soft)) {
  soft_tbl <- bind_rows(.soft)
  twin(soft_tbl, "soft anchor checks", "outputs/48_sensitivity_batch_soft_anchors.csv")
}

summary_tbl <- bind_rows(.results$log)
twin(summary_tbl, "sensitivity batch item status", "outputs/48_sensitivity_batch_item_status.csv")
report("sensitivity batch complete: ",
       sum(summary_tbl$status == "OK"), " OK, ",
       sum(summary_tbl$status == "FAILED"), " failed, ",
       sum(summary_tbl$status == "BLOCKED"), " blocked, ",
       sum(summary_tbl$status %in% c("DROPPED", "WITHDRAWN")), " not run by design")
