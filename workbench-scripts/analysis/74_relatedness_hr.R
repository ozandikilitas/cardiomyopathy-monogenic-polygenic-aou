# 74_relatedness_hr.R
# Purpose: carrier-only cause-specific Cox HR (M1: carrier + sex; age time scale, delayed entry) with
#          All of Us relatedness-flagged samples excluded, next to the primary analytic cohort.
# Reported in: Table S5b
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/74_relatedness_hr.R
# Analytic cohort: load_primary_cohort() (264,294 / 2,502 carriers, TTN complex allele excluded).
# Outcomes ACHF, NIHF, NICM. Setup and helpers follow analysis/48_sensitivity_batch.R.
# The primary HRs are checked against the values of scripts 73 and 45 before output.
# Disclosure: aggregate only, every cell >= 20 or suppressed; arm counts within 20 of the primary
# count are shown as lower bounds (complementary suppression).

.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(tibble)
  library(stringr); library(readr)
  library(survival); library(rms); library(data.table); library(readxl)
})

source("tools/aou_report.R")
source("tools/surv_helpers.R")

MIN_EVENTS <- MIN_CELL     # 20; do not report an estimate resting on fewer events
EPS        <- 1e-6         # aeqSurv zero-length-interval tolerance (38/39/42/45)
PGS_LO     <- 50
PGS_HI     <- 95
ALPHA      <- 0.05

BACKUP <- Sys.getenv("CMP_BACKUP_DIR", unset = "cohort_inputs")
AUX    <- Sys.getenv("AOU_AUX_DIR", unset = "aou_aux")
V      <- "variants"

# =============================================================================
# Item bookkeeping
# =============================================================================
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

#' Hard anchor: stop this item if a recomputed value has drifted.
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

#' Soft anchor: a direction, not a number. Reported and recorded, never fatal.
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

#' Twin an output: provenance-stamped copy (skip = 4) + clean deliverable
#' (skip = 0). echo = FALSE saves both without echoing rows.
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

# =============================================================================
# Cohort + column contract
# =============================================================================
cohort <- load_primary_cohort()
report("primary (QC-applied) cohort: ", nrow(cohort), " | carriers: ", sum(cohort$carrier))
stopifnot(nrow(cohort) == 264294L, sum(cohort$carrier) == 2502L)

# NICM = has_cmp / age_cmp.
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

# =============================================================================
# Shared fitting harness (as in 45_hazard_scale_sensitivities.R)
# =============================================================================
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
  # A robust fit (the Fine-Gray arm) carries both SEs; the robust one is the
  # correct basis for its interval.
  se_col <- if ("robust se" %in% colnames(s)) "robust se" else "se(coef)"
  b <- s[term, "coef"]; se <- s[term, se_col]
  tibble(HR = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se),
         p = s[term, "Pr(>|z|)"])
}

#' PRIMARY carrier model (M1): carrier + sex, NO PGS term. The joint and additive
#' models give close but different values, so anchors name the model.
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

#' rcs(x, 3) basis evaluated at the data AND at contrast points, one call, fixed
#' knots - 38_/45_'s construction.
spline_basis <- function(x, at) {
  kn   <- attr(rcspline.eval(x, nk = 3, inclx = TRUE), "knots")
  Ball <- rcspline.eval(c(x, at), knots = kn, inclx = TRUE)
  n    <- length(x)
  list(B = Ball[seq_len(n), , drop = FALSE],
       Bat = Ball[n + seq_along(at), , drop = FALSE],
       nb = ncol(Ball), bn = paste0("s", seq_len(ncol(Ball))))
}

#' 07_'s KM construction (see 41_ header); `scheme` selects the entry/exit definition.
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

#' Cumulative incidence (%) with CI at fixed ages, from a KM/Aalen fit.
cuminc_at <- function(fit, ages) {
  s <- summary(fit, times = ages, extend = TRUE)
  tibble(age = ages, cum_inc_pct = 100 * (1 - s$surv),
         lo = 100 * (1 - s$upper), hi = 100 * (1 - s$lower),
         n_at_risk = as.integer(s$n.risk))
}

#' Age at which cumulative incidence first reaches p, with CI - 15_'s estimator
#' (survival:::quantile.survfit).
age_at_cuminc <- function(fit, p = 0.10) {
  q <- quantile(fit, probs = p, conf.int = TRUE)
  c(est = unname(as.numeric(q$quantile)),
    lo  = unname(as.numeric(q$lower)),
    hi  = unname(as.numeric(q$upper)))
}

# =============================================================================
# Lazy loaders for the sources the cohort frame does not carry
# =============================================================================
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

#' The full genotyped cohort (413,843 after QC), person-level: id, ancestry,
#' carrier and the per-gene carrier flags. No EHR columns exist for it.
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

#' cohort_all: every EHR-linked participant, without the >1-year-span filter.
#' 07_'s construction.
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

#' The CDR cutoff = latest coded event anywhere in the release (07_'s definition),
#' expressed as a per-participant age.
add_cdr_age <- function(df, cutoff) {
  df |> mutate(cdr_age = as.numeric(difftime(cutoff, date_of_birth, units = "days") / 365.25))
}

# =============================================================================
# S5b relatedness-flag exclusion (run at top level; the run_item() wrapper above is not used)
  rel_path <- file.path(AUX, "relatedness/samples_relatedness_flagged_samples.tsv")
  if (!file.exists(rel_path))
    stop("relatedness exclusion requires ", rel_path, " (04_qc_sensitivity.R's relatedness list)")
  rel_flagged <- fread(rel_path, select = "sample_id")$sample_id

  sets <- list(
    primary          = cohort,
    related_excluded = cohort |> filter(!person_id %in% rel_flagged)
  )
  res <- imap_dfr(sets, function(d0, set_name) {
    pmap_outcomes(function(label, outcome, age_col)
      bind_cols(tibble(analysis_set = set_name, outcome = label),
                carrier_hr(d0, outcome, age_col, tag = paste(set_name, label))))
  })
  a <- res |> filter(analysis_set == "primary") |> arrange(match(outcome, OUTCOMES$label))
  check_anchor("primary carrier HR (M1, no PGS term) = 73_/45_ values", a$HR, c(2.396, 2.664, 4.454), 0.005)
  # complementary suppression: the related-excluded arm is nested in primary; an arm
  # count within 20 of the primary count is replaced by a lower bound (>= 20 below, floor 10/100)
  lb <- function(n) { st <- ifelse(n >= 1000, 100, 10); paste0(">", format((n - 20) %/% st * st, big.mark = ",")) }
  pri <- res |> filter(analysis_set == "primary")
  res <- res |> left_join(pri |> select(outcome, p_ev = n_events, p_ex = n_exposed_events), by = "outcome") |>
    mutate(n_events = ifelse(analysis_set != "primary" & (p_ev - n_events) < 20, lb(n_events), format(n_events, big.mark = ",")),
           n_exposed_events = ifelse(analysis_set != "primary" & (p_ex - n_exposed_events) < 20, lb(n_exposed_events), format(n_exposed_events, big.mark = ","))) |>
    select(-p_ev, -p_ex)
  twin(res, "S5b relatedness excluded carrier HR hazard scale",
       "outputs/74_relatedness_hr.csv")


report("74 done")
