# 49_entry_time_and_arrhythmia_class.R
# Purpose: Entry-time sensitivity arms for penetrance and age at onset (including the strict first-adult-record arm from script 51),
#          the arrhythmia gene-class analysis, and supporting case-composition and Table 1 checks.
# Reported in: Table S8d (arrhythmia gene class); the other items are checks behind the text
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/49_entry_time_and_arrhythmia_class.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(purrr); library(tibble)
  library(stringr); library(survival); library(data.table)
})

source("tools/aou_report.R")
source("tools/surv_helpers.R")

MIN_EVENTS <- MIN_CELL
EPS        <- 1e-6
PGS_LO     <- 50
PGS_HI     <- 95
BACKUP <- Sys.getenv("CMP_BACKUP_DIR", unset = "cohort_inputs")
AUX    <- Sys.getenv("AOU_AUX_DIR", unset = "aou_aux")

.results <- new.env(parent = emptyenv()); .results$log <- list()
.soft <- list()

note_item <- function(id, status, detail = "") {
  .results$log[[length(.results$log) + 1]] <- tibble(item = id, status = status, detail = substr(detail, 1, 400))
  report(sprintf("[%s] %s %s", id, status, detail))
}
run_item <- function(id, fn) {
  report("---- ", id, " ----")
  out <- try(fn(), silent = TRUE)
  if (inherits(out, "try-error")) { note_item(id, "FAILED", trimws(as.character(out))); return(invisible(NULL)) }
  note_item(id, "OK"); invisible(out)
}
check_anchor <- function(label, observed, expected, tol) {
  if (length(observed) != length(expected))
    stop(sprintf("ANCHOR FAIL %s: got %d values, expected %d", label, length(observed), length(expected)))
  bad <- which(!is.finite(observed) | abs(observed - expected) > tol)
  if (length(bad)) stop(sprintf("ANCHOR FAIL %s: observed %s vs expected %s (tol %s)",
                                label, paste(round(observed[bad], 4), collapse = "/"),
                                paste(expected[bad], collapse = "/"), tol))
  report("  anchor ok: ", label, " [", paste(round(observed, 4), collapse = " "), "]"); invisible(TRUE)
}
soft_anchor <- function(label, observed, expected, tol) {
  ok <- all(is.finite(observed) & is.finite(expected) & abs(observed - expected) <= tol)
  .soft[[length(.soft) + 1]] <<- tibble(check = label, observed = paste(round(observed, 4), collapse = " "),
                                        expected = paste(round(expected, 4), collapse = " "), tol = tol, agrees = ok)
  report("  soft anchor ", if (ok) "ok: " else "DRIFT: ", label,
         " [", paste(round(observed, 4), collapse = " "), "] vs [", paste(round(expected, 4), collapse = " "), "]")
  invisible(ok)
}
twin <- function(df, label, clean_path, echo = TRUE) {
  if (echo) report_table(df, label) else { p <- save_table(df, label); report("  [saved]", p, "(", nrow(df), "rows, not echoed)") }
  write_gated_csv(df, clean_path); report("  [clean]", clean_path); invisible(df)
}

cohort <- load_primary_cohort()
report("primary (QC-applied) cohort: ", nrow(cohort), " | carriers: ", sum(cohort$carrier))

.adult_cache <- "cache/first_adult_ehr_age.rds"
if (file.exists(.adult_cache)) {
  .n0 <- nrow(cohort)
  .adult <- readRDS(.adult_cache) |>
    transmute(.pid = as.numeric(person_id), first_adult_ehr_age)
  cohort <- cohort |> mutate(.pid = as.numeric(person_id)) |>
    left_join(.adult, by = ".pid") |> select(-.pid)
  stopifnot(nrow(cohort) == .n0, !anyDuplicated(cohort$person_id))
  report("strict entry arm: first_adult_ehr_age attached (",
         sum(!is.na(cohort$first_adult_ehr_age)), " of ", nrow(cohort), " mapped)")
}

OUTCOMES <- tribble(
  ~label,  ~outcome,              ~age_col,
  "ACHF",  "has_hf",              "age_hf",
  "NIHF",  "has_nonischemic_hf",  "age_hf",
  "NICM",  "has_cmp",             "age_cmp"
)
SUBTYPES <- tribble(
  ~subtype, ~outcome, ~age_col,  ~carrier_col,  ~pgs_pct_col,
  "NICM",   "has_cmp", "age_cmp", "carrier",     "percentile_MostSimilarPop_PGS_HF",
  "HCM",    "has_hcm", "age_hcm", "HCM_carrier", "percentile_MostSimilarPop_PGS_HCM",
  "DCM",    "has_dcm", "age_dcm", "DCM_carrier", "percentile_MostSimilarPop_PGS_DCM"
)
COLS <- list(carrier = "carrier", ancestry = "genetic_ancestry", sex = "sex_at_birth",
             enroll_age = "enroll_age", first_ehr = "first_ehr_age", fu_age = "FU_age",
             death_age = "death_age", pgs_pct = "percentile_MostSimilarPop_PGS_HF",
             pgs_z = "Z_MostSimilarPop_PGS_HF")

assert_cols <- function(df, needed, what) {
  miss <- setdiff(needed, names(df))
  if (length(miss)) stop(sprintf("COLUMN CONTRACT (%s): missing %s", what, paste(miss, collapse = ", ")))
  invisible(TRUE)
}
assert_cols(cohort, unlist(COLS, use.names = FALSE), "COLS")
assert_cols(cohort, unique(c(OUTCOMES$outcome, OUTCOMES$age_col)), "OUTCOMES")
assert_cols(cohort, unique(c(SUBTYPES$outcome, SUBTYPES$age_col, SUBTYPES$carrier_col, SUBTYPES$pgs_pct_col)), "SUBTYPES")

ANC3    <- c("eur", "afr", "amr")
ANC_LAB <- c(eur = "European", afr = "African", amr = "Admixed American",
             eas = "East Asian", sas = "South Asian", mid = "Middle Eastern")
anc_label <- function(x) { y <- unname(ANC_LAB[as.character(x)]); ifelse(is.na(y), as.character(x), y) }

prep <- function(df, outcome, age_col, tag = "") {
  d  <- build_surv(df, outcome, age_col) |> filter(!is.na(.data[[COLS$sex]]))
  n0 <- nrow(d); d <- d |> filter(stop - entry > EPS)
  if (nrow(d) < n0) report("  zero-length intervals dropped ", tag, ": ", suppress(n0 - nrow(d)))
  d
}
hr_row <- function(fit, term) {
  s <- summary(fit)$coefficients
  if (!term %in% rownames(s)) return(tibble(HR = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_))
  se_col <- if ("robust se" %in% colnames(s)) "robust se" else "se(coef)"
  b <- s[term, "coef"]; se <- s[term, se_col]
  tibble(HR = exp(b), lo = exp(b - 1.96 * se), hi = exp(b + 1.96 * se), p = s[term, "Pr(>|z|)"])
}
cuminc_at <- function(fit, ages) {
  s <- summary(fit, times = ages, extend = TRUE)
  tibble(age = ages, cum_inc_pct = 100 * (1 - s$surv), lo = 100 * (1 - s$upper),
         hi = 100 * (1 - s$lower), n_at_risk = as.integer(s$n.risk))
}
age_at_cuminc <- function(fit, p = 0.10) {
  q <- quantile(fit, probs = p, conf.int = TRUE)
  c(est = unname(as.numeric(q$quantile)), lo = unname(as.numeric(q$lower)), hi = unname(as.numeric(q$upper)))
}
km07 <- function(df, outcome, age_col, scheme, carrier_val = 1, floor_age = 20) {
  d <- df
  if (!is.null(carrier_val)) d <- d |> filter(.data[[COLS$carrier]] == carrier_val)
  d <- d |> mutate(event = as.integer(.data[[outcome]]), event_age = .data[[age_col]])
  d <- switch(scheme,
    entry_at_first_ehr = d |> mutate(entry = .data[[COLS$first_ehr]], stop = coalesce(event_age, .data[[COLS$fu_age]])),
    as_published       = d |> mutate(entry = .data[[COLS$enroll_age]], stop = coalesce(event_age, .data[[COLS$fu_age]])),
    floor_pmax         = d |> mutate(entry = pmax(.data[[COLS$first_ehr]], floor_age), stop = coalesce(event_age, .data[[COLS$fu_age]])),
    adult_strict       = d |> mutate(entry = first_adult_ehr_age, stop = coalesce(event_age, .data[[COLS$fu_age]])),
    stop("unknown scheme: ", scheme))
  d |> filter(stop > entry) |>
    mutate(event = if_else(stop > 90, 0L, coalesce(event, 0L)), stop = pmin(stop, 90)) |>
    filter(!is.na(entry), !is.na(stop), stop > entry)
}

.cache <- new.env(parent = emptyenv())
qc_flagged <- data.table::fread(file.path(AUX, "qc/flagged_samples.tsv"), select = "s")$s
rdata_env <- function() {
  if (is.null(.cache$rd)) { e <- new.env(); load(file.path(BACKUP, "phenotyping_intermediate_space.RData"), envir = e); .cache$rd <- e }
  .cache$rd
}
geno_full <- function() {
  if (is.null(.cache$geno)) {
    hdr  <- names(fread("cache/genotype_matrix.csv", sep = "\t", nrows = 1))
    keep <- grep("^[0-9]+-", hdr, value = TRUE, invert = TRUE)
    .cache$geno <- fread("cache/genotype_matrix.csv", sep = "\t", select = keep) |>
      as_tibble() |> filter(!person_id %in% qc_flagged)
  }
  .cache$geno
}

run_item("entry_time_arms", function() {
  have_adult <- "first_adult_ehr_age" %in% names(cohort)
  if (!have_adult) report("  adult_18_strict arm NOT RUN: first_adult_ehr_age absent (needs ",
                          "sql/first_adult_ehr_date.sql). pmax(18) + main + incident_only ship; ",
                          "max(first_ehr_age, 18) is NOT substituted for the strict arm.")
  pops <- list(all = function(d) d, carriers = function(d) filter(d, .data[[COLS$carrier]] == 1))

  estA <- function(d0, outcome, age_col, tag) {
    d <- prep(d0, outcome, age_col, tag)
    if (sum(d$status == 1L) < MIN_EVENTS) return(NULL)
    fit <- survfit(Surv(entry, stop, status == 1) ~ 1, data = d); list(fit = fit, ages = cuminc_at(fit, c(50, 60, 70)))
  }
  estB <- function(d0, outcome, age_col, scheme, floor_age = 20) {
    d <- km07(d0, outcome, age_col, scheme, carrier_val = NULL, floor_age = floor_age)
    if (sum(d$event == 1L) < MIN_EVENTS) return(NULL)
    fit <- survfit(Surv(entry, stop, event) ~ 1, data = d); list(fit = fit, ages = cuminc_at(fit, c(50, 60, 70)))
  }
  ARMS <- tibble(
    arm       = c("main", "main", "incident_only", "adult_18_pmax", "adult_18_strict"),
    estimator = c("delayed_entry_cause_specific", "km_penetrance", "km_penetrance", "km_penetrance", "km_penetrance"),
    scheme    = c(NA, "entry_at_first_ehr", "as_published", "floor_pmax", "adult_strict"),
    floor_age = c(NA, NA, NA, 18, 18))
  if (!have_adult) ARMS <- ARMS |> filter(arm != "adult_18_strict")

  res <- pmap_dfr(OUTCOMES, function(label, outcome, age_col) {
    imap_dfr(pops, function(pfn, pop) {
      pmap_dfr(ARMS, function(arm, estimator, scheme, floor_age) {
        map_dfr(c("Overall", ANC3), function(anc) {
          d0 <- pfn(if (anc == "Overall") cohort else filter(cohort, .data[[COLS$ancestry]] == anc))
          tag <- paste(label, pop, arm, anc)
          r <- if (estimator == "delayed_entry_cause_specific") estA(d0, outcome, age_col, tag)
               else estB(d0, outcome, age_col, scheme, if (is.na(floor_age)) 20 else floor_age)
          lab <- if (anc == "Overall") anc else anc_label(anc)
          if (is.null(r)) return(tibble(outcome = label, population = pop, arm = arm, estimator = estimator, ancestry = lab, suppressed = TRUE))
          a10 <- age_at_cuminc(r$fit, 0.10)
          tibble(outcome = label, population = pop, arm = arm, estimator = estimator, ancestry = lab, suppressed = FALSE,
                 age_at_10pct = a10[["est"]], age10_lo = a10[["lo"]], age10_hi = a10[["hi"]],
                 cum_inc_50 = r$ages$cum_inc_pct[1], ci50_lo = r$ages$lo[1], ci50_hi = r$ages$hi[1],
                 cum_inc_60 = r$ages$cum_inc_pct[2], ci60_lo = r$ages$lo[2], ci60_hi = r$ages$hi[2],
                 cum_inc_70 = r$ages$cum_inc_pct[3], ci70_lo = r$ages$lo[3], ci70_hi = r$ages$hi[3])
        })
      })
    })
  })
  pick <- function(pop, armv, est, col) {
    r <- res[!res$suppressed & res$population == pop & res$arm == armv & res$estimator == est & res$ancestry == "Overall", , drop = FALSE]
    r <- r[order(match(r$outcome, OUTCOMES$label)), , drop = FALSE]; if (!col %in% names(r)) return(rep(NA_real_, nrow(r))); r[[col]]
  }
  a1 <- res |> filter(population == "all", arm == "main", estimator == "delayed_entry_cause_specific",
                      outcome == "ACHF", ancestry %in% anc_label(ANC3)) |> arrange(match(ancestry, anc_label(ANC3)))
  check_anchor("whole-cohort ACHF age at 10% (15_)", a1$age_at_10pct, c(58.7, 43.3, 48.5), 0.6)
  check_anchor("carriers main vs 07_ entry_at_first_ehr", pick("carriers", "main", "km_penetrance", "cum_inc_50"), c(27.1, 23.2, 31.6), 1.0)
  check_anchor("carriers incident-only vs 07_ as_published", pick("carriers", "incident_only", "km_penetrance", "cum_inc_50"), c(24.6, 17.5, 30.7), 1.5)

  contrast <- pmap_dfr(OUTCOMES, function(label, outcome, age_col) {
    pmap_dfr(ARMS, function(arm, estimator, scheme, floor_age) {
      d0 <- filter(cohort, .data[[COLS$ancestry]] %in% c("eur", "afr"))
      d <- if (estimator == "delayed_entry_cause_specific") prep(d0, outcome, age_col, paste("contrast", label, arm)) |> mutate(ev = as.integer(status == 1L))
           else km07(d0, outcome, age_col, scheme, carrier_val = NULL, floor_age = if (is.na(floor_age)) 20 else floor_age) |> mutate(ev = as.integer(event == 1L))
      d <- d |> mutate(anc = factor(.data[[COLS$ancestry]], levels = c("eur", "afr")))
      if (sum(d$ev) < MIN_EVENTS || sum(d$ev & d$anc == "afr") < MIN_EVENTS)
        return(tibble(outcome = label, arm = arm, estimator = estimator, suppressed = TRUE))
      f <- coxph(as.formula(sprintf("Surv(entry, stop, ev == 1) ~ anc + %s", COLS$sex)), data = d)
      bind_cols(tibble(outcome = label, arm = arm, estimator = estimator), hr_row(f, "ancafr") |> rename(HR_afr_vs_eur = HR), tibble(suppressed = FALSE))
    })
  })
  ac <- contrast |> filter(outcome == "ACHF", arm == "main", estimator == "delayed_entry_cause_specific")
  soft_anchor("main ACHF African-vs-European HR (expected ~2.457)", ac$HR_afr_vs_eur, 2.457, 0.06)
  if (!have_adult) note_item("entry_time_strict", "BLOCKED", "first_adult_ehr_age not mapped; pmax(18) arm shipped")
  twin(res,      "Penetrance and age at onset by arm and ancestry", "outputs/49_entry_time_and_arrhythmia_class_adult18_by_ancestry.csv", echo = FALSE)
  twin(contrast, "African vs European hazard ratio by arm",        "outputs/49_entry_time_and_arrhythmia_class_ancestry_contrast_by_arm.csv")
})

pool_s12 <- function(x) if_else(x %in% c("afr", "amr"), x, "eur_or_other")
run_item("age_onset_pooled", function() {
  d_all <- cohort |> mutate(anc_pooled = pool_s12(.data[[COLS$ancestry]]))
  strata <- c("eur_or_other", "afr", "amr")
  res <- pmap_dfr(OUTCOMES, function(label, outcome, age_col) {
    map_dfr(strata, function(a) {
      d <- prep(filter(d_all, anc_pooled == a), outcome, age_col, paste(label, a))
      n_ev <- sum(d$status == 1L)
      if (n_ev < MIN_EVENTS) return(tibble(outcome = label, ancestry = a, suppressed = TRUE))
      fit <- survfit(Surv(entry, stop, status == 1) ~ 1, data = d)
      qmed <- quantile(fit, probs = 0.5, conf.int = TRUE); a10 <- age_at_cuminc(fit, 0.10)
      tibble(outcome = label, ancestry = a, suppressed = FALSE,
             median_age = as.numeric(qmed$quantile), median_lo = as.numeric(qmed$lower), median_hi = as.numeric(qmed$upper),
             age_at_10pct = a10[["est"]], age10_lo = a10[["lo"]], age10_hi = a10[["hi"]])
    })
  })
  a <- res |> filter(outcome == "ACHF")
  check_anchor("ACHF age at 10% (afr/amr standalone)", a$age_at_10pct[a$ancestry %in% c("afr", "amr")], c(43.3, 48.5), 0.6)
  soft_anchor("ACHF age at 10% (eur_or_other ~ eur 58.7)", a$age_at_10pct[a$ancestry == "eur_or_other"], 58.7, 1.5)
  twin(res, "Age at first diagnosis, pooled eur_or_other with CIs", "outputs/49_entry_time_and_arrhythmia_class_age_onset_eur_or_other.csv")
})

run_item("case_overlap", function() {
  res <- pmap_dfr(SUBTYPES, function(subtype, outcome, age_col, carrier_col, pgs_pct_col) {
    d <- cohort |> filter(.data[[outcome]] == TRUE, !is.na(.data[[pgs_pct_col]])) |>
      transmute(geno = as.integer(.data[[carrier_col]] > 0), highpgs = as.integer(.data[[pgs_pct_col]] >= PGS_HI))
    both <- sum(d$geno == 1 & d$highpgs == 1); geno_only <- sum(d$geno == 1 & d$highpgs == 0)
    pgs_only <- sum(d$geno == 0 & d$highpgs == 1); neither <- sum(d$geno == 0 & d$highpgs == 0)
    ft <- fisher.test(matrix(c(both, geno_only, pgs_only, neither), nrow = 2))
    ok <- min(both, geno_only, pgs_only, neither) > MIN_EVENTS
    tibble(subtype = subtype, n_cases = nrow(d), n_geno_pos = both + geno_only, n_high_pgs = both + pgs_only,
           n_both = if (ok) both else NA_integer_, n_geno_only = if (ok) geno_only else NA_integer_,
           n_pgs_only = if (ok) pgs_only else NA_integer_, n_neither = if (ok) neither else NA_integer_,
           cells_suppressed = !ok, odds_ratio = unname(ft$estimate), fisher_p = ft$p.value)
  })
  twin(res, "Genotype-positive x high-PGS overlap among cases", "outputs/49_entry_time_and_arrhythmia_class_case_overlap_2x2.csv")
})

CLASSES <- list(
  TTN        = "TTN",
  Sarcomeric = c("MYH7", "MYBPC3", "TNNT2", "TNNI3", "TPM1", "MYL2", "MYL3", "ACTC1", "TNNC1"),
  Desmosomal = c("PKP2", "DSP", "DSC2", "DSG2"),
  Other      = c("LMNA", "FLNC", "BAG3", "DES", "SCN5A", "PRKAG2", "TMEM43")
)
run_item("arrhythmia_class", function() {
  assert_cols(cohort, c("has_arm", "age_arm"), "arrhythmia")
  cc <- cohort
  for (cl in names(CLASSES)) {
    cols <- intersect(paste0(CLASSES[[cl]], "_carrier"), names(cc))
    if (!length(cols)) stop(sprintf("arrhythmia gene class REQUIRES per-gene *_carrier columns for class %s (09_gene_class.R)", cl))
    cc[[paste0("class_", cl)]] <- as.integer(rowSums(cc[, cols, drop = FALSE], na.rm = TRUE) > 0)
  }
  res <- map_dfr(names(CLASSES), function(cl) {
    v <- paste0("class_", cl)
    d <- prep(filter(cc, .data[[v]] == 1 | .data[[COLS$carrier]] == 0), "has_arm", "age_arm", cl) |> filter(!is.na(Z_PGS))
    n_cc <- sum(d[[v]] == 1, na.rm = TRUE); n_case <- sum(d$status == 1L & d[[v]] == 1, na.rm = TRUE)
    if (n_case < MIN_EVENTS) return(tibble(gene_class = cl, n_class_carriers = n_cc, n_class_cases = n_case, suppressed = TRUE))
    fit <- try({
      f_main <- coxph(as.formula(sprintf("Surv(entry, stop, status == 1) ~ %s + Z_PGS + %s", v, COLS$sex)), data = d)
      f_int  <- coxph(as.formula(sprintf("Surv(entry, stop, status == 1) ~ %s * Z_PGS + %s", v, COLS$sex)), data = d)
      s <- summary(f_int)$coefficients; ir <- grep(sprintf("^%s:Z_PGS$|^Z_PGS:%s$", v, v), rownames(s))
      list(main = f_main, p_int = if (length(ir)) s[ir[1], "Pr(>|z|)"] else NA_real_)
    }, silent = TRUE)
    if (inherits(fit, "try-error"))
      return(tibble(gene_class = cl, n_class_carriers = n_cc, n_class_cases = n_case, suppressed = TRUE, note = "model did not converge"))
    bind_cols(tibble(gene_class = cl, n_class_carriers = n_cc, n_class_cases = n_case, suppressed = FALSE),
              hr_row(fit$main, v)       |> rename(carrier_HR = HR, carrier_lo = lo, carrier_hi = hi, carrier_p = p),
              hr_row(fit$main, "Z_PGS") |> rename(pgs_HR = HR, pgs_lo = lo, pgs_hi = hi, pgs_p = p),
              tibble(class_x_pgs_p = fit$p_int))
  })
  m <- sum(!res$suppressed)
  res <- res |> mutate(mt_method = "holm", mt_family_size = m,
                       class_x_pgs_p_adj = if (m > 0) if_else(suppressed, NA_real_, p.adjust(class_x_pgs_p, "holm", n = m)) else NA_real_)
  report("  arrhythmia gene class has no primary-set anchor (new outcome in this model); rests on the ",
         "column contract + the delayed-entry construction shared with 09/39.")
  twin(res, "Arrhythmia gene-class carrier HR, per-SD PGS, class x PGS interaction", "outputs/49_entry_time_and_arrhythmia_class_arrhythmia_gene_class_pgs.csv")
})

ANC6 <- c("eur", "afr", "amr", "eas", "mid", "sas")
run_item("case_composition", function() {
  six <- pmap_dfr(SUBTYPES, function(subtype, outcome, age_col, carrier_col, pgs_pct_col) {
    cases <- filter(cohort, .data[[outcome]] == TRUE)
    tibble(ancestry = factor(as.character(cases[[COLS$ancestry]]), levels = ANC6), geno = cases[[carrier_col]] > 0) |>
      group_by(ancestry, .drop = FALSE) |>
      summarise(n_cases = n(), n_geno_pos = sum(geno, na.rm = TRUE), .groups = "drop") |>
      mutate(subtype = subtype, ancestry = as.character(ancestry), .before = 1)
  }) |> mutate(pct_geno_pos = pct(n_geno_pos, n_cases, digits = 1))
  collapse_one <- function(d) {
    keep <- d; pool <- d[0, ]
    repeat {
      bad <- any(keep$n_cases > 0 & keep$n_cases < MIN_EVENTS) | any(keep$n_geno_pos > 0 & keep$n_geno_pos < MIN_EVENTS)
      if (!bad || nrow(keep) == 0) break
      i <- which.min(keep$n_cases); pool <- bind_rows(pool, keep[i, ]); keep <- keep[-i, ]
    }
    if (nrow(pool)) {
      cat("[log-only] pooled into other_pooled for", d$subtype[1], ":", paste(pool$ancestry, collapse = " "), "\n")
      bind_rows(keep, tibble(subtype = d$subtype[1], ancestry = "other_pooled", n_cases = sum(pool$n_cases), n_geno_pos = sum(pool$n_geno_pos)))
    } else keep
  }
  collapsed <- six |> select(subtype, ancestry, n_cases, n_geno_pos) |> group_split(subtype) |>
    map_dfr(collapse_one) |> mutate(pct_geno_pos = pct(n_geno_pos, n_cases, digits = 1))
  tot <- six |> group_by(subtype) |> summarise(n = sum(n_cases), .groups = "drop") |> arrange(match(subtype, c("NICM", "HCM", "DCM")))

  cc <- cohort |> mutate(stratum = factor(as.character(.data[[COLS$ancestry]]), levels = ANC6)) |>
    group_by(stratum, .drop = FALSE) |>
    summarise(n_carriers = sum(.data[[COLS$carrier]] > 0, na.rm = TRUE),
              n_noncarriers = sum(.data[[COLS$carrier]] == 0, na.rm = TRUE), .groups = "drop") |>
    mutate(stratum = as.character(stratum))
  twin(six,       "Genotype-positive among cases by ancestry, European standalone", "outputs/49_entry_time_and_arrhythmia_class_case_composition_by_ancestry.csv")
  twin(collapsed, "Releasable collapsed ancestry partition (other_pooled)",         "outputs/49_entry_time_and_arrhythmia_class_case_composition_collapsed.csv")
  twin(cc,        "Primary-set carrier / non-carrier by ancestry",                  "outputs/49_entry_time_and_arrhythmia_class_carrier_by_ancestry_primary.csv")
})

AT_ENROLL <- tribble(
  ~label,        ~outcome,              ~age_col,
  "ACHF",        "has_hf",              "age_hf",
  "NIHF",        "has_nonischemic_hf",  "age_hf",
  "NICM",        "has_cmp",             "age_cmp",
  "HCM",         "has_hcm",             "age_hcm",
  "DCM",         "has_dcm",             "age_dcm",
  "Arrhythmia",  "has_arm",             "age_arm"
)
COMORB <- c(CAD = "has_cad", Hypertension = "has_htn", Hyperlipidaemia = "has_hld", Diabetes = "has_dm", ValveDisease = "has_valve")
run_item("table1_ehr", function() {
  assert_cols(cohort, unique(c(AT_ENROLL$outcome, AT_ENROLL$age_col, COMORB)), "Table 1 rows")
  cc <- cohort |> mutate(.grp = if_else(.data[[COLS$carrier]] > 0, "carrier", "non_carrier"))
  n_by <- cc |> count(.grp, name = "n_group")

  count_row <- function(mask, variable, timing) {
    cc |> mutate(hit = mask) |> group_by(.grp) |> summarise(n = sum(hit, na.rm = TRUE), n_group = n(), .groups = "drop") |>
      pivot_wider(names_from = .grp, values_from = c(n, n_group)) |>
      transmute(variable, timing, n_carrier = n_carrier, pct_carrier = pct(n_carrier, n_group_carrier, 2),
                n_non_carrier = n_non_carrier, pct_non_carrier = pct(n_non_carrier, n_group_non_carrier, 2))
  }
  partA <- bind_rows(
    imap_dfr(COMORB, ~ count_row(as.integer(cc[[.x]]) > 0, .y, "ever")),
    pmap_dfr(AT_ENROLL, function(label, outcome, age_col) count_row(coalesce(cc[[outcome]], FALSE), label, "total")),
    pmap_dfr(AT_ENROLL, function(label, outcome, age_col)
      count_row(coalesce(cc[[outcome]], FALSE) & !is.na(cc[[age_col]]) & cc[[age_col]] <= cc[[COLS$enroll_age]], label, "at_enrollment"))
  )
  twin(partA, "Table 1 EHR-linked counts by carrier status, primary frame", "outputs/49_entry_time_and_arrhythmia_class_table1_ehr_by_carrier_primary.csv")

  partB <- try({
    full <- geno_full() |> mutate(person_id = as.numeric(person_id), carrier = as.integer(carrier > 0))
    e <- rdata_env()
    demog <- get("demog_phen_df", envir = e) |> as_tibble() |>
      transmute(person_id = as.numeric(person_id), dob = as.Date(substr(as.character(date_of_birth), 1, 10)),
                sex_at_birth = as.character(sex_at_birth))
    enrol <- get("enroll_df", envir = e) |> as_tibble() |>
      transmute(person_id = as.numeric(person_id), consent = as.Date(substr(as.character(primary_consent_date), 1, 10)))
    ds <- full |> left_join(demog, by = "person_id") |> left_join(enrol, by = "person_id") |>
      mutate(has_demog = !is.na(dob) & !is.na(sex_at_birth), age_at_consent = as.numeric(consent - dob) / 365.25,
             grp = if_else(carrier > 0, "carrier", "non_carrier")) |> filter(has_demog)
    report("  Table 1 Part B demographic coverage: ", nrow(ds), " of 413,843 (", sprintf("%.1f%%", 100 * nrow(ds) / 413843), ")")
    age_b <- ds |> group_by(grp) |>
      summarise(basis = "demographics_subset", variable = "age_at_consent", n_demog = n(),
                q25 = quantile(age_at_consent, .25, na.rm = TRUE), median = median(age_at_consent, na.rm = TRUE),
                q75 = quantile(age_at_consent, .75, na.rm = TRUE), .groups = "drop") |>
      transmute(basis, variable, grp, n_demog, value = sprintf("%.1f [%.1f-%.1f]", median, q25, q75))
    sex_b <- ds |> count(grp, sex_at_birth, name = "n") |> group_by(grp) |> mutate(n_group = sum(n)) |> ungroup() |>
      transmute(basis = "demographics_subset", variable = paste0("sex_", sex_at_birth), grp, n_demog = n, value = pct(n, n_group, 1))
    twin(bind_rows(age_b, sex_b), "Genotyped age + sex by carrier status (demographics subset)", "outputs/49_entry_time_and_arrhythmia_class_genotyped_age_sex_by_carrier.csv")
    TRUE
  }, silent = TRUE)
  if (inherits(partB, "try-error"))
    note_item("table1_ehr_partB", "BLOCKED", paste("genotyped age/sex needs geno_full() + demog RData; Part A shipped.", trimws(as.character(partB))))
})

if (length(.soft)) { soft_tbl <- bind_rows(.soft); twin(soft_tbl, "Soft-anchor checks", "outputs/49_entry_time_and_arrhythmia_class_soft_anchor_checks.csv") }
summary_tbl <- bind_rows(.results$log)
twin(summary_tbl, "Batch item status", "outputs/49_entry_time_and_arrhythmia_class_item_status.csv")
report("Batch complete: ", sum(summary_tbl$status == "OK"), " OK, ",
       sum(summary_tbl$status == "FAILED"), " failed, ", sum(summary_tbl$status == "BLOCKED"), " blocked")
