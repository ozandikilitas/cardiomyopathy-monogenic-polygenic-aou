# 12_ancestry_prs_performance.R
# Purpose: Ancestry-stratified polygenic score effects, discrimination and transferability tests.
# Reported in: Table S6b; Supplementary Fig. S4
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/12_ancestry_prs_performance.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(rms)
})

source("tools/aou_report.R")

AUX <- Sys.getenv("AOU_AUX_DIR", unset = "aou_aux")
qc_flagged <- fread(file.path(AUX, "qc/flagged_samples.tsv"), select = "s")$s

cohort <- readRDS("cache/cohort.rds") |>
  filter(!person_id %in% qc_flagged) |>
  filter(!is.na(enroll_age), !is.na(sex_at_birth)) |>
  mutate(genetic_ancestry = as.character(genetic_ancestry))

report("cohort after QC:", nrow(cohort), "| ancestry groups:",
       n_distinct(cohort$genetic_ancestry))

PAIRS <- tribble(
  ~score,    ~outcome,             ~outcome_label,
  "PGS_HF",  "has_hf",             "ACHF",
  "PGS_HF",  "has_nonischemic_hf", "NIHF",
  "PGS_HF",  "has_cmp",            "NICM",
  "PGS_DCM", "has_cmp",            "NICM"
)

MIN_GROUP <- 500

auc_ci <- function(a, n_case, n_ctrl) {
  if (is.na(a) || n_case < 2 || n_ctrl < 2) return(c(NA, NA))
  q1 <- a / (2 - a)
  q2 <- 2 * a^2 / (1 + a)
  se <- sqrt((a * (1 - a) + (n_case - 1) * (q1 - a^2) +
                (n_ctrl - 1) * (q2 - a^2)) / (n_case * n_ctrl))
  c(max(0, a - 1.96 * se), min(1, a + 1.96 * se))
}

cstat <- function(fit) unname(fit$stats["C"])

fmt_p <- function(p) {
  if (is.na(p)) return(NA_character_)
  if (p < 1e-300) return("<1e-300")
  sprintf("%.2e", p)
}

fit_cell <- function(d, y, zcol) {
  d <- d |>
    transmute(y = as.integer(.data[[y]]),
              z = .data[[zcol]],
              enroll_age, sex_at_birth = droplevels(factor(sex_at_birth))) |>
    filter(!is.na(y), !is.na(z))

  n <- nrow(d); n_cases <- sum(d$y == 1)
  out <- tibble(n = n, n_cases = n_cases,
                OR_per_SD = NA_real_, lo = NA_real_, hi = NA_real_,
                C_pgs_only = NA_real_, C_pgs_lo = NA_real_, C_pgs_hi = NA_real_,
                C_age_sex = NA_real_, C_age_sex_pgs = NA_real_, delta_C = NA_real_,
                log_or = NA_real_, se_log_or = NA_real_)
  if (n < MIN_GROUP || n_cases < MIN_CELL || (n - n_cases) < MIN_CELL) return(out)

  assign("dd", datadist(d), envir = .GlobalEnv)
  options(datadist = "dd")

  ok <- function(expr) tryCatch(expr, error = function(e) NULL)

  f_pgs  <- ok(lrm(y ~ z, data = d))
  f_base <- ok(lrm(y ~ rcs(enroll_age, 3) + sex_at_birth, data = d))
  f_full <- ok(lrm(y ~ rcs(enroll_age, 3) + sex_at_birth + z, data = d))
  if (is.null(f_full)) return(out)

  b  <- unname(coef(f_full)["z"])
  se <- unname(sqrt(vcov(f_full)["z", "z"]))
  c_pgs <- if (is.null(f_pgs)) NA_real_ else cstat(f_pgs)
  ci <- auc_ci(c_pgs, n_cases, n - n_cases)

  out |> mutate(
    OR_per_SD = round(exp(b), 3),
    lo = round(exp(b - 1.96 * se), 3),
    hi = round(exp(b + 1.96 * se), 3),
    C_pgs_only = round(c_pgs, 4),
    C_pgs_lo = round(ci[1], 4), C_pgs_hi = round(ci[2], 4),
    C_age_sex = if (is.null(f_base)) NA_real_ else round(cstat(f_base), 4),
    C_age_sex_pgs = round(cstat(f_full), 4),
    delta_C = if (is.null(f_base)) NA_real_ else round(cstat(f_full) - cstat(f_base), 4),
    log_or = b, se_log_or = se
  )
}

ancestries <- cohort |> count(genetic_ancestry, sort = TRUE) |>
  filter(n >= MIN_GROUP) |> pull(genetic_ancestry)

report("ancestry groups modelled:", length(ancestries),
       "| groups below", MIN_GROUP, "dropped whole:",
       n_distinct(cohort$genetic_ancestry) - length(ancestries))

strat <- pmap_dfr(PAIRS, function(score, outcome, outcome_label) {
  zcol <- paste0("Z_MostSimilarPop_", score)
  if (!zcol %in% names(cohort)) {
    report("SKIP - no column", zcol)
    return(tibble())
  }
  map_dfr(ancestries, function(a) {
    fit_cell(cohort |> filter(genetic_ancestry == a), outcome, zcol) |>
      mutate(score = score, outcome = outcome_label, ancestry = a, .before = 1)
  })
})

withheld <- strat |> filter(is.na(OR_per_SD))
if (nrow(withheld)) {
  report("cells withheld (below", MIN_CELL, "cases or", MIN_GROUP, "participants):",
         nrow(withheld))
}
strat <- strat |> filter(!is.na(OR_per_SD))

strat_out <- strat |>
  select(score, outcome, ancestry, n, n_cases, OR_per_SD, lo, hi,
         C_pgs_only, C_pgs_lo, C_pgs_hi, C_age_sex, C_age_sex_pgs, delta_C)

agg_ok(strat_out)
report_table(strat_out, "ANCESTRY-STRATIFIED PGS EFFECT AND DISCRIMINATION")

transfer <- pmap_dfr(PAIRS, function(score, outcome, outcome_label) {
  zcol <- paste0("Z_MostSimilarPop_", score)
  if (!zcol %in% names(cohort)) return(tibble())

  keep <- strat |> filter(score == !!score, outcome == !!outcome_label)
  if (nrow(keep) < 2) return(tibble())

  d <- cohort |>
    filter(genetic_ancestry %in% keep$ancestry) |>
    transmute(y = as.integer(.data[[outcome]]),
              z = .data[[zcol]],
              enroll_age,
              sex_at_birth = droplevels(factor(sex_at_birth)),
              anc = droplevels(factor(genetic_ancestry))) |>
    filter(!is.na(y), !is.na(z))

  assign("dd", datadist(d), envir = .GlobalEnv)
  options(datadist = "dd")

  int <- tryCatch({
    fit <- lrm(y ~ rcs(enroll_age, 3) + sex_at_birth + z * anc, data = d)
    a <- anova(fit)
    r <- grep("All Interactions", rownames(a))
    if (length(r)) c(unname(a[r[1], "Chi-Square"]), unname(a[r[1], "d.f."]))
    else c(NA_real_, NA_real_)
  }, error = function(e) c(NA_real_, NA_real_))

  p_int <- if (is.na(int[1])) NA_real_ else pchisq(int[1], int[2], lower.tail = FALSE)

  w  <- 1 / keep$se_log_or^2
  bb <- sum(w * keep$log_or) / sum(w)
  q  <- sum(w * (keep$log_or - bb)^2)
  df <- nrow(keep) - 1
  i2 <- max(0, 100 * (q - df) / q)

  tibble(score = score, outcome = outcome_label,
         groups = nrow(keep),
         pooled_OR_per_SD = round(exp(bb), 3),
         chisq_score_x_ancestry = round(int[1], 2),
         df_interaction = int[2],
         p_score_x_ancestry = fmt_p(p_int),
         cochran_Q = round(q, 3), df_Q = df,
         p_heterogeneity = fmt_p(pchisq(q, df, lower.tail = FALSE)),
         I2_pct = round(i2, 1))
})

report_table(transfer, "PGS TRANSFERABILITY TESTS ACROSS ANCESTRY")

spread <- strat |>
  group_by(score, outcome) |>
  summarise(groups = n(),
            min_OR_per_SD = min(OR_per_SD),
            max_OR_per_SD = max(OR_per_SD),
            fold_range = round(max(OR_per_SD) / min(OR_per_SD), 2),
            min_C_pgs = min(C_pgs_only),
            max_C_pgs = max(C_pgs_only),
            all_CIs_cover_all_points = all(map_lgl(OR_per_SD,
                                                   ~ all(lo <= .x & hi >= .x))),
            .groups = "drop")

report_table(spread, "SPREAD OF PGS EFFECT AND DISCRIMINATION ACROSS ANCESTRY")

report("done")
