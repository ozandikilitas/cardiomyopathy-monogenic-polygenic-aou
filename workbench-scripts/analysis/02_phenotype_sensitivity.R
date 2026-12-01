# 02_phenotype_sensitivity.R
# Purpose: Carrier odds ratios by case definition (code-count thresholds) and gene-class membership per carrier.
# Reported in: Table S4a
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/02_phenotype_sensitivity.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(rms)
})

source("tools/aou_report.R")

AUX <- Sys.getenv("AOU_AUX_DIR", unset = "aou_aux")

qc_flagged <- fread(file.path(AUX, "qc/flagged_samples.tsv"), select = "s")$s
cohort <- readRDS("cache/cohort.rds") |> filter(!person_id %in% qc_flagged)

report("primary (QC-flagged removed) analytic cohort:", nrow(cohort),
       "| carriers:", sum(cohort$carrier))

outcomes <- tribble(
  ~label,        ~outcome,             ~count_col,
  "ACHF",        "has_hf",             "n_hf_code",
  "NIHF",        "has_nonischemic_hf", "n_hf_code",
  "NICM",        "has_cmp",            "n_cmp_code",
  "HCM",         "has_hcm",            "n_hcm_code",
  "DCM",         "has_dcm",            "n_dcm_code",
  "Arrhythmia",  "has_arm",            "n_arm_code"
)

carrier_or <- function(df, y) {
  df <- df |> filter(!is.na(.data[[y]]), !is.na(enroll_age), !is.na(sex_at_birth))
  assign("dd", datadist(df), envir = .GlobalEnv)
  options(datadist = "dd")
  f <- as.formula(sprintf("%s ~ rcs(enroll_age, 3) + sex_at_birth + carrier", y))
  fit <- lrm(f, data = df, x = TRUE, y = TRUE)
  est <- unname(coef(fit)["carrier"])
  se  <- unname(sqrt(vcov(fit)["carrier", "carrier"]))
  c(OR = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))
}

results <- pmap_dfr(outcomes, function(label, outcome, count_col) {
  map_dfr(c(1, 2, 3), function(k) {
    df <- cohort |>
      mutate(!!outcome := as.integer(
        .data[[outcome]] & coalesce(.data[[count_col]], 0L) >= k))

    n_cases <- sum(df[[outcome]], na.rm = TRUE)
    n_carrier_cases <- sum(df[[outcome]] & df$carrier == 1, na.rm = TRUE)

    if (n_carrier_cases < MIN_CELL) {
      return(tibble(outcome = label, min_codes = k, n_cases = n_cases,
                    n_carrier_cases = n_carrier_cases,
                    OR = NA, lo = NA, hi = NA))
    }

    or <- carrier_or(df, outcome)
    tibble(outcome = label, min_codes = k,
           n_cases = n_cases, n_carrier_cases = n_carrier_cases,
           OR = round(or[["OR"]], 2), lo = round(or[["lo"]], 2), hi = round(or[["hi"]], 2))
  })
})

agg_ok(results)
report_table(results, "CARRIER OR BY CASE DEFINITION")

shrink <- results |>
  select(outcome, min_codes, n_cases) |>
  pivot_wider(names_from = min_codes, values_from = n_cases,
              names_prefix = "codes_ge_") |>
  mutate(pct_retained_at_2 = round(100 * codes_ge_2 / codes_ge_1, 1),
         pct_retained_at_3 = round(100 * codes_ge_3 / codes_ge_1, 1))

report_table(shrink, "CASE COUNT BY THRESHOLD")

carriers <- cohort |> filter(carrier == 1)

overlap <- carriers |>
  mutate(n_classes = DCM_carrier + HCM_carrier + ACM_carrier,
         n_classes = if_else(n_classes >= 2, "2+", as.character(n_classes))) |>
  count(n_classes, name = "n") |>
  mutate(pct_of_carriers = round(100 * n / nrow(carriers), 1))

agg_ok(overlap)
report_table(overlap, "GENE-CLASS MEMBERSHIP PER CARRIER")

class_counts <- tibble(
  class = c("DCM", "HCM", "ACM"),
  n     = c(sum(carriers$DCM_carrier), sum(carriers$HCM_carrier), sum(carriers$ACM_carrier))
)
agg_ok(class_counts)
report_table(class_counts, "CARRIERS PER CLASS (sums exceed unique carriers)")

report("unique carriers:", nrow(carriers),
       "| sum of class counts:", sum(class_counts$n),
       "| inflation factor:", round(sum(class_counts$n) / nrow(carriers), 3))

report("done")
