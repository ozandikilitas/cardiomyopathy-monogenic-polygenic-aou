# 21_sex_disaggregated_cohort.R
# Purpose: Sex-disaggregated cohort characteristics.
# Reported in: Source Data, Table 1 (SAGER companion)
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/21_sex_disaggregated_cohort.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
})

source("tools/aou_report.R")

AUX <- Sys.getenv("AOU_AUX_DIR", unset = "aou_aux")

cohort <- readRDS("cache/cohort.rds")

qc_flagged <- fread(file.path(AUX, "qc/flagged_samples.tsv"), select = "s")$s
report("analytic cohort before QC exclusion:", nrow(cohort))
cohort <- cohort |> filter(!person_id %in% qc_flagged)
report("primary set (QC-flagged removed):", nrow(cohort))

sex_counts <- cohort |>
  count(sex_at_birth, name = "n")

small_levels <- sex_counts$sex_at_birth[sex_counts$n > 0 & sex_counts$n < MIN_CELL]
big_levels   <- sex_counts$sex_at_birth[sex_counts$n >= MIN_CELL]

cat("[log-only] sex_at_birth categories present:",
    paste(sex_counts$sex_at_birth, collapse = " | "), "\n")
cat("[log-only] pooled into other_or_not_reported:",
    if (length(small_levels)) paste(small_levels, collapse = " | ") else "(none)", "\n")

report("sex_at_birth: ", length(big_levels), "categories at or above MIN_CELL reported",
       "individually;", length(small_levels), "pooled into other_or_not_reported")

cohort <- cohort |>
  mutate(sex = if_else(sex_at_birth %in% big_levels,
                       as.character(sex_at_birth), "other_or_not_reported"))

pooled_n <- sum(cohort$sex == "other_or_not_reported")
if (pooled_n > 0 && pooled_n < MIN_CELL) {
  report("other_or_not_reported bucket is below MIN_CELL; dropped whole rather than masked")
  cohort <- cohort |> filter(sex != "other_or_not_reported")
}

SEX_N <- cohort |> count(sex, name = "n_sex")
report("strata retained:", paste(SEX_N$sex, collapse = " | "))

BINARY <- c(
  carrier_any_cm        = "carrier",
  achf                  = "has_hf",
  nihf                  = "has_nonischemic_hf",
  nicm                  = "has_cmp",
  hcm                   = "has_hcm",
  dcm                   = "has_dcm",
  arrhythmia            = "has_arm",
  cad                   = "has_cad",
  hypertension          = "has_htn",
  diabetes              = "has_dm",
  hyperlipidaemia       = "has_hld",
  valve_disease         = "has_valve"
)

binary_tbl <- imap_dfr(BINARY, function(col, label) {
  cohort |>
    group_by(sex) |>
    summarise(n = sum(as.integer(.data[[col]]) > 0, na.rm = TRUE), .groups = "drop") |>
    mutate(variable = label, level = "yes", .before = 1)
})

anc_grid <- cohort |>
  count(sex, genetic_ancestry, name = "n") |>
  complete(sex, genetic_ancestry, fill = list(n = 0L)) |>
  mutate(genetic_ancestry = as.character(genetic_ancestry))

anc_violates <- function(g, keep) {
  g |> filter(genetic_ancestry %in% keep, n > 0, n < MIN_CELL) |> nrow() > 0
}
pool_violates <- function(g, pooled) {
  if (!length(pooled)) return(FALSE)
  g |> filter(genetic_ancestry %in% pooled) |>
    group_by(sex) |> summarise(n = sum(n), .groups = "drop") |>
    filter(n > 0, n < MIN_CELL) |> nrow() > 0
}

keep_anc <- sort(unique(anc_grid$genetic_ancestry))
pool_anc <- character(0)
repeat {
  if (!anc_violates(anc_grid, keep_anc) && !pool_violates(anc_grid, pool_anc)) break
  if (!length(keep_anc)) break
  totals <- anc_grid |> filter(genetic_ancestry %in% keep_anc) |>
    group_by(genetic_ancestry) |> summarise(n = sum(n), .groups = "drop") |>
    arrange(n)
  moving <- totals$genetic_ancestry[1]
  pool_anc <- c(pool_anc, moving)
  keep_anc <- setdiff(keep_anc, moving)
}

cat("[log-only] ancestry levels pooled into other_pooled in the sex table:",
    if (length(pool_anc)) paste(pool_anc, collapse = " | ") else "(none)", "\n")
report("ancestry block:", length(keep_anc), "levels reported individually,",
       length(pool_anc), "pooled into other_pooled")

anc_tbl <- bind_rows(
  anc_grid |> filter(genetic_ancestry %in% keep_anc) |> rename(level = genetic_ancestry),
  anc_grid |> filter(genetic_ancestry %in% pool_anc) |>
    group_by(sex) |> summarise(n = sum(n), .groups = "drop") |>
    mutate(level = "other_pooled")
) |>
  mutate(variable = "genetic_ancestry", .before = 1)

anc_chk <- anc_tbl |> group_by(sex) |> summarise(n = sum(n), .groups = "drop") |>
  left_join(SEX_N, by = "sex")
stopifnot(all(anc_chk$n == anc_chk$n_sex))
report("ancestry block sums to each sex stratum's denominator: PASS")

categorical <- bind_rows(binary_tbl, anc_tbl) |>
  left_join(SEX_N, by = "sex") |>
  mutate(pct_within_sex = pct(n, n_sex, 2)) |>
  select(variable, level, sex, n, n_sex, pct_within_sex) |>
  arrange(variable, level, sex)

report("categorical rows:", nrow(categorical), "| of which masked (count below MIN_CELL):",
       sum(categorical$n > 0 & categorical$n < MIN_CELL))

report_table(categorical, "SAGER sex-disaggregated cohort characteristics categorical")

CONTINUOUS <- c(
  enrolment_age         = "enroll_age",
  ehr_span_years        = "EHR_length",
  first_ehr_age         = "first_ehr_age",
  followup_years_post_enrolment = "inc_FU",
  pgs_hf_z              = "Z_MostSimilarPop_PGS_HF"
)

continuous <- imap_dfr(CONTINUOUS, function(col, label) {
  cohort |>
    group_by(sex) |>
    summarise(n_nonmissing = sum(!is.na(.data[[col]])),
              q25    = round(quantile(.data[[col]], 0.25, na.rm = TRUE), 2),
              median = round(median(.data[[col]], na.rm = TRUE), 2),
              q75    = round(quantile(.data[[col]], 0.75, na.rm = TRUE), 2),
              .groups = "drop") |>
    mutate(variable = label, .before = 1)
})

agg_ok(continuous)
report_table(continuous, "SAGER sex-disaggregated cohort characteristics continuous")

stopifnot(sum(SEX_N$n_sex) == nrow(cohort))

recon <- imap_dfr(BINARY, function(col, label) {
  tibble(variable = label,
         n_summed_over_sex = sum(categorical$n[categorical$variable == label]),
         n_pooled_direct   = sum(as.integer(cohort[[col]]) > 0, na.rm = TRUE))
}) |>
  mutate(agrees = n_summed_over_sex == n_pooled_direct)

if (all(recon$agrees)) {
  report("consistency: per-sex counts sum to the pooled count for all",
         nrow(recon), "binary variables: PASS")
} else {
  stop("per-sex counts do not sum to the pooled count - stratification lost rows")
}
report_table(recon, "SAGER sex stratification consistency check")

report("done")
