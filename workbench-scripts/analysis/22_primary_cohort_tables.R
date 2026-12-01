# 22_primary_cohort_tables.R
# Purpose: Cohort tables on the primary analysis set, including subtype case counts.
# Reported in: Table S4a
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/22_primary_cohort_tables.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
})

source("tools/aou_report.R")

AUX <- Sys.getenv("AOU_AUX_DIR", unset = "aou_aux")

cohort <- readRDS("cache/cohort.rds")
qc_flagged <- fread(file.path(AUX, "qc/flagged_samples.tsv"), select = "s")$s

n_before_qc <- nrow(cohort)
cohort <- cohort |> filter(!person_id %in% qc_flagged)
N_PRIMARY <- nrow(cohort)

report("analytic cohort before QC exclusion:", n_before_qc,
       "| primary (QC-flagged removed):", N_PRIMARY,
       "| carriers:", sum(cohort$carrier))


cohort <- cohort |> mutate(stratum = as.character(genetic_ancestry))

anc_counts <- cohort |> count(stratum, name = "n")
small_anc <- anc_counts$stratum[anc_counts$n > 0 & anc_counts$n < MIN_CELL]

cat("[log-only] ancestry levels present:",
    paste(anc_counts$stratum, collapse = " | "), "\n")
cat("[log-only] ancestry levels below MIN_CELL as strata:",
    if (length(small_anc)) paste(small_anc, collapse = " | ") else "(none)", "\n")

cohort_all <- cohort
if (length(small_anc)) {
  report("ancestry strata below MIN_CELL and therefore not shown separately:",
         length(small_anc))
  cohort <- cohort |> filter(!stratum %in% small_anc)
}

ANC_N <- cohort |> count(stratum, name = "n_stratum")
report("ancestry strata reported:", nrow(ANC_N), "|",
       paste(ANC_N$stratum, collapse = " "))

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
    group_by(stratum) |>
    summarise(n = sum(as.integer(.data[[col]]) > 0, na.rm = TRUE), .groups = "drop") |>
    mutate(variable = label, level = "yes", .before = 1)
})

sex_grid <- cohort |>
  count(stratum, sex_at_birth, name = "n") |>
  complete(stratum, sex_at_birth, fill = list(n = 0L)) |>
  mutate(sex_at_birth = as.character(sex_at_birth))

sex_violates <- function(g, keep) {
  g |> filter(sex_at_birth %in% keep, n > 0, n < MIN_CELL) |> nrow() > 0
}
pool_violates <- function(g, pooled) {
  if (!length(pooled)) return(FALSE)
  g |> filter(sex_at_birth %in% pooled) |>
    group_by(stratum) |> summarise(n = sum(n), .groups = "drop") |>
    filter(n > 0, n < MIN_CELL) |> nrow() > 0
}

keep_sex <- sort(unique(sex_grid$sex_at_birth))
pool_sex <- character(0)
repeat {
  if (!sex_violates(sex_grid, keep_sex) && !pool_violates(sex_grid, pool_sex)) break
  if (!length(keep_sex)) break
  totals <- sex_grid |> filter(sex_at_birth %in% keep_sex) |>
    group_by(sex_at_birth) |> summarise(n = sum(n), .groups = "drop") |> arrange(n)
  moving <- totals$sex_at_birth[1]
  pool_sex <- c(pool_sex, moving)
  keep_sex <- setdiff(keep_sex, moving)
}

cat("[log-only] sex levels pooled into other_or_not_reported:",
    if (length(pool_sex)) paste(pool_sex, collapse = " | ") else "(none)", "\n")
report("sex block:", length(keep_sex), "levels reported individually,",
       length(pool_sex), "pooled")

sex_tbl <- bind_rows(
  sex_grid |> filter(sex_at_birth %in% keep_sex) |> rename(level = sex_at_birth),
  sex_grid |> filter(sex_at_birth %in% pool_sex) |>
    group_by(stratum) |> summarise(n = sum(n), .groups = "drop") |>
    mutate(level = "other_or_not_reported")
) |>
  mutate(variable = "sex_at_birth", .before = 1)

sex_chk <- sex_tbl |> group_by(stratum) |> summarise(n = sum(n), .groups = "drop") |>
  left_join(ANC_N, by = "stratum")
stopifnot(all(sex_chk$n == sex_chk$n_stratum))
report("sex block sums to each ancestry stratum's denominator: PASS")

categorical <- bind_rows(binary_tbl, sex_tbl) |>
  left_join(ANC_N, by = "stratum") |>
  mutate(measure = "n (%)",
         pct_or_median_iqr = pct(n, n_stratum, 2))

CONTINUOUS <- c(
  enrolment_age                 = "enroll_age",
  ehr_span_years                = "EHR_length",
  first_ehr_age                 = "first_ehr_age",
  followup_years_post_enrolment = "inc_FU",
  pgs_hf_z                      = "Z_MostSimilarPop_PGS_HF"
)

continuous <- imap_dfr(CONTINUOUS, function(col, label) {
  cohort |>
    group_by(stratum) |>
    summarise(n = sum(!is.na(.data[[col]])),
              q25    = quantile(.data[[col]], 0.25, na.rm = TRUE),
              median = median(.data[[col]], na.rm = TRUE),
              q75    = quantile(.data[[col]], 0.75, na.rm = TRUE),
              .groups = "drop") |>
    mutate(variable = label, level = "median [IQR]", .before = 1)
}) |>
  left_join(ANC_N, by = "stratum") |>
  mutate(measure = "median [IQR]",
         pct_or_median_iqr = sprintf("%.2f [%.2f-%.2f]", median, q25, q75)) |>
  select(variable, level, stratum, n, n_stratum, measure, pct_or_median_iqr)

agg_ok(continuous)

table1 <- bind_rows(
  categorical |> select(variable, level, stratum, n, n_stratum, measure, pct_or_median_iqr),
  continuous
) |>
  arrange(variable, level, stratum)

report("Table 1 rows:", nrow(table1),
       "| masked cells (count below MIN_CELL):",
       sum(table1$n > 0 & table1$n < MIN_CELL))

report_table(table1, "Table 1 cohort characteristics by ancestry primary set")
write_gated_csv(table1, "outputs/table1_by_ancestry_primary.csv")
report("wrote outputs/table1_by_ancestry_primary.csv")

carrier_by_anc <- cohort |>
  group_by(stratum) |>
  summarise(n_carriers = sum(carrier > 0, na.rm = TRUE),
            n_stratum  = n(), .groups = "drop") |>
  arrange(desc(n_stratum))

carrier_tbl <- bind_rows(
  tibble(stratum = "overall_primary",
         n_carriers = sum(cohort_all$carrier > 0, na.rm = TRUE),
         n_stratum  = nrow(cohort_all)),
  carrier_by_anc
) |>
  mutate(carrier_pct = if_else(n_carriers > 0 & n_carriers < MIN_CELL,
                               NA_real_, round(100 * n_carriers / n_stratum, 4)))

report("carrier rows:", nrow(carrier_tbl), "| masked:",
       sum(carrier_tbl$n_carriers > 0 & carrier_tbl$n_carriers < MIN_CELL))
report_table(carrier_tbl, "Carrier status counts overall and by ancestry primary set")
write_gated_csv(carrier_tbl, "outputs/carrier_counts_by_ancestry_primary.csv")
report("wrote outputs/carrier_counts_by_ancestry_primary.csv")

report("by-gene carrier counts: full-cohort basis, see analysis/26_fig1_gene_distribution.R",
       "- deliberately not reported on the analytic frame")

SUBTYPES <- c(
  HCM        = "has_hcm",
  DCM        = "has_dcm",
  NICM       = "has_cmp",
  ACHF       = "has_hf",
  NIHF       = "has_nonischemic_hf",
  Arrhythmia = "has_arm"
)

ANC3 <- c("eur", "afr", "amr")
cohort3 <- cohort_all |> filter(stratum %in% ANC3)

subtypes <- imap_dfr(SUBTYPES, function(col, label) {
  tibble(phenotype = label,
         n_cases_all_ancestry = sum(as.integer(cohort_all[[col]]) > 0, na.rm = TRUE),
         n_cohort_all_ancestry = nrow(cohort_all),
         n_cases_eur_afr_amr = sum(as.integer(cohort3[[col]]) > 0, na.rm = TRUE),
         n_cohort_eur_afr_amr = nrow(cohort3))
}) |>
  mutate(case_pct_all_ancestry = round(100 * n_cases_all_ancestry / n_cohort_all_ancestry, 4)) |>
  arrange(desc(n_cases_all_ancestry))

agg_ok(subtypes)


report_table(subtypes, "Subtype case counts primary set")
write_gated_csv(subtypes, "outputs/subtype_case_counts_primary.csv")
report("wrote outputs/subtype_case_counts_primary.csv")

report("done")
