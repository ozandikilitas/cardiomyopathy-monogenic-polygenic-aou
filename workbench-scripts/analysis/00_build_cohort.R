# 00_build_cohort.R
# Purpose: Cohort build, step 1: builds the reference analytic frame (phenotypes, carrier flags, polygenic scores)
#          from the phenotyping workspace and cache/genotype_matrix.csv and caches it as cache/cohort.rds; 00b-00d rebuild the analytic cohort from it.
# Reported in: Cohort build (reference frame checked by 00b_build_cohort_full.R)
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/00_build_cohort.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
})

source("tools/aou_report.R")

BACKUP <- Sys.getenv("CMP_BACKUP_DIR", unset = "cohort_inputs")
CACHE  <- "cache"
dir.create(CACHE, showWarnings = FALSE)

load(file.path(BACKUP, "phenotyping_intermediate_space.RData"))

geno_cols <- names(fread("cache/genotype_matrix.csv", sep = "\t", nrows = 1))
keep <- geno_cols[grepl("_carrier$", geno_cols) |
                    geno_cols %in% c("person_id", "genetic_ancestry", "carrier", "carrier_sum")]

geno <- fread("cache/genotype_matrix.csv", sep = "\t", select = keep)

read_pgs <- function(which) {
  fread(file.path(BACKUP, "calc_results", which, "aou/score/aou_pgs.txt.gz"),
        select = c("IID", "PGS", "SUM", "Z_MostSimilarPop", "percentile_MostSimilarPop"))
}

pgs <- bind_rows(read_pgs("NatGen_HeartFailure"), read_pgs("Subphenotype_HeartFailure")) |>
  mutate(PGS = case_when(str_detect(PGS, "PGS005097") ~ "PGS_HF",
                         str_detect(PGS, "PGS004862") ~ "PGS_DCM",
                         str_detect(PGS, "PGS004910") ~ "PGS_HCM")) |>
  filter(!is.na(PGS)) |>
  rename(person_id = IID) |>
  pivot_wider(id_cols = person_id,
              names_from = PGS,
              values_from = c(Z_MostSimilarPop, percentile_MostSimilarPop)) |>
  mutate(person_id = as.integer(person_id))

cohort <- final_phen_df |>
  distinct(person_id, .keep_all = TRUE) |>
  filter((last_ehr_age - first_ehr_age) > 1) |>
  mutate(EHR_length = last_ehr_age - first_ehr_age) |>
  inner_join(geno, by = "person_id") |>
  inner_join(pgs,  by = "person_id") |>
  mutate(
    across(starts_with("prev_"), ~ replace_na(.x, FALSE)),
    inc_FU = as.numeric(interval(enroll_date, last_ehr_date) / years(1))
  ) |>
  as_tibble()

saveRDS(cohort, file.path(CACHE, "cohort.rds"))

report("cohort rows:", nrow(cohort), "cols:", ncol(cohort))
report("carriers:", sum(cohort$carrier, na.rm = TRUE),
       "=", sprintf("%.3f%%", 100 * mean(cohort$carrier, na.rm = TRUE)))

baseline <- tibble(
  quantity = c("N", "carriers", "median_enroll_age", "pct_female",
               "median_EHR_length", "pct_has_hf", "pct_has_nihf", "pct_has_cmp"),
  value = c(nrow(cohort),
            sum(cohort$carrier),
            round(median(cohort$enroll_age, na.rm = TRUE), 1),
            round(100 * mean(cohort$sex_at_birth == "Female", na.rm = TRUE), 1),
            round(median(cohort$EHR_length, na.rm = TRUE), 1),
            round(100 * mean(cohort$has_hf, na.rm = TRUE), 2),
            round(100 * mean(cohort$has_nonischemic_hf, na.rm = TRUE), 2),
            round(100 * mean(cohort$has_cmp, na.rm = TRUE), 2)),
  manuscript = c(229823, 2208, 56, 62, 10, 9.1, 6.2, 4.0)
)
report_table(baseline, "BASELINE vs MANUSCRIPT (Table 1)")

report("cached to", file.path(CACHE, "cohort.rds"))
