# 00b_build_cohort_full.R
# Purpose: Cohort build, step 2: rebuilds the phenotype frame with tools/cell30_final_phen.R on the person frame pulled by
#          36_pull_demographics.py (no self-reported race/ethnicity restriction), checks that the rebuild restricted to the
#          participants of the reference frame (00_build_cohort.R) reproduces that frame exactly, and writes
#          cache/cohort_full.rds and cache/final_phen_df_full.rds.
# Reported in: Analytic cohort; Tables 1, S5a and S17
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/00b_build_cohort_full.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({ library(tidyverse); library(data.table); library(lubridate); library(bit64) })
source("tools/aou_report.R")

BACKUP <- Sys.getenv("CMP_BACKUP_DIR", unset = "cohort_inputs")
load(file.path(BACKUP, "phenotyping_intermediate_space.RData"))

orig_person <- dataset_66644339_person_df
sr3_ids <- as.numeric(orig_person$person_id)

demog <- fread("cache/demographics_all_wgs.csv", colClasses = list(character = "date_of_birth"))
dataset_66644339_person_df <- demog |>
  as_tibble() |>
  mutate(person_id = as.numeric(person_id),
         date_of_birth = format(ymd_hms(date_of_birth, truncated = 3, tz = "UTC"), "%Y-%m-%d %H:%M:%S"))

chk <- orig_person |>
  transmute(person_id = as.numeric(person_id),
            dob0 = as.Date(ymd_hms(date_of_birth, truncated = 3)), sex0 = as.character(sex_at_birth)) |>
  inner_join(dataset_66644339_person_df |>
               transmute(person_id, dob1 = as.Date(ymd_hms(date_of_birth)), sex1 = sex_at_birth),
             by = "person_id")
report("orig person rows:", nrow(orig_person), "| matched in new pull:", nrow(chk),
       "| DOB mismatches:", sum(chk$dob0 != chk$dob1, na.rm = TRUE),
       "| sex mismatches:", sum(chk$sex0 != chk$sex1, na.rm = TRUE))

source("tools/cell30_final_phen.R")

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
  pivot_wider(id_cols = person_id, names_from = PGS,
              values_from = c(Z_MostSimilarPop, percentile_MostSimilarPop)) |>
  mutate(person_id = as.integer(person_id))

cohort_full <- final_phen_df |>
  distinct(person_id, .keep_all = TRUE) |>
  filter((last_ehr_age - first_ehr_age) > 1) |>
  mutate(EHR_length = last_ehr_age - first_ehr_age) |>
  inner_join(geno, by = "person_id") |>
  inner_join(pgs,  by = "person_id") |>
  mutate(across(starts_with("prev_"), ~ replace_na(.x, FALSE)),
         inc_FU = as.numeric(interval(enroll_date, last_ehr_date) / years(1))) |>
  as_tibble()

old <- readRDS("cache/cohort.rds") |> arrange(person_id)
sub <- cohort_full |> filter(person_id %in% sr3_ids) |> arrange(person_id) |> select(all_of(names(old)))
same_ids <- identical(old$person_id, sub$person_id)
diff_cols <- if (same_ids) names(old)[!map2_lgl(old, sub, ~ isTRUE(all.equal(.x, .y, check.attributes = FALSE)))] else NA
report("GATE: old rows", nrow(old), "| restricted rebuild rows", nrow(sub),
       "| identical ids:", same_ids, "| columns differing:", if (length(diff_cols)) paste(diff_cols, collapse = " ") else "none")
saveRDS(cohort_full, "cache/cohort_full_staging.rds")
for (v in intersect(diff_cols, c("death_age", "FU_age"))) {
  a <- old[[v]]; b <- sub[[v]]; d <- abs(a - b)
  report(v, ": NA in old only", sum(is.na(a) & !is.na(b)), "| NA in new only", sum(!is.na(a) & is.na(b)),
         "| both present & differ >1e-6:", sum(d > 1e-6, na.rm = TRUE),
         "| differ >1 day:", sum(d > 1/365.25, na.rm = TRUE),
         "| abs diff q50/q99 (years):", signif(quantile(d[d > 1e-6], c(.5, .99), na.rm = TRUE), 3))
}
report("old death_date class:", class(old$death_date)[1], attr(old$death_date, "tzone") %||% "none",
       "| new:", class(sub$death_date)[1], attr(sub$death_date, "tzone") %||% "none",
       "| RData death_df date class:", class(death_df$death_date)[1])
stopifnot(same_ids, length(diff_cols) == 0)

saveRDS(cohort_full, "cache/cohort_full.rds")
saveRDS(final_phen_df, "cache/final_phen_df_full.rds")
report("cohort_full rows:", nrow(cohort_full), "| added vs reference frame:", nrow(cohort_full) - nrow(old),
       "| carriers:", sum(cohort_full$carrier, na.rm = TRUE))
report_table(cohort_full |> count(genetic_ancestry, name = "n") |> mutate(n = if_else(n < 20, NA_integer_, n)),
             "cohort_full by genetic ancestry (pre-QC-flag exclusion; NA = <20)")
report("done")
