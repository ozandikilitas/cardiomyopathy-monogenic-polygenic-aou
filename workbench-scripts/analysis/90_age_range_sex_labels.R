# 90_age_range_sex_labels.R
# Purpose: age range of both cohorts as binned counts at the edges of the age distribution, and the
#          sex-at-birth response categories present in each cohort.
# Reported in: Methods; Table 1
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/90_age_range_sex_labels.R
# An exact minimum or maximum is one participant's value, so only binned counts (cells < 20 masked) are
# reported: youngest single-year bins (<18, 18, 19) and oldest bins (85-89, 90+), and whether the
# youngest and oldest reportable bins hold >= 20 participants. The text then states e.g. "18 to 90
# years or older" without disclosing an extreme value.
# Sex: the sex-at-birth response categories with masked counts, so the Table 1 "other" row can be
# labeled with the program's response options.
# Cohorts and age definitions are those of 70_table1_by_carrier.R. Outputs go to outputs/ (masked).
.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({ library(tidyverse); library(data.table) })
source("tools/aou_report.R")

BACKUP <- Sys.getenv("CMP_BACKUP_DIR", unset = "cohort_inputs")
AUX <- Sys.getenv("AOU_AUX_DIR", unset = "aou_aux")
qc_flagged <- fread(file.path(AUX, "qc/flagged_samples.tsv"), select = "s")$s

full <- fread("cache/genotype_matrix.csv", sep = "\t", select = "person_id") |>
  as_tibble() |> filter(!person_id %in% qc_flagged) |> mutate(person_id = as.numeric(person_id))
stopifnot(nrow(full) == 413843L)
demog <- fread("cache/demographics_all_wgs.csv", select = c("person_id", "date_of_birth", "sex_at_birth"),
               colClasses = list(character = "date_of_birth")) |> as_tibble() |>
  transmute(person_id = as.numeric(person_id),
            date_of_birth = as.Date(substr(date_of_birth, 1, 10)),
            sex_at_birth = as.character(sex_at_birth))
e <- new.env(); load(file.path(BACKUP, "phenotyping_intermediate_space.RData"), envir = e)
enrol <- get("enroll_df", envir = e) |> as_tibble() |>
  transmute(person_id = as.numeric(person_id),
            consent_date = as.Date(substr(as.character(primary_consent_date), 1, 10)))
full <- full |> left_join(demog, by = "person_id") |> left_join(enrol, by = "person_id") |>
  mutate(age = as.numeric(consent_date - date_of_birth) / 365.25)

coh <- readRDS("cache/cohort.rds") |> filter(!person_id %in% qc_flagged) |>
  mutate(age = enroll_age, sex_at_birth = as.character(sex_at_birth))
stopifnot(nrow(coh) == 264294L)

age_bins <- function(d, cohort) {
  a <- floor(d$age)
  tibble(cohort = cohort,
         bin = c("missing", "<18", "18", "19", "20-24", "80-84", "85-89", "90+"),
         n = c(sum(is.na(a)), sum(a < 18, na.rm = TRUE), sum(a == 18, na.rm = TRUE),
               sum(a == 19, na.rm = TRUE), sum(a >= 20 & a <= 24, na.rm = TRUE),
               sum(a >= 80 & a <= 84, na.rm = TRUE), sum(a >= 85 & a <= 89, na.rm = TRUE),
               sum(a >= 90, na.rm = TRUE)))
}
ages <- bind_rows(age_bins(full, "genotyped"), age_bins(coh, "analytic"))
report_table(ages, "age at consent, edge bins (years, floor)")

sexes <- bind_rows(full |> count(cohort = "genotyped", sex_at_birth = coalesce(sex_at_birth, "(missing)")),
                   coh |> count(cohort = "analytic", sex_at_birth = coalesce(sex_at_birth, "(missing)")))
report_table(sexes, "sex at birth response categories")
