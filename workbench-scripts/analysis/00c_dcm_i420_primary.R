# 00c_dcm_i420_primary.R
# Purpose: Cohort build, step 3: defines DCM by ICD-10-CM I42.0 alone (has_dcm, age_dcm), keeps the broader definition
#          (ICD-9-CM 425.4 or ICD-10-CM I42.0) as has_dcm_any and age_dcm_any, adds icd10_age (age on 1 October 2015),
#          and writes cache/cohort.rds.
# Reported in: Primary DCM definition; Tables S2 and S5e
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/00c_dcm_i420_primary.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({ library(tidyverse); library(lubridate); library(bit64) })
source("tools/aou_report.R")

BACKUP <- Sys.getenv("CMP_BACKUP_DIR", unset = "cohort_inputs")
e <- new.env(); load(file.path(BACKUP, "phenotyping_intermediate_space.RData"), envir = e)

occ <- get("dcm_omop_df", envir = e) |>
  transmute(person_id = as.numeric(person_id),
            code = trimws(as.character(source_concept_code)),
            dt = ymd_hms(condition_start_datetime))

first_dt <- function(codes) occ |> filter(code %in% codes) |>
  group_by(person_id) |> summarise(dt = min(dt), .groups = "drop")

cohort <- readRDS("cache/cohort_full.rds")
yrs <- function(dt) as.numeric(difftime(dt, cohort$date_of_birth, units = "days") / 365.25)

any_ <- first_dt(c("425.4", "I42.0"))
i420 <- first_dt("I42.0")
m_any  <- match(cohort$person_id, any_$person_id)
m_i420 <- match(cohort$person_id, i420$person_id)

cohort <- cohort |>
  mutate(has_dcm_any = !is.na(m_any),  age_dcm_any = yrs(any_$dt[m_any]),
         has_dcm_i420 = !is.na(m_i420), age_dcm_i420 = yrs(i420$dt[m_i420]),
         icd10_age = yrs(as.POSIXct("2015-10-01", tz = "UTC")))

ok_flag <- identical(as.logical(cohort$has_dcm), cohort$has_dcm_any)
d <- abs(cohort$age_dcm - cohort$age_dcm_any)
ok_age <- identical(is.na(cohort$age_dcm), is.na(cohort$age_dcm_any)) && all(d < 1e-6, na.rm = TRUE)
report("GATE DCM (425.4|I42.0) rebuilt from occurrences: flag identical", ok_flag, "| age identical", ok_age,
       "| n has_dcm", sum(cohort$has_dcm, na.rm = TRUE))
stopifnot(ok_flag, ok_age)

n_i420_pre <- sum(cohort$has_dcm_i420 & cohort$age_dcm_i420 < cohort$icd10_age, na.rm = TRUE)
cohort <- cohort |>
  mutate(has_dcm = has_dcm_i420, age_dcm = age_dcm_i420,
         prev_dcm = replace_na(age_dcm <= enroll_age, FALSE)) |>
  select(-has_dcm_i420, -age_dcm_i420)

saveRDS(cohort, "cache/cohort.rds")
report("new primary cohort rows:", nrow(cohort), "| DCM (I42.0) cases:", sum(cohort$has_dcm),
       "| DCM (425.4|I42.0) cases:", sum(cohort$has_dcm_any),
       "| I42.0 dated before 2015-10-01:", if (n_i420_pre < 20) "<20" else n_i420_pre)
report("done")
