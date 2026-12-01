# 51_join_first_adult_ehr.R
# Purpose: Converts the first-adult-record dates pulled by 50_pull_first_adult_ehr.py into ages, checks them against the
#          cohort entry ages and writes cache/first_adult_ehr_age.rds (person-level, stays in the workspace) for the
#          strict first-adult-record entry arm of script 49.
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/51_join_first_adult_ehr.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({ library(dplyr); library(data.table) })
source("tools/aou_report.R")
source("tools/surv_helpers.R")

BACKUP <- Sys.getenv("CMP_BACKUP_DIR", unset = "cohort_inputs")
SRC    <- "cache/first_adult_ehr_date.csv"
OUT    <- "cache/first_adult_ehr_age.rds"
stopifnot(file.exists(SRC))

cohort <- load_primary_cohort()

dates <- fread(SRC) |> as_tibble() |>
  transmute(person_id = as.numeric(person_id),
            d18 = as.Date(substr(as.character(first_ehr_date_ge_18), 1, 10)),
            d20 = as.Date(substr(as.character(first_ehr_date_ge_20), 1, 10)))
report("pulled date rows: ", nrow(dates))

e <- new.env(); load(file.path(BACKUP, "phenotyping_intermediate_space.RData"), envir = e)
dob <- data.table::fread("cache/demographics_all_wgs.csv") |> as_tibble() |>
  transmute(person_id = as.numeric(person_id),
            dob = as.Date(substr(as.character(date_of_birth), 1, 10))) |>
  filter(!is.na(dob))

ehr <- get("ehr_dates_df", envir = e) |> as_tibble() |>
  transmute(person_id = as.numeric(person_id),
            f_ehr = as.Date(substr(as.character(first_ehr_date), 1, 10)))

ages <- dates |> inner_join(dob, by = "person_id") |> left_join(ehr, by = "person_id") |>
  transmute(person_id,
            first_adult_ehr_age = as.numeric(d18 - dob) / 365.25,
            first_adult_ehr_age_20 = as.numeric(d20 - dob) / 365.25,
            first_ehr_age_same_basis = as.numeric(f_ehr - dob) / 365.25)

coh <- cohort |> transmute(person_id = as.numeric(person_id), first_ehr_age)
j   <- coh |> left_join(ages, by = "person_id")
n_have <- sum(!is.na(j$first_adult_ehr_age))
report("primary-cohort coverage of first_adult_ehr_age: ", n_have, " of ", nrow(j),
       sprintf("  (%.2f%%)", 100 * n_have / nrow(j)))

TOL <- 0.01

bad_18 <- sum(!is.na(j$first_adult_ehr_age) & j$first_adult_ehr_age < 18 - TOL)

bad_mono <- sum(!is.na(j$first_adult_ehr_age) & !is.na(j$first_ehr_age_same_basis) &
                  j$first_adult_ehr_age < j$first_ehr_age_same_basis - TOL)

bad_basis <- sum(!is.na(j$first_ehr_age_same_basis) & !is.na(j$first_ehr_age) &
                   abs(j$first_ehr_age_same_basis - j$first_ehr_age) > TOL)

report("rows with first_adult_ehr_age < 18 (must be 0): ", bad_18)
report("rows with first_adult_ehr_age < first_ehr_age, same basis (must be 0): ", bad_mono)
report("rows where the derived basis disagrees with cohort$first_ehr_age (must be 0): ", bad_basis)
if (bad_18 > 0 || bad_mono > 0 || bad_basis > 0)
  stop("construction check failed - do not use this column")

pm  <- pmax(j$first_ehr_age, 18)
gap <- j$first_adult_ehr_age - pm
n_gap <- sum(!is.na(gap) & gap > TOL)
report("participants where strict entry is later than the pmax(18) entry: ",
       n_gap, " of ", n_have, sprintf("  (%.2f%%)", 100 * n_gap / n_have))
if (n_gap >= MIN_CELL) {
  qs <- quantile(gap[!is.na(gap) & gap > TOL], c(.25, .5, .75), names = FALSE)
  report("  immortal time credited by pmax, years, quartiles: ",
         paste(sprintf("%.2f", qs), collapse = " / "))
}

saveRDS(ages, OUT)
report("wrote ", OUT, " (person-level, stays in the workbench)")
report("JOIN COMPLETE")
