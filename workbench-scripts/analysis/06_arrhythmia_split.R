# 06_arrhythmia_split.R
# Purpose: Splits the arrhythmia phenotype into subtypes using analysis/arrhythmia_code_groups.R and caches the split.
# Reported in: Input to 39_supp_arrhythmia_timetoevent.R (Supplementary Fig. S5); Table S2 arrhythmia partition
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/06_arrhythmia_split.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(tidyverse)
  library(rms)
})

source("tools/aou_report.R")

BACKUP <- Sys.getenv("CMP_BACKUP_DIR", unset = "cohort_inputs")

source("analysis/arrhythmia_code_groups.R")

e <- new.env()
load(file.path(BACKUP, "phenotyping_intermediate_space.RData"), envir = e)

occ <- bind_rows(
  get("arm_omop_diag_df", envir = e) |>
    transmute(person_id, code = as.character(source_concept_code),
              when = condition_start_datetime),
  get("arm_omop_proc_df", envir = e) |>
    transmute(person_id, code = as.character(source_concept_code),
              when = procedure_datetime)
) |>
  mutate(when = ymd_hms(when),
         group = case_when(code %in% TACHY ~ "tachy",
                           code %in% BRADY ~ "brady",
                           code %in% OTHER ~ "other",
                           TRUE            ~ "UNASSIGNED"),
         subgroup = case_when(code %in% VENTRICULAR      ~ "ventricular",
                              code %in% SUPRAVENTRICULAR ~ "supraventricular",
                              code %in% CARDIAC_ARREST   ~ "cardiac_arrest",
                              TRUE                       ~ NA_character_))

unassigned <- occ |> filter(group == "UNASSIGNED") |> distinct(code) |> pull(code)
if (length(unassigned)) {
  report("WARNING unassigned codes:", paste(unassigned, collapse = ","))
} else {
  report("all observed arrhythmia codes assigned")
}

coverage <- tibble(
  group = c("tachy", "brady", "other",
            "ventricular (subset of tachy)",
            "supraventricular (subset of tachy)",
            "tachy, attributable to neither chamber",
            "cardiac_arrest (subset of other)"),
  n_codes = c(length(TACHY), length(BRADY), length(OTHER),
              length(VENTRICULAR), length(SUPRAVENTRICULAR),
              length(TACHY_UNATTRIBUTABLE), length(CARDIAC_ARREST)),
  is_partition_member = c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE, FALSE)
)
report_table(coverage, "CODE ASSIGNMENT")

new_group_codes <- bind_rows(
  tibble(group = "ventricular_tachyarrhythmia", code = VENTRICULAR,
         parent_group = "tachy"),
  tibble(group = "supraventricular_tachyarrhythmia", code = SUPRAVENTRICULAR,
         parent_group = "tachy"),
  tibble(group = "tachy_not_attributable_to_a_chamber", code = TACHY_UNATTRIBUTABLE,
         parent_group = "tachy"),
  tibble(group = "cardiac_arrest", code = CARDIAC_ARREST, parent_group = "other")
) |>
  mutate(coding_system = case_when(grepl("^[0-9]{5}$", code) ~ "CPT",
                                   grepl("^[A-Z]", code)     ~ "ICD-10-CM",
                                   TRUE                      ~ "ICD-9-CM"),
         observed_in_cohort = code %in% unique(occ$code)) |>
  arrange(group, coding_system, code)

report_table(new_group_codes, "CODE ASSIGNMENT for the ventricular and cardiac arrest subsets")

per_person <- occ |>
  filter(group %in% c("tachy", "brady")) |>
  group_by(person_id, group) |>
  summarise(first_when = min(when, na.rm = TRUE), n_code = n(), .groups = "drop") |>
  pivot_wider(id_cols = person_id, names_from = group,
              values_from = c(first_when, n_code))

per_person_sub <- occ |>
  filter(!is.na(subgroup)) |>
  group_by(person_id, subgroup) |>
  summarise(first_when = min(when, na.rm = TRUE), n_code = n(), .groups = "drop") |>
  pivot_wider(id_cols = person_id, names_from = subgroup,
              values_from = c(first_when, n_code))

cohort <- readRDS("cache/cohort.rds") |>
  left_join(per_person, by = "person_id") |>
  left_join(per_person_sub, by = "person_id") |>
  mutate(
    has_tachy = !is.na(first_when_tachy),
    has_brady = !is.na(first_when_brady),
    age_tachy = as.numeric(difftime(first_when_tachy, date_of_birth, units = "days") / 365.25),
    age_brady = as.numeric(difftime(first_when_brady, date_of_birth, units = "days") / 365.25),
    n_code_tachy = coalesce(n_code_tachy, 0L),
    n_code_brady = coalesce(n_code_brady, 0L),
    has_vtach  = !is.na(first_when_ventricular),
    has_svt    = !is.na(first_when_supraventricular),
    has_arrest = !is.na(first_when_cardiac_arrest),
    age_vtach  = as.numeric(difftime(first_when_ventricular, date_of_birth, units = "days") / 365.25),
    age_svt    = as.numeric(difftime(first_when_supraventricular, date_of_birth, units = "days") / 365.25),
    age_arrest = as.numeric(difftime(first_when_cardiac_arrest, date_of_birth, units = "days") / 365.25),
    n_code_ventricular      = coalesce(n_code_ventricular, 0L),
    n_code_supraventricular = coalesce(n_code_supraventricular, 0L),
    n_code_cardiac_arrest   = coalesce(n_code_cardiac_arrest, 0L)
  )

composition <- cohort |>
  summarise(
    n_original_arrhythmia = sum(has_arm, na.rm = TRUE),
    n_tachy               = sum(has_tachy),
    n_brady               = sum(has_brady),
    n_both                = sum(has_tachy & has_brady),
    n_tachy_only          = sum(has_tachy & !has_brady),
    n_brady_only          = sum(has_brady & !has_tachy),
    n_neither             = sum(has_arm & !has_tachy & !has_brady, na.rm = TRUE),
    n_ventricular         = sum(has_vtach),
    n_supraventricular    = sum(has_svt),
    n_vt_and_svt          = sum(has_vtach & has_svt),
    n_ventricular_only    = sum(has_vtach & !has_svt),
    n_cardiac_arrest      = sum(has_arrest)
  ) |>
  pivot_longer(everything(), names_to = "quantity", values_to = "n") |>
  mutate(pct_of_original = round(100 * n / sum(cohort$has_arm, na.rm = TRUE), 1))

agg_ok(composition)
report_table(composition, "COMPOSITION OF THE ORIGINAL ARRHYTHMIA PHENOTYPE")

carrier_or <- function(df, y, label) {
  d <- df |> filter(!is.na(.data[[y]]), !is.na(enroll_age), !is.na(sex_at_birth))
  assign("dd", datadist(d), envir = .GlobalEnv)
  options(datadist = "dd")
  fit <- lrm(as.formula(sprintf("%s ~ rcs(enroll_age, 3) + sex_at_birth + carrier", y)),
             data = d, x = TRUE, y = TRUE)
  est <- unname(coef(fit)["carrier"])
  se  <- unname(sqrt(vcov(fit)["carrier", "carrier"]))
  tibble(phenotype = label,
         n_cases = sum(as.integer(d[[y]]), na.rm = TRUE),
         n_carrier_cases = sum(as.integer(d[[y]]) & d$carrier == 1, na.rm = TRUE),
         OR = round(exp(est), 2),
         lo = round(exp(est - 1.96 * se), 2),
         hi = round(exp(est + 1.96 * se), 2))
}

cohort <- cohort |>
  mutate(has_arm_i = as.integer(has_arm),
         has_tachy_i = as.integer(has_tachy),
         has_brady_i = as.integer(has_brady),
         has_tachy_only_i = as.integer(has_tachy & !has_brady),
         has_brady_only_i = as.integer(has_brady & !has_tachy),
         has_vtach_i  = as.integer(has_vtach),
         has_svt_i    = as.integer(has_svt),
         has_arrest_i = as.integer(has_arrest))

or_tbl <- bind_rows(
  carrier_or(cohort, "has_arm_i",        "Arrhythmia (as published)"),
  carrier_or(cohort, "has_tachy_i",      "Tachyarrhythmia"),
  carrier_or(cohort, "has_brady_i",      "Bradyarrhythmia / conduction"),
  carrier_or(cohort, "has_tachy_only_i", "Tachyarrhythmia, no conduction disease"),
  carrier_or(cohort, "has_brady_only_i", "Conduction disease, no tachyarrhythmia"),
  carrier_or(cohort, "has_vtach_i",      "Ventricular tachyarrhythmia"),
  carrier_or(cohort, "has_svt_i",        "Supraventricular tachyarrhythmia"),
  carrier_or(cohort, "has_arrest_i",     "Cardiac arrest (sensitivity)")
)

small <- or_tbl |> filter(n_carrier_cases < MIN_CELL)
if (nrow(small)) {
  for (i in seq_len(nrow(small)))
    report("  SUPPRESS OR row", small$phenotype[i],
           ": carrier cases below", MIN_CELL, "- row dropped")
  or_tbl <- or_tbl |> filter(n_carrier_cases >= MIN_CELL)
}

agg_ok(or_tbl)
report_table(or_tbl, "CARRIER ORs BY ARRHYTHMIA SUBTYPE")

saveRDS(cohort |> select(person_id, has_tachy, has_brady, age_tachy, age_brady,
                         n_code_tachy, n_code_brady,
                         has_vtach, has_svt, has_arrest,
                         age_vtach, age_svt, age_arrest,
                         n_code_ventricular, n_code_supraventricular,
                         n_code_cardiac_arrest),
        "cache/arrhythmia_split.rds")
report("done")
