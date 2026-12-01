# surv_helpers.R
# Purpose: Single definition of the primary analytic cohort loader and of the survival time scale
#          (build_surv()), shared by the time-to-event scripts so the definitions cannot drift.
# Run from workbench-scripts/ in the All of Us Researcher Workbench: source()d by analysis/08_time_to_event.R,
#   38_fig2_fig4_timetoevent_unified.R and the other time-to-event scripts
#
# Requires: dplyr (for the pipe/mutate) and data.table::fread for the QC list.

AUX_DIR <- Sys.getenv("AOU_AUX_DIR", unset = "aou_aux")

#' The primary (QC-applied) analytic cohort.
#'
#' cache/cohort.rds minus the All of Us QC-flagged samples. Centralised so
#' "primary" means one thing in every script.
load_primary_cohort <- function() {
  qc_flagged <- data.table::fread(file.path(AUX_DIR, "qc/flagged_samples.tsv"),
                                  select = "s")$s
  readRDS("cache/cohort.rds") |> dplyr::filter(!person_id %in% qc_flagged)
}

# -----------------------------------------------------------------------------
# Build the competing-risks time scale for one outcome.
#   status 0 = censored, 1 = disease, 2 = death without disease
# Entry at first coded record (Scheme B), cap at age 90.
# -----------------------------------------------------------------------------
# NIHF shares age_hf with ACHF but is a strict subset of it: a participant whose
# first HF code is ischemic has age_hf set but has_nonischemic_hf FALSE. Such a
# participant is CENSORED at that date, not counted as an event and not followed
# onward - having developed ischemic HF they are no longer at risk of incident
# non-ischemic HF as a first heart-failure event. Using age_hf alone to define
# the event would silently make NIHF identical to ACHF.
# Both options default to FALSE (the primary analysis); they exist for sensitivity
# analyses.
#   exclude_prevalent: drop cases coded at/before entry instead of following them
#                      as non-cases (2-3% of cases)
#   dcm_icd10_entry:   DCM entry at max(first record, 2015-10-01)
build_surv <- function(df, outcome, age_col, exclude_prevalent = FALSE, dcm_icd10_entry = FALSE) {
  df |>
    mutate(
      # DCM is defined by ICD-10-CM I42.0 only, which cannot be coded before the
      # ICD-10 transition, so DCM time at risk starts at max(first record, 2015-10-01).
      entry     = if (dcm_icd10_entry && outcome == "has_dcm")
                    pmax(first_ehr_age, icd10_age) else first_ehr_age,
      dx_age    = .data[[age_col]],
      is_case   = coalesce(.data[[outcome]], FALSE),
      # earliest post-entry exit, whichever comes first
      dx_valid    = !is.na(dx_age)     & dx_age     > entry,
      death_valid = !is.na(death_age)  & death_age  > entry,
      dx_first    = dx_valid & (!death_valid | dx_age <= death_age),
      status = case_when(
        dx_first &  is_case ~ 1L,   # the outcome of interest
        dx_first & !is_case ~ 0L,   # competing diagnosis: censor here
        death_valid         ~ 2L,   # died without the diagnosis
        TRUE                ~ 0L),
      stop = case_when(
        dx_first    ~ dx_age,
        status == 2L ~ death_age,
        TRUE         ~ FU_age)
    ) |>
    # Optional: a case whose qualifying code is at/before entry is PREVALENT for
    # this outcome - exclude it rather than follow it as a non-case (the default
    # follows it as a non-case; 2-3% of cases).
    filter(!(exclude_prevalent & is_case & !is.na(dx_age) & dx_age <= entry)) |>
    filter(!is.na(entry), !is.na(stop), stop > entry) |>
    mutate(status = if_else(stop > 90, 0L, status),
           stop   = pmin(stop, 90),
           Z_PGS  = Z_MostSimilarPop_PGS_HF)
}
