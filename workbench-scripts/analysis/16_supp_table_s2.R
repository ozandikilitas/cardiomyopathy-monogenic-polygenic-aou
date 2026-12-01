# 16_supp_table_s2.R
# Purpose: Code-level phenotype dictionary with the broader DCM definition (ICD-9-CM 425.4 or ICD-10-CM I42.0);
#          its public OMOP code descriptions are the source of the Table S2 descriptions (see the README note on the S1-S10 builder input).
# Reported in: Table S2 (descriptions)
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/16_supp_table_s2.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(tidyverse)
})

source("tools/aou_report.R")
source("analysis/arrhythmia_code_groups.R")

BACKUP <- Sys.getenv("CMP_BACKUP_DIR", unset = "cohort_inputs")

e <- new.env()
load(file.path(BACKUP, "phenotyping_intermediate_space.RData"), envir = e)

omop <- get("omop_map", envir = e) |>
  transmute(vocabulary_id = as.character(vocabulary_id),
            domain_id     = as.character(domain_id),
            code          = as.character(concept_code),
            description   = as.character(concept_name)) |>
  distinct()

report("omop_map dictionary rows (deduplicated):", nrow(omop))

SOURCE_VOCABS <- c("ICD9CM", "ICD10CM", "CPT4", "ICD9Proc", "ICD10PCS")

omop <- omop |> filter(vocabulary_id %in% SOURCE_VOCABS)
icd <- omop |> filter(str_detect(vocabulary_id, "^ICD"))

RX <- list(
  HF   = "^I11.0|^I13.0|^I13.2|^I50.|^402.01|^402.11|^402.91|^404.01|^404.03|^404.11|^404.13|^404.91|^404.93|^428.",
  NICM = "^425.1|^425.4|^425.8|^I42.0|^I42.1|^I42.2|^I42.5|^I42.8|^I42.9",
  HCM  = "^425.1|^I42.1|^I42.2",
  DCM  = "^425.4|^I42.0",
  CAD  = "^I21|^I22|^I23|^I24.1|^I25.2|^I25.5|^410|^411|^412"
)

by_rx <- function(rx) icd |> filter(str_detect(code, rx))

cad_proc <- omop |>
  filter(domain_id == "Procedure",
         str_detect(vocabulary_id, "ICD|CPT"),
         str_detect(description, regex("coronary artery bypass|coronary angioplasty|coronary stent",
                                       ignore_case = TRUE)))

row_of <- function(df, phenotype, role, subtype = NA_character_, note = NA_character_) {
  df |> transmute(phenotype, role, subtype, vocabulary = vocabulary_id,
                  code, description, note)
}

NIHF_NOTE <- paste(
  "NIHF is derived, not coded directly: a participant with >=1 heart-failure code",
  "and either no coronary-artery-disease code or a first CAD code more than one",
  "year after the first HF code."
)

parts <- list(
  row_of(by_rx(RX$NICM), "Non-ischemic cardiomyopathy (NICM)", "include"),
  row_of(by_rx(RX$HCM), "Hypertrophic cardiomyopathy (HCM)", "include",
         note = "Subtype of NICM."),
  row_of(by_rx(RX$DCM), "Dilated cardiomyopathy (DCM)", "include",
         note = "Subtype of NICM."),
  row_of(by_rx(RX$HF), "All-cause heart failure (ACHF)", "include"),
  row_of(by_rx(RX$HF), "Non-ischemic heart failure (NIHF)", "include", note = NIHF_NOTE),
  row_of(by_rx(RX$CAD), "Non-ischemic heart failure (NIHF)", "exclude",
         note = "Coronary artery disease, diagnosis codes. Used to exclude ischemic aetiology."),
  row_of(cad_proc, "Non-ischemic heart failure (NIHF)", "exclude",
         note = "Coronary artery disease, revascularisation procedures. Matched on procedure name.")
)

cm_space <- icd |> filter(str_detect(code, "^425|^I42"), str_detect(code, fixed(".")))
cm_excluded <- cm_space |> filter(!str_detect(code, RX$NICM))

takotsubo <- icd |>
  filter(str_detect(description, regex("takotsubo|stress[- ]induced|stress cardiomyopathy",
                                       ignore_case = TRUE)))

parts <- c(parts, list(
  row_of(cm_excluded, "Non-ischemic cardiomyopathy (NICM)", "exclude",
         note = "Cardiomyopathy code deliberately outside the NICM definition (Methods: alcohol-related and other secondary forms)."),
  row_of(takotsubo, "Non-ischemic cardiomyopathy (NICM)", "exclude",
         note = "Stress-induced (takotsubo) cardiomyopathy, excluded per Methods.")
))

VENT_NOTE <- paste(
  "Ventricular tachyarrhythmia: ventricular tachycardia, fibrillation or",
  "flutter diagnosis, or catheter ablation for ventricular tachycardia.",
  "Defibrillator device codes are deliberately excluded — in a cardiomyopathy",
  "carrier cohort an implantable defibrillator is frequently placed for primary",
  "prevention, so the device marks the indication rather than an arrhythmic event."
)
SVT_NOTE <- paste(
  "Supraventricular tachyarrhythmia: atrial fibrillation or flutter, or",
  "pre-excitation, or ablation of the AV node / a supraventricular focus / atrial",
  "fibrillation."
)
UNATTR_NOTE <- paste(
  "Tachyarrhythmia code not attributable to a chamber: a diagnostic",
  "electrophysiology component, the add-on ablation code 93655 (which may follow",
  "either a supraventricular or a ventricular ablation), or a defibrillator device",
  "code. Counted in the combined tachyarrhythmia phenotype but in NEITHER the",
  "ventricular nor the supraventricular subtype."
)
ARREST_NOTE <- paste(
  "Analysed separately as the cardiac-arrest sensitivity endpoint; still",
  "excluded from the tachyarrhythmia and conduction subtypes."
)

arm_codes <- tibble(
  code = c(TACHY, BRADY, OTHER),
  subtype = c(rep("tachyarrhythmia", length(TACHY)),
              rep("bradyarrhythmia / conduction", length(BRADY)),
              rep("other — excluded from both subtypes", length(OTHER)))
) |>
  mutate(
    subtype_detail = case_when(
      code %in% VENTRICULAR          ~ "ventricular tachyarrhythmia",
      code %in% SUPRAVENTRICULAR     ~ "supraventricular tachyarrhythmia",
      code %in% TACHY_UNATTRIBUTABLE ~ "tachyarrhythmia, not attributable to a chamber",
      code %in% CARDIAC_ARREST       ~ "cardiac arrest (sensitivity endpoint)",
      TRUE                           ~ NA_character_),
    note = case_when(
      code %in% CARDIAC_ARREST       ~ paste(OTHER_REASON[code], ARREST_NOTE),
      str_starts(subtype, "other")   ~ OTHER_REASON[code],
      code %in% VENTRICULAR          ~ VENT_NOTE,
      code %in% SUPRAVENTRICULAR     ~ SVT_NOTE,
      code %in% TACHY_UNATTRIBUTABLE ~ UNATTR_NOTE,
      TRUE                           ~ NA_character_))

arm <- arm_codes |>
  left_join(omop |> filter(str_detect(vocabulary_id, "^ICD|^CPT")) |>
              distinct(code, .keep_all = TRUE),
            by = "code") |>
  transmute(phenotype = "Arrhythmia", role = "include", subtype, subtype_detail,
            vocabulary = vocabulary_id, code, description, note)

missing_desc <- arm |> filter(is.na(description)) |> pull(code)
if (length(missing_desc)) {
  report("NOTE codes with no dictionary description:", paste(missing_desc, collapse = ","))
}

parts <- c(parts, list(arm))

s2 <- bind_rows(parts) |>
  arrange(phenotype, role, subtype, vocabulary, code) |>
  distinct(phenotype, role, subtype, vocabulary, code, .keep_all = TRUE)

observed_codes <- function(...) {
  objs <- c(...)
  out <- character(0)
  for (o in objs) {
    if (!exists(o, envir = e)) next
    df <- get(o, envir = e)
    if (!"source_concept_code" %in% names(df)) next
    out <- c(out, unique(as.character(df$source_concept_code)))
  }
  unique(trimws(out))
}

seen <- unique(c(
  observed_codes("cmp_omop_df", "hcm_omop_df", "dcm_omop_df"),
  observed_codes("hf_omop_df"),
  observed_codes("cad_omop_diag_df", "cad_omop_proc_df"),
  observed_codes("arm_omop_diag_df", "arm_omop_proc_df")
))
report("distinct source codes observed across all phenotype pulls:", length(seen))

s2 <- s2 |>
  mutate(observed_in_cohort = case_when(
    str_detect(phenotype, "NICM") & role == "exclude" ~ NA,
    TRUE ~ code %in% seen
  ))

summary_tbl <- s2 |>
  group_by(phenotype, role) |>
  summarise(distinct_codes = n(),
            distinct_codes_observed = sum(observed_in_cohort, na.rm = TRUE),
            not_queried = sum(is.na(observed_in_cohort)),
            .groups = "drop") |>
  arrange(phenotype, role) |>
  as.data.frame()

report_table(summary_tbl, "SUPPLEMENTARY TABLE S2 — codes per phenotype")

subtype_tbl <- s2 |>
  filter(phenotype == "Arrhythmia") |>
  count(subtype, name = "distinct_codes") |>
  as.data.frame()
report_table(subtype_tbl, "S2 arrhythmia subtype partition")

detail_tbl <- s2 |>
  filter(phenotype == "Arrhythmia", !is.na(subtype_detail)) |>
  count(subtype, subtype_detail, name = "distinct_codes") |>
  as.data.frame()
report_table(detail_tbl, "S2 arrhythmia subtype detail ventricular supraventricular arrest")

path <- save_table(s2, "supplementary table s2 long format")
report("full S2 written:", path, "|", nrow(s2), "rows x", ncol(s2), "cols")

report("checks:")
report("  every row has a description:", all(!is.na(s2$description)))
report("  arrhythmia codes total (expect 116):",
       s2 |> filter(phenotype == "Arrhythmia") |> nrow())
report("  HCM+DCM codes are a subset of NICM includes:",
       all(s2 |> filter(phenotype |> str_detect("HCM|DCM")) |> pull(code) %in%
             (s2 |> filter(phenotype |> str_detect("NICM"), role == "include") |> pull(code))))
clash <- s2 |> count(phenotype, code) |> filter(n > 1)
report("  no code is both included and excluded for the same phenotype:", nrow(clash) == 0)
if (nrow(clash)) {
  detail <- s2 |>
    semi_join(clash, by = c("phenotype", "code")) |>
    arrange(phenotype, code, role)
  report("  CLASHES (", nrow(clash), "codes ):")
  for (i in seq_len(min(nrow(detail), 24))) {
    report("   ", detail$phenotype[i], "|", detail$code[i], "|", detail$vocabulary[i],
           "|", detail$role[i], "|", detail$description[i])
  }
}

SUPP <- Sys.getenv("CMP_SUPP_DIR", unset = "supp_tables")

sheet_map <- list(
  "Non_ischemic_cardiomyopathy" = "Non-ischemic cardiomyopathy (NICM)",
  "Heart_Failure"               = "All-cause heart failure (ACHF)",
  "Coronary_artery_disease"     = "Non-ischemic heart failure (NIHF)",
  "Arrhythmia"                  = "Arrhythmia"
)

report("versus the observed-code S2 sheets:")
for (sheet in names(sheet_map)) {
  f <- file.path(SUPP, paste0("supp_1524362__", sheet, ".csv"))
  old <- read.csv(f, skip = 1, stringsAsFactors = FALSE)
  old_codes <- unique(trimws(as.character(old$source_concept_code)))
  new_codes <- s2 |> filter(phenotype == sheet_map[[sheet]]) |> pull(code) |> unique()
  missing <- setdiff(old_codes, new_codes)
  report("  ", sheet, ": sheet", length(old_codes),
         "| dictionary", length(new_codes),
         "| sheet codes not in the dictionary:", length(missing))
  if (length(missing)) {
    report("     MISSING:", paste(head(missing, 15), collapse = ","))
  }
}

report("done")
