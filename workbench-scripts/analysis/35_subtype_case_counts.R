# 35_subtype_case_counts.R
# Purpose: Genotype-positive and high-PGS counts among subtype cases used in the Results.
# Reported in: Table S4a; Results text
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/35_subtype_case_counts.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
})

source("tools/aou_report.R")

AUX <- Sys.getenv("AOU_AUX_DIR", unset = "aou_aux")

qc_flagged <- fread(file.path(AUX, "qc/flagged_samples.tsv"), select = "s")$s
cohort <- readRDS("cache/cohort.rds") |> filter(!person_id %in% qc_flagged)

report("primary analytic cohort:", nrow(cohort), "| carriers:", sum(cohort$carrier))

SENTENCES <- tribble(
  ~phenotype, ~outcome_col, ~carrier_col, ~pgs_col,                            ~pgs_label,
  "NICM",     "has_cmp",    "carrier",    "percentile_MostSimilarPop_PGS_HF",  "PGS_HF (PGS005097)",
  "HCM",      "has_hcm",    "HCM_carrier","percentile_MostSimilarPop_PGS_HCM", "PGS_HCM (PGS004910)",
  "DCM",      "has_dcm",    "DCM_carrier","percentile_MostSimilarPop_PGS_DCM", "PGS_DCM (PGS004862)"
)

sentence <- pmap_dfr(SENTENCES, function(phenotype, outcome_col, carrier_col,
                                         pgs_col, pgs_label) {
  stopifnot(all(c(outcome_col, carrier_col, pgs_col) %in% names(cohort)))
  cases <- cohort |> filter(.data[[outcome_col]])
  n_cases <- nrow(cases)
  n_geno  <- sum(cases[[carrier_col]] > 0, na.rm = TRUE)
  n_high  <- sum(cases[[pgs_col]] >= 95, na.rm = TRUE)
  tibble(phenotype,
         score_used = pgs_label,
         n_cases = n_cases,
         n_genotype_positive = n_geno,
         pct_genotype_positive = round(100 * n_geno / n_cases, 1),
         n_high_pgs = n_high,
         pct_high_pgs = round(100 * n_high / n_cases, 1))
})

agg_ok(sentence)
report_table(sentence, "Subtype case genotype-positive and high-PGS counts primary set")
write_gated_csv(sentence, "outputs/subtype_case_counts_primary.csv")
report("wrote outputs/subtype_case_counts_primary.csv")


dcm_high <- sentence$n_high_pgs[sentence$phenotype == "DCM"]
report("DCM high-PGS count > 400 (anchor for the broader DCM definition, ICD-9-CM 425.4 or ICD-10-CM I42.0):", dcm_high > 400)
report("DCM high-PGS on the matched score:", dcm_high)

report("done")
