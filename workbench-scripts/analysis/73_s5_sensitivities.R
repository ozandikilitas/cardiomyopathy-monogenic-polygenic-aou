# 73_s5_sensitivities.R
# Purpose: two Supplementary Table S5 sensitivity analyses on the analytic cohort.
# Reported in: Tables S5b, S5e
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/73_s5_sensitivities.R
# A  SCN5A-only carriers excluded, as in R/sensitivity_models.R run_scn5a_sensitivity: participants
#    whose only P/LP gene is SCN5A are dropped; flag built as in 10_curation_transparency.R.
#    Outcomes ACHF, NIHF, NICM, and DCM (SCN5A is a DCM gene).
# B  DCM with entry at max(first coded record, 2015-10-01): build_surv(dcm_icd10_entry = TRUE).
# Carrier-only and joint (+ per-SD PGS) cause-specific Cox, sex-adjusted, as script 71.
# Non-primary carrier-event counts are coarsened (complementary suppression).
.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({ library(tidyverse); library(survival) })
source("tools/aou_report.R"); source("tools/surv_helpers.R")
cohort <- load_primary_cohort()

gene_cols <- names(cohort)[str_detect(names(cohort), "_carrier$")]
other_genes <- setdiff(gene_cols, c("SCN5A_carrier", "DCM_carrier", "HCM_carrier", "ACM_carrier"))
cohort <- cohort |> mutate(n_other_genes = rowSums(across(all_of(other_genes)), na.rm = TRUE),
                           scn5a_only = as.integer(coalesce(SCN5A_carrier, 0) == 1 & n_other_genes == 0))
report("SCN5A-only carriers in analytic cohort:", suppress(sum(cohort$scn5a_only)))

specs <- tribble(~label, ~outcome, ~age_col, ~pgs,
  "ACHF", "has_hf", "age_hf", "HF", "NIHF", "has_nonischemic_hf", "age_hf", "HF",
  "NICM", "has_cmp", "age_cmp", "HF", "DCM", "has_dcm", "age_dcm", "DCM")
prep <- function(df, outcome, age_col, pgs, icd10 = FALSE) {
  build_surv(df, outcome, age_col, dcm_icd10_entry = icd10) |>
    mutate(Z_PGS = .data[[paste0("Z_MostSimilarPop_PGS_", pgs)]], ev = as.integer(status == 1)) |>
    filter(!is.na(sex_at_birth), !is.na(Z_PGS), stop - entry > 1e-6)
}
ci <- function(fit, term) {
  b <- coef(fit)[term]; se <- sqrt(diag(vcov(fit)))[term]
  tibble(HR = signif(exp(b), 3), lo = signif(exp(b - 1.96 * se), 3), hi = signif(exp(b + 1.96 * se), 3),
         p = signif(2 * pnorm(-abs(b / se)), 2))
}
fit2 <- function(d) bind_rows(
  ci(coxph(Surv(entry, stop, ev) ~ carrier + sex_at_birth, data = d), "carrier") |> mutate(model = "carrier-only"),
  ci(coxph(Surv(entry, stop, ev) ~ carrier + Z_PGS + sex_at_birth, data = d), "carrier") |> mutate(model = "joint"))
run <- function(label, d, set, primary) {
  nc <- sum(d$ev == 1 & d$carrier == 1)
  if (nc < MIN_CELL) return(tibble(outcome = label, set = set, carrier_events = "<20"))
  fit2(d) |> mutate(outcome = label, set = set, carrier_events = if (primary) suppress(nc) else ">=20", .before = 1)
}

a <- pmap_dfr(specs, function(label, outcome, age_col, pgs) bind_rows(
  run(label, prep(cohort, outcome, age_col, pgs), "primary", TRUE),
  run(label, prep(cohort |> filter(scn5a_only == 0), outcome, age_col, pgs), "SCN5A-only carriers excluded", FALSE)))
report_table(a, "S5 SCN5A-only carriers excluded")

b <- bind_rows(
  run("DCM", prep(cohort, "has_dcm", "age_dcm", "DCM"), "primary (entry at first coded record)", TRUE),
  run("DCM", prep(cohort, "has_dcm", "age_dcm", "DCM", icd10 = TRUE), "entry at max(first record, 2015-10-01)", FALSE))
report_table(b, "S5 DCM entry at the ICD-10 transition")
report("done")
