model_spec <- data.frame(
  outcome = c("ACHF", "NIHF", "NICM", "DCM", "HCM", "Arrhythmia"),
  outcome_field = c("outcome_achf", "outcome_nihf", "outcome_nicm", "outcome_dcm", "outcome_hcm",
                    "outcome_arrhythmia"),
  age_field = c("age_achf", "age_nihf_or_hf", "age_nicm", "age_dcm", "age_hcm",
                "age_arrhythmia"),
  carrier_field = c("carrier_any_cm", "carrier_any_cm", "carrier_any_cm", "carrier_dcm", "carrier_hcm",
                    "carrier_any_cm"),
  pgs_z_field = c("pgs_hf_z", "pgs_hf_z", "pgs_hf_z", "pgs_dcm_z", "pgs_hcm_z", "pgs_hf_z"),
  pgs_percentile_field = c("pgs_hf_percentile", "pgs_hf_percentile", "pgs_hf_percentile",
                           "pgs_dcm_percentile", "pgs_hcm_percentile", "pgs_hf_percentile"),
  code_count_field = c("n_achf_codes", "n_nihf_hf_codes", "n_nicm_codes", "n_dcm_codes", "n_hcm_codes",
                       "n_arrhythmia_codes"),
  pgs_catalog_id = c("PGS005097", "PGS005097", "PGS005097", "PGS004862", "PGS004910", "PGS005097"),
  false_age_is_censor = c(FALSE, TRUE, FALSE, FALSE, FALSE, FALSE),
  coalesce_missing_outcome = rep(TRUE, 6L),
  stringsAsFactors = FALSE
)
