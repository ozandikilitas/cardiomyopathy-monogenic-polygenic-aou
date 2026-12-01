make_valid_fixture <- function() {
  n <- 12L
  i <- seq_len(n)
  data <- data.frame(
    subject_id = sprintf("S%02d", i),
    sex_at_birth = factor(rep(c("reference", "comparison"), length.out = n),
                          levels = c("reference", "comparison"), ordered = TRUE),
    carrier_any_cm = as.integer(i %% 3L == 0L),
    first_ehr_age = 20 + i,
    followup_age = 70 + i / 10,
    death_age = c(rep(NA_real_, 10L), 65, NA_real_),
    eligible_primary = as.integer(i != 2L),
    eligible_any_ehr = 1L,
    enroll_age = 35 + i / 10,
    last_ehr_age = 68 + i / 10,
    cdr_cutoff_age = 64 + i / 10,
    outcome_achf = as.integer(i %in% c(3L, 6L)),
    age_achf = c(NA, NA, 45, rep(NA_real_, 2L), 58, rep(NA_real_, 6L)),
    outcome_nihf = as.integer(i == 3L),
    age_nihf_or_hf = c(NA, NA, 45, rep(NA_real_, 9L)),
    outcome_nicm = as.integer(i == 6L),
    age_nicm = c(rep(NA_real_, 5L), 58, rep(NA_real_, 6L)),
    outcome_dcm = as.integer(i == 6L),
    age_dcm = c(rep(NA_real_, 5L), 58, rep(NA_real_, 6L)),
    outcome_hcm = as.integer(i == 3L),
    age_hcm = c(NA, NA, 45, rep(NA_real_, 9L)),
    outcome_dcm_i420 = as.integer(i == 6L),
    age_dcm_i420 = c(rep(NA_real_, 5L), 59, rep(NA_real_, 6L)),
    post_2015_ehr = 1L,
    carrier_dcm = as.integer(i == 6L),
    carrier_hcm = as.integer(i == 3L),
    carrier_acm = 0L,
    scn5a_only = 0L,
    relatedness_flag = 0L,
    genetic_ancestry = rep(c("eur", "afr", "amr"), length.out = n),
    pgs_hf_z = (i - 6.5) / 3,
    pgs_hf_percentile = (i - 0.5) / n * 100,
    pgs_dcm_z = (i - 6.5) / 4,
    pgs_dcm_percentile = (i - 0.5) / n * 100,
    pgs_hcm_z = (i - 6.5) / 5,
    pgs_hcm_percentile = (i - 0.5) / n * 100,
    n_achf_codes = as.integer(data.frame(i = i)$i %% 4L),
    n_nihf_hf_codes = as.integer(i %% 4L),
    n_nicm_codes = as.integer(i %% 4L),
    n_dcm_codes = as.integer(i %% 4L),
    n_hcm_codes = as.integer(i %% 4L),
    outcome_arrhythmia = as.integer(i == 9L),
    age_arrhythmia = c(rep(NA_real_, 8L), 60, rep(NA_real_, 3L)),
    n_arrhythmia_codes = as.integer(i %% 4L),
    prev_htn = as.integer(i %% 2L == 0L),
    prev_dm = as.integer(i %% 4L == 0L),
    prev_hld = as.integer(i %% 3L == 0L),
    prev_cad = as.integer(i %% 5L == 0L),
    prev_valve = as.integer(i %% 6L == 0L),
    stringsAsFactors = FALSE
  )

  for (pc in paste0("PC", 1:16)) data[[pc]] <- i / as.integer(sub("PC", "", pc))

  genes <- c("actc1", "bag3", "des", "dsc2", "dsg2", "dsp", "flnc", "lmna",
             "mybpc3", "myh7", "myl2", "myl3", "pkp2", "prkag2", "rbm20", "scn5a",
             "tmem43", "tnnc1", "tnni3", "tnnt2", "tpm1", "ttn")
  for (gene in genes) data[[paste0("carrier_", gene)]] <- 0L
  data$carrier_ttn[6] <- 1L
  data$carrier_myh7[3] <- 1L
  data
}

make_valid_metadata <- function() {
  list(
    snapshot_label = "controlled analytic snapshot v1",
    qc_flags_excluded = TRUE,
    pgs_catalog_ids = c(HF = "PGS005097", DCM = "PGS004862", HCM = "PGS004910"),
    pgs_scale = "MostSimilarPop standardized values and percentiles",
    outcome_dictionary_version = "phenotype-dictionary-v1",
    minimum_cell = 20L,
    sex_at_birth_levels = c("reference", "comparison"),
    followup_rule = "fu_age_v1",
    followup_source_field = "FU_age",
    followup_derivation = "max_last_ehr_death",
    followup_missing_value_rule = "source_defined_pending_equivalence",
    diagnosis_clinical_stream = "coded-clinical-records-v1",
    followup_clinical_stream = "coded-clinical-records-v1",
    diagnosis_followup_same_stream = TRUE,
    entry_source_field = "first_ehr_age",
    entry_derivation = "age at first qualifying coded clinical record",
    eligibility_source_field = "eligible_primary",
    eligibility_derivation = "follow-up span greater than one year",
    created_by = "build_model_ready_input.R@v1"
  )
}

make_coefficient_result <- function() {
  data.frame(
    outcome = "ACHF", stratum = "Overall", model = "carrier_cox",
    term = "carrier_any_cm", log_hr = log(1.5), std_error = 0.2,
    hazard_ratio = 1.5, conf_low = 1.01, conf_high = 2.23, p_value = 0.04,
    stringsAsFactors = FALSE
  )
}

test_input_contract <- function() {
  data <- make_valid_fixture()
  metadata <- make_valid_metadata()

  assert_identical(validate_model_input(data, metadata, model_spec, c("ACHF", "NIHF")),
                   invisible(TRUE), "valid selected outcomes")

  missing <- data
  missing$pgs_hf_percentile <- NULL
  assert_error_code(validate_model_input(missing, metadata, model_spec, "ACHF"),
                    "INPUT_MISSING_COLUMN", "selected field required")
  assert_identical(validate_model_input(missing, metadata, model_spec, "DCM"),
                   invisible(TRUE), "unselected field not required")

  duplicate <- data
  duplicate$subject_id[2] <- duplicate$subject_id[1]
  assert_error_code(validate_model_input(duplicate, metadata, model_spec, "ACHF"),
                    "INPUT_DUPLICATE_ID", "duplicate identifiers rejected",
                    absent = c("S01", "1 participant", "2 participants"))

  invalid_binary <- data
  invalid_binary$carrier_any_cm[1] <- 2L
  assert_error_code(validate_model_input(invalid_binary, metadata, model_spec, "ACHF"),
                    "INPUT_INVALID_BINARY", "invalid binary rejected")

  invalid_percentile <- data
  invalid_percentile$pgs_hf_percentile[c(1, 2)] <- c(-0.01, 100.01)
  assert_error_code(validate_model_input(invalid_percentile, metadata, model_spec, "ACHF"),
                    "INPUT_INVALID_PERCENTILE", "percentile bounds enforced")

  invalid_entry <- data
  invalid_entry$first_ehr_age[1] <- 90
  assert_error_code(validate_model_input(invalid_entry, metadata, model_spec, "ACHF"),
                    "INPUT_INVALID_AGE", "entry below age 90 enforced")

  missing_event_age <- data
  missing_event_age$outcome_achf[1] <- 1L
  missing_event_age$age_achf[1] <- NA_real_
  assert_error_code(validate_model_input(missing_event_age, metadata, model_spec, "ACHF"),
                    "INPUT_EVENT_AGE", "true event requires age")

  false_ordinary_age <- data
  false_ordinary_age$outcome_achf[1] <- 0L
  false_ordinary_age$age_achf[1] <- 55
  assert_identical(validate_model_input(false_ordinary_age, metadata, model_spec, "ACHF"),
                   invisible(TRUE), "ordinary false-case censor age retained")

  false_nihf_age <- data
  false_nihf_age$outcome_nihf[1] <- 0L
  false_nihf_age$age_nihf_or_hf[1] <- 55
  assert_identical(validate_model_input(false_nihf_age, metadata, model_spec, "NIHF"),
                   invisible(TRUE), "NIHF competing censor age retained")

  inconsistent <- data
  inconsistent$carrier_dcm[6] <- 1L
  inconsistent$carrier_any_cm[6] <- 0L
  assert_error_code(validate_model_input(inconsistent, metadata, model_spec, "DCM"),
                    "INPUT_CARRIER_INCONSISTENT", "subtype implies any carrier")

  bad_metadata <- metadata
  bad_metadata$qc_flags_excluded <- FALSE
  assert_error_code(validate_model_input(data, bad_metadata, model_spec, "ACHF"),
                    "INPUT_METADATA", "QC attestation required")

  reversed_levels <- metadata
  reversed_levels$sex_at_birth_levels <- rev(reversed_levels$sex_at_birth_levels)
  assert_error_code(validate_model_input(data, reversed_levels, model_spec, "ACHF"),
                    "INPUT_FACTOR_LEVELS", "sex level order matched")

  absent_levels <- metadata
  absent_levels$sex_at_birth_levels <- NULL
  assert_error_code(validate_model_input(data, absent_levels, model_spec, "ACHF"),
                    "INPUT_FACTOR_LEVELS", "sex level metadata required")

  bad_lineage <- metadata
  bad_lineage$followup_derivation <- "last EHR only"
  assert_error_code(validate_model_input(data, bad_lineage, model_spec, "ACHF"),
                    "INPUT_METADATA", "follow-up lineage required")

  mixed <- data
  mixed$eligible_primary[2] <- 0L
  mixed$eligible_any_ehr[2] <- 1L
  assert_identical(validate_model_input(mixed, metadata, model_spec, "ACHF"),
                   invisible(TRUE), "primary and all-EHR eligibility coexist")

  result <- make_coefficient_result()
  clean <- sanitize_result(result, "coefficient")
  assert_identical(clean, result, "allowlisted aggregate result rebuilt")
  assert_true(identical(.row_names_info(clean, 0L), .set_row_names(nrow(clean))),
              "automatic result row names")

  with_id <- result
  with_id$subject_id <- "S01"
  assert_error_code(sanitize_result(with_id, "coefficient"), "OUTPUT_IDENTIFIER",
                    "identifier output rejected", absent = "S01")

  for (field in c("entry", "stop", "event_age")) {
    with_time <- result
    with_time[[field]] <- 50
    assert_error_code(sanitize_result(with_time, "coefficient"), "OUTPUT_EVENT_TIME",
                      paste("event-time output rejected", field))
  }

  model_object <- result
  class(model_object) <- c("coxph", "data.frame")
  assert_error_code(sanitize_result(model_object, "coefficient"), "OUTPUT_OBJECT",
                    "fitted model class rejected")

  path_result <- result
  path_result$model <- "/restricted/location/model.rds"
  assert_error_code(sanitize_result(path_result, "coefficient"), "OUTPUT_PATH",
                    "path output rejected", absent = "/restricted/location/model.rds")

  relative_path <- result
  relative_path$model <- "results/model.rds"
  assert_error_code(sanitize_result(relative_path, "coefficient"), "OUTPUT_PATH",
                    "relative path output rejected", absent = "results/model.rds")

  wrong_order <- result[rev(names(result))]
  assert_error_code(sanitize_result(wrong_order, "coefficient"), "OUTPUT_SCHEMA",
                    "schema order enforced")

  participant_rows <- result
  row.names(participant_rows) <- "S01"
  assert_error_code(sanitize_result(participant_rows, "coefficient"), "OUTPUT_IDENTIFIER",
                    "participant-like row names rejected", absent = "S01")

  named_columns <- unclass(result)
  names(named_columns$log_hr) <- "S01"
  named_vector <- structure(named_columns, class = "data.frame", row.names = .set_row_names(1L))
  assert_error_code(sanitize_result(named_vector, "coefficient"), "OUTPUT_OBJECT",
                    "named atomic vector rejected", absent = "S01")

  attributed <- result
  attr(attributed$log_hr, "source") <- "private"
  assert_error_code(sanitize_result(attributed, "coefficient"), "OUTPUT_OBJECT",
                    "custom vector attribute rejected", absent = "private")

  canary <- "CANARY_CONDITION_VALUE"
  nested_condition <- result
  nested_condition$payload <- I(list(simpleError(canary)))
  assert_error_code(sanitize_result(nested_condition, "coefficient"), "OUTPUT_OBJECT",
                    "nested condition rejected without echo", absent = canary)

  fake_model <- result
  class(fake_model) <- c("private_fit", "data.frame")
  assert_error_code(sanitize_result(fake_model, "coefficient"), "OUTPUT_OBJECT",
                    "fake model class rejected")

  nonfinite <- result
  nonfinite$hazard_ratio <- Inf
  assert_error_code(sanitize_result(nonfinite, "coefficient"), "OUTPUT_SCHEMA",
                    "non-finite required value rejected")
}
