mutate_field <- function(data, field, value) {
  data[[field]] <- value
  data
}

test_family_validation <- function() {
  data <- make_valid_fixture()
  metadata <- make_valid_metadata()

  dcm_cases <- list(
    outcome_dcm = 2L, age_dcm = -1, pgs_dcm_z = "invalid",
    outcome_dcm_i420 = 2L, age_dcm_i420 = -1, post_2015_ehr = 2L
  )
  dcm_codes <- c("INPUT_INVALID_BINARY", "INPUT_INVALID_AGE", "INPUT_METADATA",
                 "INPUT_INVALID_BINARY", "INPUT_INVALID_AGE", "INPUT_INVALID_BINARY")
  for (i in seq_along(dcm_cases)) {
    field <- names(dcm_cases)[i]
    assert_error_code(validate_model_input(mutate_field(data, field, dcm_cases[[i]]), metadata,
                                           model_spec, "dcm_definition"),
                      dcm_codes[i], paste("dcm_definition rejects", field))
  }

  for (field in c("prev_htn", "prev_dm", "prev_hld", "prev_cad", "prev_valve")) {
    assert_error_code(validate_model_input(mutate_field(data, field, 2L), metadata, model_spec,
                                           "cardiometabolic"),
                      "INPUT_INVALID_BINARY", paste("cardiometabolic rejects", field))
  }
  assert_error_code(validate_model_input(mutate_field(data, "pgs_hf_z", "invalid"), metadata,
                                         model_spec, "cardiometabolic"),
                    "INPUT_METADATA", "cardiometabolic rejects pgs_hf_z")

  threshold_spec <- model_spec[model_spec$outcome != "Arrhythmia", , drop = FALSE]
  for (field in threshold_spec$outcome_field) {
    assert_error_code(validate_model_input(mutate_field(data, field, 2L), metadata, model_spec,
                                           "code_threshold"),
                      "INPUT_INVALID_BINARY", paste("code_threshold rejects", field))
  }
  for (field in threshold_spec$age_field) {
    assert_error_code(validate_model_input(mutate_field(data, field, -1), metadata, model_spec,
                                           "code_threshold"),
                      "INPUT_INVALID_AGE", paste("code_threshold rejects", field))
  }
  for (field in threshold_spec$code_count_field) {
    assert_error_code(validate_model_input(mutate_field(data, field, -1L), metadata, model_spec,
                                           "code_threshold"),
                      "INPUT_METADATA", paste("code_threshold rejects", field))
  }

  entry_cases <- list(eligible_primary = 2L, eligible_any_ehr = 2L,
                      enroll_age = -1, cdr_cutoff_age = -1)
  entry_codes <- c("INPUT_INVALID_BINARY", "INPUT_INVALID_BINARY",
                   "INPUT_INVALID_AGE", "INPUT_INVALID_AGE")
  for (i in seq_along(entry_cases)) {
    field <- names(entry_cases)[i]
    assert_error_code(validate_model_input(mutate_field(data, field, entry_cases[[i]]), metadata,
                                           model_spec, "entry"),
                      entry_codes[i], paste("entry rejects", field))
  }

  assert_error_code(validate_model_input(mutate_field(data, "relatedness_flag", 2L), metadata,
                                         model_spec, "relatedness"),
                    "INPUT_INVALID_BINARY", "relatedness rejects relatedness_flag")
  assert_error_code(validate_model_input(mutate_field(data, "scn5a_only", 2L), metadata,
                                         model_spec, "scn5a"),
                    "INPUT_INVALID_BINARY", "scn5a rejects scn5a_only")
  scn5a_inconsistent <- data
  scn5a_inconsistent$carrier_scn5a[1] <- 1L
  scn5a_inconsistent$carrier_any_cm[1] <- 0L
  assert_error_code(validate_model_input(scn5a_inconsistent, metadata, model_spec, "scn5a"),
                    "INPUT_CARRIER_INCONSISTENT", "SCN5A carrier implies any-CM carrier")

  genes <- paste0("carrier_", c(
    "actc1", "bag3", "des", "dsc2", "dsg2", "dsp", "flnc", "lmna", "mybpc3", "myh7",
    "myl2", "myl3", "pkp2", "prkag2", "rbm20", "scn5a", "tmem43", "tnnc1", "tnni3",
    "tnnt2", "tpm1", "ttn"
  ))
  for (field in genes) {
    assert_error_code(validate_model_input(mutate_field(data, field, 2L), metadata, model_spec,
                                           "scn5a"),
                      "INPUT_INVALID_BINARY", paste("scn5a rejects", field))
    assert_error_code(validate_model_input(mutate_field(data, field, 2L), metadata, model_spec,
                                           "gene_class"),
                      "INPUT_INVALID_BINARY", paste("gene_class rejects", field))
  }

  for (field in paste0("PC", 1:16)) {
    assert_error_code(validate_model_input(mutate_field(data, field, "invalid"), metadata,
                                           model_spec, "pc_adjustment"),
                      "INPUT_METADATA", paste("pc_adjustment rejects", field))
  }
  assert_error_code(validate_model_input(mutate_field(data, "pgs_hf_z", "invalid"), metadata,
                                         model_spec, "pc_adjustment"),
                    "INPUT_METADATA", "pc_adjustment rejects selected PGS")
  assert_error_code(validate_model_input(mutate_field(data, "outcome_arrhythmia", 2L), metadata,
                                         model_spec, "pc_adjustment"),
                    "INPUT_INVALID_BINARY", "pc_adjustment rejects arrhythmia outcome")
  assert_error_code(validate_model_input(mutate_field(data, "age_arrhythmia", -1), metadata,
                                         model_spec, "pc_adjustment"),
                    "INPUT_INVALID_AGE", "pc_adjustment rejects arrhythmia age")
  missing_arrhythmia_age <- data
  missing_arrhythmia_age$outcome_arrhythmia[1] <- 1L
  missing_arrhythmia_age$age_arrhythmia[1] <- NA_real_
  assert_error_code(validate_model_input(missing_arrhythmia_age, metadata, model_spec,
                                         "pc_adjustment"),
                    "INPUT_EVENT_AGE", "pc_adjustment requires true arrhythmia event age")
  missing_ancestry <- data
  missing_ancestry$genetic_ancestry <- NULL
  assert_error_code(validate_model_input(missing_ancestry, metadata, model_spec, "pc_adjustment"),
                    "INPUT_MISSING_COLUMN", "pc_adjustment requires ancestry")
  invalid_ancestry <- data
  invalid_ancestry$genetic_ancestry[1] <- "CANARY_ANCESTRY_VALUE"
  assert_error_code(validate_model_input(invalid_ancestry, metadata, model_spec, "pc_adjustment"),
                    "INPUT_METADATA", "pc_adjustment rejects invalid ancestry without echo",
                    absent = "CANARY_ANCESTRY_VALUE")
}

make_output_fixtures <- function() {
  list(
    coefficient = make_coefficient_result(),
    ph_diagnostics = data.frame(outcome = "ACHF", model = "joint_continuous_pgs_cox",
      term = "GLOBAL", chisq = 1, df = 3, p_value = 0.5, stringsAsFactors = FALSE),
    percentile_contrasts = data.frame(outcome = "ACHF", stratum = "Overall",
      model = "additive_no_interaction", contrast = "carrier_at_50",
      reference_percentile = 50, contrast_percentile = 95, knot_1 = 10, knot_2 = 50,
      knot_3 = 90, log_hr = 0.1, std_error = 0.2, hazard_ratio = 1.1,
      conf_low = 0.8, conf_high = 1.5, stringsAsFactors = FALSE),
    continuous_interaction = data.frame(outcome = "ACHF", stratum = "Overall",
      exposure = "carrier_any_cm", model = "carrier_by_pgs_interaction", interaction_scale = "continuous_z",
      df = 1, lr_chisq = 1.2, lrt_p = 0.3, stringsAsFactors = FALSE),
    spline_interaction = data.frame(outcome = "ACHF", stratum = "Overall",
      exposure = "carrier_any_cm", model = "carrier_by_pgs_interaction",
      interaction_scale = "three_knot_percentile_spline", df = 2, lr_chisq = 1.2,
      lrt_p = 0.3, knot_1 = 10, knot_2 = 50, knot_3 = 90, departure_log_hr = 0.1,
      departure_se = 0.2, departure_ratio = 1.1, departure_low = 0.8,
      departure_high = 1.5, departure_direction = "super-additive", stringsAsFactors = FALSE),
    km = data.frame(outcome = "ACHF", stratum = "Overall",
      estimator = "delayed_entry_km_complement", age = 50,
      cumulative_diagnosis_pct = 10, conf_low_pct = 5, conf_high_pct = 15,
      stringsAsFactors = FALSE),
    aalen_johansen = data.frame(outcome = "ACHF", stratum = "Overall",
      estimator = "aalen_johansen_death_competing", age = 50,
      cumulative_incidence_pct = 8, stringsAsFactors = FALSE),
    sensitivity = data.frame(analysis = "relatedness", arm = "primary", outcome = "ACHF",
      stratum = "Overall", model = "carrier_cox", term = "carrier_any_cm", log_hr = 0.1,
      std_error = 0.2, hazard_ratio = 1.1, conf_low = 0.8, conf_high = 1.5,
      p_value = 0.4, stringsAsFactors = FALSE),
    cardiometabolic_sensitivity = data.frame(analysis = "cardiometabolic",
      arm = "cardiometabolic_adjusted", outcome = "ACHF", stratum = "Overall",
      model = "joint_continuous_pgs_cox", term = "pgs_hf_z", log_hr = 0.1,
      std_error = 0.2, hazard_ratio = 1.1, conf_low = 0.8, conf_high = 1.5,
      p_value = 0.4, covariates = "prev_htn,prev_dm,prev_hld,prev_cad,prev_valve",
      percent_change_log_hr = 2, stringsAsFactors = FALSE),
    pc_sensitivity = data.frame(analysis = "pc_adjustment", arm = "with_pcs",
      outcome = "ACHF", stratum = "Overall", model = "joint_continuous_pgs_cox",
      term = "pgs_hf_z", log_hr = 0.1, std_error = 0.2, hazard_ratio = 1.1,
      conf_low = 0.8, conf_high = 1.5, p_value = 0.4, model_family = "joint",
      n_pcs_used = 3L, pc_terms = "PC1,PC2,PC16", stringsAsFactors = FALSE),
    code_threshold_sensitivity = data.frame(analysis = "diagnostic_code_threshold",
      arm = "minimum_2_codes", outcome = "ACHF", stratum = "Overall", model = "carrier_cox",
      term = "carrier_any_cm", log_hr = 0.1, std_error = 0.2, hazard_ratio = 1.1,
      conf_low = 0.8, conf_high = 1.5, p_value = 0.4, minimum_codes = 2L,
      stringsAsFactors = FALSE),
    entry_sensitivity = data.frame(arm = "primary_first_ehr", population = "carrier_any_cm=1",
      outcome = "ACHF", stratum = "Overall", estimator = "delayed_entry_km_complement",
      age = 50, cumulative_diagnosis_pct = 10, conf_low_pct = 5, conf_high_pct = 15,
      stringsAsFactors = FALSE),
    release_manifest = data.frame(output_name = "primary_cox", row_key = "ACHF:Overall:carrier_any_cm",
      release_status = "PASS", reason_code = NA_character_, stringsAsFactors = FALSE)
  )
}

test_character_values <- function() {
  fixtures <- make_output_fixtures()
  for (schema_name in names(fixtures)) {
    value <- fixtures[[schema_name]]
    assert_identical(sanitize_result(value, schema_name), value,
                     paste(schema_name, "accepts public labels"))
    character_fields <- names(value)[vapply(value, is.character, logical(1))]
    label_fields <- setdiff(character_fields, c("output_name", "row_key"))
    for (field in label_fields) {
      changed <- value
      changed[[field]] <- "unrecognized_label"
      assert_error_code(sanitize_result(changed, schema_name), "OUTPUT_SCHEMA",
                        paste(schema_name, "constrains", field))
    }
    canaries <- c("S01", "participant_id=S01", "CANARY_PARTICIPANT_987")
    for (canary in canaries) {
      changed <- value
      changed[[character_fields[1]]] <- canary
      assert_error_code(sanitize_result(changed, schema_name), "OUTPUT_IDENTIFIER",
                        paste(schema_name, "rejects identifier value"), absent = canary)
    }
    for (canary in c("Warning: CANARY_WARNING_VALUE", "Error: CANARY_ERROR_VALUE")) {
      changed <- value
      changed[[character_fields[1]]] <- canary
      assert_error_code(sanitize_result(changed, schema_name), "OUTPUT_OBJECT",
                        paste(schema_name, "rejects condition prose"), absent = canary)
    }
  }

  bad_pc_terms <- fixtures$pc_sensitivity
  for (value in c("PC2,PC1", "PC1,PC17")) {
    bad_pc_terms$pc_terms <- value
    assert_error_code(sanitize_result(bad_pc_terms, "pc_sensitivity"), "OUTPUT_SCHEMA",
                      "PC terms use increasing PC1-PC16 grammar", absent = value)
  }
  bad_pc_terms$pc_terms <- "PC1, participant_id=S01"
  assert_error_code(sanitize_result(bad_pc_terms, "pc_sensitivity"), "OUTPUT_IDENTIFIER",
                    "PC terms reject identifier payload", absent = bad_pc_terms$pc_terms)

  bad_covariates <- fixtures$cardiometabolic_sensitivity
  for (value in c("prev_dm,prev_htn", "prev_htn,other")) {
    bad_covariates$covariates <- value
    assert_error_code(sanitize_result(bad_covariates, "cardiometabolic_sensitivity"),
                      "OUTPUT_SCHEMA", "covariates use canonical public order", absent = value)
  }
  bad_covariates$covariates <- "prev_htn,participant_id=S01"
  assert_error_code(sanitize_result(bad_covariates, "cardiometabolic_sensitivity"),
                    "OUTPUT_IDENTIFIER", "covariates reject identifier payload",
                    absent = bad_covariates$covariates)

  for (term in c("class_ttn", "class_sarcomeric", "class_desmosomal", "class_other_dcm")) {
    class_result <- fixtures$coefficient
    class_result$term <- term
    assert_identical(sanitize_result(class_result, "coefficient"), class_result,
                     paste("class coefficient accepts", term))
  }
  ph_sex <- fixtures$ph_diagnostics
  ph_sex$term <- "sex_at_birth"
  assert_identical(sanitize_result(ph_sex, "ph_diagnostics"), ph_sex,
                   "PH diagnostics accept sex_at_birth term")
  unsupported_spline_label <- fixtures$spline_interaction
  unsupported_spline_label$model <- "carrier_by_pgs_spline_interaction"
  assert_error_code(sanitize_result(unsupported_spline_label, "spline_interaction"),
                    "OUTPUT_SCHEMA", "spline model rejects unsupported inferred label")

  paths <- c("private.R", "PRIVATE.CSV", "C:private", "D:\\private",
             "\\\\server\\share", "results/private", "HTTPS://example.invalid/file")
  for (path in paths) {
    changed <- fixtures$coefficient
    changed$model <- path
    assert_error_code(sanitize_result(changed, "coefficient"), "OUTPUT_PATH",
                      "path and URI forms rejected", absent = path)
  }
}

test_optional_character_fields <- function() {
  no_departure <- make_output_fixtures()$spline_interaction
  optional <- c("departure_log_hr", "departure_se", "departure_ratio", "departure_low",
                "departure_high", "departure_direction")
  no_departure[optional] <- list(NA_real_, NA_real_, NA_real_, NA_real_, NA_real_, NA_character_)
  assert_identical(sanitize_result(no_departure, "spline_interaction"), no_departure,
                   "optional departure fields may all be missing")

  missing_required <- no_departure
  missing_required$model <- NA_character_
  assert_error_code(sanitize_result(missing_required, "spline_interaction"), "OUTPUT_SCHEMA",
                    "required character field remains nonmissing")

  invalid_direction <- no_departure
  invalid_direction$departure_direction <- "arbitrary-direction"
  assert_error_code(sanitize_result(invalid_direction, "spline_interaction"), "OUTPUT_SCHEMA",
                    "nonmissing optional direction keeps exact grammar")
}

test_interaction_exposure_schema <- function() {
  continuous <- data.frame(
    outcome = "ACHF", stratum = "Overall", exposure = "carrier_any_cm",
    model = "carrier_by_pgs_interaction", interaction_scale = "continuous_z",
    df = 1, lr_chisq = 1.2, lrt_p = 0.3, stringsAsFactors = FALSE
  )
  spline <- data.frame(
    outcome = "ACHF", stratum = "Overall", exposure = "carrier_any_cm",
    model = "carrier_by_pgs_interaction", interaction_scale = "three_knot_percentile_spline",
    df = 2, lr_chisq = 1.2, lrt_p = 0.3, knot_1 = 10, knot_2 = 50, knot_3 = 90,
    departure_log_hr = NA_real_, departure_se = NA_real_, departure_ratio = NA_real_,
    departure_low = NA_real_, departure_high = NA_real_, departure_direction = NA_character_,
    stringsAsFactors = FALSE
  )
  assert_identical(names(sanitize_result(continuous, "continuous_interaction")), names(continuous),
                   "continuous interaction exposure has exact column order")
  assert_identical(names(sanitize_result(spline, "spline_interaction")), names(spline),
                   "spline interaction exposure has exact column order")

  exposures <- c("carrier_any_cm", "carrier_dcm", "carrier_hcm", "class_ttn",
                 "class_sarcomeric", "class_desmosomal", "class_other_dcm")
  for (exposure in exposures) {
    continuous$exposure <- exposure
    spline$exposure <- exposure
    assert_identical(sanitize_result(continuous, "continuous_interaction"), continuous,
                     paste("continuous interaction accepts", exposure))
    assert_identical(sanitize_result(spline, "spline_interaction"), spline,
                     paste("spline interaction accepts", exposure))
  }

  missing_column <- continuous[names(continuous) != "exposure"]
  assert_error_code(sanitize_result(missing_column, "continuous_interaction"), "OUTPUT_SCHEMA",
                    "continuous interaction requires exposure column")
  missing_value <- continuous
  missing_value$exposure <- NA_character_
  assert_error_code(sanitize_result(missing_value, "continuous_interaction"), "OUTPUT_SCHEMA",
                    "interaction exposure cannot be missing")
  for (value in c("carrier_acm", "TTN", "private_exposure_field")) {
    invalid <- continuous
    invalid$exposure <- value
    assert_error_code(sanitize_result(invalid, "continuous_interaction"), "OUTPUT_SCHEMA",
                      "interaction exposure rejects alias or private field", absent = value)
  }
  canary <- "CANARY_PARTICIPANT_EXPOSURE_987"
  invalid <- spline
  invalid$exposure <- canary
  assert_error_code(sanitize_result(invalid, "spline_interaction"), "OUTPUT_IDENTIFIER",
                    "interaction exposure canary is rejected without echo", absent = canary)

  row_keys <- c("ACHF:Overall:class_ttn:continuous_z",
                "ACHF:Overall:class_sarcomeric:continuous_z")
  manifest <- data.frame(output_name = rep("continuous_interactions", 2L), row_key = row_keys,
                         release_status = rep("PASS", 2L), reason_code = rep(NA_character_, 2L),
                         stringsAsFactors = FALSE)
  assert_identical(sanitize_result(manifest, "release_manifest"), manifest,
                   "interaction row keys include exposure identity")
  assert_true(length(unique(row_keys)) == 2L,
              "same outcome stratum and scale have distinct exposure row keys")
}

test_sensitivity_arm_consistency <- function() {
  fixtures <- make_output_fixtures()

  adjusted <- fixtures$cardiometabolic_sensitivity
  unadjusted <- adjusted
  unadjusted$arm <- "unadjusted"
  unadjusted$percent_change_log_hr <- NA_real_
  assert_identical(sanitize_result(unadjusted, "cardiometabolic_sensitivity"), unadjusted,
                   "unadjusted arm requires absent percent change")
  assert_identical(sanitize_result(adjusted, "cardiometabolic_sensitivity"), adjusted,
                   "adjusted arm requires finite percent change")

  invalid_unadjusted <- unadjusted
  invalid_unadjusted$percent_change_log_hr <- 2
  assert_error_code(sanitize_result(invalid_unadjusted, "cardiometabolic_sensitivity"),
                    "OUTPUT_SCHEMA", "unadjusted arm rejects populated percent change")
  invalid_adjusted <- adjusted
  invalid_adjusted$percent_change_log_hr <- NA_real_
  assert_error_code(sanitize_result(invalid_adjusted, "cardiometabolic_sensitivity"),
                    "OUTPUT_SCHEMA", "adjusted arm rejects missing percent change")
  nonfinite_adjusted <- adjusted
  nonfinite_adjusted$percent_change_log_hr <- Inf
  assert_error_code(sanitize_result(nonfinite_adjusted, "cardiometabolic_sensitivity"),
                    "OUTPUT_SCHEMA", "adjusted arm rejects nonfinite percent change")
  wrong_cardiometabolic_arm <- adjusted
  wrong_cardiometabolic_arm$arm <- "primary"
  assert_error_code(sanitize_result(wrong_cardiometabolic_arm,
                                    "cardiometabolic_sensitivity"),
                    "OUTPUT_SCHEMA", "cardiometabolic schema rejects unrelated arm")

  with_pcs <- fixtures$pc_sensitivity
  without_pcs <- with_pcs
  without_pcs$arm <- "without_pcs"
  without_pcs$n_pcs_used <- 0L
  without_pcs$pc_terms <- NA_character_
  assert_identical(sanitize_result(without_pcs, "pc_sensitivity"), without_pcs,
                   "without-PC arm requires zero count and absent terms")
  assert_identical(sanitize_result(with_pcs, "pc_sensitivity"), with_pcs,
                   "with-PC arm requires matching positive terms")

  invalid_pc <- list(
    without_terms = transform(without_pcs, pc_terms = "PC1"),
    without_count = transform(without_pcs, n_pcs_used = 1L),
    without_both = transform(without_pcs, n_pcs_used = 1L, pc_terms = "PC1"),
    with_missing = transform(with_pcs, pc_terms = NA_character_),
    with_zero = transform(with_pcs, n_pcs_used = 0L),
    with_zero_missing = transform(with_pcs, n_pcs_used = 0L, pc_terms = NA_character_),
    with_mismatch = transform(with_pcs, n_pcs_used = 2L)
  )
  for (name in names(invalid_pc)) {
    assert_error_code(sanitize_result(invalid_pc[[name]], "pc_sensitivity"), "OUTPUT_SCHEMA",
                      paste("PC arm rejects", name, "crossing"))
  }
  wrong_pc_arm <- with_pcs
  wrong_pc_arm$arm <- "primary"
  assert_error_code(sanitize_result(wrong_pc_arm, "pc_sensitivity"), "OUTPUT_SCHEMA",
                    "PC schema rejects unrelated arm")
}

test_followup_lineage <- function() {
  data <- make_valid_fixture()
  metadata <- make_valid_metadata()
  assert_identical(validate_model_input(data, metadata, model_spec, "ACHF"), invisible(TRUE),
                   "versioned follow-up rule accepted")

  changes <- list(
    followup_rule = c("free_text", "fu_age", "not_fu_age_v1"),
    followup_source_field = c("followup", "not_FU_age"),
    followup_derivation = c("maximum of last-EHR age and death age", "not_max_last_ehr_death",
                            "max_last_ehr"),
    followup_missing_value_rule = c("not an executable rule", "complete_cases",
                                    "source_defined_pending_equivalence_v2")
  )
  for (field in names(changes)) {
    for (value in changes[[field]]) {
      changed <- metadata
      changed[[field]] <- value
      assert_error_code(validate_model_input(data, changed, model_spec, "ACHF"),
                        "INPUT_METADATA", paste("lineage rejects", field), absent = value)
    }
  }
}
