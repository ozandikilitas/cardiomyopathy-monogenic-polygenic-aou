.input_stop <- function(code, fields) {
  stop(sprintf("%s: %s", code, paste(fields, collapse = ", ")), call. = FALSE)
}

.is_binary <- function(x, allow_missing = FALSE) {
  (is.logical(x) || (is.numeric(x) && !is.object(x))) &&
    (allow_missing || !anyNA(x)) && all(is.na(x) | x %in% c(0, 1))
}

.is_nonempty_text <- function(x) {
  is.character(x) && length(x) > 0L && !anyNA(x) && all(nzchar(trimws(x)))
}

.gene_carrier_fields <- paste0("carrier_", c(
  "actc1", "bag3", "des", "dsc2", "dsg2", "dsp", "flnc", "lmna", "mybpc3", "myh7",
  "myl2", "myl3", "pkp2", "prkag2", "rbm20", "scn5a", "tmem43", "tnnc1", "tnni3",
  "tnnt2", "tpm1", "ttn"
))

validate_model_input <- function(data, metadata, spec, analyses) {
  if (!is.data.frame(data) || !is.list(metadata) || is.null(names(metadata)) ||
      !is.data.frame(spec) || !is.character(analyses) || !length(analyses)) {
    .input_stop("INPUT_METADATA", "input structure")
  }

  spec_fields <- c("outcome", "outcome_field", "age_field", "carrier_field", "pgs_z_field",
                   "pgs_percentile_field", "code_count_field", "pgs_catalog_id",
                   "false_age_is_censor", "coalesce_missing_outcome")
  if (!identical(names(spec), spec_fields) || anyDuplicated(spec$outcome)) {
    .input_stop("INPUT_METADATA", "model specification")
  }

  analysis_families <- c("entry", "relatedness", "scn5a", "gene_class", "dcm_definition",
                         "cardiometabolic", "pc_adjustment", "code_threshold")
  unknown <- setdiff(analyses, c(spec$outcome, analysis_families))
  if (length(unknown)) .input_stop("INPUT_METADATA", "analysis selection")

  selected <- spec[spec$outcome %in% analyses, , drop = FALSE]
  binary_fields <- c("carrier_any_cm", "eligible_primary", selected$outcome_field,
                     selected$carrier_field)
  age_fields <- c("first_ehr_age", "followup_age", "death_age", selected$age_field)
  percentile_fields <- selected$pgs_percentile_field
  numeric_fields <- selected$pgs_z_field
  count_fields <- selected$code_count_field
  event_fields <- selected$outcome_field
  event_age_fields <- selected$age_field

  if ("entry" %in% analyses) {
    binary_fields <- c(binary_fields, "eligible_any_ehr")
    age_fields <- c(age_fields, "enroll_age", "last_ehr_age", "cdr_cutoff_age")
  }
  if ("relatedness" %in% analyses) binary_fields <- c(binary_fields, "relatedness_flag")
  if (any(c("scn5a", "gene_class") %in% analyses)) {
    binary_fields <- c(binary_fields, .gene_carrier_fields)
  }
  if ("scn5a" %in% analyses) binary_fields <- c(binary_fields, "scn5a_only")
  if ("dcm_definition" %in% analyses) {
    binary_fields <- c(binary_fields, "outcome_dcm", "outcome_dcm_i420", "post_2015_ehr")
    age_fields <- c(age_fields, "age_dcm", "age_dcm_i420")
    numeric_fields <- c(numeric_fields, "pgs_dcm_z")
    event_fields <- c(event_fields, "outcome_dcm", "outcome_dcm_i420")
    event_age_fields <- c(event_age_fields, "age_dcm", "age_dcm_i420")
  }
  if ("cardiometabolic" %in% analyses) {
    age_fields <- c(age_fields, "enroll_age", "last_ehr_age")
    numeric_fields <- c(numeric_fields, "pgs_hf_z")
    binary_fields <- c(binary_fields, "prev_htn", "prev_dm", "prev_hld", "prev_cad",
                       "prev_valve")
  }
  if ("pc_adjustment" %in% analyses) {
    pc_row <- spec[spec$outcome == "Arrhythmia", , drop = FALSE]
    if (nrow(pc_row) != 1L) .input_stop("INPUT_METADATA", "PC model specification")
    binary_fields <- c(binary_fields, pc_row$outcome_field)
    age_fields <- c(age_fields, pc_row$age_field)
    event_fields <- c(event_fields, pc_row$outcome_field)
    event_age_fields <- c(event_age_fields, pc_row$age_field)
    numeric_fields <- c(numeric_fields, "pgs_hf_z", paste0("PC", 1:16))
  }
  if ("code_threshold" %in% analyses) {
    threshold_spec <- spec[spec$outcome != "Arrhythmia", , drop = FALSE]
    binary_fields <- c(binary_fields, threshold_spec$outcome_field)
    age_fields <- c(age_fields, threshold_spec$age_field)
    count_fields <- c(count_fields, threshold_spec$code_count_field)
    event_fields <- c(event_fields, threshold_spec$outcome_field)
    event_age_fields <- c(event_age_fields, threshold_spec$age_field)
  }
  binary_fields <- unique(binary_fields)
  age_fields <- unique(age_fields)
  percentile_fields <- unique(percentile_fields)
  numeric_fields <- unique(numeric_fields)
  count_fields <- unique(count_fields)
  event_pairs <- unique(data.frame(flag = event_fields, age = event_age_fields,
                                   stringsAsFactors = FALSE))
  required <- unique(c("subject_id", "sex_at_birth", binary_fields, age_fields,
                       percentile_fields, numeric_fields, count_fields))
  missing <- setdiff(required, names(data))
  if (length(missing)) .input_stop("INPUT_MISSING_COLUMN", missing)

  id <- data$subject_id
  if (!(is.character(id) || is.integer(id)) || anyNA(id)) {
    .input_stop("INPUT_METADATA", "subject_id type")
  }
  if (anyDuplicated(id)) .input_stop("INPUT_DUPLICATE_ID", "subject_id uniqueness")

  if ("pc_adjustment" %in% analyses) {
    if (!"genetic_ancestry" %in% names(data)) {
      .input_stop("INPUT_MISSING_COLUMN", "genetic_ancestry")
    }
    ancestry <- data$genetic_ancestry
    if (!is.character(ancestry) || anyNA(ancestry) ||
        !all(ancestry %in% c("eur", "afr", "amr", "eas", "sas", "mid"))) {
      .input_stop("INPUT_METADATA", "genetic_ancestry")
    }
  }

  levels_supplied <- metadata$sex_at_birth_levels
  if (!is.factor(data$sex_at_birth) || !is.ordered(data$sex_at_birth) ||
      nlevels(data$sex_at_birth) != 2L || !.is_nonempty_text(levels_supplied) ||
      length(levels_supplied) != 2L || anyDuplicated(levels_supplied) ||
      !identical(levels(data$sex_at_birth), levels_supplied)) {
    .input_stop("INPUT_FACTOR_LEVELS", "sex_at_birth")
  }

  metadata_text <- c("snapshot_label", "pgs_scale", "outcome_dictionary_version", "followup_rule",
                     "followup_source_field", "followup_derivation", "followup_missing_value_rule",
                     "diagnosis_clinical_stream", "followup_clinical_stream", "entry_source_field",
                     "entry_derivation", "eligibility_source_field", "eligibility_derivation",
                     "created_by")
  if (any(!vapply(metadata[metadata_text], .is_nonempty_text, logical(1))) ||
      !identical(metadata$qc_flags_excluded, TRUE) ||
      !identical(metadata$minimum_cell, 20L) ||
      !identical(metadata$diagnosis_followup_same_stream, TRUE) ||
      !identical(metadata$diagnosis_clinical_stream, metadata$followup_clinical_stream) ||
      !identical(unname(metadata$pgs_catalog_ids), c("PGS005097", "PGS004862", "PGS004910")) ||
      !identical(metadata$followup_rule, "fu_age_v1") ||
      !identical(metadata$followup_source_field, "FU_age") ||
      !identical(metadata$followup_derivation, "max_last_ehr_death") ||
      !identical(metadata$followup_missing_value_rule, "source_defined_pending_equivalence") ||
      !grepl("^[A-Za-z][A-Za-z0-9_.-]*[.]R@[A-Za-z0-9_.-]+$", metadata$created_by)) {
    .input_stop("INPUT_METADATA", "metadata sidecar")
  }

  for (field in binary_fields) {
    outcome_row <- match(field, spec$outcome_field)
    allow_missing <- !is.na(outcome_row) && isTRUE(spec$coalesce_missing_outcome[outcome_row])
    if (!.is_binary(data[[field]], allow_missing)) {
      .input_stop("INPUT_INVALID_BINARY", field)
    }
  }

  for (field in age_fields) {
    value <- data[[field]]
    if (!is.numeric(value) || is.object(value) || any(!is.na(value) & (!is.finite(value) | value < 0))) {
      .input_stop("INPUT_INVALID_AGE", field)
    }
  }
  if (any(!is.na(data$first_ehr_age) & data$first_ehr_age >= 90) ||
      any(!is.na(data$first_ehr_age) & !is.na(data$followup_age) &
          data$followup_age <= data$first_ehr_age)) {
    .input_stop("INPUT_INVALID_AGE", "primary risk interval")
  }
  for (entry in intersect(c("enroll_age"), names(data))) {
    for (stop_field in intersect(c("last_ehr_age", "cdr_cutoff_age"), required)) {
      if (any(!is.na(data[[entry]]) & !is.na(data[[stop_field]]) &
              data[[stop_field]] <= data[[entry]])) {
        .input_stop("INPUT_INVALID_AGE", paste(entry, stop_field))
      }
    }
  }

  for (row in seq_len(nrow(event_pairs))) {
    flag <- data[[event_pairs$flag[row]]]
    age <- data[[event_pairs$age[row]]]
    if (any(!is.na(flag) & flag == 1 & is.na(age))) {
      .input_stop("INPUT_EVENT_AGE", event_pairs$flag[row])
    }
  }

  for (field in percentile_fields) {
    value <- data[[field]]
    if (!is.numeric(value) || is.object(value) ||
        any(!is.na(value) & (!is.finite(value) | value < 0 | value > 100))) {
      .input_stop("INPUT_INVALID_PERCENTILE", field)
    }
  }
  for (field in numeric_fields) {
    if (!is.numeric(data[[field]]) || is.object(data[[field]])) {
      .input_stop("INPUT_METADATA", paste(field, "type"))
    }
  }
  for (field in count_fields) {
    value <- data[[field]]
    if (!(is.integer(value) || (is.numeric(value) && !is.object(value))) ||
        any(!is.na(value) & (!is.finite(value) | value < 0 | value != floor(value)))) {
      .input_stop("INPUT_METADATA", paste(field, "nonnegative integer"))
    }
  }

  implication_fields <- intersect(c("carrier_dcm", "carrier_hcm", "carrier_acm", "carrier_scn5a",
                                    "scn5a_only",
                                    paste0("class_", c("ttn", "sarcomeric", "desmosomal", "other_dcm"))),
                                  binary_fields)
  for (field in implication_fields) {
    if (any(data[[field]] == 1 & data$carrier_any_cm != 1)) {
      .input_stop("INPUT_CARRIER_INCONSISTENT", field)
    }
  }
  if ("scn5a_only" %in% binary_fields) {
    other_genes <- setdiff(intersect(.gene_carrier_fields, required), "carrier_scn5a")
    if (any(data$scn5a_only == 1 & rowSums(data[other_genes], na.rm = TRUE) > 0)) {
      .input_stop("INPUT_CARRIER_INCONSISTENT", "scn5a_only")
    }
  }

  invisible(TRUE)
}

.output_schemas <- local({
  schema <- function(types, optional = character()) list(types = types, optional = optional)
  list(
    coefficient = schema(c(outcome = "character", stratum = "character", model = "character",
      term = "character", log_hr = "double", std_error = "double", hazard_ratio = "double",
      conf_low = "double", conf_high = "double", p_value = "double")),
    ph_diagnostics = schema(c(outcome = "character", model = "character", term = "character",
      chisq = "double", df = "double", p_value = "double")),
    percentile_contrasts = schema(c(outcome = "character", stratum = "character", model = "character",
      contrast = "character", reference_percentile = "double", contrast_percentile = "double",
      knot_1 = "double", knot_2 = "double", knot_3 = "double", log_hr = "double",
      std_error = "double", hazard_ratio = "double", conf_low = "double", conf_high = "double")),
    continuous_interaction = schema(c(outcome = "character", stratum = "character",
      exposure = "character", model = "character", interaction_scale = "character", df = "double",
      lr_chisq = "double", lrt_p = "double")),
    spline_interaction = schema(c(outcome = "character", stratum = "character",
      exposure = "character", model = "character", interaction_scale = "character", df = "double",
      lr_chisq = "double", lrt_p = "double", knot_1 = "double", knot_2 = "double",
      knot_3 = "double", departure_log_hr = "double", departure_se = "double",
      departure_ratio = "double", departure_low = "double", departure_high = "double",
      departure_direction = "character"),
      c("departure_log_hr", "departure_se", "departure_ratio", "departure_low", "departure_high",
        "departure_direction")),
    km = schema(c(outcome = "character", stratum = "character", estimator = "character", age = "double",
      cumulative_diagnosis_pct = "double", conf_low_pct = "double", conf_high_pct = "double")),
    aalen_johansen = schema(c(outcome = "character", stratum = "character", estimator = "character",
      age = "double", cumulative_incidence_pct = "double")),
    sensitivity = schema(c(analysis = "character", arm = "character", outcome = "character",
      stratum = "character", model = "character", term = "character", log_hr = "double",
      std_error = "double", hazard_ratio = "double", conf_low = "double", conf_high = "double",
      p_value = "double")),
    cardiometabolic_sensitivity = schema(c(analysis = "character", arm = "character",
      outcome = "character", stratum = "character", model = "character", term = "character",
      log_hr = "double", std_error = "double", hazard_ratio = "double", conf_low = "double",
      conf_high = "double", p_value = "double", covariates = "character",
      percent_change_log_hr = "double"), "percent_change_log_hr"),
    pc_sensitivity = schema(c(analysis = "character", arm = "character", outcome = "character",
      stratum = "character", model = "character", term = "character", log_hr = "double",
      std_error = "double", hazard_ratio = "double", conf_low = "double", conf_high = "double",
      p_value = "double", model_family = "character", n_pcs_used = "integer",
      pc_terms = "character"), "pc_terms"),
    code_threshold_sensitivity = schema(c(analysis = "character", arm = "character",
      outcome = "character", stratum = "character", model = "character", term = "character",
      log_hr = "double", std_error = "double", hazard_ratio = "double", conf_low = "double",
      conf_high = "double", p_value = "double", minimum_codes = "integer")),
    entry_sensitivity = schema(c(arm = "character", population = "character", outcome = "character",
      stratum = "character", estimator = "character", age = "double",
      cumulative_diagnosis_pct = "double", conf_low_pct = "double", conf_high_pct = "double")),
    release_manifest = schema(c(output_name = "character", row_key = "character",
      release_status = "character", reason_code = "character"), "reason_code")
  )
})

.output_stop <- function(code) stop(code, call. = FALSE)

.valid_output_character <- function(field, value, optional = FALSE) {
  allowed <- list(
    outcome = c("ACHF", "NIHF", "NICM", "DCM", "HCM", "Arrhythmia"),
    stratum = c("Overall", "European", "African", "Admixed American"),
    model = c("carrier_cox", "joint_continuous_pgs_cox", "additive_no_interaction",
              "carrier_by_pgs_interaction"),
    exposure = c("carrier_any_cm", "carrier_dcm", "carrier_hcm", "class_ttn",
                 "class_sarcomeric", "class_desmosomal", "class_other_dcm"),
    term = c("carrier_any_cm", "carrier_dcm", "carrier_hcm", "carrier_acm",
             "class_ttn", "class_sarcomeric", "class_desmosomal", "class_other_dcm",
             "pgs_hf_z", "pgs_dcm_z", "pgs_hcm_z", "pgs_rcs_1", "pgs_rcs_2",
             "sex_at_birth", "GLOBAL"),
    contrast = c("carrier_at_50", "pgs_95", "both_at_95"),
    interaction_scale = c("continuous_z", "three_knot_percentile_spline"),
    departure_direction = c("super-additive", "sub-additive"),
    estimator = c("delayed_entry_km_complement", "aalen_johansen_death_competing"),
    analysis = c("relatedness", "scn5a", "dcm_definition", "cardiometabolic",
                 "pc_adjustment", "diagnostic_code_threshold"),
    arm = c("primary", "relatedness_excluded", "scn5a_only_excluded", "primary_full_window",
            "primary_post_2015", "i420_post_2015", "unadjusted", "cardiometabolic_adjusted",
            "without_pcs", "with_pcs", "minimum_1_code", "minimum_2_codes", "minimum_3_codes",
            "primary_first_ehr", "incident_enrollment", "primary_cdr_censored",
            "all_ehr_enrollment", "all_ehr_cdr_censored"),
    population = "carrier_any_cm=1",
    model_family = c("carrier_only", "joint"),
    covariates = c("prev_htn,prev_dm,prev_hld,prev_cad,prev_valve",
                   "prev_htn,prev_dm,prev_hld,prev_valve"),
    release_status = c("PASS", "WITHHOLD"),
    reason_code = c("CELL_FLOOR", "DERIVABLE_COMPLEMENT", "OUTPUT_SCHEMA")
  )
  if (is.na(value)) return(optional)
  if (field == "pc_terms") {
    parts <- strsplit(value, ",", fixed = TRUE)[[1L]]
    numbers <- suppressWarnings(as.integer(sub("^PC", "", parts)))
    return(length(parts) > 0L && all(grepl("^PC([1-9]|1[0-6])$", parts)) &&
             !anyNA(numbers) && identical(numbers, sort(unique(numbers))))
  }
  if (field == "output_name") return(grepl("^[a-z][a-z0-9_]{0,63}$", value))
  if (field == "row_key") {
    token <- "(ACHF|NIHF|NICM|DCM|HCM|Arrhythmia|Overall|European|African|Admixed American|carrier_any_cm|carrier_dcm|carrier_hcm|carrier_acm|class_ttn|class_sarcomeric|class_desmosomal|class_other_dcm|pgs_hf_z|pgs_dcm_z|pgs_hcm_z|GLOBAL|continuous_z|three_knot_percentile_spline|primary|relatedness_excluded|scn5a_only_excluded|primary_full_window|primary_post_2015|i420_post_2015|unadjusted|cardiometabolic_adjusted|without_pcs|with_pcs|minimum_[123]_codes)"
    return(grepl(paste0("^", token, "(:", token, ")*$"), value))
  }
  field %in% names(allowed) && value %in% allowed[[field]]
}

sanitize_result <- function(x, schema_name) {
  schema <- .output_schemas[[schema_name]]
  if (is.null(schema)) .output_stop("OUTPUT_SCHEMA")

  forbidden_object <- function(value, top = FALSE) {
    if (inherits(value, "condition") || inherits(value, c("connection", "formula", "coxph", "cox.zph",
                                                           "survfit")) || is.environment(value) ||
        is.call(value) || typeof(value) == "externalptr" || is.matrix(value) || is.array(value)) TRUE
    else if (top) !is.data.frame(value) || !identical(class(value), "data.frame") ||
      !setequal(names(attributes(value)), c("names", "class", "row.names"))
    else if (is.list(value)) TRUE
    else if (!is.atomic(value) || !is.null(names(value)) || !is.null(attributes(value))) TRUE
    else FALSE
  }

  if (forbidden_object(x, TRUE)) .output_stop("OUTPUT_OBJECT")
  automatic_rows <- identical(.row_names_info(x, 0L), .set_row_names(nrow(x)))
  if (!automatic_rows) {
    if (any(grepl("^[A-Za-z]+[0-9]+$", row.names(x)))) .output_stop("OUTPUT_IDENTIFIER")
    .output_stop("OUTPUT_SCHEMA")
  }
  if (any(vapply(x, forbidden_object, logical(1)))) .output_stop("OUTPUT_OBJECT")

  fields <- names(x)
  identifier_deny <- c("id", "subject_id", "participant_id", "person_id", "patient_id",
                       "record_id", "row_id")
  identifier_pattern <- "^(subject|participant|person|patient)(_[a-z0-9]+)*_?id$"
  if (any(fields %in% identifier_deny | grepl(identifier_pattern, fields, ignore.case = TRUE))) {
    .output_stop("OUTPUT_IDENTIFIER")
  }
  event_time_deny <- c("entry", "stop", "event_age", "diagnosis_age", "death_age",
                       "first_ehr_age", "followup_age", "last_ehr_age", "event_time")
  if (any(fields %in% event_time_deny)) .output_stop("OUTPUT_EVENT_TIME")
  if (any(grepl("^(prediction|predictions|residual|residuals|model_frame|fit|payload)$", fields))) {
    .output_stop("OUTPUT_OBJECT")
  }

  character_values <- unlist(x[vapply(x, is.character, logical(1))], use.names = FALSE)
  if (length(character_values) && any(grepl("^[a-z][a-z0-9+.-]*://|^[a-z]:|[/\\\\]|[.](r|rds|rdata|csv|tsv|txt|json|xlsx?|docx?|pdf)$",
                                                character_values, ignore.case = TRUE, perl = TRUE))) {
    .output_stop("OUTPUT_PATH")
  }
  if (length(character_values) && any(grepl("\\b(error|warning)\\b", character_values,
                                            ignore.case = TRUE, perl = TRUE))) {
    .output_stop("OUTPUT_OBJECT")
  }
  if (length(character_values) && any(grepl("(^|[^A-Za-z0-9])(S[0-9]+|participant_id|subject_id|person_id|patient_id|CANARY_PARTICIPANT)([^A-Za-z0-9]|$)",
                                            character_values, ignore.case = TRUE, perl = TRUE))) {
    .output_stop("OUTPUT_IDENTIFIER")
  }

  if (!identical(fields, names(schema$types))) .output_stop("OUTPUT_SCHEMA")
  for (field in fields) {
    value <- x[[field]]
    expected <- unname(schema$types[[field]])
    actual <- typeof(value)
    if (!identical(actual, expected)) .output_stop("OUTPUT_SCHEMA")
    if (!field %in% schema$optional && anyNA(value)) .output_stop("OUTPUT_SCHEMA")
    if (is.numeric(value) && any(!is.na(value) & !is.finite(value))) .output_stop("OUTPUT_SCHEMA")
    if (is.character(value) && any(!vapply(value, .valid_output_character, logical(1),
                                            field = field, optional = field %in% schema$optional))) {
      .output_stop("OUTPUT_SCHEMA")
    }
  }

  if (schema_name == "cardiometabolic_sensitivity") {
    if (any(!x$arm %in% c("unadjusted", "cardiometabolic_adjusted")) ||
        any(x$arm == "unadjusted" & !is.na(x$percent_change_log_hr)) ||
        any(x$arm == "cardiometabolic_adjusted" & is.na(x$percent_change_log_hr))) {
      .output_stop("OUTPUT_SCHEMA")
    }
  }
  if (schema_name == "pc_sensitivity") {
    term_count <- vapply(strsplit(ifelse(is.na(x$pc_terms), "", x$pc_terms), ",", fixed = TRUE),
                         function(parts) if (identical(parts, "")) 0L else length(parts), integer(1))
    if (any(!x$arm %in% c("without_pcs", "with_pcs")) ||
        any(x$arm == "without_pcs" & (x$n_pcs_used != 0L | !is.na(x$pc_terms))) ||
        any(x$arm == "with_pcs" & (x$n_pcs_used <= 0L | is.na(x$pc_terms) |
                                     x$n_pcs_used != term_count))) {
      .output_stop("OUTPUT_SCHEMA")
    }
  }

  columns <- lapply(x, function(value) {
    attributes(value) <- NULL
    value
  })
  names(columns) <- fields
  as.data.frame(columns, optional = TRUE, stringsAsFactors = FALSE)
}
