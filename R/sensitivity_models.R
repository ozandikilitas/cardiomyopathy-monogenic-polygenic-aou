.sensitivity_stop <- function(analysis = NULL) {
  if (is.null(analysis)) stop("MODEL_FIT", call. = FALSE)
  stop(paste0("SENSITIVITY_FAILED: ", analysis), call. = FALSE)
}

.prefix_sensitivity <- function(result, analysis, arm) {
  result$model <- ifelse(result$model == "carrier_cox", "carrier_cox",
                         "joint_continuous_pgs_cox")
  result <- cbind(data.frame(analysis = analysis, arm = arm,
                             stringsAsFactors = FALSE), result)
  row.names(result) <- NULL
  result
}

.valid_binary_sensitivity <- function(x) {
  (is.logical(x) || (is.numeric(x) && !is.object(x))) &&
    !anyNA(x) && all(x %in% c(0, 1))
}

run_entry_sensitivity <- function(data, outcome_col, event_age_col,
                                  outcome_label, ages = c(50, 60, 70),
                                  population_col = "carrier_any_cm",
                                  population_value = 1) {
  .validate_fixed_age(outcome_label, "Overall", ages)
  if (!identical(population_col, "carrier_any_cm") ||
      !identical(as.double(population_value), 1)) .sensitivity_stop()
  selected <- data[[population_col]] == population_value
  d <- data[!is.na(selected) & selected, , drop = FALSE]
  arms <- c("primary_first_ehr", "incident_enrollment", "primary_cdr_censored",
            "all_ehr_enrollment", "all_ehr_cdr_censored")
  eligibility <- c("primary", "primary", "primary", "all_ehr", "all_ehr")
  rows <- Map(function(arm, eligible) {
    frame <- make_penetrance_frame(d, outcome_col, event_age_col, arm, eligible)
    if (!nrow(frame) || !any(frame$event == 1L)) .sensitivity_stop()
    s <- .fit_km_summary(frame, frame$event == 1L, ages)
    data.frame(
      arm = rep(arm, length(ages)), population = rep("carrier_any_cm=1", length(ages)),
      outcome = rep(outcome_label, length(ages)), stratum = rep("Overall", length(ages)),
      estimator = rep("delayed_entry_km_complement", length(ages)), age = as.double(ages),
      cumulative_diagnosis_pct = 100 * (1 - as.double(s$surv)),
      conf_low_pct = 100 * (1 - as.double(s$upper)),
      conf_high_pct = 100 * (1 - as.double(s$lower)), stringsAsFactors = FALSE
    )
  }, arms, eligibility)
  result <- do.call(rbind, rows)
  row.names(result) <- NULL
  result
}

run_relatedness_sensitivity <- function(data, outcome_col,
                                        diagnosis_age_col, outcome_label) {
  if (!"relatedness_flag" %in% names(data) ||
      !.valid_binary_sensitivity(data$relatedness_flag)) .sensitivity_stop()
  primary <- fit_carrier_cox(data, outcome_col, diagnosis_age_col,
                             outcome_label = outcome_label)
  keep <- !is.na(data$relatedness_flag) & data$relatedness_flag == 0
  excluded <- fit_carrier_cox(data[keep, , drop = FALSE], outcome_col,
                              diagnosis_age_col, outcome_label = outcome_label)
  rbind(.prefix_sensitivity(primary, "relatedness", "primary"),
        .prefix_sensitivity(excluded, "relatedness", "relatedness_excluded"))
}

run_scn5a_sensitivity <- function(data, outcome_col,
                                  diagnosis_age_col, outcome_label) {
  if (!"scn5a_only" %in% names(data) ||
      !.valid_binary_sensitivity(data$scn5a_only)) .sensitivity_stop()
  primary <- fit_carrier_cox(data, outcome_col, diagnosis_age_col,
                             outcome_label = outcome_label)
  keep <- !is.na(data$scn5a_only) & data$scn5a_only == 0
  excluded <- fit_carrier_cox(data[keep, , drop = FALSE], outcome_col,
                              diagnosis_age_col, outcome_label = outcome_label)
  rbind(.prefix_sensitivity(primary, "scn5a", "primary"),
        .prefix_sensitivity(excluded, "scn5a", "scn5a_only_excluded"))
}

run_dcm_definition_sensitivity <- function(data) {
  arms <- list(
    primary_full_window = c("outcome_dcm", "age_dcm"),
    primary_post_2015 = c("outcome_dcm", "age_dcm"),
    i420_post_2015 = c("outcome_dcm_i420", "age_dcm_i420")
  )
  rows <- lapply(names(arms), function(arm) {
    d <- data
    if (arm != "primary_full_window") {
      keep <- !is.na(d$post_2015_ehr) & d$post_2015_ehr == 1
      d <- d[keep, , drop = FALSE]
    }
    fit <- fit_joint_cox(d, arms[[arm]][1L], arms[[arm]][2L], "pgs_dcm_z",
                         outcome_label = "DCM")
    .prefix_sensitivity(fit, "dcm_definition", arm)
  })
  result <- do.call(rbind, rows)
  row.names(result) <- NULL
  result
}

.fit_sensitivity_cox <- function(d, rhs, targets, public_terms, model,
                                 outcome_label, analysis) {
  fit <- tryCatch(withCallingHandlers(
    survival::coxph(
      stats::as.formula(paste("survival::Surv(entry, stop, event) ~",
                              paste(rhs, collapse = " + "))),
      data = d, ties = "efron", singular.ok = TRUE, na.action = na.fail,
      model = FALSE, x = FALSE, y = FALSE,
      control = survival::coxph.control(timefix = TRUE)
    ), warning = function(w) stop("MODEL_FIT", call. = FALSE)),
    error = function(e) .sensitivity_stop())
  .coefficient_rows(fit, targets, public_terms, model,
                    outcome_label, "Overall", analysis)
}

run_cardiometabolic_sensitivity <- function(data, outcome_col,
                                            event_age_col, outcome_label,
                                            pgs_z_col = "pgs_hf_z") {
  covariates <- c("prev_htn", "prev_dm", "prev_hld", "prev_cad", "prev_valve")
  if (outcome_label == "NIHF") covariates <- setdiff(covariates, "prev_cad")
  d <- make_penetrance_frame(data, outcome_col, event_age_col,
                             "incident_enrollment", "primary")
  required <- c("carrier_any_cm", pgs_z_col, "sex_at_birth", covariates)
  if (!all(required %in% names(d))) .sensitivity_stop()
  d <- d[complete.cases(d[required]), , drop = FALSE]
  d$exposure <- as.double(d$carrier_any_cm)
  d$pgs_z <- as.double(d[[pgs_z_col]])
  if (!nrow(d) || !any(d$event == 1L) || length(unique(d$exposure)) != 2L) {
    .sensitivity_stop()
  }
  base <- .fit_sensitivity_cox(d, c("exposure", "pgs_z", "sex_at_birth"),
    c("exposure", "pgs_z"), c("carrier_any_cm", pgs_z_col),
    "joint_continuous_pgs_cox", outcome_label, "cardiometabolic")
  adjusted <- .fit_sensitivity_cox(d, c("exposure", "pgs_z", "sex_at_birth", covariates),
    c("exposure", "pgs_z"), c("carrier_any_cm", pgs_z_col),
    "joint_continuous_pgs_cox", outcome_label, "cardiometabolic")
  if (any(base$log_hr == 0)) .sensitivity_stop()
  covariate_label <- paste(covariates, collapse = ",")
  base <- .prefix_sensitivity(base, "cardiometabolic", "unadjusted")
  adjusted <- .prefix_sensitivity(adjusted, "cardiometabolic", "cardiometabolic_adjusted")
  base$covariates <- covariate_label
  adjusted$covariates <- covariate_label
  base$percent_change_log_hr <- NA_real_
  adjusted$percent_change_log_hr <- 100 * (adjusted$log_hr - base$log_hr) / base$log_hr
  result <- rbind(base, adjusted)
  row.names(result) <- NULL
  result
}

.prepare_pc_frame <- function(data, outcome_col, diagnosis_age_col,
                              outcome_label, model_family, pgs_z_col,
                              stratum_label) {
  joint <- identical(model_family, "joint")
  if (!model_family %in% c("carrier_only", "joint")) .sensitivity_stop()
  .prepare_cox_frame(data, outcome_col, diagnosis_age_col, "carrier_any_cm",
    if (joint) pgs_z_col else NULL, analysis = "pc_adjustment",
    outcome_label = outcome_label, stratum_label = stratum_label)
}

.fit_pc_arm <- function(d, pcs, outcome_label, model_family, pgs_z_col) {
  d$event <- d$status == 1L
  rhs <- c("exposure", if (model_family == "joint") "pgs_z", "sex_at_birth", pcs)
  targets <- c("exposure", if (model_family == "joint") "pgs_z")
  public <- c("carrier_any_cm", if (model_family == "joint") pgs_z_col)
  model <- if (model_family == "joint") "joint_continuous_pgs_cox" else "carrier_cox"
  .fit_sensitivity_cox(d, rhs, targets, public, model, outcome_label, "pc_adjustment")
}

run_pc_sensitivity <- function(data, outcome_col, diagnosis_age_col,
                               outcome_label, model_family,
                               stratum_label = "Overall",
                               pgs_z_col = "pgs_hf_z") {
  .validate_public_labels(outcome_label, stratum_label, "carrier_any_cm", "pc_adjustment")
  allowed_outcomes <- if (identical(model_family, "carrier_only")) {
    c("ACHF", "NIHF", "NICM", "Arrhythmia")
  } else if (identical(model_family, "joint")) {
    c("ACHF", "NIHF", "NICM")
  } else character()
  if (!outcome_label %in% allowed_outcomes) .sensitivity_stop()
  pc_names <- paste0("PC", 1:16)
  if (!all(pc_names %in% names(data))) .sensitivity_stop()
  d <- .prepare_pc_frame(data, outcome_col, diagnosis_age_col,
                         outcome_label, model_family, pgs_z_col, stratum_label)
  without <- .fit_pc_arm(d, character(), outcome_label, model_family, pgs_z_col)
  sds <- vapply(pc_names, function(pc) stats::sd(d[[pc]], na.rm = TRUE), numeric(1))
  pcs <- pc_names[is.finite(sds) & sds > 1e-8]
  if (!length(pcs)) .sensitivity_stop()
  with_data <- d[complete.cases(d[pcs]), , drop = FALSE]
  with <- .fit_pc_arm(with_data, pcs, outcome_label, model_family, pgs_z_col)
  without <- .prefix_sensitivity(without, "pc_adjustment", "without_pcs")
  with <- .prefix_sensitivity(with, "pc_adjustment", "with_pcs")
  without$model_family <- model_family
  with$model_family <- model_family
  without$n_pcs_used <- 0L
  with$n_pcs_used <- as.integer(length(pcs))
  without$pc_terms <- NA_character_
  with$pc_terms <- paste(pcs, collapse = ",")
  result <- rbind(without, with)
  result$stratum <- stratum_label
  row.names(result) <- NULL
  result
}

run_code_threshold_sensitivity <- function(data, outcome_col,
                                           first_code_age_col, code_count_col,
                                           outcome_label,
                                           thresholds = c(1L, 2L, 3L)) {
  if (!identical(as.integer(thresholds), 1:3) ||
      any(c(".qualified_outcome") %in% names(data)) ||
      !all(c(outcome_col, first_code_age_col, code_count_col) %in% names(data))) {
    .sensitivity_stop()
  }
  rows <- lapply(as.integer(thresholds), function(k) {
    d <- data
    d$.qualified_outcome <- !is.na(d[[outcome_col]]) & d[[outcome_col]] == 1 &
      !is.na(d[[code_count_col]]) & d[[code_count_col]] >= k
    fit <- fit_carrier_cox(d, ".qualified_outcome", first_code_age_col,
                           outcome_label = outcome_label)
    result <- .prefix_sensitivity(fit, "diagnostic_code_threshold",
                                  paste0("minimum_", k, if (k == 1L) "_code" else "_codes"))
    result$minimum_codes <- k
    result
  })
  result <- do.call(rbind, rows)
  row.names(result) <- NULL
  result
}

run_required_sensitivities <- function(data, metadata, spec) {
  analyses <- c("entry", "relatedness", "scn5a", "dcm_definition",
                "cardiometabolic", "pc_adjustment", "code_threshold")
  tryCatch(validate_model_input(data, metadata, spec, analyses),
           error = function(e) .sensitivity_stop("validation"))
  primary <- spec[spec$outcome %in% c("ACHF", "NIHF", "NICM"), , drop = FALSE]
  all_rows <- spec[spec$outcome != "Arrhythmia", , drop = FALSE]
  run_rows <- function(rows, fn) {
    result <- lapply(seq_len(nrow(rows)), function(i) fn(rows[i, , drop = FALSE]))
    value <- do.call(rbind, result)
    row.names(value) <- NULL
    value
  }
  guarded <- function(name, fn, schema) tryCatch({
    value <- fn()
    sanitize_result(value, schema)
  }, error = function(e) .sensitivity_stop(name))
  outputs <- list()
  outputs$entry <- guarded("entry", function() run_rows(primary, function(s) {
    run_entry_sensitivity(data, s$outcome_field, s$age_field, s$outcome)
  }), "entry_sensitivity")
  outputs$relatedness <- guarded("relatedness", function() run_rows(primary, function(s) {
    run_relatedness_sensitivity(data, s$outcome_field, s$age_field, s$outcome)
  }), "sensitivity")
  outputs$scn5a <- guarded("scn5a", function() run_rows(primary, function(s) {
    run_scn5a_sensitivity(data, s$outcome_field, s$age_field, s$outcome)
  }), "sensitivity")
  outputs$dcm_definition <- guarded("dcm_definition", function() {
    run_dcm_definition_sensitivity(data)
  }, "sensitivity")
  outputs$cardiometabolic <- guarded("cardiometabolic", function() run_rows(primary, function(s) {
    run_cardiometabolic_sensitivity(data, s$outcome_field, s$age_field,
                                    s$outcome, s$pgs_z_field)
  }), "cardiometabolic_sensitivity")
  outputs$pc_adjustment <- guarded("pc_adjustment", function() {
    combinations <- list(
      carrier_only = spec[spec$outcome %in% c("ACHF", "NIHF", "NICM", "Arrhythmia"), ,
                          drop = FALSE],
      joint = primary
    )
    strata <- c(Overall = NA_character_, European = "eur", African = "afr",
                `Admixed American` = "amr")
    do.call(rbind, lapply(names(combinations), function(family) {
      run_rows(combinations[[family]], function(s) do.call(rbind, lapply(names(strata), function(label) {
        d <- data
        code <- strata[[label]]
        if (!is.na(code)) d <- d[d$genetic_ancestry == code, , drop = FALSE]
        run_pc_sensitivity(d, s$outcome_field, s$age_field, s$outcome, family,
                           stratum_label = label, pgs_z_col = s$pgs_z_field)
      })))
    }))
  }, "pc_sensitivity")
  outputs$code_threshold <- guarded("code_threshold", function() run_rows(all_rows, function(s) {
    run_code_threshold_sensitivity(data, s$outcome_field, s$age_field,
                                   s$code_count_field, s$outcome)
  }), "code_threshold_sensitivity")
  outputs
}
