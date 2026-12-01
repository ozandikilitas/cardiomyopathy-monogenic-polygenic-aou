.sensitivity_fixture <- function() {
  d <- .cox_fixture()
  n <- nrow(d)
  i <- seq_len(n)
  d$eligible_any_ehr <- 1L
  d$enroll_age <- d$first_ehr_age + 0.5
  d$last_ehr_age <- d$followup_age
  d$cdr_cutoff_age <- pmin(d$last_ehr_age, d$enroll_age + 8)
  d$relatedness_flag <- as.integer(i %in% c(2L, 8L))
  d$scn5a_only <- as.integer(i %in% c(3L, 9L))
  d$post_2015_ehr <- as.integer(i %% 3L != 0L)
  d$outcome_dcm <- d$outcome
  d$age_dcm <- d$diagnosis_age
  d$outcome_dcm_i420 <- as.integer(d$outcome == 1L & i %% 4L != 0L)
  d$age_dcm_i420 <- ifelse(d$outcome_dcm_i420 == 1L, d$diagnosis_age + 0.25, NA_real_)
  d$pgs_dcm_z <- qnorm((i - 0.25) / (n + 0.5))
  d$prev_htn <- as.integer(i %% 2L == 0L)
  d$prev_dm <- as.integer(i %% 5L == 0L)
  d$prev_hld <- as.integer(i %% 3L == 0L)
  d$prev_cad <- as.integer(i %% 7L == 0L)
  d$prev_valve <- as.integer(i %% 11L == 0L)
  d$PC1 <- as.double(i)
  d$PC2 <- 1
  d$PC3 <- 1e-10 * i
  for (j in 4:16) d[[paste0("PC", j)]] <- sin(i / (j + 1)) + (i %% j) / j
  d$PC5[c(4, 17)] <- NA_real_
  d$n_codes <- as.integer(1L + i %% 3L)
  d
}

.assert_rows_equal <- function(actual, expected, label) {
  fields <- c("log_hr", "std_error", "hazard_ratio", "conf_low", "conf_high", "p_value")
  .assert_close(unlist(actual[fields], use.names = FALSE),
                unlist(expected[fields], use.names = FALSE), label)
}

.direct_sensitivity_fit <- function(data, outcome_col, age_col, pgs_col = NULL,
                                    extra = character(), penetrance = FALSE) {
  d <- if (penetrance) {
    make_penetrance_frame(data, outcome_col, age_col,
                          "incident_enrollment", "primary")
  } else {
    make_survival_frame(data, outcome_col, age_col)
  }
  required <- c("carrier_any_cm", "sex_at_birth", pgs_col, extra)
  d <- d[complete.cases(d[required]), , drop = FALSE]
  if (!penetrance) {
    d <- d[d$stop - d$entry > 1e-6 & d$eligible_primary == 1L, , drop = FALSE]
    d$event <- d$status == 1L
  }
  d$exposure <- as.double(d$carrier_any_cm)
  if (!is.null(pgs_col)) d$pgs_z <- as.double(d[[pgs_col]])
  rhs <- c("exposure", if (!is.null(pgs_col)) "pgs_z", "sex_at_birth", extra)
  survival::coxph(
    stats::as.formula(paste("survival::Surv(entry, stop, event) ~",
                            paste(rhs, collapse = " + "))),
    data = d, ties = "efron", singular.ok = TRUE, na.action = na.fail,
    model = FALSE, x = FALSE, y = FALSE,
    control = survival::coxph.control(timefix = TRUE)
  )
}

.direct_pc_frame <- function(data, outcome_col, age_col, pgs_col = NULL) {
  required <- c("carrier_any_cm", "sex_at_birth", pgs_col)
  d <- data[complete.cases(data[required]), , drop = FALSE]
  d <- make_survival_frame(d, outcome_col, age_col)
  d <- d[!is.na(d$sex_at_birth) & d$stop - d$entry > 1e-6 &
           !is.na(d$eligible_primary) & d$eligible_primary == 1L, , drop = FALSE]
  d$exposure <- as.double(d$carrier_any_cm)
  if (!is.null(pgs_col)) d$pgs_z <- as.double(d[[pgs_col]])
  d
}

test_sensitivity_models <- function() {
  d <- .sensitivity_fixture()

  related <- run_relatedness_sensitivity(d, "outcome", "diagnosis_age", "ACHF")
  direct_primary <- fit_carrier_cox(d, "outcome", "diagnosis_age", outcome_label = "ACHF")
  direct_related <- fit_carrier_cox(d[d$relatedness_flag == 0L, ], "outcome",
                                    "diagnosis_age", outcome_label = "ACHF")
  .assert_rows_equal(related[related$arm == "primary", ], direct_primary,
                     "relatedness primary arm equals direct carrier fit")
  .assert_rows_equal(related[related$arm == "relatedness_excluded", ], direct_related,
                     "relatedness exclusion equals exact Boolean direct fit")
  .assert_coefficient(related[related$arm == "primary", ], .direct_carrier(d), "exposure",
                      "relatedness primary statistics equal independent coxph fit")
  .assert_coefficient(related[related$arm == "relatedness_excluded", ],
                      .direct_carrier(d[d$relatedness_flag == 0L, ]), "exposure",
                      "relatedness excluded statistics equal independent coxph fit")
  assert_identical(sanitize_result(related, "sensitivity"), related,
                   "relatedness result passes sanitizer")

  scn5a <- run_scn5a_sensitivity(d, "outcome", "diagnosis_age", "ACHF")
  direct_scn5a <- fit_carrier_cox(d[d$scn5a_only == 0L, ], "outcome",
                                  "diagnosis_age", outcome_label = "ACHF")
  .assert_rows_equal(scn5a[scn5a$arm == "primary", ], direct_primary,
                     "SCN5A primary arm equals direct carrier fit")
  .assert_rows_equal(scn5a[scn5a$arm == "scn5a_only_excluded", ], direct_scn5a,
                     "SCN5A exclusion equals exact Boolean direct fit")
  .assert_coefficient(scn5a[scn5a$arm == "scn5a_only_excluded", ],
                      .direct_carrier(d[d$scn5a_only == 0L, ]), "exposure",
                      "SCN5A excluded statistics equal independent coxph fit")
  assert_identical(sanitize_result(scn5a, "sensitivity"), scn5a,
                   "SCN5A result passes sanitizer")

  malformed_related <- d
  malformed_related$relatedness_flag[1] <- 2L
  related_failure <- .capture_model_failure(function() run_relatedness_sensitivity(
    malformed_related, "outcome", "diagnosis_age", "ACHF"
  ))
  assert_true(identical(related_failure$message, "MODEL_FIT") &&
                !length(related_failure$stdout) && !length(related_failure$stderr),
              "standalone relatedness runner rejects malformed flag without channels")
  malformed_scn5a <- d
  malformed_scn5a$scn5a_only[1] <- 2L
  scn5a_failure <- .capture_model_failure(function() run_scn5a_sensitivity(
    malformed_scn5a, "outcome", "diagnosis_age", "ACHF"
  ))
  assert_true(identical(scn5a_failure$message, "MODEL_FIT") &&
                !length(scn5a_failure$stdout) && !length(scn5a_failure$stderr),
              "standalone SCN5A runner rejects malformed flag without channels")

  dcm <- run_dcm_definition_sensitivity(d)
  assert_identical(dcm$arm, rep(c("primary_full_window", "primary_post_2015",
                                  "i420_post_2015"), each = 2L),
                   "DCM arms and target-term rows have fixed order")
  dcm_post <- d[d$post_2015_ehr == 1L, ]
  direct_dcm_post <- fit_joint_cox(dcm_post, "outcome_dcm", "age_dcm", "pgs_dcm_z",
                                   outcome_label = "DCM")
  direct_i420 <- fit_joint_cox(dcm_post, "outcome_dcm_i420", "age_dcm_i420",
                               "pgs_dcm_z", outcome_label = "DCM")
  .assert_rows_equal(dcm[dcm$arm == "primary_post_2015", ][1, ], direct_dcm_post[1, ],
                     "DCM post-2015 carrier estimate equals direct matched-window fit")
  .assert_rows_equal(dcm[dcm$arm == "i420_post_2015", ][2, ], direct_i420[2, ],
                     "I42.0 post-2015 PGS estimate equals direct matched-window fit")
  direct_i420_cox <- .direct_sensitivity_fit(
    dcm_post, "outcome_dcm_i420", "age_dcm_i420", "pgs_dcm_z"
  )
  .assert_coefficient(dcm[dcm$arm == "i420_post_2015", ][1, ],
                      direct_i420_cox, "exposure",
                      "I42.0 carrier statistics equal independent coxph fit")
  i420_frame <- make_survival_frame(dcm_post, "outcome_dcm_i420", "age_dcm_i420")
  event_i <- which(i420_frame$status == 1L)[1]
  assert_true(i420_frame$stop[event_i] == i420_frame$age_dcm_i420[event_i] &&
                i420_frame$stop[event_i] != i420_frame$age_dcm[event_i],
              "I42.0 arm uses I42.0 first-code age")
  assert_identical(sanitize_result(dcm, "sensitivity"), dcm,
                   "DCM result passes sanitizer")

  cardio <- run_cardiometabolic_sensitivity(d, "outcome", "diagnosis_age", "ACHF")
  assert_identical(cardio$arm, rep(c("unadjusted", "cardiometabolic_adjusted"), each = 2L),
                   "cardiometabolic model rows have fixed order")
  assert_identical(unique(cardio$covariates),
    "prev_htn,prev_dm,prev_hld,prev_cad,prev_valve",
    "ACHF cardiometabolic model uses all five covariates")
  assert_true(all(is.na(cardio$percent_change_log_hr[cardio$arm == "unadjusted"])),
              "unadjusted cardiometabolic rows have absent percent change")
  for (term in c("carrier_any_cm", "pgs_hf_z")) {
    b0 <- cardio$log_hr[cardio$arm == "unadjusted" & cardio$term == term]
    b1 <- cardio$log_hr[cardio$arm == "cardiometabolic_adjusted" & cardio$term == term]
    .assert_close(cardio$percent_change_log_hr[
      cardio$arm == "cardiometabolic_adjusted" & cardio$term == term
    ], 100 * (b1 - b0) / b0, paste("cardiometabolic direct log-HR change", term))
  }
  direct_cardio_base <- .direct_sensitivity_fit(
    d, "outcome", "diagnosis_age", "pgs_hf_z", penetrance = TRUE
  )
  direct_cardio_adjusted <- .direct_sensitivity_fit(
    d, "outcome", "diagnosis_age", "pgs_hf_z",
    c("prev_htn", "prev_dm", "prev_hld", "prev_cad", "prev_valve"), TRUE
  )
  .assert_coefficient(cardio[cardio$arm == "unadjusted" &
                              cardio$term == "carrier_any_cm", ],
                      direct_cardio_base, "exposure",
                      "cardiometabolic base carrier equals independent coxph fit")
  .assert_coefficient(cardio[cardio$arm == "cardiometabolic_adjusted" &
                              cardio$term == "pgs_hf_z", ],
                      direct_cardio_adjusted, "pgs_z",
                      "cardiometabolic adjusted PGS equals independent coxph fit")
  nihf <- run_cardiometabolic_sensitivity(d, "outcome", "diagnosis_age", "NIHF")
  assert_identical(unique(nihf$covariates), "prev_htn,prev_dm,prev_hld,prev_valve",
                   "NIHF cardiometabolic model omits only CAD")
  assert_identical(sanitize_result(cardio, "cardiometabolic_sensitivity"), cardio,
                   "cardiometabolic result passes sanitizer")

  pc <- run_pc_sensitivity(d, "outcome", "diagnosis_age", "ACHF", "joint")
  assert_identical(pc$arm, rep(c("without_pcs", "with_pcs"), each = 2L),
                   "PC sensitivity arm and target-term order")
  assert_true(all(pc$n_pcs_used[pc$arm == "without_pcs"] == 0L) &&
                all(is.na(pc$pc_terms[pc$arm == "without_pcs"])),
              "no-PC arm records zero terms without sentinel")
  expected_pcs <- c("PC1", paste0("PC", 4:16))
  assert_identical(unique(pc$pc_terms[pc$arm == "with_pcs"]),
                   paste(expected_pcs, collapse = ","),
                   "PC2 and PC3 are removed after final joint-frame selection")
  direct_pc <- .direct_sensitivity_fit(d, "outcome", "diagnosis_age", "pgs_hf_z",
                                       expected_pcs)
  .assert_coefficient(pc[pc$arm == "with_pcs" & pc$term == "carrier_any_cm", ],
                      direct_pc, "exposure",
                      "PC-adjusted carrier equals independent complete-case coxph fit")
  stratum <- d[1:80, ]
  stratum$PC4 <- 1
  pc_stratum <- run_pc_sensitivity(stratum, "outcome", "diagnosis_age", "ACHF",
                                   "carrier_only", stratum_label = "African")
  assert_true(!grepl("(^|,)PC4(,|$)", unique(na.omit(pc_stratum$pc_terms))),
              "stratum-constant PC4 is removed within stratum")
  assert_identical(sanitize_result(pc, "pc_sensitivity"), pc,
                   "PC sensitivity result passes sanitizer")
  assert_error_code(run_pc_sensitivity(
    d, "outcome", "diagnosis_age", "Arrhythmia", "joint"
  ), "MODEL_FIT", "joint PC sensitivity rejects undocumented arrhythmia family")
  assert_error_code(run_pc_sensitivity(
    d, "outcome", "diagnosis_age", "DCM", "carrier_only"
  ), "MODEL_FIT", "carrier-only PC sensitivity rejects undocumented DCM family")

  threshold_fixture <- data.frame(
    outcome = c(1L, 1L, 1L, 0L, 0L), first_code = c(50, 55, 60, NA, 52),
    count = c(1L, 2L, 3L, NA_integer_, 5L), first_ehr_age = 40,
    followup_age = 70, death_age = NA_real_
  )
  threshold_status <- function(k) {
    x <- threshold_fixture
    x$qualified <- !is.na(x$outcome) & x$outcome == 1L &
      !is.na(x$count) & x$count >= k
    make_survival_frame(x, "qualified", "first_code")[c("status", "stop")]
  }
  k2 <- threshold_status(2L)
  k3 <- threshold_status(3L)
  assert_identical(k2$status, c(0L, 1L, 1L, 0L, 0L),
                   "threshold two statuses retain former cases as censored")
  assert_identical(k2$stop, c(50, 55, 60, 70, 52),
                   "threshold two stops retain unchanged first-code ages")
  assert_identical(k3$status, c(0L, 0L, 1L, 0L, 0L),
                   "threshold three statuses are exact")
  assert_identical(k3$stop, c(50, 55, 60, 70, 52),
                   "threshold three never moves event to kth-code age")
  thresholds <- run_code_threshold_sensitivity(
    d, "outcome", "diagnosis_age", "n_codes", "ACHF"
  )
  assert_identical(thresholds$minimum_codes, 1:3,
                   "diagnostic threshold output order is one two three")
  assert_identical(sanitize_result(thresholds, "code_threshold_sensitivity"), thresholds,
                   "diagnostic threshold result passes sanitizer")
  direct_threshold <- d
  direct_threshold$.qualified_outcome <- direct_threshold$outcome == 1L &
    !is.na(direct_threshold$n_codes) & direct_threshold$n_codes >= 3L
  .assert_coefficient(thresholds[thresholds$minimum_codes == 3L, ],
                      .direct_carrier(transform(direct_threshold,
                        outcome = .qualified_outcome)), "exposure",
                      "threshold-three carrier equals independent first-age coxph fit")

  entry_data <- d
  entry_data$carrier_any_cm <- as.integer(seq_len(nrow(entry_data)) %% 4L == 0L)
  entry <- run_entry_sensitivity(entry_data, "outcome", "diagnosis_age", "ACHF")
  assert_identical(unique(entry$arm), c("primary_first_ehr", "incident_enrollment",
    "primary_cdr_censored", "all_ehr_enrollment", "all_ehr_cdr_censored"),
    "entry sensitivity contains only five approved arms")
  assert_identical(sanitize_result(entry, "entry_sensitivity"), entry,
                   "entry sensitivity passes sanitizer")

  valid <- make_valid_fixture()
  n_valid <- nrow(valid)
  valid$outcome_achf <- as.integer(seq_len(n_valid) %% 4L == 0L)
  valid$age_achf <- ifelse(valid$outcome_achf == 1L, valid$first_ehr_age + 5, NA_real_)
  assert_identical(validate_model_input(valid, make_valid_metadata(), model_spec,
    c("entry", "relatedness", "scn5a", "dcm_definition", "cardiometabolic",
      "pc_adjustment", "code_threshold")), invisible(TRUE),
    "family-only Task 9 validation succeeds")

  orchestration_data <- do.call(rbind, lapply(0:5, function(block) {
    value <- d
    value$subject_id <- paste0(value$subject_id, "B", block)
    value$pgs_hf_z <- value$pgs_hf_z + block / 100
    value$pgs_dcm_z <- value$pgs_dcm_z + block / 100
    for (pc in paste0("PC", 1:16)) value[[pc]] <- value[[pc]] + block / 1000
    value
  }))
  row.names(orchestration_data) <- NULL
  names(orchestration_data)[names(orchestration_data) == "outcome"] <- "outcome_achf"
  names(orchestration_data)[names(orchestration_data) == "diagnosis_age"] <- "age_achf"
  for (row in 2:5) {
    orchestration_data[[model_spec$outcome_field[row]]] <- orchestration_data$outcome_achf
    orchestration_data[[model_spec$age_field[row]]] <- orchestration_data$age_achf
    orchestration_data[[model_spec$pgs_z_field[row]]] <- orchestration_data$pgs_hf_z
    orchestration_data[[model_spec$pgs_percentile_field[row]]] <-
      (seq_len(nrow(orchestration_data)) - 0.5) / nrow(orchestration_data) * 100
    orchestration_data[[model_spec$code_count_field[row]]] <- orchestration_data$n_codes
  }
  orchestration_data$pgs_hf_percentile <-
    (seq_len(nrow(orchestration_data)) - 0.5) / nrow(orchestration_data) * 100
  orchestration_data$n_achf_codes <- orchestration_data$n_codes
  orchestration_data$n_nihf_hf_codes <- orchestration_data$n_codes
  orchestration_data$carrier_any_cm <- as.integer(seq_len(nrow(orchestration_data)) %% 4L == 0L)
  orchestration_data$outcome_dcm_i420 <- orchestration_data$outcome_dcm
  orchestration_data$age_dcm_i420 <- ifelse(
    orchestration_data$outcome_dcm_i420 == 1L,
    orchestration_data$age_dcm + 0.25, NA_real_
  )
  genes <- c("actc1", "bag3", "des", "dsc2", "dsg2", "dsp", "flnc", "lmna",
             "mybpc3", "myh7", "myl2", "myl3", "pkp2", "prkag2", "rbm20",
             "scn5a", "tmem43", "tnnc1", "tnni3", "tnnt2", "tpm1", "ttn")
  for (gene in genes) orchestration_data[[paste0("carrier_", gene)]] <- 0L
  orchestration_data$carrier_dcm <- orchestration_data$carrier_any_cm
  orchestration_data$carrier_hcm <- orchestration_data$carrier_any_cm
  orchestration_data$carrier_acm <- 0L
  orchestration_data$scn5a_only <- 0L
  orchestration_data$genetic_ancestry <- rep(c("eur", "afr", "amr"),
                                             each = 2L * nrow(d))
  orchestration_data$PC4[orchestration_data$genetic_ancestry == "afr"] <- 1
  eur <- orchestration_data$genetic_ancestry == "eur"
  score_missing <- eur & seq_len(nrow(orchestration_data)) %% 5L == 0L
  orchestration_data$pgs_hf_z[score_missing] <- NA_real_
  orchestration_data$PC6[eur] <- ifelse(score_missing[eur],
                                        seq_len(sum(eur))[score_missing[eur]], 1)
  orchestration_data$PC8 <- orchestration_data$PC7
  orchestration_data$outcome_arrhythmia <- orchestration_data$outcome_achf
  orchestration_data$age_arrhythmia <- orchestration_data$age_achf
  orchestration_data$n_arrhythmia_codes <- orchestration_data$n_codes
  pc_spec <- model_spec
  pc_calls <- data.frame(outcome = character(), model_family = character(),
                         stratum = character(), stringsAsFactors = FALSE)
  pc_filters <- logical()
  original_pc_runner <- run_pc_sensitivity
  on.exit(assign("run_pc_sensitivity", original_pc_runner, envir = .GlobalEnv), add = TRUE)
  assign("run_pc_sensitivity", function(data, outcome_col, diagnosis_age_col,
      outcome_label, model_family, stratum_label = "Overall",
      pgs_z_col = "pgs_hf_z") {
    pc_calls <<- rbind(pc_calls, data.frame(
      outcome = outcome_label, model_family = model_family,
      stratum = stratum_label, stringsAsFactors = FALSE
    ))
    expected_code <- if (stratum_label == "Overall") NA_character_ else
      c(European = "eur", African = "afr", `Admixed American` = "amr")[[stratum_label]]
    pc_filters <<- c(pc_filters, if (is.na(expected_code)) TRUE else
      all(data$genetic_ancestry == expected_code))
    original_pc_runner(data, outcome_col, diagnosis_age_col, outcome_label,
                       model_family, stratum_label, pgs_z_col)
  }, envir = .GlobalEnv)
  outputs <- run_required_sensitivities(orchestration_data, make_valid_metadata(), pc_spec)
  expected_pc_calls <- do.call(rbind, lapply(list(
    carrier_only = c("ACHF", "NIHF", "NICM", "Arrhythmia"),
    joint = c("ACHF", "NIHF", "NICM")
  ), function(outcomes) do.call(rbind, lapply(outcomes, function(outcome) {
    data.frame(outcome = outcome,
      model_family = if (outcome == "Arrhythmia") "carrier_only" else NA_character_,
      stratum = c("Overall", "European", "African", "Admixed American"),
      stringsAsFactors = FALSE)
  }))))
  expected_pc_calls$model_family <- rep(c(rep("carrier_only", 4L), rep("joint", 3L)), each = 4L)
  row.names(expected_pc_calls) <- NULL
  assert_identical(pc_calls, expected_pc_calls,
                   "orchestrator requests exact 28-call PC grid in fixed order")
  .test_state$pc_calls <- pc_calls
  assert_true(all(pc_filters),
              "orchestrator filters exact ancestry code before every stratum fit")
  assert_identical(names(outputs), c("entry", "relatedness", "scn5a", "dcm_definition",
    "cardiometabolic", "pc_adjustment", "code_threshold"),
    "required sensitivity outputs have exact atomic order")
  assert_true(!any(vapply(outputs, function(x) any(grepl(
    "id|count|risk|entry|stop|time|fit", names(x), ignore.case = TRUE
  )), logical(1))), "all required outputs omit IDs counts times and model objects")
  pc_output <- outputs$pc_adjustment
  assert_identical(sanitize_result(pc_output, "pc_sensitivity"), pc_output,
                   "full 28-combination PC output passes sanitizer")
  assert_true(!"genetic_ancestry" %in% names(pc_output),
              "PC output returns public strata without ancestry codes")

  stratum_codes <- c(Overall = NA_character_, European = "eur", African = "afr",
                     `Admixed American` = "amr")
  combinations <- list(
    carrier_only = c(ACHF = "outcome_achf", NIHF = "outcome_nihf",
                     NICM = "outcome_nicm", Arrhythmia = "outcome_arrhythmia"),
    joint = c(ACHF = "outcome_achf", NIHF = "outcome_nihf", NICM = "outcome_nicm")
  )
  age_fields <- c(ACHF = "age_achf", NIHF = "age_nihf_or_hf",
                  NICM = "age_nicm", Arrhythmia = "age_arrhythmia")
  pc_names <- paste0("PC", 1:16)
  for (family in names(combinations)) {
    for (outcome in names(combinations[[family]])) {
      for (stratum in names(stratum_codes)) {
        direct_data <- orchestration_data
        code <- stratum_codes[[stratum]]
        if (!is.na(code)) direct_data <- direct_data[direct_data$genetic_ancestry == code, ]
        pgs <- if (family == "joint") "pgs_hf_z" else NULL
        frame <- .direct_pc_frame(direct_data, combinations[[family]][[outcome]],
                                  age_fields[[outcome]], pgs)
        sds <- vapply(pc_names, function(pc) stats::sd(frame[[pc]], na.rm = TRUE), numeric(1))
        pcs <- pc_names[is.finite(sds) & sds > 1e-8]
        complete <- frame[complete.cases(frame[pcs]), , drop = FALSE]
        without <- .direct_sensitivity_fit(
          direct_data, combinations[[family]][[outcome]], age_fields[[outcome]], pgs
        )
        with <- survival::coxph(
          stats::as.formula(paste("survival::Surv(entry, stop, event) ~",
            paste(c("exposure", if (family == "joint") "pgs_z", "sex_at_birth", pcs),
                  collapse = " + "))),
          data = transform(complete, event = status == 1L), ties = "efron",
          singular.ok = TRUE, na.action = na.fail, model = FALSE, x = FALSE, y = FALSE,
          control = survival::coxph.control(timefix = TRUE)
        )
        target_terms <- c(carrier_any_cm = "exposure")
        if (family == "joint") target_terms <- c(target_terms, pgs_hf_z = "pgs_z")
        for (term in names(target_terms)) {
          .assert_coefficient(pc_output[
            pc_output$outcome == outcome & pc_output$model_family == family &
              pc_output$stratum == stratum & pc_output$arm == "without_pcs" &
              pc_output$term == term, ], without, target_terms[[term]],
            paste("PC grid direct no-PC", family, outcome, stratum, term))
          .assert_coefficient(pc_output[
            pc_output$outcome == outcome & pc_output$model_family == family &
              pc_output$stratum == stratum & pc_output$arm == "with_pcs" &
              pc_output$term == term, ], with, target_terms[[term]],
            paste("PC grid direct with-PC", family, outcome, stratum, term))
        }
        reported <- unique(pc_output$pc_terms[
          pc_output$outcome == outcome & pc_output$model_family == family &
            pc_output$stratum == stratum & pc_output$arm == "with_pcs"])
        assert_identical(reported, paste(pcs, collapse = ","),
                         paste("PC grid reports selected terms", family, outcome, stratum))
      }
    }
  }
  assert_true(grepl("(^|,)PC4(,|$)", unique(pc_output$pc_terms[
    pc_output$model_family == "carrier_only" & pc_output$outcome == "ACHF" &
      pc_output$stratum == "Overall" & pc_output$arm == "with_pcs"])) &&
    !grepl("(^|,)PC4(,|$)", unique(pc_output$pc_terms[
      pc_output$model_family == "carrier_only" & pc_output$outcome == "ACHF" &
        pc_output$stratum == "African" & pc_output$arm == "with_pcs"])),
    "PC4 is removed only in its constant ancestry stratum")
  assert_true(grepl("(^|,)PC6(,|$)", unique(pc_output$pc_terms[
    pc_output$model_family == "carrier_only" & pc_output$outcome == "ACHF" &
      pc_output$stratum == "European" & pc_output$arm == "with_pcs"])) &&
    !grepl("(^|,)PC6(,|$)", unique(pc_output$pc_terms[
      pc_output$model_family == "joint" & pc_output$outcome == "ACHF" &
        pc_output$stratum == "European" & pc_output$arm == "with_pcs"])),
    "joint score missingness precedes within-frame PC6 selection")

  bad <- orchestration_data
  bad$relatedness_flag[1] <- 2L
  failure <- capture_error(run_required_sensitivities(bad, make_valid_metadata(), model_spec))
  assert_true(is.character(failure) && grepl("^SENSITIVITY_FAILED: validation", failure) &&
                !grepl("S001|relatedness_flag.*2", failure),
              "orchestrator fails atomically with stable validation label")
  missing_ancestry <- orchestration_data
  missing_ancestry$genetic_ancestry <- NULL
  missing_ancestry_error <- capture_error(run_required_sensitivities(
    missing_ancestry, make_valid_metadata(), pc_spec
  ))
  assert_true(identical(missing_ancestry_error, "SENSITIVITY_FAILED: validation"),
              "orchestrator rejects missing ancestry with stable error")
  invalid_ancestry <- orchestration_data
  invalid_ancestry$genetic_ancestry[1] <- "CANARY_ANCESTRY_VALUE"
  invalid_ancestry_error <- capture_error(run_required_sensitivities(
    invalid_ancestry, make_valid_metadata(), pc_spec
  ))
  assert_true(identical(invalid_ancestry_error, "SENSITIVITY_FAILED: validation") &&
                !grepl("CANARY", invalid_ancestry_error),
              "orchestrator rejects invalid ancestry without echo")
  missing_arrhythmia <- orchestration_data
  missing_arrhythmia$outcome_arrhythmia <- NULL
  missing_arrhythmia_error <- capture_error(run_required_sensitivities(
    missing_arrhythmia, make_valid_metadata(), pc_spec
  ))
  assert_true(identical(missing_arrhythmia_error, "SENSITIVITY_FAILED: validation"),
              "orchestrator rejects missing arrhythmia outcome with stable error")
  missing_arrhythmia_age <- orchestration_data
  missing_arrhythmia_age$age_arrhythmia <- NULL
  missing_arrhythmia_age_error <- capture_error(run_required_sensitivities(
    missing_arrhythmia_age, make_valid_metadata(), pc_spec
  ))
  assert_true(identical(missing_arrhythmia_age_error, "SENSITIVITY_FAILED: validation"),
              "orchestrator rejects missing arrhythmia age with stable error")
  canary <- d
  canary$relatedness_flag <- "CANARY_FLAG_VALUE"
  canary_failure <- .capture_model_failure(function() run_relatedness_sensitivity(
    canary, "outcome", "diagnosis_age", "ACHF"
  ))
  assert_true(identical(canary_failure$message, "MODEL_FIT") &&
                !length(canary_failure$stdout) && !length(canary_failure$stderr),
              "sensitivity condition and channels suppress synthetic canary")
}
