.cox_fixture <- function() {
  i <- 1:120
  entry <- 35 + (i %% 7)
  stop <- entry + 1 + (i %% 13) / 2
  status <- as.integer(((i * 7) %% 11) < 4)
  event_rows <- which(status == 1L)
  stop[event_rows[2]] <- stop[event_rows[1]]
  data.frame(
    subject_id = sprintf("S%03d", i),
    outcome = status,
    diagnosis_age = stop,
    first_ehr_age = as.double(entry),
    followup_age = as.double(stop + 10),
    death_age = NA_real_,
    eligible_primary = 1L,
    carrier_any_cm = as.integer(i %% 5 == 0),
    sex_at_birth = factor(ifelse(i %% 2 == 0, "reference", "comparison"),
                          levels = c("reference", "comparison"), ordered = TRUE),
    pgs_hf_z = qnorm((i - 0.5) / 120),
    stringsAsFactors = FALSE
  )
}

.direct_frame <- function(data, pgs = FALSE, exposure = "carrier_any_cm",
                          any_carrier = NULL) {
  d <- data
  if (!is.null(any_carrier)) {
    d <- d[d[[exposure]] == 1 | d[[any_carrier]] == 0, , drop = FALSE]
  }
  if (pgs) d <- d[!is.na(d$pgs_hf_z), , drop = FALSE]
  d <- make_survival_frame(d, "outcome", "diagnosis_age")
  d <- d[!is.na(d$sex_at_birth) & d$stop - d$entry > 1e-6, , drop = FALSE]
  d <- d[d$eligible_primary == 1L, , drop = FALSE]
  d
}

.direct_carrier <- function(data, ties = "efron", timefix = TRUE,
                            exposure = "carrier_any_cm", any_carrier = NULL) {
  d <- .direct_frame(data, exposure = exposure, any_carrier = any_carrier)
  d$exposure <- d[[exposure]]
  survival::coxph(
    survival::Surv(entry, stop, status == 1) ~ exposure + sex_at_birth,
    data = d, ties = ties, singular.ok = TRUE, na.action = na.fail,
    model = FALSE, x = FALSE, y = FALSE,
    control = survival::coxph.control(timefix = timefix)
  )
}

.direct_joint <- function(data, timefix = TRUE) {
  d <- .direct_frame(data, pgs = TRUE)
  d$exposure <- d$carrier_any_cm
  d$pgs_z <- d$pgs_hf_z
  survival::coxph(
    survival::Surv(entry, stop, status == 1) ~ exposure + pgs_z + sex_at_birth,
    data = d, ties = "efron", singular.ok = TRUE, na.action = na.fail,
    model = FALSE, x = FALSE, y = FALSE,
    control = survival::coxph.control(timefix = timefix)
  )
}

.assert_coefficient <- function(row, fit, term, label) {
  table <- summary(fit)$coefficients
  beta <- unname(table[term, "coef"])
  se <- unname(table[term, "se(coef)"])
  expected <- c(beta, se, exp(beta), exp(beta - 1.96 * se),
                exp(beta + 1.96 * se), unname(table[term, "Pr(>|z|)"]))
  actual <- unname(unlist(row[c("log_hr", "std_error", "hazard_ratio", "conf_low",
                                "conf_high", "p_value")], use.names = FALSE))
  tolerance <- 1e-8 + 1e-7 * abs(expected)
  assert_true(all(abs(actual - expected) <= tolerance), label)
}

.capture_model_failure <- function(thunk) {
  message <- NULL
  stdout <- capture.output({
    stderr <- capture.output({
      message <- tryCatch({
        thunk()
        NULL
      }, error = function(e) conditionMessage(e))
    }, type = "message")
  }, type = "output")
  list(message = message, stdout = stdout, stderr = stderr)
}

test_cox_models <- function() {
  data <- .cox_fixture()
  carrier <- fit_carrier_cox(data, "outcome", "diagnosis_age",
                             outcome_label = "ACHF")
  direct_carrier <- .direct_carrier(data)
  assert_identical(names(carrier), c("outcome", "stratum", "model", "term", "log_hr",
    "std_error", "hazard_ratio", "conf_low", "conf_high", "p_value"),
    "carrier output exact column order")
  assert_identical(nrow(carrier), 1L, "carrier output has one row")
  assert_identical(unname(unlist(carrier[1, 1:4], use.names = FALSE)),
                   c("ACHF", "Overall", "carrier_cox", "carrier_any_cm"),
                   "carrier output labels")
  .assert_coefficient(carrier, direct_carrier, "exposure",
                      "carrier statistics equal direct Efron fit")
  assert_identical(sanitize_result(carrier, "coefficient"), carrier,
                   "carrier output passes aggregate sanitizer")
  assert_true(!any(grepl("fit|count|entry|stop|sex", names(carrier))),
              "carrier output has no fit count time or nuisance leakage")

  joint <- fit_joint_cox(data, "outcome", "diagnosis_age", "pgs_hf_z",
                         outcome_label = "ACHF")
  direct_joint <- .direct_joint(data)
  assert_identical(joint$term, c("carrier_any_cm", "pgs_hf_z"),
                   "joint output term order")
  assert_identical(joint$model, rep("joint_continuous_pgs_cox", 2),
                   "joint output model label")
  .assert_coefficient(joint[1, , drop = FALSE], direct_joint, "exposure",
                      "joint carrier statistics equal direct fit")
  .assert_coefficient(joint[2, , drop = FALSE], direct_joint, "pgs_z",
                      "joint PGS statistics equal direct fit")
  assert_identical(sanitize_result(joint, "coefficient"), joint,
                   "joint output passes aggregate sanitizer")
  assert_true(!any(grepl("fit|count|entry|stop|sex", names(joint))),
              "joint output has no fit count time or nuisance leakage")

  breslow <- .direct_carrier(data, ties = "breslow")
  assert_true(any(abs(coef(direct_carrier) - coef(breslow)) > 1e-10),
              "tied fixture distinguishes Efron from Breslow")

  near <- data
  event_rows <- which(near$outcome == 1L)
  near$diagnosis_age[event_rows[1:2]] <- c(50, 50 + 1e-10)
  near$followup_age[event_rows[1:2]] <- near$diagnosis_age[event_rows[1:2]] + 10
  wrapped_near <- fit_joint_cox(near, "outcome", "diagnosis_age", "pgs_hf_z",
                                outcome_label = "ACHF")
  direct_true <- .direct_joint(near, timefix = TRUE)
  direct_false <- .direct_joint(near, timefix = FALSE)
  .assert_coefficient(wrapped_near[1, , drop = FALSE], direct_true, "exposure",
                      "near-time wrapper equals timefix true")
  assert_true(any(abs(coef(direct_true) - coef(direct_false)) > 1e-10),
              "near-time fixture distinguishes timefix true from false")

  subtype <- data
  subtype$carrier_dcm <- subtype$carrier_any_cm
  off_subtype <- seq(3, 117, by = 9)
  subtype$carrier_any_cm[off_subtype] <- 1L
  subtype$carrier_dcm[off_subtype] <- 0L
  subtype_fit <- fit_carrier_cox(subtype, "outcome", "diagnosis_age",
    exposure_col = "carrier_dcm", any_carrier_col = "carrier_any_cm",
    outcome_label = "DCM")
  direct_subtype <- .direct_carrier(subtype, exposure = "carrier_dcm",
                                    any_carrier = "carrier_any_cm")
  .assert_coefficient(subtype_fit, direct_subtype, "exposure",
                      "off-subtype carriers are excluded")
  recoded <- subtype
  recoded$carrier_any_cm <- recoded$carrier_dcm
  assert_true(unname(abs(subtype_fit$log_hr - coef(.direct_carrier(
    recoded, exposure = "carrier_dcm", any_carrier = "carrier_any_cm"))["exposure"]) > 1e-8),
    "off-subtype carriers are not recoded as controls")

  tiny <- data[1, , drop = FALSE]
  tiny$outcome <- 1L
  tiny$diagnosis_age <- tiny$first_ehr_age + 5e-7
  tiny$followup_age <- tiny$first_ehr_age + 5
  with_tiny <- rbind(data, tiny)
  assert_identical(nrow(.direct_frame(with_tiny)), nrow(.direct_frame(data)),
                   "Cox preprocessing drops 5e-7 interval")
  assert_identical(nrow(make_survival_frame(with_tiny, "outcome", "diagnosis_age")),
                   nrow(make_survival_frame(data, "outcome", "diagnosis_age")) + 1L,
                   "KM input constructor retains 5e-7 interval")

  ineligible <- data
  ineligible$eligible_primary[1:15] <- 0L
  eligible_fit <- fit_carrier_cox(ineligible, "outcome", "diagnosis_age",
                                  outcome_label = "ACHF")
  .assert_coefficient(eligible_fit, .direct_carrier(ineligible), "exposure",
                      "primary Cox filters eligibility before fitting")

  eligibility_calls <- list(
    carrier = function(d) fit_carrier_cox(
      d, "outcome", "diagnosis_age", outcome_label = "ACHF"
    ),
    joint = function(d) fit_joint_cox(
      d, "outcome", "diagnosis_age", "pgs_hf_z", outcome_label = "ACHF"
    ),
    ph = function(d) run_ph_diagnostics(
      d, "outcome", "diagnosis_age", "pgs_hf_z", "ACHF"
    )
  )
  for (missing_pattern in c("all", "partial")) {
    missing_eligibility <- data
    missing_eligibility$subject_id[1] <- "CANARY_ELIGIBILITY_PARTICIPANT"
    if (missing_pattern == "all") {
      missing_eligibility$eligible_primary <- NA_integer_
    } else {
      missing_eligibility$eligible_primary[c(1, 7, 19)] <- NA_integer_
    }
    for (entry_point in names(eligibility_calls)) {
      failure <- .capture_model_failure(function() {
        eligibility_calls[[entry_point]](missing_eligibility)
      })
      assert_true(identical(failure$message,
                            paste0("MODEL_FIT: ", if (entry_point == "carrier") {
                              "carrier_cox"
                            } else {
                              "joint_continuous_pgs_cox"
                            }, "/ACHF/Overall")),
                  paste(entry_point, missing_pattern,
                        "missing eligibility has stable failure"))
      assert_true(length(failure$stdout) == 0L && length(failure$stderr) == 0L &&
                    !grepl("missing value where TRUE/FALSE needed|CANARY_ELIGIBILITY_PARTICIPANT",
                           failure$message),
                  paste(entry_point, missing_pattern,
                        "missing eligibility has no output or canary"))
    }
  }

  reversed <- data
  reversed$sex_at_birth <- factor(reversed$sex_at_birth,
    levels = rev(levels(reversed$sex_at_birth)), ordered = TRUE)
  reverse_joint <- fit_joint_cox(reversed, "outcome", "diagnosis_age", "pgs_hf_z",
                                 outcome_label = "ACHF")
  assert_true(all(abs(reverse_joint$log_hr - joint$log_hr) <= 1e-8),
              "reversed supplied sex levels preserve target coefficients")

  nuisance_alias <- data
  nuisance_alias$sex_at_birth <- factor(ifelse(nuisance_alias$carrier_any_cm == 1L,
    "comparison", "reference"), levels = c("reference", "comparison"), ordered = TRUE)
  nuisance_result <- fit_carrier_cox(nuisance_alias, "outcome", "diagnosis_age",
                                     outcome_label = "ACHF")
  assert_identical(nuisance_result$term, "carrier_any_cm",
                   "aliased nuisance factor does not omit target term")
  assert_true(is.finite(nuisance_result$log_hr), "aliased nuisance target statistic is finite")

  no_event <- data
  no_event$outcome <- 0L
  assert_error_code(fit_carrier_cox(no_event, "outcome", "diagnosis_age",
    outcome_label = "ACHF"), "MODEL_NO_EVENT", "no-event frame fails stably")
  empty <- data
  empty$eligible_primary <- 0L
  assert_error_code(fit_carrier_cox(empty, "outcome", "diagnosis_age",
    outcome_label = "ACHF"), "MODEL_EMPTY_FRAME", "empty frame fails stably")
  one_exposure <- data
  one_exposure$carrier_any_cm <- 0L
  assert_error_code(fit_carrier_cox(one_exposure, "outcome", "diagnosis_age",
    outcome_label = "ACHF"), "MODEL_NO_EXPOSURE_CONTRAST",
    "missing exposure contrast fails stably")
  one_sex <- data
  one_sex$sex_at_birth <- factor("reference", levels = c("reference", "comparison"),
                                 ordered = TRUE)
  assert_error_code(fit_carrier_cox(one_sex, "outcome", "diagnosis_age",
    outcome_label = "ACHF"), "MODEL_FACTOR_LEVELS", "missing sex level fails stably")
  aliased_pgs <- data
  aliased_pgs$pgs_hf_z <- aliased_pgs$carrier_any_cm
  assert_error_code(fit_joint_cox(aliased_pgs, "outcome", "diagnosis_age", "pgs_hf_z",
    outcome_label = "ACHF"), "MODEL_ALIASED_TERM", "aliased PGS target fails stably")
  nonfinite <- data
  nonfinite$pgs_hf_z[1] <- Inf
  assert_error_code(fit_joint_cox(nonfinite, "outcome", "diagnosis_age", "pgs_hf_z",
    outcome_label = "ACHF"), "MODEL_NONFINITE", "nonfinite PGS fails stably")
  assert_error_code(fit_carrier_cox(data, "outcome", "diagnosis_age",
    exposure_col = "missing_exposure", outcome_label = "ACHF"), "MODEL_FIT",
    "missing exposure field fails stably")
  assert_error_code(fit_joint_cox(data, "outcome", "diagnosis_age", "missing_pgs",
    outcome_label = "ACHF"), "MODEL_FIT", "missing PGS field fails stably")

  separation <- data
  separation$outcome <- separation$carrier_any_cm
  separation$diagnosis_age <- ifelse(separation$outcome == 1L,
                                     separation$first_ehr_age + 2, NA_real_)
  warning_seen <- FALSE
  separation_message <- tryCatch(
    withCallingHandlers(
      fit_carrier_cox(separation, "outcome", "diagnosis_age", outcome_label = "ACHF"),
      warning = function(w) {
        warning_seen <<- TRUE
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) conditionMessage(e)
  )
  assert_identical(warning_seen, FALSE, "upstream Cox warning is not propagated")
  assert_true(is.character(separation_message) &&
                grepl("^MODEL_(FIT|NONFINITE):", separation_message) &&
                !grepl("coefficient|infinite|warning|S001", separation_message, ignore.case = TRUE),
              "upstream Cox warning becomes privacy-safe model failure")

  unsafe_label_message <- capture_error(fit_carrier_cox(
    data, "outcome", "diagnosis_age", outcome_label = "CANARY_PARTICIPANT",
    stratum_label = "S001"
  ))
  assert_true(is.character(unsafe_label_message) &&
                grepl("^MODEL_FIT:", unsafe_label_message) &&
                !grepl("CANARY_PARTICIPANT|S001", unsafe_label_message),
              "invalid public labels are not echoed by model errors")
  private_exposure <- data
  private_exposure$CANARY_PARTICIPANT <- private_exposure$carrier_any_cm
  private_term_message <- capture_error(fit_carrier_cox(
    private_exposure, "outcome", "diagnosis_age", exposure_col = "CANARY_PARTICIPANT",
    outcome_label = "ACHF"
  ))
  assert_true(is.character(private_term_message) &&
                grepl("^MODEL_FIT:", private_term_message) &&
                !grepl("CANARY_PARTICIPANT", private_term_message),
              "invalid public term label is not returned or echoed")

  ph <- run_ph_diagnostics(data, "outcome", "diagnosis_age", "pgs_hf_z", "ACHF")
  direct_ph_data <- .direct_frame(data, pgs = TRUE)
  direct_ph_data$exposure <- direct_ph_data$carrier_any_cm
  direct_ph_data$pgs_z <- direct_ph_data$pgs_hf_z
  direct_ph_fit <- survival::coxph(
    survival::Surv(entry, stop, status == 1) ~ exposure + pgs_z + sex_at_birth,
    data = direct_ph_data, ties = "efron", singular.ok = TRUE, na.action = na.fail,
    model = FALSE, x = TRUE, y = TRUE,
    control = survival::coxph.control(timefix = TRUE)
  )
  direct_ph <- survival::cox.zph(direct_ph_fit)$table
  direct_terms <- rownames(direct_ph)
  direct_terms[direct_terms == "exposure"] <- "carrier_any_cm"
  direct_terms[direct_terms == "pgs_z"] <- "pgs_hf_z"
  assert_identical(ph$term, direct_terms, "PH public term order includes GLOBAL")
  assert_true(all(abs(ph$chisq - direct_ph[, "chisq"]) <= 1e-8),
              "PH chi-square equals direct cox.zph")
  assert_true(all(abs(ph$df - direct_ph[, "df"]) <= 1e-8),
              "PH df equals direct cox.zph")
  assert_true(all(abs(ph$p_value - direct_ph[, "p"]) <= 1e-8),
              "PH P values equal direct cox.zph")
  assert_identical(names(ph), c("outcome", "model", "term", "chisq", "df", "p_value"),
                   "PH output exact schema without residual or time data")
  assert_identical(sanitize_result(ph, "ph_diagnostics"), ph,
                   "PH output uses sanitizer-approved public labels")

  canary <- data
  canary$subject_id[1] <- "CANARY_PARTICIPANT"
  canary_message <- capture_error(fit_joint_cox(canary, "outcome", "diagnosis_age",
    "missing_pgs", outcome_label = "ACHF"))
  assert_true(!grepl("CANARY_PARTICIPANT|S001|missing_pgs|Surv|warning", canary_message),
              "model conditions suppress participant formula and warning canaries")
  visible <- capture.output(try(fit_joint_cox(canary, "outcome", "diagnosis_age",
    "missing_pgs", outcome_label = "ACHF"), silent = TRUE))
  assert_identical(visible, character(), "model errors do not print canaries")
}
