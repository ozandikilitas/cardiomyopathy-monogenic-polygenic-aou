suppressPackageStartupMessages(library(rms))

.direct_continuous_interaction <- function(data) {
  d <- data[!is.na(data$pgs_hf_z), , drop = FALSE]
  d <- make_survival_frame(d, "outcome", "diagnosis_age")
  d <- d[!is.na(d$sex_at_birth) & d$stop - d$entry > 1e-6 &
           !is.na(d$eligible_primary) & d$eligible_primary == 1L, , drop = FALSE]
  d$exposure <- as.double(d$carrier_any_cm)
  d$pgs_z <- as.double(d$pgs_hf_z)
  settings <- list(data = d, ties = "efron", singular.ok = TRUE, na.action = na.fail,
                   model = FALSE, x = TRUE, y = TRUE,
                   control = survival::coxph.control(timefix = TRUE))
  additive <- do.call(survival::coxph, c(list(
    formula = survival::Surv(entry, stop, status == 1) ~ exposure + pgs_z + sex_at_birth),
    settings))
  interaction <- do.call(survival::coxph, c(list(
    formula = survival::Surv(entry, stop, status == 1) ~ exposure * pgs_z + sex_at_birth),
    settings))
  list(data = d, additive = additive, interaction = interaction)
}

.direct_spline_interaction <- function(data) {
  d <- .direct_percentile_frame(data)
  initial <- Hmisc::rcspline.eval(d$pgs_hf_percentile, nk = 3, inclx = TRUE)
  knots <- attr(initial, "knots")
  d$pgs_rcs_1 <- initial[, 1]
  d$pgs_rcs_2 <- initial[, 2]
  settings <- list(data = d, ties = "efron", singular.ok = TRUE, na.action = na.fail,
                   model = FALSE, x = TRUE, y = TRUE,
                   control = survival::coxph.control(timefix = TRUE))
  additive <- do.call(survival::coxph, c(list(
    formula = survival::Surv(entry, stop, status == 1) ~
      exposure + pgs_rcs_1 + pgs_rcs_2 + sex_at_birth), settings))
  interaction <- do.call(survival::coxph, c(list(
    formula = survival::Surv(entry, stop, status == 1) ~
      exposure * (pgs_rcs_1 + pgs_rcs_2) + sex_at_birth), settings))
  list(data = d, knots = knots, additive = additive, interaction = interaction)
}

test_interaction_models <- function() {
  genes <- c("actc1", "bag3", "des", "dsc2", "dsg2", "dsp", "flnc", "lmna",
             "mybpc3", "myh7", "myl2", "myl3", "pkp2", "prkag2", "rbm20",
             "scn5a", "tmem43", "tnnc1", "tnni3", "tnnt2", "tpm1", "ttn")
  gene_data <- as.data.frame(setNames(replicate(length(genes), integer(6), simplify = FALSE),
                                      paste0("carrier_", genes)))
  gene_data$carrier_ttn[1] <- 1L
  gene_data$carrier_myh7[2] <- 1L
  gene_data$carrier_dsp[3] <- 1L
  gene_data$carrier_lmna[4] <- 1L
  gene_data$carrier_ttn[5] <- 1L
  gene_data$carrier_dsp[5] <- 1L
  flags <- make_gene_class_flags(gene_data)
  assert_identical(names(flags), c(names(gene_data), "class_ttn", "class_sarcomeric",
                                    "class_desmosomal", "class_other_dcm"),
                   "gene classes append exactly four public fields")
  assert_identical(flags$class_ttn, c(1L, 0L, 0L, 0L, 1L, 0L),
                   "TTN class uses exact TTN map")
  assert_identical(flags$class_sarcomeric, c(0L, 1L, 0L, 0L, 0L, 0L),
                   "sarcomeric class uses exact nine-gene map")
  assert_identical(flags$class_desmosomal, c(0L, 0L, 1L, 0L, 1L, 0L),
                   "desmosomal class uses exact four-gene map")
  assert_identical(flags$class_other_dcm, c(0L, 0L, 0L, 1L, 0L, 0L),
                   "other DCM class uses exact seven-gene map")
  assert_true(flags$class_ttn[5] == 1L && flags$class_desmosomal[5] == 1L,
              "cross-class carrier remains positive in both classes")
  missing_gene <- gene_data[, setdiff(names(gene_data), "carrier_tnnc1"), drop = FALSE]
  assert_error_code(make_gene_class_flags(missing_gene), "GENE_CLASS_INPUT",
                    "missing mapped gene fails instead of shrinking class")
  missing_unmapped_gene <- gene_data[, setdiff(names(gene_data), "carrier_rbm20"), drop = FALSE]
  assert_error_code(make_gene_class_flags(missing_unmapped_gene), "GENE_CLASS_INPUT",
                    "missing required RBM20 field fails stably")

  data <- .task8_fixture()
  continuous <- fit_continuous_interaction(data, "outcome", "diagnosis_age", "pgs_hf_z",
                                            outcome_label = "ACHF")
  direct_continuous <- .direct_continuous_interaction(data)
  expected_lr <- 2 * (as.numeric(logLik(direct_continuous$interaction)) -
                      as.numeric(logLik(direct_continuous$additive)))
  expected_p <- pchisq(expected_lr, 1, lower.tail = FALSE)
  wald_p <- summary(direct_continuous$interaction)$coefficients[
    "exposure:pgs_z", "Pr(>|z|)"]
  assert_identical(names(continuous), c("outcome", "stratum", "exposure", "model",
                                        "interaction_scale", "df", "lr_chisq", "lrt_p"),
                   "continuous interaction output has exact schema")
  assert_identical(continuous$exposure, "carrier_any_cm",
                   "continuous default exposure is identified")
  assert_true(abs(continuous$lr_chisq - expected_lr) < 1e-10 &&
                abs(continuous$lrt_p - expected_p) < 1e-12 && continuous$df == 1,
              "continuous interaction LRT equals direct log-likelihood calculation")
  assert_true(abs(continuous$lrt_p - wald_p) > 1e-8,
              "continuous LRT is materially distinct from coefficient Wald P")
  assert_true(identical(direct_continuous$additive$y, direct_continuous$interaction$y) &&
                setequal(setdiff(colnames(direct_continuous$interaction$x),
                                 colnames(direct_continuous$additive$x)),
                         "exposure:pgs_z") &&
                attr(logLik(direct_continuous$interaction), "df") -
                  attr(logLik(direct_continuous$additive), "df") == 1,
              "continuous direct models use identical rows and verified nested terms")
  assert_identical(sanitize_result(continuous, "continuous_interaction"), continuous,
                   "continuous interaction output passes sanitizer")

  spline <- fit_spline_interaction(data, "outcome", "diagnosis_age", "pgs_hf_percentile",
                                   outcome_label = "ACHF")
  direct_spline <- .direct_spline_interaction(data)
  expected_spline_lr <- 2 * (as.numeric(logLik(direct_spline$interaction)) -
                             as.numeric(logLik(direct_spline$additive)))
  expected_spline_p <- pchisq(expected_spline_lr, 2, lower.tail = FALSE)
  assert_identical(names(spline), c("outcome", "stratum", "exposure", "model",
    "interaction_scale", "df", "lr_chisq", "lrt_p", "knot_1", "knot_2", "knot_3",
    "departure_log_hr", "departure_se", "departure_ratio", "departure_low",
    "departure_high", "departure_direction"), "spline interaction output has exact schema")
  assert_identical(spline$exposure, "carrier_any_cm",
                   "spline default exposure is identified")
  assert_true(abs(spline$lr_chisq - expected_spline_lr) < 1e-10 &&
                abs(spline$lrt_p - expected_spline_p) < 1e-12 && spline$df == 2,
              "spline interaction LRT equals direct two-df calculation")
  spline_knots <- as.double(unlist(spline[1, c("knot_1", "knot_2", "knot_3")],
                                   use.names = FALSE))
  assert_true(max(abs(spline_knots - direct_spline$knots)) < 1e-12,
              "spline interaction uses one retained-frame stored basis")
  spline_extra <- setdiff(colnames(direct_spline$interaction$x),
                          colnames(direct_spline$additive$x))
  assert_true(identical(direct_spline$additive$y, direct_spline$interaction$y) &&
                setequal(spline_extra, c("exposure:pgs_rcs_1", "exposure:pgs_rcs_2")) &&
                attr(logLik(direct_spline$interaction), "df") -
                  attr(logLik(direct_spline$additive), "df") == 2,
              "spline direct models use identical rows and verified nested terms")

  at <- Hmisc::rcspline.eval(c(50, 95), knots = direct_spline$knots, inclx = TRUE)
  beta <- coef(direct_spline$interaction)
  covariance <- vcov(direct_spline$interaction)
  vector_at <- function(carrier, row) {
    vector <- setNames(rep(0, length(beta)), names(beta))
    vector["exposure"] <- carrier
    vector[c("pgs_rcs_1", "pgs_rcs_2")] <- at[row, ] - at[1, ]
    vector[c("exposure:pgs_rcs_1", "exposure:pgs_rcs_2")] <- carrier * at[row, ]
    vector
  }
  departure_vector <- vector_at(1, 2) - vector_at(1, 1) - vector_at(0, 2)
  nuisance_term <- setdiff(names(beta), c("exposure", "pgs_rcs_1", "pgs_rcs_2",
                                          "exposure:pgs_rcs_1", "exposure:pgs_rcs_2"))
  assert_true(all(departure_vector[c("exposure", "pgs_rcs_1", "pgs_rcs_2",
                                      nuisance_term)] == 0) &&
                max(abs(departure_vector[c("exposure:pgs_rcs_1", "exposure:pgs_rcs_2")] -
                          (at[2, ] - at[1, ]))) < 1e-12,
              "departure vector leaves only interaction-basis increments")
  expected_departure <- sum(departure_vector * beta)
  expected_departure_se <- sqrt(as.numeric(t(departure_vector) %*% covariance %*%
                                              departure_vector))
  assert_true(max(abs(c(spline$departure_log_hr, spline$departure_se,
                        spline$departure_ratio, spline$departure_low, spline$departure_high) -
                      c(expected_departure, expected_departure_se, exp(expected_departure),
                        exp(expected_departure - 1.96 * expected_departure_se),
                        exp(expected_departure + 1.96 * expected_departure_se)))) < 1e-10,
              "departure estimate and interval equal direct covariance result")
  known_beta <- c(exposure = log(2), pgs_rcs_1 = 0.01, pgs_rcs_2 = -0.02,
                  sex_at_birth.L = 0.03, exposure.pgs_rcs_1 = 0.04,
                  exposure.pgs_rcs_2 = -0.01)
  names(known_beta)[5:6] <- c("exposure:pgs_rcs_1", "exposure:pgs_rcs_2")
  known_covariance <- diag(c(.01, .02, .03, .04, .05, .06))
  dimnames(known_covariance) <- list(names(known_beta), names(known_beta))
  known_vector <- c(exposure = 0, pgs_rcs_1 = 0, pgs_rcs_2 = 0,
                    sex_at_birth.L = 0, exposure.pgs_rcs_1 = 45,
                    exposure.pgs_rcs_2 = 12)
  names(known_vector)[5:6] <- c("exposure:pgs_rcs_1", "exposure:pgs_rcs_2")
  known <- linear_contrast_ci(known_beta, known_covariance, known_vector,
                              "departure_95_vs_50")
  known_estimate <- 45 * .04 + 12 * -.01
  known_se <- sqrt(45^2 * .05 + 12^2 * .06)
  assert_true(max(abs(c(known$log_hr, known$std_error, known$hazard_ratio,
                        known$conf_low, known$conf_high) -
                      c(known_estimate, known_se, exp(known_estimate),
                        exp(known_estimate - 1.96 * known_se),
                        exp(known_estimate + 1.96 * known_se)))) < 1e-12,
              "known diagonal interaction covariance gives direct departure result")
  assert_identical(spline$departure_direction,
    if (expected_departure > 0) "super-additive" else "sub-additive",
    "departure direction follows separately labeled log contrast")
  assert_identical(sanitize_result(spline, "spline_interaction"), spline,
                   "spline interaction output passes sanitizer")

  no_departure <- fit_spline_interaction(data, "outcome", "diagnosis_age",
    "pgs_hf_percentile", outcome_label = "ACHF", include_departure = FALSE)
  assert_true(identical(no_departure$lrt_p, spline$lrt_p) &&
                identical(no_departure$lr_chisq, spline$lr_chisq) &&
                all(is.na(no_departure[, grep("^departure_", names(no_departure))])),
              "optional departure fields do not alter omnibus LRT")
  assert_identical(sanitize_result(no_departure, "spline_interaction"), no_departure,
                   "spline output without departure passes sanitizer")

  assert_identical(.clean_lr_chisq(10, 10 - 2e-11), 0,
                   "tiny negative likelihood ratio is clamped at declared tolerance")
  assert_error_code(.clean_lr_chisq(10, 9.999), "MODEL_FIT",
                    "materially negative likelihood ratio fails stably")

  subtype <- data
  subtype$carrier_dcm <- subtype$carrier_any_cm
  off_subtype <- seq(3, 117, by = 9)
  subtype$carrier_any_cm[off_subtype] <- 1L
  subtype$carrier_dcm[off_subtype] <- 0L
  subtype_result <- fit_continuous_interaction(subtype, "outcome", "diagnosis_age", "pgs_hf_z",
    exposure_col = "carrier_dcm", any_carrier_col = "carrier_any_cm", outcome_label = "DCM")
  kept <- subtype[subtype$carrier_dcm == 1 | subtype$carrier_any_cm == 0, , drop = FALSE]
  kept$carrier_any_cm <- kept$carrier_dcm
  direct_subtype <- .direct_continuous_interaction(kept)
  direct_subtype_lr <- 2 * (as.numeric(logLik(direct_subtype$interaction)) -
                            as.numeric(logLik(direct_subtype$additive)))
  assert_true(abs(subtype_result$lr_chisq - direct_subtype_lr) < 1e-10,
              "continuous subtype interaction excludes off-subtype carriers")

  exposure_fields <- c("carrier_any_cm", "carrier_dcm", "carrier_hcm", "class_ttn",
                       "class_sarcomeric", "class_desmosomal", "class_other_dcm")
  exposure_data <- data
  for (field in exposure_fields) exposure_data[[field]] <- exposure_data$carrier_any_cm
  continuous_exposures <- lapply(exposure_fields, function(field) {
    fit_continuous_interaction(exposure_data, "outcome", "diagnosis_age", "pgs_hf_z",
      exposure_col = field, outcome_label = "ACHF")
  })
  spline_exposures <- lapply(exposure_fields, function(field) {
    fit_spline_interaction(exposure_data, "outcome", "diagnosis_age", "pgs_hf_percentile",
      exposure_col = field, outcome_label = "ACHF")
  })
  assert_identical(vapply(continuous_exposures, function(value) value$exposure, character(1)),
                   exposure_fields, "continuous outputs identify all approved exposures")
  assert_identical(vapply(spline_exposures, function(value) value$exposure, character(1)),
                   exposure_fields, "spline outputs identify all approved exposures")
  continuous_numeric <- c("df", "lr_chisq", "lrt_p")
  spline_numeric <- c(continuous_numeric, "knot_1", "knot_2", "knot_3",
                      "departure_log_hr", "departure_se", "departure_ratio",
                      "departure_low", "departure_high")
  assert_true(all(vapply(continuous_exposures, function(value) {
    identical(value[continuous_numeric], continuous[continuous_numeric])
  }, logical(1))), "continuous exposure identity does not change numerical results")
  assert_true(all(vapply(spline_exposures, function(value) {
    identical(value[spline_numeric], spline[spline_numeric])
  }, logical(1))), "spline exposure identity does not change numerical results")

  private_exposure <- data
  private_exposure$CANARY_PRIVATE_EXPOSURE <- private_exposure$carrier_any_cm
  private_calls <- list(
    continuous = function() fit_continuous_interaction(
      private_exposure, "outcome", "diagnosis_age", "pgs_hf_z",
      exposure_col = "CANARY_PRIVATE_EXPOSURE", outcome_label = "ACHF"),
    spline = function() fit_spline_interaction(
      private_exposure, "outcome", "diagnosis_age", "pgs_hf_percentile",
      exposure_col = "CANARY_PRIVATE_EXPOSURE", outcome_label = "ACHF")
  )
  for (entry_point in names(private_calls)) {
    private_failure <- .capture_task8_failure(private_calls[[entry_point]])
    assert_true(identical(private_failure$message,
                          "MODEL_FIT: carrier_by_pgs_interaction/ACHF/Overall") &&
                  length(private_failure$stdout) == 0L &&
                  length(private_failure$stderr) == 0L &&
                  !grepl("CANARY_PRIVATE_EXPOSURE", private_failure$message, fixed = TRUE),
                paste(entry_point, "rejects private exposure without echo"))
  }

  approved <- data
  approved$pgs_dcm_percentile <- approved$pgs_hf_percentile
  approved$pgs_hcm_percentile <- approved$pgs_hf_percentile
  approved$carrier_dcm <- approved$carrier_any_cm
  approved$carrier_hcm <- approved$carrier_any_cm
  approved_specs <- list(
    list(field = "pgs_hf_percentile", exposure = "carrier_any_cm",
         any_carrier = NULL, outcome = "ACHF"),
    list(field = "pgs_dcm_percentile", exposure = "carrier_dcm",
         any_carrier = "carrier_any_cm", outcome = "DCM"),
    list(field = "pgs_hcm_percentile", exposure = "carrier_hcm",
         any_carrier = "carrier_any_cm", outcome = "HCM")
  )
  approved_results <- lapply(approved_specs, function(spec) {
    fit_spline_interaction(approved, "outcome", "diagnosis_age", spec$field,
      exposure_col = spec$exposure, any_carrier_col = spec$any_carrier,
      outcome_label = spec$outcome)
  })
  assert_true(all(vapply(approved_results, function(value) {
    is.data.frame(value) && nrow(value) == 1L && value$df == 2
  }, logical(1))), "spline interaction accepts all three approved percentile fields")

  private_percentile <- data
  private_percentile$CANARY_PRIVATE_PERCENTILE <- private_percentile$pgs_hf_percentile
  private_failure <- .capture_task8_failure(function() {
    fit_spline_interaction(private_percentile, "outcome", "diagnosis_age",
      "CANARY_PRIVATE_PERCENTILE", outcome_label = "ACHF")
  })
  assert_true(identical(private_failure$message,
                        "MODEL_FIT: carrier_by_pgs_interaction/ACHF/Overall") &&
                length(private_failure$stdout) == 0L && length(private_failure$stderr) == 0L &&
                !grepl("CANARY_PRIVATE_PERCENTILE", private_failure$message, fixed = TRUE),
              "spline interaction rejects private percentile field without echo")

  assert_true(!any(grepl("fit|count|entry|stop|time|CANARY", names(continuous),
                         ignore.case = TRUE)) &&
                !any(grepl("fit|count|entry|stop|time|CANARY", names(spline),
                           ignore.case = TRUE)),
              "interaction outputs have no model count time or canary leakage")
  canary <- data
  canary$subject_id[1] <- "CANARY_PARTICIPANT"
  failure <- .capture_task8_failure(function() {
    fit_continuous_interaction(canary, "outcome", "diagnosis_age", "missing_pgs",
                               outcome_label = "ACHF")
  })
  assert_true(is.character(failure$message) && grepl("^MODEL_FIT:", failure$message) &&
                length(failure$stdout) == 0L && length(failure$stderr) == 0L &&
                !grepl("CANARY_PARTICIPANT|missing_pgs|Surv|warning", failure$message),
              "interaction failures suppress field formula warning and participant canaries")
}
