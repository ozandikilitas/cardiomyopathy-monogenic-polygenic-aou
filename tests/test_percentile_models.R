suppressPackageStartupMessages(library(rms))

.task8_fixture <- function() {
  i <- 1:120
  entry <- 35 + (i %% 7)
  stop <- entry + 1 + (i %% 13) / 2
  status <- as.integer(((i * 7) %% 11) < 4)
  event_rows <- which(status == 1L)
  stop[event_rows[2]] <- stop[event_rows[1]]
  data.frame(
    subject_id = sprintf("SYN%03d", i),
    outcome = status,
    diagnosis_age = as.double(stop),
    first_ehr_age = as.double(entry),
    followup_age = as.double(stop + 10),
    death_age = NA_real_,
    eligible_primary = 1L,
    carrier_any_cm = as.integer(i %% 5 == 0),
    sex_at_birth = factor(ifelse(i %% 2 == 0, "reference", "comparison"),
                          levels = c("reference", "comparison"), ordered = TRUE),
    pgs_hf_z = qnorm((i - 0.5) / 120),
    pgs_hf_percentile = (i - 0.5) / 120 * 100,
    stringsAsFactors = FALSE
  )
}

.capture_task8_failure <- function(thunk) {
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

.direct_percentile_frame <- function(data, exposure = "carrier_any_cm", any_carrier = NULL) {
  d <- data
  if (!is.null(any_carrier)) {
    keep <- d[[exposure]] == 1 | d[[any_carrier]] == 0
    d <- d[!is.na(keep) & keep, , drop = FALSE]
  }
  d <- d[!is.na(d$pgs_hf_percentile), , drop = FALSE]
  d <- make_survival_frame(d, "outcome", "diagnosis_age")
  d <- d[!is.na(d$sex_at_birth) & d$stop - d$entry > 1e-6, , drop = FALSE]
  d <- d[!is.na(d$eligible_primary) & d$eligible_primary == 1L, , drop = FALSE]
  d$exposure <- as.double(d[[exposure]])
  d
}

test_percentile_models <- function() {
  x <- 1:120
  direct_initial <- Hmisc::rcspline.eval(x, nk = 3, inclx = TRUE)
  expected_knots <- c(12.9, 60.5, 108.1)
  expected_selected <- matrix(c(
    1, 0,
    12, 0,
    13, 1.1033825294823703e-7,
    60, 11.52892528334864,
    61, 12.278925283348643,
    108, 71.25000011033829,
    109, 72.75000000000003,
    120, 89.25000000000006,
    50, 5.634402032871977,
    95, 51.99805043340867
  ), ncol = 2, byrow = TRUE)
  basis <- make_rcs_basis(x, c(50, 95))
  assert_identical(names(basis), c("basis", "at_basis", "knots", "basis_names"),
                   "RCS wrapper has exact return fields")
  assert_true(max(abs(basis$knots - expected_knots)) < 1e-12,
              "RCS wrapper returns compatibility-runtime knots")
  assert_identical(dim(basis$basis), c(120L, 2L), "RCS data basis has two columns")
  assert_identical(dim(basis$at_basis), c(2L, 2L), "RCS evaluation basis has two rows")
  assert_identical(basis$basis_names, c("pgs_rcs_1", "pgs_rcs_2"),
                   "RCS basis names are public model terms")
  selected <- rbind(basis$basis[c(1, 12, 13, 60, 61, 108, 109, 120), , drop = FALSE],
                    basis$at_basis)
  assert_true(max(abs(unname(selected) - expected_selected)) < 1e-12,
              "RCS selected basis values equal hard-coded values")
  direct_fixed <- Hmisc::rcspline.eval(c(x, 50, 95), knots = attr(direct_initial, "knots"),
                                       inclx = TRUE)
  assert_true(max(abs(unname(rbind(basis$basis, basis$at_basis)) -
                          unname(direct_fixed))) < 1e-12,
              "RCS wrapper equals direct Hmisc fixed-knot evaluation")

  under_100 <- make_rcs_basis(1:40, c(5, 20, 36))
  direct_under_100 <- Hmisc::rcspline.eval(c(1:40, 5, 20, 36),
    knots = attr(Hmisc::rcspline.eval(1:40, nk = 3, inclx = TRUE), "knots"), inclx = TRUE)
  assert_true(max(abs(unname(rbind(under_100$basis, under_100$at_basis)) -
                          unname(direct_under_100))) < 1e-12,
              "RCS samples below 100 equal direct Hmisc")

  with_missing <- make_rcs_basis(c(NA_real_, x, NA_real_), c(50, 95))
  assert_true(all(is.na(with_missing$basis[c(1, 122), ])) &&
                all(is.finite(with_missing$basis[2:121, ])),
              "RCS missing rows remain missing without changing finite rows")
  assert_true(max(abs(with_missing$knots - expected_knots)) < 1e-12,
              "RCS missing values do not alter estimated knots")

  boundary_ties <- c(rep(0, 6), 1:108, rep(100, 6))
  tied <- make_rcs_basis(boundary_ties, c(5, 95))
  direct_tied_initial <- Hmisc::rcspline.eval(boundary_ties, nk = 3, inclx = TRUE)
  direct_tied <- Hmisc::rcspline.eval(c(boundary_ties, 5, 95),
    knots = attr(direct_tied_initial, "knots"), inclx = TRUE)
  assert_true(max(abs(unname(rbind(tied$basis, tied$at_basis)) -
                          unname(direct_tied))) < 1e-12,
              "RCS boundary ties around five percent equal direct Hmisc")

  near_knots <- as.vector(rbind(expected_knots - 1e-8, expected_knots,
                                expected_knots + 1e-8))
  fixed_near <- make_rcs_basis(x, near_knots, expected_knots)
  fixed_grid <- make_rcs_basis(x, seq(0, 100, 0.25), expected_knots)
  direct_near <- Hmisc::rcspline.eval(near_knots, knots = expected_knots, inclx = TRUE)
  direct_grid <- Hmisc::rcspline.eval(seq(0, 100, 0.25), knots = expected_knots, inclx = TRUE)
  assert_true(max(abs(unname(fixed_near$at_basis) - unname(direct_near))) < 1e-12,
              "RCS knot-side values equal direct fixed-knot evaluation")
  assert_true(max(abs(unname(fixed_grid$at_basis) - unname(direct_grid))) < 1e-12,
              "RCS dense grid equals direct fixed-knot evaluation")
  assert_true(identical(fixed_near$knots, expected_knots) &&
                identical(fixed_grid$knots, expected_knots),
              "RCS fixed-point evaluation never re-estimates knots")

  sinks_before <- c(output = sink.number(), message = sink.number(type = "message"))
  canary_failure <- .capture_task8_failure(function() {
    make_rcs_basis(c(rep(912345, 10), rep(987654, 10), rep(765432, 10)))
  })
  sinks_after <- c(output = sink.number(), message = sink.number(type = "message"))
  assert_identical(canary_failure$message, "RCS_INPUT",
                   "RCS invalid unique-value input has stable error")
  assert_true(length(canary_failure$stdout) == 0L && length(canary_failure$stderr) == 0L &&
                !grepl("912345|987654|765432|Frequency|knots requested|warning",
                       canary_failure$message, ignore.case = TRUE),
              "RCS frequency and warning canaries do not reach conditions or channels")
  assert_identical(sinks_after, sinks_before, "RCS wrapper restores output and message sinks")
  assert_error_code(make_rcs_basis(1:5), "RCS_INPUT",
                    "RCS fewer than six observations fail stably")
  assert_error_code(make_rcs_basis(rep(1:2, each = 10)), "RCS_INPUT",
                    "RCS fewer than three unique values fail stably")
  assert_error_code(make_rcs_basis(c(1:20, Inf)), "RCS_INPUT",
                    "RCS nonfinite input fails stably")

  beta <- c(exposure = log(2), pgs_rcs_1 = log(1.5),
            pgs_rcs_2 = log(1.2), sexcomparison = log(1.1))
  covariance <- diag(c(.04, .09, .16, .01))
  dimnames(covariance) <- list(names(beta), names(beta))
  covariance[1, 2] <- covariance[2, 1] <- .01
  covariance[1, 3] <- covariance[3, 1] <- -.005
  covariance[2, 3] <- covariance[3, 2] <- .02
  d_carrier <- c(exposure = 1, pgs_rcs_1 = 0, pgs_rcs_2 = 0, sexcomparison = 0)
  d_pgs <- c(exposure = 0, pgs_rcs_1 = 2, pgs_rcs_2 = 1, sexcomparison = 0)
  d_both <- c(exposure = 1, pgs_rcs_1 = 2, pgs_rcs_2 = 1, sexcomparison = 0)
  carrier_ci <- linear_contrast_ci(beta, covariance, d_carrier, "carrier_at_50")
  pgs_ci <- linear_contrast_ci(beta, covariance, d_pgs, "pgs_95")
  both_ci <- linear_contrast_ci(beta, covariance, d_both, "both_at_95")
  assert_true(abs(carrier_ci$hazard_ratio - 2) < 1e-12 &&
                abs(pgs_ci$hazard_ratio - 2.7) < 1e-12 &&
                abs(both_ci$hazard_ratio - 5.4) < 1e-12,
              "linear contrasts recover hand-calculated hazard ratios")
  assert_true(abs(both_ci$log_hr - carrier_ci$log_hr - pgs_ci$log_hr) < 1e-12,
              "combined contrast log HR is the exact additive sum")
  expected_both <- c(sqrt(.67), exp(log(5.4) - 1.96 * sqrt(.67)),
                     exp(log(5.4) + 1.96 * sqrt(.67)))
  assert_true(max(abs(c(both_ci$std_error, both_ci$conf_low, both_ci$conf_high) -
                          expected_both)) < 1e-12,
              "combined contrast uses full covariance variance 0.67")
  assert_true(abs(both_ci$conf_low - carrier_ci$conf_low * pgs_ci$conf_low) > 1e-5 &&
                abs(both_ci$conf_high - carrier_ci$conf_high * pgs_ci$conf_high) > 1e-5,
              "combined confidence interval is not multiplied endpoints")
  assert_identical(names(both_ci), c("contrast", "log_hr", "std_error", "hazard_ratio",
                                     "conf_low", "conf_high"),
                   "linear contrast has exact schema without P value")

  nonsymmetric <- covariance
  nonsymmetric[1, 2] <- nonsymmetric[1, 2] + 1e-4
  assert_error_code(linear_contrast_ci(beta, nonsymmetric, d_both, "both_at_95"),
                    "CONTRAST_INPUT", "nonsymmetric covariance fails stably")
  mismatch <- d_both
  names(mismatch)[1] <- "wrong_name"
  assert_error_code(linear_contrast_ci(beta, covariance, mismatch, "both_at_95"),
                    "CONTRAST_INPUT", "mismatched contrast names fail stably")
  nonfinite_beta <- beta
  nonfinite_beta[1] <- Inf
  assert_error_code(linear_contrast_ci(nonfinite_beta, covariance, d_both, "both_at_95"),
                    "CONTRAST_INPUT", "nonfinite contrast input fails stably")
  negative_covariance <- covariance * 0
  negative_covariance[1, 1] <- -1e-4
  assert_error_code(linear_contrast_ci(beta, negative_covariance, d_carrier, "carrier_at_50"),
                    "CONTRAST_INPUT", "materially negative contrast variance fails stably")
  tiny_negative <- negative_covariance
  tiny_negative[1, 1] <- -5e-13
  cleaned <- linear_contrast_ci(beta, tiny_negative, d_carrier, "carrier_at_50")
  assert_identical(cleaned$std_error, 0, "tiny negative contrast variance is clamped to zero")

  data <- .task8_fixture()
  result <- fit_percentile_contrasts(data, "outcome", "diagnosis_age",
    "pgs_hf_percentile", outcome_label = "ACHF")
  direct_data <- .direct_percentile_frame(data)
  direct_basis <- Hmisc::rcspline.eval(direct_data$pgs_hf_percentile, nk = 3, inclx = TRUE)
  direct_knots <- attr(direct_basis, "knots")
  direct_data$pgs_rcs_1 <- direct_basis[, 1]
  direct_data$pgs_rcs_2 <- direct_basis[, 2]
  direct_fit <- survival::coxph(
    survival::Surv(entry, stop, status == 1) ~ exposure + pgs_rcs_1 + pgs_rcs_2 + sex_at_birth,
    data = direct_data, ties = "efron", singular.ok = TRUE, na.action = na.fail,
    model = FALSE, x = FALSE, y = FALSE,
    control = survival::coxph.control(timefix = TRUE)
  )
  direct_at <- Hmisc::rcspline.eval(c(50, 95), knots = direct_knots, inclx = TRUE)
  delta <- direct_at[2, ] - direct_at[1, ]
  direct_vectors <- rbind(
    carrier_at_50 = c(exposure = 1, pgs_rcs_1 = 0, pgs_rcs_2 = 0, sexcomparison = 0),
    pgs_95 = c(exposure = 0, pgs_rcs_1 = delta[1], pgs_rcs_2 = delta[2], sexcomparison = 0),
    both_at_95 = c(exposure = 1, pgs_rcs_1 = delta[1], pgs_rcs_2 = delta[2], sexcomparison = 0)
  )
  direct_statistics <- t(apply(direct_vectors, 1, function(v) {
    estimate <- sum(v * coef(direct_fit))
    se <- sqrt(as.numeric(t(v) %*% vcov(direct_fit) %*% v))
    c(estimate, se, exp(estimate), exp(estimate - 1.96 * se), exp(estimate + 1.96 * se))
  }))
  assert_identical(names(result), c("outcome", "stratum", "model", "contrast",
    "reference_percentile", "contrast_percentile", "knot_1", "knot_2", "knot_3",
    "log_hr", "std_error", "hazard_ratio", "conf_low", "conf_high"),
    "additive percentile output has exact schema")
  assert_identical(result$contrast, c("carrier_at_50", "pgs_95", "both_at_95"),
                   "additive percentile contrasts have fixed row order")
  assert_true(max(abs(unname(as.matrix(result[, c("log_hr", "std_error", "hazard_ratio",
    "conf_low", "conf_high")])) - direct_statistics)) < 1e-8,
    "additive percentile contrasts equal direct fit and covariance algebra")
  result_knots <- as.double(unlist(result[1, c("knot_1", "knot_2", "knot_3")],
                                   use.names = FALSE))
  assert_true(max(abs(result_knots - direct_knots)) < 1e-12,
              "additive percentile output returns retained-frame knots")
  assert_true(abs(result$log_hr[3] - result$log_hr[1] - result$log_hr[2]) < 1e-12,
              "additive model combined log HR equals component sum")
  assert_identical(sanitize_result(result, "percentile_contrasts"), result,
                   "additive percentile output passes sanitizer")
  assert_true(!any(grepl("fit|count|entry|stop|time|CANARY", names(result), ignore.case = TRUE)),
              "additive percentile output has no model count time or canary leakage")

  ordered <- data
  ordered$eligible_primary[1:30] <- 0L
  ordered$pgs_hf_percentile[1:30] <- rep(c(0, 100), 15)
  ordered_result <- fit_percentile_contrasts(ordered, "outcome", "diagnosis_age",
    "pgs_hf_percentile", outcome_label = "ACHF")
  ordered_direct <- .direct_percentile_frame(ordered)
  ordered_knots <- attr(Hmisc::rcspline.eval(ordered_direct$pgs_hf_percentile,
                                             nk = 3, inclx = TRUE), "knots")
  broad_knots <- attr(Hmisc::rcspline.eval(ordered$pgs_hf_percentile,
                                           nk = 3, inclx = TRUE), "knots")
  ordered_result_knots <- as.double(unlist(
    ordered_result[1, c("knot_1", "knot_2", "knot_3")], use.names = FALSE))
  assert_true(max(abs(ordered_result_knots - ordered_knots)) < 1e-12 &&
                max(abs(ordered_knots - broad_knots)) > 1e-3,
              "additive knots are estimated after all eligibility filters")

  subtype <- data
  subtype$carrier_dcm <- subtype$carrier_any_cm
  off_subtype <- seq(3, 117, by = 9)
  subtype$carrier_any_cm[off_subtype] <- 1L
  subtype$carrier_dcm[off_subtype] <- 0L
  subtype_result <- fit_percentile_contrasts(subtype, "outcome", "diagnosis_age",
    "pgs_hf_percentile", exposure_col = "carrier_dcm", any_carrier_col = "carrier_any_cm",
    outcome_label = "DCM")
  subtype_direct <- .direct_percentile_frame(subtype, "carrier_dcm", "carrier_any_cm")
  subtype_knots <- attr(Hmisc::rcspline.eval(subtype_direct$pgs_hf_percentile,
                                             nk = 3, inclx = TRUE), "knots")
  subtype_result_knots <- as.double(unlist(
    subtype_result[1, c("knot_1", "knot_2", "knot_3")], use.names = FALSE))
  assert_true(max(abs(subtype_result_knots - subtype_knots)) < 1e-12,
              "additive subtype comparison excludes off-subtype carriers before knots")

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
    fit_percentile_contrasts(approved, "outcome", "diagnosis_age", spec$field,
      exposure_col = spec$exposure, any_carrier_col = spec$any_carrier,
      outcome_label = spec$outcome)
  })
  assert_true(all(vapply(approved_results, function(value) {
    is.data.frame(value) && nrow(value) == 3L &&
      identical(value$contrast, c("carrier_at_50", "pgs_95", "both_at_95"))
  }, logical(1))), "additive model accepts all three approved percentile fields")

  private_percentile <- data
  private_percentile$CANARY_PRIVATE_PERCENTILE <- private_percentile$pgs_hf_percentile
  private_failure <- .capture_task8_failure(function() {
    fit_percentile_contrasts(private_percentile, "outcome", "diagnosis_age",
      "CANARY_PRIVATE_PERCENTILE", outcome_label = "ACHF")
  })
  assert_true(identical(private_failure$message,
                        "MODEL_FIT: additive_no_interaction/ACHF/Overall") &&
                length(private_failure$stdout) == 0L && length(private_failure$stderr) == 0L &&
                !grepl("CANARY_PRIVATE_PERCENTILE", private_failure$message, fixed = TRUE),
              "additive model rejects private percentile field without echo")

  canary <- data
  canary$subject_id[1] <- "CANARY_PARTICIPANT"
  failure <- .capture_task8_failure(function() {
    fit_percentile_contrasts(canary, "outcome", "diagnosis_age", "missing_percentile",
                             outcome_label = "ACHF")
  })
  assert_true(is.character(failure$message) && grepl("^MODEL_FIT:", failure$message) &&
                length(failure$stdout) == 0L && length(failure$stderr) == 0L &&
                !grepl("CANARY_PARTICIPANT|missing_percentile|Surv|warning", failure$message),
              "additive model failures suppress field formula warning and participant canaries")
}
