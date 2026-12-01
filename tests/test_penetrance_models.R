.assert_close <- function(actual, expected, label, atol = 1e-8, rtol = 1e-7) {
  record_assertion(length(actual) == length(expected) &&
    all(abs(actual - expected) <= atol + rtol * abs(expected)), label)
}

.penetrance_fixture <- function() {
  data.frame(
    subject_id = sprintf("S%02d", 1:4),
    carrier_any_cm = 1L,
    outcome = c(1L, 0L, 1L, 0L),
    diagnosis_age = c(50, 60, 55, 70),
    first_ehr_age = c(40, 40, 45, 52),
    followup_age = c(80, 80, 80, 80),
    death_age = NA_real_,
    stringsAsFactors = FALSE
  )
}

test_penetrance_models <- function() {
  d <- .penetrance_fixture()
  km <- estimate_km_at_ages(d, "outcome", "diagnosis_age", "ACHF",
                            ages = c(50, 55, 70))
  expected_pct <- 100 * c(1 / 3, 5 / 9, 5 / 9)
  assert_identical(names(km), c("outcome", "stratum", "estimator", "age",
    "cumulative_diagnosis_pct", "conf_low_pct", "conf_high_pct"),
    "KM output has exact schema")
  .assert_close(km$cumulative_diagnosis_pct, expected_pct,
                "KM delayed-entry steps equal hand calculation")
  sf <- make_survival_frame(d, "outcome", "diagnosis_age")
  direct <- survival::survfit(
    survival::Surv(entry, stop, status == 1) ~ 1, data = sf,
    conf.int = 0.95, conf.type = "log", stype = 1, ctype = 1,
    se.fit = TRUE, timefix = TRUE
  )
  direct_summary <- summary(direct, times = c(50, 55, 70), extend = TRUE)
  .assert_close(km$conf_low_pct, 100 * (1 - direct_summary$upper),
                "KM lower diagnosis bounds transform upper survival bounds")
  .assert_close(km$conf_high_pct, 100 * (1 - direct_summary$lower),
                "KM upper diagnosis bounds transform lower survival bounds")
  assert_identical(sanitize_result(km, "km"), km,
                   "KM output passes public sanitizer")
  assert_true(!any(grepl("risk|id|entry|stop|fit|time", names(km))),
              "KM output omits IDs risk sets times and fit objects")

  aj_data <- data.frame(
    subject_id = c("S01", "S02", "S03"), carrier_any_cm = 1L,
    outcome = c(0L, 1L, 0L), diagnosis_age = c(NA, 50, 60),
    first_ehr_age = 40, followup_age = 80,
    death_age = c(45, NA, NA), stringsAsFactors = FALSE
  )
  aj_km <- estimate_km_at_ages(aj_data, "outcome", "diagnosis_age", "ACHF",
                               ages = 55)
  aj <- estimate_aalen_johansen_at_ages(
    aj_data, "outcome", "diagnosis_age", "ACHF", ages = c(55, 80)
  )
  .assert_close(aj_km$cumulative_diagnosis_pct, 50,
                "competing death is censored by cause-specific KM")
  .assert_close(aj$cumulative_incidence_pct, c(100 / 3, 100 / 3),
                "Aalen-Johansen disease estimate and extension equal hand calculation")
  aj_frame <- make_survival_frame(aj_data, "outcome", "diagnosis_age")
  aj_frame$state <- factor(aj_frame$status, levels = 0:2,
                           labels = c("censored", "disease", "death"))
  direct_aj <- survival::survfit(
    survival::Surv(entry, stop, state) ~ 1, data = aj_frame,
    id = subject_id, stype = 1, ctype = 1, timefix = TRUE
  )
  assert_identical(colnames(direct_aj$pstate), c("(s0)", "disease", "death"),
                   "Aalen-Johansen states exclude censored pstate")
  assert_identical(names(aj), c("outcome", "stratum", "estimator", "age",
    "cumulative_incidence_pct"), "Aalen-Johansen output has exact schema")
  assert_identical(sanitize_result(aj, "aalen_johansen"), aj,
                   "Aalen-Johansen output passes public sanitizer")

  mixed <- rbind(d, transform(d, subject_id = paste0(subject_id, "N"),
                              carrier_any_cm = 0L))
  km_carriers <- estimate_km_at_ages(
    mixed, "outcome", "diagnosis_age", "ACHF", ages = 55,
    population_col = "carrier_any_cm", population_value = 1
  )
  aj_carriers <- estimate_aalen_johansen_at_ages(
    mixed, "outcome", "diagnosis_age", "ACHF", ages = 55,
    population_col = "carrier_any_cm", population_value = 1
  )
  carrier_frame_km <- .fixed_age_frame(
    mixed, "outcome", "diagnosis_age", "carrier_any_cm", 1, FALSE
  )
  carrier_frame_aj <- .fixed_age_frame(
    mixed, "outcome", "diagnosis_age", "carrier_any_cm", 1, TRUE
  )
  assert_identical(carrier_frame_km$subject_id, carrier_frame_aj$subject_id,
                   "KM and Aalen-Johansen use identical carrier risk-set IDs")
  assert_true(!"subject_id" %in% c(names(km_carriers), names(aj_carriers)),
              "fixed-age outputs do not return risk-set IDs")

  arms <- data.frame(
    subject_id = sprintf("S%02d", 1:4),
    outcome = c(1L, 1L, 0L, 1L), event_age = c(45, 60, NA, 65),
    eligible_primary = c(1L, 1L, 1L, 0L), eligible_any_ehr = 1L,
    first_ehr_age = 40, enroll_age = 50,
    last_ehr_age = c(80, 80, 80, 80), cdr_cutoff_age = c(70, 70, 70, 70),
    stringsAsFactors = FALSE
  )
  schemes <- c("primary_first_ehr", "incident_enrollment", "primary_cdr_censored",
               "all_ehr_enrollment", "all_ehr_cdr_censored")
  eligibility <- c("primary", "primary", "primary", "all_ehr", "all_ehr")
  frames <- Map(function(s, e) make_penetrance_frame(
    arms, "outcome", "event_age", s, e
  ), schemes, eligibility)
  assert_identical(unname(vapply(frames, nrow, integer(1))), c(3L, 2L, 2L, 3L, 3L),
                   "five arms apply prevalent drop and eligibility exactly")
  assert_true(frames[[1]]$event[1] == 1L && frames[[1]]$stop[1] == 45,
              "first-EHR arm retains age-45 event")
  assert_true(!"S01" %in% frames[[2]]$subject_id,
              "enrollment arm drops prevalent event")
  assert_true("S04" %in% frames[[4]]$subject_id && "S04" %in% frames[[5]]$subject_id,
              "all-EHR arms include primary-ineligible row")
  assert_true(frames[[2]]$stop[frames[[2]]$subject_id == "S03"] == 80 &&
                frames[[3]]$stop[frames[[3]]$subject_id == "S03"] == 70,
              "CDR arm censors no-event row at CDR age")
  assert_true(frames[[5]]$stop[frames[[5]]$subject_id == "S03"] == 70,
              "combined arm uses all-EHR eligibility and CDR censoring")
  assert_error_code(make_penetrance_frame(
    arms, "outcome", "event_age", "incident_enrollment", "all_ehr"
  ), "PENETRANCE_SCHEME", "incompatible penetrance scheme rejected")
  assert_error_code(make_penetrance_frame(
    arms, "outcome", "event_age", "incident_enrollment", "primary",
    entry_col = "first_ehr_age"
  ), "PENETRANCE_SCHEME", "named penetrance arm cannot override entry semantics")
  assert_error_code(make_penetrance_frame(
    arms, "outcome", "event_age", "primary_cdr_censored", "primary",
    censor_col = "last_ehr_age"
  ), "PENETRANCE_SCHEME", "named penetrance arm cannot override censor semantics")
  explicit <- make_penetrance_frame(
    arms, "outcome", "event_age", "primary_cdr_censored", "primary",
    entry_col = "enroll_age", censor_col = "cdr_cutoff_age"
  )
  assert_identical(explicit[c("entry", "stop", "event")], frames[[3]][c("entry", "stop", "event")],
                   "matching explicit columns preserve named arm semantics")

  age_cap <- data.frame(
    outcome = c(1L, 1L), event_age = c(90, 91), eligible_primary = 1L,
    first_ehr_age = 40, last_ehr_age = 95
  )
  cap <- make_penetrance_frame(age_cap, "outcome", "event_age",
                               "primary_first_ehr", "primary")
  assert_identical(cap$event, c(1L, 0L),
                   "penetrance event at 90 remains and later event censors")
  assert_identical(cap$stop, c(90, 90), "penetrance age cap is exact")

  duplicate <- aj_data
  duplicate$subject_id[2] <- duplicate$subject_id[1]
  assert_error_code(estimate_aalen_johansen_at_ages(
    duplicate, "outcome", "diagnosis_age", "ACHF", ages = 55
  ), "MODEL_FIT", "Aalen-Johansen rejects duplicate IDs without echo",
  absent = "S01")
  private <- d
  private$CANARY_PRIVATE_OUTCOME <- private$outcome
  failure <- .capture_model_failure(function() estimate_km_at_ages(
    private, "CANARY_PRIVATE_OUTCOME", "CANARY_PRIVATE_AGE", "ACHF", ages = 55
  ))
  assert_true(identical(failure$message, "MODEL_FIT") &&
                !grepl("CANARY", failure$message) &&
                !length(failure$stdout) && !length(failure$stderr),
              "fixed-age failure suppresses field and channel canaries")
}
