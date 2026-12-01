test_survival_frame <- function() {
  precedence <- data.frame(
    subject_id = sprintf("S%02d", 1:10),
    marker = 10:1,
    outcome = c(1L, 1L, 1L, 1L, 1L, 0L, 1L, 1L, 0L, 0L),
    diagnosis_age = c(50, 49, 60, 55, 55, 60, 95, 90, NA, NA),
    first_ehr_age = rep(50, 10),
    followup_age = c(80, 80, 80, 80, 80, 100, 100, 100, 100, 50),
    death_age = c(NA, NA, 55, 60, 55, 70, NA, NA, 95, NA),
    stringsAsFactors = FALSE
  )
  got <- make_survival_frame(precedence, "outcome", "diagnosis_age")
  assert_identical(got$subject_id, sprintf("S%02d", 1:9),
                   "S01-S10 retained row order")
  assert_identical(got$marker, 10:2, "input columns and values retained")
  assert_identical(got$status, c(0L, 0L, 2L, 1L, 1L, 0L, 0L, 1L, 0L),
                   "S01-S10 event precedence")
  assert_identical(got$stop, c(80, 80, 55, 55, 55, 60, 90, 90, 90),
                   "S01-S10 stop precedence")
  assert_identical(names(got), c(names(precedence), "status", "entry", "stop"),
                   "survival columns appended in contract order")
  assert_identical(typeof(got$status), "integer", "status is integer")
  assert_identical(typeof(got$entry), "double", "entry is double")
  assert_identical(typeof(got$stop), "double", "stop is double")
  assert_true(!"Z_PGS" %in% names(got), "no hidden PGS alias")

  nihf <- data.frame(
    outcome_nihf = c(1L, 0L), age_nihf_or_hf = c(60, 55),
    first_ehr_age = c(40, 40), followup_age = c(80, 80),
    death_age = c(NA_real_, NA_real_)
  )
  nihf_got <- make_survival_frame(nihf, "outcome_nihf", "age_nihf_or_hf")
  assert_identical(nihf_got$status, c(1L, 0L),
                   "NIHF event and false-NIHF censor status")
  assert_identical(nihf_got$stop, c(60, 55),
                   "NIHF event and first-HF censor age")

  tiny <- data.frame(
    outcome = 1L, diagnosis_age = 50 + 5e-7, first_ehr_age = 50,
    followup_age = 80, death_age = NA_real_
  )
  tiny_got <- make_survival_frame(tiny, "outcome", "diagnosis_age")
  assert_identical(nrow(tiny_got), 1L, "positive 5e-7 interval retained by constructor")
  assert_true(tiny_got$stop - tiny_got$entry > 0 &&
                tiny_got$stop - tiny_got$entry <= 1e-6,
              "constructor does not apply Cox epsilon filter")

  boundaries <- data.frame(
    outcome = c(1L, 1L, 0L, 0L), diagnosis_age = c(90, 90 + 1e-7, NA, NA),
    first_ehr_age = rep(40, 4), followup_age = rep(100, 4),
    death_age = c(NA, NA, 90, 90 + 1e-7)
  )
  boundary_got <- make_survival_frame(boundaries, "outcome", "diagnosis_age")
  assert_identical(boundary_got$status, c(1L, 0L, 2L, 0L),
                   "age 90 retains status and later exits censor")
  assert_identical(boundary_got$stop, rep(90, 4), "age 90 cap is exact")

  after_followup <- data.frame(
    outcome = 1L, diagnosis_age = 70, first_ehr_age = 40,
    followup_age = 60, death_age = NA_real_
  )
  assert_identical(make_survival_frame(after_followup, "outcome", "diagnosis_age")$stop,
                   70, "diagnosis is not compared with follow-up")

  assert_error_code(make_survival_frame(precedence, "missing", "diagnosis_age"),
                    "SURVIVAL_INPUT", "missing survival column rejected")
  bad_type <- precedence
  bad_type$diagnosis_age <- as.character(bad_type$diagnosis_age)
  assert_error_code(make_survival_frame(bad_type, "outcome", "diagnosis_age"),
                    "SURVIVAL_INPUT", "invalid survival type rejected")

  for (reserved in c("status", "entry", "stop")) {
    collision <- precedence
    collision[[reserved]] <- "CANARY_RESERVED_VALUE"
    message <- capture_error(make_survival_frame(collision, "outcome", "diagnosis_age"))
    assert_true(is.character(message) && identical(message, "SURVIVAL_INPUT") &&
                  !grepl("CANARY_RESERVED_VALUE", message, fixed = TRUE),
                paste("reserved survival column rejected", reserved))
  }
  collisions <- precedence
  collisions$status <- "CANARY_STATUS_VALUE"
  collisions$entry <- "CANARY_ENTRY_VALUE"
  collisions$stop <- "CANARY_STOP_VALUE"
  collision_message <- capture_error(
    make_survival_frame(collisions, "outcome", "diagnosis_age")
  )
  assert_true(identical(collision_message, "SURVIVAL_INPUT") &&
                !grepl("CANARY_", collision_message, fixed = TRUE),
              "combined reserved survival columns rejected without echo")
}
