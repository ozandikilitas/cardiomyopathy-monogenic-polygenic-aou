.survival_stop <- function() stop("SURVIVAL_INPUT", call. = FALSE)

make_survival_frame <- function(data, outcome_col, diagnosis_age_col,
                                entry_col = "first_ehr_age",
                                followup_col = "followup_age",
                                death_col = "death_age") {
  columns <- c(outcome_col, diagnosis_age_col, entry_col, followup_col, death_col)
  scalar_names <- vapply(columns, function(x) {
    is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  }, logical(1))
  if (!is.data.frame(data) || !all(scalar_names) || anyDuplicated(columns) ||
      !all(columns %in% names(data)) ||
      any(c("status", "entry", "stop") %in% names(data))) {
    .survival_stop()
  }

  case <- data[[outcome_col]]
  ages <- data[c(diagnosis_age_col, entry_col, followup_col, death_col)]
  valid_case <- (is.logical(case) || (is.numeric(case) && !is.object(case))) &&
    all(is.na(case) | case %in% c(0, 1))
  valid_ages <- all(vapply(ages, function(x) {
    is.numeric(x) && !is.object(x) && all(is.na(x) | is.finite(x))
  }, logical(1)))
  if (!valid_case || !valid_ages) .survival_stop()

  entry <- as.double(data[[entry_col]])
  diagnosis <- as.double(data[[diagnosis_age_col]])
  death <- as.double(data[[death_col]])
  followup <- as.double(data[[followup_col]])
  case <- !is.na(case) & case == 1

  diagnosis_valid <- !is.na(diagnosis) & !is.na(entry) & diagnosis > entry
  death_valid <- !is.na(death) & !is.na(entry) & death > entry
  diagnosis_first <- diagnosis_valid & (!death_valid | diagnosis <= death)

  status <- ifelse(diagnosis_first & case, 1L,
    ifelse(diagnosis_first, 0L, ifelse(death_valid, 2L, 0L)))
  stop_age <- ifelse(diagnosis_first, diagnosis,
    ifelse(death_valid, death, followup))

  keep <- !is.na(entry) & !is.na(stop_age) & stop_age > entry
  result <- data[keep, , drop = FALSE]
  uncapped_stop <- stop_age[keep]
  status <- as.integer(status[keep])
  status[uncapped_stop > 90] <- 0L

  result$status <- status
  result$entry <- as.double(entry[keep])
  result$stop <- as.double(pmin(uncapped_stop, 90))
  row.names(result) <- NULL
  result
}

make_penetrance_frame <- function(data, outcome_col, event_age_col,
                                  scheme, eligibility,
                                  entry_col = NULL, censor_col = NULL) {
  definitions <- list(
    primary_first_ehr = c("primary", "first_ehr_age", "last_ehr_age"),
    incident_enrollment = c("primary", "enroll_age", "last_ehr_age"),
    primary_cdr_censored = c("primary", "enroll_age", "cdr_cutoff_age"),
    all_ehr_enrollment = c("all_ehr", "enroll_age", "last_ehr_age"),
    all_ehr_cdr_censored = c("all_ehr", "enroll_age", "cdr_cutoff_age")
  )
  scalar <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  if (!is.data.frame(data) || !scalar(outcome_col) || !scalar(event_age_col) ||
      !scalar(scheme) || !scalar(eligibility) || !scheme %in% names(definitions) ||
      definitions[[scheme]][1L] != eligibility ||
      any(c("entry", "stop", "event") %in% names(data))) {
    stop("PENETRANCE_SCHEME", call. = FALSE)
  }
  definition <- definitions[[scheme]]
  valid_override <- (is.null(entry_col) || identical(entry_col, definition[2L])) &&
    (is.null(censor_col) || identical(censor_col, definition[3L]))
  if (!valid_override) stop("PENETRANCE_SCHEME", call. = FALSE)
  eligibility_col <- if (eligibility == "primary") "eligible_primary" else "eligible_any_ehr"
  required <- c(outcome_col, event_age_col, eligibility_col, definition[2:3])
  if (!all(required %in% names(data))) {
    code <- if (grepl("cdr", scheme, fixed = TRUE)) "INPUT_MISSING_COLUMN" else "PENETRANCE_SCHEME"
    stop(code, call. = FALSE)
  }
  binary <- data[c(outcome_col, eligibility_col)]
  ages <- data[c(event_age_col, definition[2:3])]
  valid_binary <- all(vapply(binary, function(x) {
    (is.logical(x) || (is.numeric(x) && !is.object(x))) &&
      all(is.na(x) | x %in% c(0, 1))
  }, logical(1)))
  valid_ages <- all(vapply(ages, function(x) {
    is.numeric(x) && !is.object(x) && all(is.na(x) | is.finite(x))
  }, logical(1)))
  if (!valid_binary || !valid_ages) stop("PENETRANCE_SCHEME", call. = FALSE)

  keep_eligible <- !is.na(data[[eligibility_col]]) & data[[eligibility_col]] == 1
  result <- data[keep_eligible, , drop = FALSE]
  entry <- as.double(result[[definition[2L]]])
  event_age <- as.double(result[[event_age_col]])
  censor_age <- as.double(result[[definition[3L]]])
  stop_age <- ifelse(!is.na(event_age), event_age, censor_age)
  event <- as.integer(!is.na(result[[outcome_col]]) & result[[outcome_col]] == 1)
  keep <- !is.na(entry) & !is.na(stop_age) & stop_age > entry
  result <- result[keep, , drop = FALSE]
  entry <- entry[keep]
  stop_age <- stop_age[keep]
  event <- event[keep]
  event[stop_age > 90] <- 0L
  stop_age <- pmin(stop_age, 90)
  keep <- !is.na(stop_age) & stop_age > entry
  result <- result[keep, , drop = FALSE]
  result$entry <- as.double(entry[keep])
  result$stop <- as.double(stop_age[keep])
  result$event <- as.integer(event[keep])
  row.names(result) <- NULL
  result
}
