.fixed_age_stop <- function() stop("MODEL_FIT", call. = FALSE)

.fixed_age_frame <- function(data, outcome_col, diagnosis_age_col,
                             population_col, population_value, require_ids) {
  if (!is.data.frame(data)) .fixed_age_stop()
  if (!is.null(population_col) || !is.null(population_value)) {
    if (!is.character(population_col) || length(population_col) != 1L ||
        is.na(population_col) || !population_col %in% names(data) ||
        length(population_value) != 1L || is.na(population_value)) .fixed_age_stop()
    selected <- data[[population_col]] == population_value
    data <- data[!is.na(selected) & selected, , drop = FALSE]
  }
  if (require_ids && (!"subject_id" %in% names(data) ||
      !(is.character(data$subject_id) || is.integer(data$subject_id)) ||
      anyNA(data$subject_id) || anyDuplicated(data$subject_id))) .fixed_age_stop()
  tryCatch(make_survival_frame(data, outcome_col, diagnosis_age_col),
           error = function(e) .fixed_age_stop())
}

.validate_fixed_age <- function(outcome_label, stratum_label, ages) {
  .validate_public_labels(outcome_label, stratum_label, "carrier_any_cm", "fixed_age")
  if (!is.numeric(ages) || !length(ages) || anyNA(ages) ||
      any(!is.finite(ages)) || is.unsorted(ages, strictly = TRUE)) .fixed_age_stop()
}

.fit_km_summary <- function(d, event, ages) {
  fit <- tryCatch(withCallingHandlers(
    survival::survfit(
      survival::Surv(entry, stop, event) ~ 1, data = d,
      conf.int = 0.95, conf.type = "log", stype = 1, ctype = 1,
      se.fit = TRUE, timefix = TRUE
    ), warning = function(w) stop("MODEL_FIT", call. = FALSE)),
    error = function(e) .fixed_age_stop())
  tryCatch(summary(fit, times = ages, extend = TRUE),
           error = function(e) .fixed_age_stop())
}

estimate_km_at_ages <- function(data, outcome_col, diagnosis_age_col,
                                outcome_label, stratum_label = "Overall",
                                ages = c(50, 60, 70),
                                population_col = NULL,
                                population_value = NULL) {
  .validate_fixed_age(outcome_label, stratum_label, ages)
  d <- .fixed_age_frame(data, outcome_col, diagnosis_age_col,
                        population_col, population_value, FALSE)
  if (!nrow(d) || !any(d$status == 1L)) .fixed_age_stop()
  summary <- .fit_km_summary(d, d$status == 1L, ages)
  result <- data.frame(
    outcome = rep(outcome_label, length(ages)),
    stratum = rep(stratum_label, length(ages)),
    estimator = rep("delayed_entry_km_complement", length(ages)),
    age = as.double(ages),
    cumulative_diagnosis_pct = 100 * (1 - as.double(summary$surv)),
    conf_low_pct = 100 * (1 - as.double(summary$upper)),
    conf_high_pct = 100 * (1 - as.double(summary$lower)),
    stringsAsFactors = FALSE
  )
  row.names(result) <- NULL
  result
}

estimate_aalen_johansen_at_ages <- function(data, outcome_col,
                                            diagnosis_age_col,
                                            outcome_label,
                                            stratum_label = "Overall",
                                            ages = c(50, 60, 70),
                                            population_col = NULL,
                                            population_value = NULL) {
  .validate_fixed_age(outcome_label, stratum_label, ages)
  d <- .fixed_age_frame(data, outcome_col, diagnosis_age_col,
                        population_col, population_value, TRUE)
  if (!nrow(d) || !any(d$status == 1L)) .fixed_age_stop()
  d$state <- factor(d$status, levels = 0:2,
                    labels = c("censored", "disease", "death"))
  fit <- tryCatch(withCallingHandlers(
    survival::survfit(
      survival::Surv(entry, stop, state) ~ 1, data = d, id = subject_id,
      stype = 1, ctype = 1, timefix = TRUE
    ), warning = function(w) stop("MODEL_FIT", call. = FALSE)),
    error = function(e) .fixed_age_stop())
  summary <- tryCatch(summary(fit, times = ages, extend = TRUE),
                      error = function(e) .fixed_age_stop())
  if (is.null(summary$pstate) || is.null(colnames(summary$pstate)) ||
      !"disease" %in% colnames(summary$pstate)) .fixed_age_stop()
  result <- data.frame(
    outcome = rep(outcome_label, length(ages)),
    stratum = rep(stratum_label, length(ages)),
    estimator = rep("aalen_johansen_death_competing", length(ages)),
    age = as.double(ages),
    cumulative_incidence_pct = 100 * as.double(summary$pstate[, "disease"]),
    stringsAsFactors = FALSE
  )
  row.names(result) <- NULL
  result
}
