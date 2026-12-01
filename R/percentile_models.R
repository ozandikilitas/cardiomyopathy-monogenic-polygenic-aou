suppressPackageStartupMessages(library(rms))

.rcs_stop <- function() stop("RCS_INPUT", call. = FALSE)

.quiet_rcspline_eval <- function(...) {
  output_text <- character()
  message_text <- character()
  output_connection <- textConnection("output_text", "w", local = TRUE)
  message_connection <- textConnection("message_text", "w", local = TRUE)
  output_sinks <- sink.number()
  message_sinks <- sink.number(type = "message")
  on.exit({
    while (sink.number(type = "message") > message_sinks) sink(type = "message")
    while (sink.number() > output_sinks) sink()
    close(message_connection)
    close(output_connection)
  }, add = TRUE)
  sink(output_connection)
  sink(message_connection, type = "message")

  failed <- FALSE
  value <- tryCatch(
    withCallingHandlers(
      Hmisc::rcspline.eval(...),
      warning = function(w) {
        failed <<- TRUE
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) {
      failed <<- TRUE
      NULL
    }
  )
  if (failed) .rcs_stop()
  value
}

make_rcs_basis <- function(x, at = numeric(), knots = NULL) {
  valid_vector <- function(value, missing = FALSE) {
    is.numeric(value) && !is.object(value) && is.null(dim(value)) &&
      (missing || !anyNA(value)) && all(is.na(value) | is.finite(value))
  }
  if (!valid_vector(x, TRUE) || !valid_vector(at) ||
      sum(!is.na(x)) < 6L || length(unique(x[!is.na(x)])) < 3L) {
    .rcs_stop()
  }
  if (!is.null(knots) && (!valid_vector(knots) || length(knots) != 3L ||
                          any(diff(knots) <= 0))) {
    .rcs_stop()
  }

  if (is.null(knots)) {
    initial <- .quiet_rcspline_eval(x, nk = 3, inclx = TRUE)
    knots <- attr(initial, "knots", exact = TRUE)
  }
  if (!is.numeric(knots) || length(knots) != 3L || any(!is.finite(knots)) ||
      any(diff(knots) <= 0)) {
    .rcs_stop()
  }
  knots <- as.double(knots)
  evaluated <- .quiet_rcspline_eval(c(x, at), knots = knots, inclx = TRUE)
  if (!is.matrix(evaluated) || !identical(dim(evaluated), c(length(x) + length(at), 2L)) ||
      !is.numeric(evaluated) || any(!is.na(evaluated) & !is.finite(evaluated))) {
    .rcs_stop()
  }

  basis_names <- c("pgs_rcs_1", "pgs_rcs_2")
  colnames(evaluated) <- basis_names
  basis_rows <- seq_len(length(x))
  at_rows <- length(x) + seq_len(length(at))
  basis <- evaluated[basis_rows, , drop = FALSE]
  at_basis <- evaluated[at_rows, , drop = FALSE]
  attr(basis, "knots") <- knots
  attr(at_basis, "knots") <- knots
  list(basis = basis, at_basis = at_basis, knots = knots, basis_names = basis_names)
}

.contrast_stop <- function() stop("CONTRAST_INPUT", call. = FALSE)

linear_contrast_ci <- function(beta, covariance, contrast, label) {
  valid_names <- function(value) {
    is.character(value) && length(value) > 0L && !anyNA(value) &&
      all(nzchar(value)) && !anyDuplicated(value)
  }
  beta_names <- names(beta)
  contrast_names <- names(contrast)
  covariance_names <- dimnames(covariance)
  valid <- is.numeric(beta) && !is.object(beta) && is.null(dim(beta)) &&
    valid_names(beta_names) && all(is.finite(beta)) &&
    is.matrix(covariance) && is.numeric(covariance) && !is.object(covariance) &&
    nrow(covariance) == length(beta) && ncol(covariance) == length(beta) &&
    length(covariance_names) == 2L && valid_names(covariance_names[[1L]]) &&
    identical(covariance_names[[1L]], covariance_names[[2L]]) &&
    setequal(covariance_names[[1L]], beta_names) && all(is.finite(covariance)) &&
    is.numeric(contrast) && !is.object(contrast) && is.null(dim(contrast)) &&
    valid_names(contrast_names) && setequal(contrast_names, beta_names) &&
    all(is.finite(contrast)) && is.character(label) && length(label) == 1L &&
    !is.na(label) && nzchar(label)
  if (!valid) .contrast_stop()

  covariance <- covariance[beta_names, beta_names, drop = FALSE]
  contrast <- contrast[beta_names]
  symmetry_tolerance <- 1e-10
  symmetry_error <- abs(covariance - t(covariance))
  if (length(symmetry_error) && max(symmetry_error) > symmetry_tolerance) .contrast_stop()
  estimate <- sum(contrast * beta)
  variance <- as.numeric(t(contrast) %*% covariance %*% contrast)
  if (!is.finite(estimate) || !is.finite(variance) || variance < -1e-12) .contrast_stop()
  if (variance < 0) variance <- 0
  standard_error <- sqrt(variance)
  derived <- c(exp(estimate), exp(estimate - 1.96 * standard_error),
               exp(estimate + 1.96 * standard_error))
  if (any(!is.finite(derived))) .contrast_stop()
  list(
    contrast = label,
    log_hr = estimate,
    std_error = standard_error,
    hazard_ratio = derived[1L],
    conf_low = derived[2L],
    conf_high = derived[3L]
  )
}

.prepare_percentile_frame <- function(data, outcome_col, diagnosis_age_col,
                                      pgs_percentile_col, exposure_col,
                                      any_carrier_col, analysis, outcome_label,
                                      stratum_label) {
  .validate_public_labels(outcome_label, stratum_label, exposure_col, analysis)
  approved_percentile_fields <- c("pgs_hf_percentile", "pgs_dcm_percentile",
                                  "pgs_hcm_percentile")
  if (!is.character(pgs_percentile_col) || length(pgs_percentile_col) != 1L ||
      is.na(pgs_percentile_col) || !pgs_percentile_col %in% approved_percentile_fields) {
    .model_stop("MODEL_FIT", analysis, outcome_label, stratum_label)
  }
  required <- c(outcome_col, diagnosis_age_col, pgs_percentile_col, exposure_col,
                any_carrier_col, "eligible_primary", "sex_at_birth", "first_ehr_age",
                "followup_age", "death_age")
  if (!is.data.frame(data) || any(!nzchar(required)) || !all(required %in% names(data))) {
    .model_stop("MODEL_FIT", analysis, outcome_label, stratum_label)
  }
  eligible <- data$eligible_primary
  if (!(is.logical(eligible) || (is.numeric(eligible) && !is.object(eligible))) ||
      anyNA(eligible) || !all(eligible %in% c(0, 1))) {
    .model_stop("MODEL_FIT", analysis, outcome_label, stratum_label)
  }
  percentile <- data[[pgs_percentile_col]]
  if (!is.numeric(percentile) || is.object(percentile) ||
      any(!is.na(percentile) & !is.finite(percentile))) {
    .model_stop("MODEL_NONFINITE", analysis, outcome_label, stratum_label)
  }

  d <- data
  if (!is.null(any_carrier_col)) {
    keep <- d[[exposure_col]] == 1 | d[[any_carrier_col]] == 0
    d <- d[!is.na(keep) & keep, , drop = FALSE]
  }
  d <- d[!is.na(d[[pgs_percentile_col]]), , drop = FALSE]
  d <- tryCatch(
    make_survival_frame(d, outcome_col, diagnosis_age_col),
    error = function(e) .model_stop("MODEL_FIT", analysis, outcome_label, stratum_label)
  )
  d <- d[!is.na(d$sex_at_birth) & d$stop - d$entry > 1e-6, , drop = FALSE]
  d <- d[!is.na(d$eligible_primary) & d$eligible_primary == 1, , drop = FALSE]
  if (!nrow(d)) .model_stop("MODEL_EMPTY_FRAME", analysis, outcome_label, stratum_label)
  if (!any(d$status == 1L)) .model_stop("MODEL_NO_EVENT", analysis, outcome_label, stratum_label)

  exposure <- d[[exposure_col]]
  if (!is.numeric(exposure) || is.object(exposure) || anyNA(exposure) ||
      !all(exposure %in% c(0, 1)) || length(unique(exposure)) != 2L) {
    .model_stop("MODEL_NO_EXPOSURE_CONTRAST", analysis, outcome_label, stratum_label)
  }
  if (!is.factor(d$sex_at_birth) || nlevels(d$sex_at_birth) != 2L ||
      length(unique(d$sex_at_birth)) != 2L) {
    .model_stop("MODEL_FACTOR_LEVELS", analysis, outcome_label, stratum_label)
  }
  d$exposure <- as.double(exposure)
  d$pgs_percentile <- as.double(d[[pgs_percentile_col]])
  d
}

.fit_percentile_cox <- function(d, interaction, keep_xy, analysis,
                                outcome_label, stratum_label) {
  tryCatch(
    withCallingHandlers(
      if (interaction) {
        survival::coxph(
          survival::Surv(entry, stop, status == 1) ~
            exposure * (pgs_rcs_1 + pgs_rcs_2) + sex_at_birth,
          data = d, ties = "efron", singular.ok = TRUE, na.action = na.fail,
          model = FALSE, x = keep_xy, y = keep_xy,
          control = survival::coxph.control(timefix = TRUE)
        )
      } else {
        survival::coxph(
          survival::Surv(entry, stop, status == 1) ~
            exposure + pgs_rcs_1 + pgs_rcs_2 + sex_at_birth,
          data = d, ties = "efron", singular.ok = TRUE, na.action = na.fail,
          model = FALSE, x = keep_xy, y = keep_xy,
          control = survival::coxph.control(timefix = TRUE)
        )
      },
      warning = function(w) stop("MODEL_FIT", call. = FALSE)
    ),
    error = function(e) .model_stop("MODEL_FIT", analysis, outcome_label, stratum_label)
  )
}

.contrast_model_components <- function(fit, target_terms, analysis,
                                       outcome_label, stratum_label) {
  beta <- coef(fit)
  if (!all(target_terms %in% names(beta)) || anyNA(beta[target_terms])) {
    .model_stop("MODEL_ALIASED_TERM", analysis, outcome_label, stratum_label)
  }
  keep <- !is.na(beta)
  beta <- beta[keep]
  covariance <- tryCatch(vcov(fit)[keep, keep, drop = FALSE],
    error = function(e) .model_stop("MODEL_FIT", analysis, outcome_label, stratum_label))
  if (any(!is.finite(beta)) || any(!is.finite(covariance))) {
    .model_stop("MODEL_NONFINITE", analysis, outcome_label, stratum_label)
  }
  list(beta = beta, covariance = covariance)
}

fit_percentile_contrasts <- function(data, outcome_col, diagnosis_age_col,
                                     pgs_percentile_col,
                                     exposure_col = "carrier_any_cm",
                                     any_carrier_col = NULL,
                                     outcome_label, stratum_label = "Overall",
                                     reference_percentile = 50,
                                     contrast_percentile = 95) {
  analysis <- "additive_no_interaction"
  points <- c(reference_percentile, contrast_percentile)
  if (!is.numeric(points) || length(points) != 2L || anyNA(points) ||
      any(!is.finite(points))) {
    .model_stop("MODEL_FIT", analysis, outcome_label, stratum_label)
  }
  d <- .prepare_percentile_frame(data, outcome_col, diagnosis_age_col,
    pgs_percentile_col, exposure_col, any_carrier_col, analysis,
    outcome_label, stratum_label)
  spline <- tryCatch(make_rcs_basis(d$pgs_percentile, points),
    error = function(e) .model_stop("MODEL_FIT", analysis, outcome_label, stratum_label))
  d$pgs_rcs_1 <- spline$basis[, 1L]
  d$pgs_rcs_2 <- spline$basis[, 2L]
  fit <- .fit_percentile_cox(d, FALSE, FALSE, analysis, outcome_label, stratum_label)
  components <- .contrast_model_components(fit, spline$basis_names, analysis,
                                             outcome_label, stratum_label)
  delta <- unname(spline$at_basis[2L, ] - spline$at_basis[1L, ])
  vectors <- lapply(list(
    carrier_at_50 = c(exposure = 1, pgs_rcs_1 = 0, pgs_rcs_2 = 0),
    pgs_95 = c(exposure = 0, pgs_rcs_1 = delta[1L], pgs_rcs_2 = delta[2L]),
    both_at_95 = c(exposure = 1, pgs_rcs_1 = delta[1L], pgs_rcs_2 = delta[2L])
  ), function(values) {
    vector <- setNames(rep(0, length(components$beta)), names(components$beta))
    vector[names(values)] <- values
    vector
  })
  estimates <- Map(function(vector, label) {
    linear_contrast_ci(components$beta, components$covariance, vector, label)
  }, vectors, names(vectors))
  rows <- do.call(rbind, lapply(estimates, function(x) {
    as.data.frame(x, stringsAsFactors = FALSE)
  }))
  row.names(rows) <- NULL
  if (abs(rows$log_hr[3L] - rows$log_hr[1L] - rows$log_hr[2L]) > 1e-12) {
    .model_stop("MODEL_FIT", analysis, outcome_label, stratum_label)
  }
  result <- data.frame(
    outcome = rep(outcome_label, 3L),
    stratum = rep(stratum_label, 3L),
    model = rep(analysis, 3L),
    contrast = rows$contrast,
    reference_percentile = rep(as.double(reference_percentile), 3L),
    contrast_percentile = rep(as.double(contrast_percentile), 3L),
    knot_1 = rep(spline$knots[1L], 3L),
    knot_2 = rep(spline$knots[2L], 3L),
    knot_3 = rep(spline$knots[3L], 3L),
    log_hr = as.double(rows$log_hr),
    std_error = as.double(rows$std_error),
    hazard_ratio = as.double(rows$hazard_ratio),
    conf_low = as.double(rows$conf_low),
    conf_high = as.double(rows$conf_high),
    stringsAsFactors = FALSE
  )
  row.names(result) <- NULL
  result
}
