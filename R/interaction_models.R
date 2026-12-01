.gene_class_stop <- function() stop("GENE_CLASS_INPUT", call. = FALSE)

make_gene_class_flags <- function(data) {
  maps <- list(
    class_ttn = "ttn",
    class_sarcomeric = c("myh7", "mybpc3", "tnnt2", "tnni3", "tpm1", "myl2",
                         "myl3", "actc1", "tnnc1"),
    class_desmosomal = c("pkp2", "dsp", "dsc2", "dsg2"),
    class_other_dcm = c("lmna", "flnc", "bag3", "des", "scn5a", "prkag2", "tmem43")
  )
  required <- paste0("carrier_", c(
    "actc1", "bag3", "des", "dsc2", "dsg2", "dsp", "flnc", "lmna", "mybpc3", "myh7",
    "myl2", "myl3", "pkp2", "prkag2", "rbm20", "scn5a", "tmem43", "tnnc1", "tnni3",
    "tnnt2", "tpm1", "ttn"
  ))
  if (!is.data.frame(data) || !all(required %in% names(data))) .gene_class_stop()
  valid <- vapply(data[required], function(value) {
    (is.logical(value) || (is.numeric(value) && !is.object(value))) &&
      !anyNA(value) && all(value %in% c(0, 1))
  }, logical(1))
  if (!all(valid)) .gene_class_stop()
  for (class_name in names(maps)) {
    fields <- paste0("carrier_", maps[[class_name]])
    data[[class_name]] <- as.integer(rowSums(data[fields]) > 0)
  }
  data
}

.clean_lr_chisq <- function(additive_loglik, interaction_loglik,
                            negative_tolerance = 1e-10) {
  values <- c(additive_loglik, interaction_loglik, negative_tolerance)
  if (!is.numeric(values) || length(values) != 3L || any(!is.finite(values)) ||
      negative_tolerance < 0) {
    stop("MODEL_FIT", call. = FALSE)
  }
  statistic <- 2 * (interaction_loglik - additive_loglik)
  if (statistic < -negative_tolerance) stop("MODEL_FIT", call. = FALSE)
  if (statistic < 0) statistic <- 0
  as.double(statistic)
}

.fit_continuous_interaction_pair <- function(d, analysis, outcome_label, stratum_label) {
  fit_one <- function(interaction) {
    tryCatch(
      withCallingHandlers(
        if (interaction) {
          survival::coxph(
            survival::Surv(entry, stop, status == 1) ~ exposure * pgs_z + sex_at_birth,
            data = d, ties = "efron", singular.ok = TRUE, na.action = na.fail,
            model = FALSE, x = TRUE, y = TRUE,
            control = survival::coxph.control(timefix = TRUE)
          )
        } else {
          survival::coxph(
            survival::Surv(entry, stop, status == 1) ~ exposure + pgs_z + sex_at_birth,
            data = d, ties = "efron", singular.ok = TRUE, na.action = na.fail,
            model = FALSE, x = TRUE, y = TRUE,
            control = survival::coxph.control(timefix = TRUE)
          )
        },
        warning = function(w) stop("MODEL_FIT", call. = FALSE)
      ),
      error = function(e) .model_stop("MODEL_FIT", analysis, outcome_label, stratum_label)
    )
  }
  list(additive = fit_one(FALSE), interaction = fit_one(TRUE))
}

.interaction_lrt <- function(pair, added_terms, expected_df, analysis,
                             outcome_label, stratum_label) {
  additive <- pair$additive
  interaction <- pair$interaction
  valid <- !is.null(additive$x) && !is.null(interaction$x) &&
    !is.null(additive$y) && !is.null(interaction$y) &&
    nrow(additive$x) == nrow(interaction$x) && identical(additive$y, interaction$y) &&
    all(colnames(additive$x) %in% colnames(interaction$x)) &&
    setequal(setdiff(colnames(interaction$x), colnames(additive$x)), added_terms)
  additive_likelihood <- logLik(additive)
  interaction_likelihood <- logLik(interaction)
  degrees <- attr(interaction_likelihood, "df") - attr(additive_likelihood, "df")
  if (!valid || !identical(as.integer(degrees), as.integer(expected_df))) {
    .model_stop("MODEL_FIT", analysis, outcome_label, stratum_label)
  }
  statistic <- tryCatch(
    .clean_lr_chisq(as.numeric(additive_likelihood), as.numeric(interaction_likelihood)),
    error = function(e) .model_stop("MODEL_FIT", analysis, outcome_label, stratum_label)
  )
  c(statistic = statistic,
    p_value = pchisq(statistic, as.double(expected_df), lower.tail = FALSE))
}

fit_continuous_interaction <- function(data, outcome_col, diagnosis_age_col,
                                       pgs_z_col,
                                       exposure_col = "carrier_any_cm",
                                       any_carrier_col = NULL,
                                       outcome_label, stratum_label = "Overall") {
  analysis <- "carrier_by_pgs_interaction"
  .validate_public_labels(outcome_label, stratum_label,
                          c(exposure_col, pgs_z_col), analysis)
  d <- .prepare_cox_frame(data, outcome_col, diagnosis_age_col, exposure_col,
    pgs_z_col, any_carrier_col, analysis, outcome_label, stratum_label)
  pair <- .fit_continuous_interaction_pair(d, analysis, outcome_label, stratum_label)
  lrt <- .interaction_lrt(pair, "exposure:pgs_z", 1L, analysis,
                          outcome_label, stratum_label)
  result <- data.frame(
    outcome = outcome_label,
    stratum = stratum_label,
    exposure = exposure_col,
    model = analysis,
    interaction_scale = "continuous_z",
    df = 1.0,
    lr_chisq = as.double(lrt[["statistic"]]),
    lrt_p = as.double(lrt[["p_value"]]),
    stringsAsFactors = FALSE
  )
  row.names(result) <- NULL
  result
}

fit_spline_interaction <- function(data, outcome_col, diagnosis_age_col,
                                   pgs_percentile_col,
                                   exposure_col = "carrier_any_cm",
                                   any_carrier_col = NULL,
                                   outcome_label, stratum_label = "Overall",
                                   reference_percentile = 50,
                                   contrast_percentile = 95,
                                   include_departure = TRUE) {
  analysis <- "carrier_by_pgs_interaction"
  points <- c(reference_percentile, contrast_percentile)
  if (!is.numeric(points) || length(points) != 2L || anyNA(points) ||
      any(!is.finite(points)) || !is.logical(include_departure) ||
      length(include_departure) != 1L || is.na(include_departure)) {
    .model_stop("MODEL_FIT", analysis, outcome_label, stratum_label)
  }
  d <- .prepare_percentile_frame(data, outcome_col, diagnosis_age_col,
    pgs_percentile_col, exposure_col, any_carrier_col, analysis,
    outcome_label, stratum_label)
  spline <- tryCatch(make_rcs_basis(d$pgs_percentile, points),
    error = function(e) .model_stop("MODEL_FIT", analysis, outcome_label, stratum_label))
  d$pgs_rcs_1 <- spline$basis[, 1L]
  d$pgs_rcs_2 <- spline$basis[, 2L]
  pair <- list(
    additive = .fit_percentile_cox(d, FALSE, TRUE, analysis, outcome_label, stratum_label),
    interaction = .fit_percentile_cox(d, TRUE, TRUE, analysis, outcome_label, stratum_label)
  )
  added_terms <- c("exposure:pgs_rcs_1", "exposure:pgs_rcs_2")
  lrt <- .interaction_lrt(pair, added_terms, 2L, analysis,
                          outcome_label, stratum_label)

  departure <- list(log_hr = NA_real_, std_error = NA_real_, hazard_ratio = NA_real_,
                    conf_low = NA_real_, conf_high = NA_real_)
  direction <- NA_character_
  if (include_departure) {
    components <- .contrast_model_components(pair$interaction,
      c("exposure", spline$basis_names, added_terms), analysis, outcome_label, stratum_label)
    vector_at <- function(carrier, row) {
      vector <- setNames(rep(0, length(components$beta)), names(components$beta))
      vector["exposure"] <- carrier
      vector[spline$basis_names] <- spline$at_basis[row, ] - spline$at_basis[1L, ]
      vector[added_terms] <- carrier * spline$at_basis[row, ]
      vector
    }
    departure_vector <- vector_at(1, 2L) - vector_at(1, 1L) - vector_at(0, 2L)
    departure <- linear_contrast_ci(components$beta, components$covariance,
                                    departure_vector, "departure_95_vs_50")
    direction <- if (departure$log_hr > 0) "super-additive" else "sub-additive"
  }

  result <- data.frame(
    outcome = outcome_label,
    stratum = stratum_label,
    exposure = exposure_col,
    model = analysis,
    interaction_scale = "three_knot_percentile_spline",
    df = 2.0,
    lr_chisq = as.double(lrt[["statistic"]]),
    lrt_p = as.double(lrt[["p_value"]]),
    knot_1 = spline$knots[1L],
    knot_2 = spline$knots[2L],
    knot_3 = spline$knots[3L],
    departure_log_hr = as.double(departure$log_hr),
    departure_se = as.double(departure$std_error),
    departure_ratio = as.double(departure$hazard_ratio),
    departure_low = as.double(departure$conf_low),
    departure_high = as.double(departure$conf_high),
    departure_direction = direction,
    stringsAsFactors = FALSE
  )
  row.names(result) <- NULL
  result
}
