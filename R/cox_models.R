.model_stop <- function(code, analysis, outcome, stratum = "Overall") {
  safe_outcomes <- c("ACHF", "NIHF", "NICM", "DCM", "HCM", "Arrhythmia")
  safe_strata <- c("Overall", "European", "African", "Admixed American")
  if (!is.character(outcome) || length(outcome) != 1L ||
      is.na(outcome) || !outcome %in% safe_outcomes) outcome <- "INVALID"
  if (!is.character(stratum) || length(stratum) != 1L ||
      is.na(stratum) || !stratum %in% safe_strata) stratum <- "INVALID"
  stop(sprintf("%s: %s/%s/%s", code, analysis, outcome, stratum), call. = FALSE)
}

.validate_public_labels <- function(outcome, stratum, terms, analysis) {
  safe_outcomes <- c("ACHF", "NIHF", "NICM", "DCM", "HCM", "Arrhythmia")
  safe_strata <- c("Overall", "European", "African", "Admixed American")
  safe_terms <- c("carrier_any_cm", "carrier_dcm", "carrier_hcm", "carrier_acm",
                  "class_ttn", "class_sarcomeric", "class_desmosomal",
                  "class_other_dcm", "pgs_hf_z", "pgs_dcm_z", "pgs_hcm_z")
  valid <- is.character(outcome) && length(outcome) == 1L && !is.na(outcome) &&
    outcome %in% safe_outcomes && is.character(stratum) && length(stratum) == 1L &&
    !is.na(stratum) && stratum %in% safe_strata && is.character(terms) &&
    length(terms) > 0L && !anyNA(terms) && all(terms %in% safe_terms)
  if (!valid) .model_stop("MODEL_FIT", analysis, outcome, stratum)
}

.prepare_cox_frame <- function(data, outcome_col, diagnosis_age_col,
                               exposure_col, pgs_z_col = NULL,
                               any_carrier_col = NULL, analysis,
                               outcome_label, stratum_label) {
  required <- c(outcome_col, diagnosis_age_col, exposure_col, "eligible_primary",
                "sex_at_birth", "first_ehr_age", "followup_age", "death_age",
                pgs_z_col, any_carrier_col)
  if (!is.data.frame(data) || any(!nzchar(required)) ||
      !all(required %in% names(data))) {
    .model_stop("MODEL_FIT", analysis, outcome_label, stratum_label)
  }
  eligible <- data$eligible_primary
  if (!(is.logical(eligible) || (is.numeric(eligible) && !is.object(eligible))) ||
      anyNA(eligible) || !all(eligible %in% c(0, 1))) {
    .model_stop("MODEL_FIT", analysis, outcome_label, stratum_label)
  }

  d <- data
  if (!is.null(any_carrier_col)) {
    keep <- d[[exposure_col]] == 1 | d[[any_carrier_col]] == 0
    d <- d[!is.na(keep) & keep, , drop = FALSE]
  }
  if (!is.null(pgs_z_col)) {
    pgs <- d[[pgs_z_col]]
    if (!is.numeric(pgs) || is.object(pgs) || any(!is.na(pgs) & !is.finite(pgs))) {
      .model_stop("MODEL_NONFINITE", analysis, outcome_label, stratum_label)
    }
    d <- d[!is.na(pgs), , drop = FALSE]
  }

  d <- tryCatch(
    make_survival_frame(d, outcome_col, diagnosis_age_col),
    error = function(e) .model_stop("MODEL_FIT", analysis, outcome_label, stratum_label)
  )
  d <- d[!is.na(d$sex_at_birth) & d$stop - d$entry > 1e-6, , drop = FALSE]
  d <- d[!is.na(d$eligible_primary) & d$eligible_primary == 1, , drop = FALSE]
  if (!nrow(d)) .model_stop("MODEL_EMPTY_FRAME", analysis, outcome_label, stratum_label)
  if (!any(d$status == 1L)) {
    .model_stop("MODEL_NO_EVENT", analysis, outcome_label, stratum_label)
  }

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
  if (!is.null(pgs_z_col)) d$pgs_z <- as.double(d[[pgs_z_col]])
  d
}

.fit_cox <- function(d, joint, keep_xy, analysis, outcome_label, stratum_label) {
  fit <- tryCatch(
    withCallingHandlers(
      if (joint && keep_xy) {
        survival::coxph(
          survival::Surv(entry, stop, status == 1) ~ exposure + pgs_z + sex_at_birth,
          data = d, ties = "efron", singular.ok = TRUE, na.action = na.fail,
          model = FALSE, x = TRUE, y = TRUE,
          control = survival::coxph.control(timefix = TRUE)
        )
      } else if (joint) {
        survival::coxph(
          survival::Surv(entry, stop, status == 1) ~ exposure + pgs_z + sex_at_birth,
          data = d, ties = "efron", singular.ok = TRUE, na.action = na.fail,
          model = FALSE, x = FALSE, y = FALSE,
          control = survival::coxph.control(timefix = TRUE)
        )
      } else {
        survival::coxph(
          survival::Surv(entry, stop, status == 1) ~ exposure + sex_at_birth,
          data = d, ties = "efron", singular.ok = TRUE, na.action = na.fail,
          model = FALSE, x = FALSE, y = FALSE,
          control = survival::coxph.control(timefix = TRUE)
        )
      },
      warning = function(w) stop("MODEL_FIT", call. = FALSE)
    ),
    error = function(e) .model_stop("MODEL_FIT", analysis, outcome_label, stratum_label)
  )
  fit
}

.coefficient_rows <- function(fit, target_terms, public_terms, model,
                              outcome_label, stratum_label, analysis) {
  table <- tryCatch(summary(fit)$coefficients,
                    error = function(e) .model_stop("MODEL_FIT", analysis,
                                                     outcome_label, stratum_label))
  if (!all(target_terms %in% rownames(table)) || anyNA(coef(fit)[target_terms])) {
    .model_stop("MODEL_ALIASED_TERM", analysis, outcome_label, stratum_label)
  }
  beta <- as.double(table[target_terms, "coef"])
  se <- as.double(table[target_terms, "se(coef)"])
  p <- as.double(table[target_terms, "Pr(>|z|)"])
  derived <- c(exp(beta), exp(beta - 1.96 * se), exp(beta + 1.96 * se))
  if (any(!is.finite(c(beta, se, p, derived))) || any(se <= 0)) {
    .model_stop("MODEL_NONFINITE", analysis, outcome_label, stratum_label)
  }
  data.frame(
    outcome = rep(outcome_label, length(target_terms)),
    stratum = rep(stratum_label, length(target_terms)),
    model = rep(model, length(target_terms)),
    term = public_terms,
    log_hr = beta,
    std_error = se,
    hazard_ratio = exp(beta),
    conf_low = exp(beta - 1.96 * se),
    conf_high = exp(beta + 1.96 * se),
    p_value = p,
    stringsAsFactors = FALSE
  )
}

fit_carrier_cox <- function(data, outcome_col, diagnosis_age_col,
                            exposure_col = "carrier_any_cm", any_carrier_col = NULL,
                            outcome_label, stratum_label = "Overall") {
  analysis <- "carrier_cox"
  .validate_public_labels(outcome_label, stratum_label, exposure_col, analysis)
  d <- .prepare_cox_frame(data, outcome_col, diagnosis_age_col, exposure_col,
    any_carrier_col = any_carrier_col, analysis = analysis,
    outcome_label = outcome_label, stratum_label = stratum_label)
  fit <- .fit_cox(d, FALSE, FALSE, analysis, outcome_label, stratum_label)
  .coefficient_rows(fit, "exposure", exposure_col, analysis,
                    outcome_label, stratum_label, analysis)
}

fit_joint_cox <- function(data, outcome_col, diagnosis_age_col, pgs_z_col,
                          exposure_col = "carrier_any_cm", any_carrier_col = NULL,
                          outcome_label, stratum_label = "Overall") {
  analysis <- "joint_continuous_pgs_cox"
  .validate_public_labels(outcome_label, stratum_label,
                          c(exposure_col, pgs_z_col), analysis)
  d <- .prepare_cox_frame(data, outcome_col, diagnosis_age_col, exposure_col,
    pgs_z_col, any_carrier_col, analysis, outcome_label, stratum_label)
  fit <- .fit_cox(d, TRUE, FALSE, analysis, outcome_label, stratum_label)
  .coefficient_rows(fit, c("exposure", "pgs_z"), c(exposure_col, pgs_z_col), analysis,
                    outcome_label, stratum_label, analysis)
}

run_ph_diagnostics <- function(data, outcome_col, diagnosis_age_col, pgs_z_col,
                               outcome_label) {
  analysis <- "joint_continuous_pgs_cox"
  .validate_public_labels(outcome_label, "Overall",
                          c("carrier_any_cm", pgs_z_col), analysis)
  d <- .prepare_cox_frame(data, outcome_col, diagnosis_age_col, "carrier_any_cm",
    pgs_z_col, analysis = analysis, outcome_label = outcome_label,
    stratum_label = "Overall")
  fit <- .fit_cox(d, TRUE, TRUE, analysis, outcome_label, "Overall")
  .coefficient_rows(fit, c("exposure", "pgs_z"), c("carrier_any_cm", pgs_z_col),
                    analysis, outcome_label, "Overall", analysis)
  diagnostics <- tryCatch(survival::cox.zph(fit),
    error = function(e) .model_stop("MODEL_FIT", analysis, outcome_label, "Overall"))
  table <- diagnostics$table
  values <- c(table[, "chisq"], table[, "df"], table[, "p"])
  if (any(!is.finite(values))) {
    .model_stop("MODEL_NONFINITE", analysis, outcome_label, "Overall")
  }
  terms <- rownames(table)
  terms[terms == "exposure"] <- "carrier_any_cm"
  terms[terms == "pgs_z"] <- pgs_z_col
  data.frame(
    outcome = rep(outcome_label, nrow(table)),
    model = rep(analysis, nrow(table)),
    term = terms,
    chisq = as.double(table[, "chisq"]),
    df = as.double(table[, "df"]),
    p_value = as.double(table[, "p"]),
    stringsAsFactors = FALSE
  )
}
