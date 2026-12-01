.synthetic_paths <- function(path) file.path(path, c("synthetic_cohort.rds", "synthetic_metadata.rds"))

.file_md5 <- function(paths) unname(tools::md5sum(paths))

.support_ok <- function(frame, exposure, event = "event", roles = "all") {
  exposed <- frame[[exposure]] == 1L
  reference <- frame[[exposure]] == 0L
  if (roles == "fixed_age") return(nrow(frame) > 20L && sum(frame[[event]] == 1L) > 20L)
  nrow(frame) > 40L && any(exposed) && any(reference) && sum(exposed & frame[[event]] == 1L) > 20L &&
    sum(reference & frame[[event]] == 1L) > 20L && sum(exposed) > 20L && sum(reference) > 20L
}

.primary_coverage <- function(data, spec) {
  strata <- c(Overall = NA_character_, European = "eur", African = "afr",
              `Admixed American` = "amr")
  families <- if (spec$outcome == "Arrhythmia") "carrier" else
    c("carrier", "joint", "percentile", "continuous", "spline")
  do.call(rbind, lapply(names(strata), function(stratum) do.call(rbind, lapply(families,
    function(family) data.frame(kind = "primary", outcome = spec$outcome,
      stratum = stratum, arm = family, exposure = spec$carrier_field,
      stringsAsFactors = FALSE)))))
}

test_synthetic_data <- function() {
  script <- file.path(root, "scripts", "generate_synthetic_data.R")
  if (file.exists(script)) source(script, local = .GlobalEnv)
  base <- file.path(tempdir(), "task10-synthetic")
  unlink(base, recursive = TRUE)
  dir.create(base)
  a <- file.path(base, "a")
  b <- file.path(base, "b")
  c <- file.path(base, "c")
  generate_synthetic_cohort(104729L, 6000L, a)
  generate_synthetic_cohort(104729L, 6000L, b)
  generate_synthetic_cohort(104723L, 6000L, c)
  paths_a <- .synthetic_paths(a)
  paths_b <- .synthetic_paths(b)
  paths_c <- .synthetic_paths(c)
  data <- readRDS(paths_a[1L])
  metadata <- readRDS(paths_a[2L])

  assert_identical(.file_md5(paths_a), .file_md5(paths_b),
                   "same seed and n produce byte-identical files")
  assert_identical(data, readRDS(paths_b[1L]), "same seed and n produce identical data")
  assert_true(!identical(.file_md5(paths_a)[1L], .file_md5(paths_c)[1L]),
              "different seeds change cohort bytes")

  analyses <- c(model_spec$outcome, "entry", "relatedness", "scn5a", "gene_class",
                "dcm_definition", "cardiometabolic", "pc_adjustment", "code_threshold")
  assert_identical(validate_model_input(data, metadata, model_spec, analyses), invisible(TRUE),
                   "generated cohort satisfies complete input contract")
  assert_identical(levels(data$sex_at_birth), c("reference", "comparison"),
                   "ordered sex levels are canonical")
  assert_true(is.ordered(data$sex_at_birth), "sex factor is ordered")
  assert_true(all(data$genetic_ancestry %in% c("eur", "afr", "amr")),
              "ancestry uses three public codes")
  assert_true(all(data$first_ehr_age < data$enroll_age &
                  data$enroll_age < data$last_ehr_age &
                  data$enroll_age < data$cdr_cutoff_age &
                  data$first_ehr_age < data$followup_age),
              "age relationships are valid")

  genes <- paste0("carrier_", c("actc1", "bag3", "des", "dsc2", "dsg2", "dsp", "flnc",
    "lmna", "mybpc3", "myh7", "myl2", "myl3", "pkp2", "prkag2", "rbm20", "scn5a",
    "tmem43", "tnnc1", "tnni3", "tnnt2", "tpm1", "ttn"))
  classes <- c("class_ttn", "class_sarcomeric", "class_desmosomal", "class_other_dcm")
  assert_true(all(c(genes, classes) %in% names(data)), "all gene and class fields are present")
  derived <- make_gene_class_flags(data)
  assert_true(all(vapply(classes, function(field) identical(data[[field]], derived[[field]]), logical(1))),
              "class flags equal fixed gene maps")
  assert_true(all((rowSums(data[genes]) > 0) == (data$carrier_any_cm == 1L)),
              "any-carrier flag equals gene-carrier union")
  assert_true(all(data$scn5a_only == as.integer(data$carrier_scn5a == 1L & rowSums(data[setdiff(genes, "carrier_scn5a")]) == 0L)),
              "SCN5A-only flag is internally consistent")

  outcome_fields <- model_spec$outcome_field
  age_fields <- model_spec$age_field
  count_fields <- model_spec$code_count_field
  assert_true(all(vapply(seq_len(nrow(model_spec)), function(i) {
    event <- data[[outcome_fields[i]]]
    age <- data[[age_fields[i]]]
    count <- data[[count_fields[i]]]
    all((event == 1L) == (count > 0L)) && all(!is.na(age[event == 1L])) &&
      all(is.na(age[event == 0L])) && all(count %in% 0:4)
  }, logical(1))), "event ages and code counts agree with outcomes")
  assert_true(all(data$outcome_nihf <= data$outcome_achf) &&
                all(data$outcome_dcm <= data$outcome_nicm) &&
                all(data$outcome_hcm <= data$outcome_nicm) &&
                all(data$age_achf[data$outcome_nihf == 1L] <= data$age_nihf_or_hf[data$outcome_nihf == 1L]) &&
                all(data$age_nicm[data$outcome_dcm == 1L] <= data$age_dcm[data$outcome_dcm == 1L]) &&
                all(data$age_nicm[data$outcome_hcm == 1L] <= data$age_hcm[data$outcome_hcm == 1L]),
              "subtype outcomes imply parent outcomes with valid timing")
  assert_true(all(vapply(c("pgs_hf_percentile", "pgs_dcm_percentile", "pgs_hcm_percentile"),
                         function(field) all(data[[field]] > 0 & data[[field]] < 100), logical(1))),
              "PGS percentiles are interior to public range")
  assert_true(all(vapply(paste0("PC", 1:16), function(field) stats::sd(data[[field]]) > 1e-8,
                         logical(1))), "all PCs vary overall")

  primary_matrix <- do.call(rbind, lapply(seq_len(nrow(model_spec)), function(i) {
    .primary_coverage(data, model_spec[i, ])
  }))
  class_matrix <- expand.grid(kind = "class", outcome = c("ACHF", "NIHF", "NICM"),
    stratum = c("Overall", "European", "African", "Admixed American"),
    arm = c("continuous", "spline"),
    exposure = c("class_ttn", "class_sarcomeric", "class_desmosomal", "class_other_dcm"),
    stringsAsFactors = FALSE)
  fixed_age_matrix <- expand.grid(kind = "fixed_age", outcome = c("ACHF", "NIHF", "NICM"),
    stratum = c("Overall", "European", "African", "Admixed American"),
    arm = c("km", "aalen_johansen"), exposure = "carrier_any_cm", stringsAsFactors = FALSE)
  sensitivity_matrix <- rbind(
    expand.grid(kind = "sensitivity", outcome = c("ACHF", "NIHF", "NICM"),
      stratum = "Overall", arm = c("relatedness_excluded", "scn5a_only_excluded",
        "unadjusted", "cardiometabolic_adjusted"), stringsAsFactors = FALSE),
    expand.grid(kind = "sensitivity", outcome = c("ACHF", "NIHF", "NICM", "Arrhythmia"),
      stratum = c("Overall", "European", "African", "Admixed American"),
      arm = c("carrier_only_without_pcs", "carrier_only_with_pcs"), stringsAsFactors = FALSE),
    expand.grid(kind = "sensitivity", outcome = c("ACHF", "NIHF", "NICM"),
      stratum = c("Overall", "European", "African", "Admixed American"),
      arm = c("joint_without_pcs", "joint_with_pcs"), stringsAsFactors = FALSE),
    expand.grid(kind = "sensitivity", outcome = model_spec$outcome[model_spec$outcome != "Arrhythmia"],
      stratum = "Overall", arm = c("minimum_1_code", "minimum_2_codes", "minimum_3_codes"),
      stringsAsFactors = FALSE),
    expand.grid(kind = "sensitivity", outcome = c("ACHF", "NIHF", "NICM"),
      stratum = "Overall", arm = c("primary_first_ehr", "incident_enrollment",
        "primary_cdr_censored", "all_ehr_enrollment", "all_ehr_cdr_censored"),
      stringsAsFactors = FALSE),
    data.frame(kind = "sensitivity", outcome = "DCM", stratum = "Overall",
      arm = c("primary_full_window", "primary_post_2015", "i420_post_2015"),
      stringsAsFactors = FALSE))
  coverage <- rbind(primary_matrix, class_matrix, fixed_age_matrix,
                    transform(sensitivity_matrix, exposure = "carrier_any_cm"))
  expected_coverage_rows <- 325L
  assert_identical(nrow(coverage), expected_coverage_rows,
                   "coverage matrix has every required model stratum and arm")
  assert_identical(sum(coverage$outcome == "DCM" & coverage$kind == "primary" &
                         coverage$exposure == "carrier_dcm"), 20L,
                   "DCM primary matrix uses carrier_dcm")
  assert_identical(sum(coverage$outcome == "HCM" & coverage$kind == "primary" &
                         coverage$exposure == "carrier_hcm"), 20L,
                   "HCM primary matrix uses carrier_hcm")
  assert_true(all(coverage$exposure[coverage$kind == "primary" &
    coverage$outcome %in% c("ACHF", "NIHF", "NICM", "Arrhythmia")] == "carrier_any_cm"),
    "primary outcome matrix uses carrier_any_cm")

  coverage_ok <- vapply(seq_len(nrow(coverage)), function(i) {
    row <- coverage[i, ]
    spec <- model_spec[model_spec$outcome == row$outcome, , drop = FALSE]
    d <- data
    code <- c(European = "eur", African = "afr", `Admixed American` = "amr")[row$stratum]
    if (!is.na(code)) d <- d[d$genetic_ancestry == code, , drop = FALSE]
    if (row$kind %in% c("primary", "class")) {
      fit_error <- capture_error({
        if (row$arm == "carrier") fit_carrier_cox(d, spec$outcome_field, spec$age_field,
          row$exposure, if (row$outcome %in% c("DCM", "HCM")) "carrier_any_cm" else NULL,
          row$outcome, row$stratum)
        if (row$arm == "joint") fit_joint_cox(d, spec$outcome_field, spec$age_field,
          spec$pgs_z_field, row$exposure,
          if (row$outcome %in% c("DCM", "HCM")) "carrier_any_cm" else NULL,
          row$outcome, row$stratum)
        if (row$arm == "percentile") fit_percentile_contrasts(d, spec$outcome_field,
          spec$age_field, spec$pgs_percentile_field, row$exposure,
          if (row$outcome %in% c("DCM", "HCM")) "carrier_any_cm" else NULL,
          row$outcome, row$stratum)
        if (row$arm == "continuous") fit_continuous_interaction(d, spec$outcome_field,
          spec$age_field, spec$pgs_z_field, row$exposure,
          if (row$outcome %in% c("DCM", "HCM")) "carrier_any_cm" else NULL,
          row$outcome, row$stratum)
        if (row$arm == "spline") fit_spline_interaction(d, spec$outcome_field,
          spec$age_field, spec$pgs_percentile_field, row$exposure,
          if (row$outcome %in% c("DCM", "HCM")) "carrier_any_cm" else NULL,
          row$outcome, row$stratum)
      })
      frame <- .prepare_cox_frame(d, spec$outcome_field, spec$age_field, row$exposure,
        if (row$arm %in% c("joint", "continuous")) spec$pgs_z_field else NULL,
        if (row$outcome %in% c("DCM", "HCM")) "carrier_any_cm" else NULL,
        "coverage", row$outcome, row$stratum)
      frame$event <- frame$status == 1L
      frame[[row$exposure]] <- frame$exposure
      return(is.null(fit_error) && .support_ok(frame, row$exposure))
    }

    if (row$kind == "fixed_age") {
      fit_error <- capture_error(if (row$arm == "km") {
        estimate_km_at_ages(d, spec$outcome_field, spec$age_field, row$outcome, row$stratum,
          population_col = "carrier_any_cm", population_value = 1L)
      } else {
        estimate_aalen_johansen_at_ages(d, spec$outcome_field, spec$age_field, row$outcome,
          row$stratum, population_col = "carrier_any_cm", population_value = 1L)
      })
      frame <- make_survival_frame(d[d$carrier_any_cm == 1L, ], spec$outcome_field, spec$age_field)
      frame$event <- frame$status == 1L
      return(is.null(fit_error) && .support_ok(frame, "carrier_any_cm", roles = "fixed_age"))
    }

    frame <- NULL
    if (row$arm %in% c("primary_first_ehr", "incident_enrollment", "primary_cdr_censored",
                       "all_ehr_enrollment", "all_ehr_cdr_censored")) {
      eligibility <- if (grepl("^all_ehr", row$arm)) "all_ehr" else "primary"
      frame <- make_penetrance_frame(d[d$carrier_any_cm == 1L, ], spec$outcome_field,
        spec$age_field, row$arm, eligibility)
      return(.support_ok(frame, "carrier_any_cm", roles = "fixed_age"))
    } else if (row$arm == "relatedness_excluded") {
      frame <- .prepare_cox_frame(d[d$relatedness_flag == 0L, ], spec$outcome_field,
        spec$age_field, "carrier_any_cm", analysis = "coverage", outcome_label = row$outcome,
        stratum_label = row$stratum); frame$event <- frame$status == 1L
    } else if (row$arm == "scn5a_only_excluded") {
      frame <- .prepare_cox_frame(d[d$scn5a_only == 0L, ], spec$outcome_field,
        spec$age_field, "carrier_any_cm", analysis = "coverage", outcome_label = row$outcome,
        stratum_label = row$stratum); frame$event <- frame$status == 1L
    } else if (grepl("_pcs$", row$arm)) {
      frame <- .prepare_pc_frame(d, spec$outcome_field, spec$age_field, row$outcome,
        if (grepl("^carrier_only", row$arm)) "carrier_only" else "joint", spec$pgs_z_field,
        row$stratum); frame$event <- frame$status == 1L; frame$carrier_any_cm <- frame$exposure
    } else if (grepl("^minimum_", row$arm)) {
      threshold <- match(row$arm, c("minimum_1_code", "minimum_2_codes", "minimum_3_codes"))
      d$.qualified <- d[[spec$outcome_field]] == 1L & d[[spec$code_count_field]] >= threshold
      frame <- .prepare_cox_frame(d, ".qualified", spec$age_field, "carrier_any_cm",
        analysis = "coverage", outcome_label = row$outcome, stratum_label = row$stratum)
      frame$event <- frame$status == 1L
    } else if (row$arm %in% c("unadjusted", "cardiometabolic_adjusted")) {
      frame <- make_penetrance_frame(d, spec$outcome_field, spec$age_field,
        "incident_enrollment", "primary"); frame$event <- frame$event == 1L
    } else {
      dd <- if (row$arm == "primary_full_window") d else d[d$post_2015_ehr == 1L, ]
      flag <- if (row$arm == "i420_post_2015") "outcome_dcm_i420" else "outcome_dcm"
      age <- if (row$arm == "i420_post_2015") "age_dcm_i420" else "age_dcm"
      frame <- .prepare_cox_frame(dd, flag, age, "carrier_any_cm", "pgs_dcm_z",
        analysis = "coverage", outcome_label = "DCM", stratum_label = "Overall")
      frame$event <- frame$status == 1L
    }
    .support_ok(frame, "carrier_any_cm")
  }, logical(1))
  .test_state$failed_coverage <- coverage[!coverage_ok, c("kind", "outcome", "stratum", "arm", "exposure")]
  assert_true(all(coverage_ok), "every coverage row has fit and four support roles above floor")

  arm_error <- capture_error(run_required_sensitivities(data, metadata, model_spec))
  assert_identical(arm_error, NULL, "all Task 9 sensitivity arms fit")
  primary_error <- capture_error({
    for (i in seq_len(nrow(model_spec))) {
      spec <- model_spec[i, ]
      fit_carrier_cox(data, spec$outcome_field, spec$age_field,
        exposure_col = spec$carrier_field, any_carrier_col = if (spec$outcome %in% c("DCM", "HCM")) "carrier_any_cm" else NULL,
        outcome_label = spec$outcome)
      if (spec$outcome != "Arrhythmia") {
        fit_joint_cox(data, spec$outcome_field, spec$age_field, spec$pgs_z_field,
          exposure_col = spec$carrier_field, any_carrier_col = if (spec$outcome %in% c("DCM", "HCM")) "carrier_any_cm" else NULL,
          outcome_label = spec$outcome)
        fit_percentile_contrasts(data, spec$outcome_field, spec$age_field,
          spec$pgs_percentile_field, exposure_col = spec$carrier_field,
          any_carrier_col = if (spec$outcome %in% c("DCM", "HCM")) "carrier_any_cm" else NULL,
          outcome_label = spec$outcome)
        fit_continuous_interaction(data, spec$outcome_field, spec$age_field, spec$pgs_z_field,
          exposure_col = spec$carrier_field, any_carrier_col = if (spec$outcome %in% c("DCM", "HCM")) "carrier_any_cm" else NULL,
          outcome_label = spec$outcome)
        fit_spline_interaction(data, spec$outcome_field, spec$age_field,
          spec$pgs_percentile_field, exposure_col = spec$carrier_field,
          any_carrier_col = if (spec$outcome %in% c("DCM", "HCM")) "carrier_any_cm" else NULL,
          outcome_label = spec$outcome)
      }
    }
    estimate_km_at_ages(data, "outcome_achf", "age_achf", "ACHF")
    estimate_aalen_johansen_at_ages(data, "outcome_achf", "age_achf", "ACHF")
  })
  assert_identical(primary_error, NULL, "all primary model families fit")

  raw <- c(readBin(paths_a[1L], "raw", file.info(paths_a[1L])$size),
           readBin(paths_a[2L], "raw", file.info(paths_a[2L])$size))
  text <- paste(rawToChar(raw[raw >= 32 & raw <= 126], multiple = TRUE), collapse = "")
  forbidden <- c("413843", "229380", "workspace", "home/jupyter", "OneDrive",
                 "hazard ratio", "p_value", "2026-")
  assert_true(!any(vapply(forbidden, grepl, logical(1), x = text, fixed = TRUE)),
              "generated files contain no real anchors paths users or timestamps")
  assert_true(!any(grepl("^(person|participant|patient|subject)[-_]?[0-9]+$", data$subject_id,
                         ignore.case = TRUE)), "synthetic IDs do not resemble participant identifiers")
  assert_true(!any(vapply(data, inherits, logical(1), what = c("coxph", "survfit"))),
              "generated cohort contains no serialized model objects")

  failed <- file.path(base, "failed")
  failure <- capture_error(generate_synthetic_cohort(1L, 20L, failed))
  assert_true(identical(failure, "SYNTHETIC_INPUT") && !dir.exists(failed),
              "induced failure leaves no partial output")
  missing_parent <- file.path(base, "missing-parent", "failed")
  failure <- capture_error(withCallingHandlers(
    generate_synthetic_cohort(1L, 1000L, missing_parent),
    warning = function(w) invokeRestart("muffleWarning")))
  assert_true(identical(failure, "SYNTHETIC_INPUT") &&
                !dir.exists(file.path(base, "missing-parent")),
              "filesystem failure is stable and leaves no partial output")
}
