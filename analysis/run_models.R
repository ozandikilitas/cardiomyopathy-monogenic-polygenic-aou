#!/usr/bin/env Rscript

.runner_exit <- function(code, status) {
  cat(code, "\n", sep = "", file = stderr())
  quit(save = "no", status = status, runLast = FALSE)
}

.parse_runner_args <- function(args) {
  keys <- c("--data", "--metadata", "--output")
  valid <- length(args) == 6L && all(args[c(TRUE, FALSE)] %in% keys) &&
    !anyDuplicated(args[c(TRUE, FALSE)]) && setequal(args[c(TRUE, FALSE)], keys)
  if (!valid) .runner_exit("RUNNER_ARGUMENTS", 2L)
  values <- setNames(args[c(FALSE, TRUE)], sub("^--", "", args[c(TRUE, FALSE)]))
  safe <- vapply(values, function(path) {
    is.character(path) && length(path) == 1L && !is.na(path) && nzchar(path) &&
      grepl("^/", path) && !grepl("(^|/)[.][.]($|/)|[;&|$`(){}<>\r\n]", path)
  }, logical(1))
  if (!all(safe)) .runner_exit("RUNNER_ARGUMENTS", 2L)
  values
}

.runner_root <- function() {
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(file_arg) != 1L) .runner_exit("RUNNER_SOURCE", 1L)
  normalizePath(file.path(dirname(sub("^--file=", "", file_arg)), ".."), mustWork = TRUE)
}

.bind_rows <- function(rows) {
  value <- do.call(rbind, rows)
  row.names(value) <- NULL
  value
}

.write_canonical_csv <- function(value, path) {
  con <- file(path, open = "wb")
  on.exit(close(con), add = TRUE)
  utils::write.table(value, con, sep = ",", row.names = FALSE, col.names = TRUE,
    quote = TRUE, qmethod = "double", na = "NA", eol = "\n", fileEncoding = "UTF-8")
}

.file_sha256 <- function(path) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  .sha256(paste0(paste(lines, collapse = "\n"), "\n"))
}

.make_owned_staging <- function(output) {
  parent <- dirname(output)
  if (file.exists(output) || dir.exists(output) || !dir.exists(parent)) {
    .runner_exit("RUNNER_ARGUMENTS", 2L)
  }
  prefix <- paste0(".", basename(output), ".cmp-stage-")
  for (attempt in seq_len(100L)) {
    staging <- tempfile(prefix, tmpdir = parent)
    if (!dir.create(staging, mode = "0700", showWarnings = FALSE)) next
    token <- paste(Sys.getpid(), basename(staging), sep = ":")
    marker <- file.path(staging, ".runner-owner")
    created <- tryCatch({
      con <- file(marker, open = "wx")
      writeLines(token, con, useBytes = TRUE)
      close(con)
      TRUE
    }, error = function(e) FALSE)
    if (created) return(list(path = staging, marker = marker, token = token))
    unlink(staging, recursive = TRUE)
  }
  stop("WRITE_FAILED", call. = FALSE)
}

.cleanup_owned_staging <- function(owned) {
  if (is.null(owned) || !dir.exists(owned$path) || !file.exists(owned$marker)) return(invisible(FALSE))
  token <- tryCatch(readLines(owned$marker, warn = FALSE), error = function(e) character())
  if (identical(token, owned$token)) {
    unlink(owned$path, recursive = TRUE)
    return(invisible(TRUE))
  }
  invisible(FALSE)
}

.commit_owned_staging <- function(owned, output) {
  if (!dir.exists(owned$path) || !file.exists(owned$marker)) return(invisible(FALSE))
  token <- tryCatch(readLines(owned$marker, warn = FALSE), error = function(e) character())
  if (!identical(token, owned$token)) return(invisible(FALSE))
  status <- suppressWarnings(system2("mv", shQuote(c("--update=none-fail", "--no-copy", "-T",
    owned$path, output)), stdout = FALSE, stderr = FALSE))
  invisible(identical(as.integer(status), 0L))
}

.exercise_signal_hook <- function(signal) {
  code <- if (signal == "term") "TERM" else "INT"
  status <- suppressWarnings(system2("sh", c("-c", shQuote(paste0("kill -", code, " $$"))),
    stdout = FALSE, stderr = FALSE))
  if (identical(as.integer(status), 0L)) stop("RUNNER_SIGNAL", call. = FALSE)
  stop("RUNNER_SIGNAL", call. = FALSE)
}

.run_release <- function(paths, root) {
  output <- paths[["output"]]
  owned <- .make_owned_staging(output)
  complete <- FALSE
  on.exit(if (!complete) .cleanup_owned_staging(owned), add = TRUE)
  sources <- c("config/model_spec.R", "R/input_contract.R", "R/survival_frame.R",
    "R/cox_models.R", "R/percentile_models.R", "R/interaction_models.R",
    "R/penetrance_models.R", "R/sensitivity_models.R", "R/disclosure.R")
  for (source_file in sources) source(file.path(root, source_file), local = .GlobalEnv)

  data <- readRDS(paths[["data"]])
  metadata <- readRDS(paths[["metadata"]])
  fault <- Sys.getenv("CMP_RUNNER_TEST_FAULT", unset = "")
  if (fault == "model") stop("MODEL_FIT", call. = FALSE)
  if (fault == "warning") warning("CANARY_MODEL_WARNING")
  if (fault == "condition") stop(simpleError("CANARY_MODEL_CONDITION"))
  if (fault %in% c("signal_term", "signal_int")) .exercise_signal_hook(sub("signal_", "", fault))
  analyses <- c("ACHF", "NIHF", "NICM", "DCM", "HCM", "entry", "relatedness",
    "scn5a", "gene_class", "dcm_definition", "cardiometabolic", "pc_adjustment",
    "code_threshold")
  validate_model_input(data, metadata, model_spec, analyses)
  data <- make_gene_class_flags(data)
  primary <- model_spec[match(c("ACHF", "NIHF", "NICM"), model_spec$outcome), ]

  outputs <- list()
  outputs$primary_carrier_cox <- sanitize_result(.bind_rows(lapply(seq_len(nrow(primary)), function(i) {
    s <- primary[i, ]
    fit_carrier_cox(data, s$outcome_field, s$age_field, outcome_label = s$outcome)
  })), "coefficient")
  outputs$primary_joint_cox <- sanitize_result(.bind_rows(lapply(seq_len(nrow(primary)), function(i) {
    s <- primary[i, ]
    fit_joint_cox(data, s$outcome_field, s$age_field, s$pgs_z_field, outcome_label = s$outcome)
  })), "coefficient")

  strata <- c(Overall = NA_character_, European = "eur", African = "afr",
              `Admixed American` = "amr")
  outputs$percentile_contrasts <- sanitize_result(.bind_rows(lapply(seq_len(nrow(primary)), function(i) {
    s <- primary[i, ]
    .bind_rows(lapply(names(strata), function(label) {
      d <- data
      if (!is.na(strata[[label]])) d <- d[d$genetic_ancestry == strata[[label]], , drop = FALSE]
      fit_percentile_contrasts(d, s$outcome_field, s$age_field, s$pgs_percentile_field,
        outcome_label = s$outcome, stratum_label = label)
    }))
  })), "percentile_contrasts")

  interaction_spec <- model_spec[match(c("ACHF", "NIHF", "NICM", "DCM", "HCM"),
                                       model_spec$outcome), ]
  base_continuous <- lapply(seq_len(nrow(interaction_spec)), function(i) {
    s <- interaction_spec[i, ]
    subtype <- s$outcome %in% c("DCM", "HCM")
    fit_continuous_interaction(data, s$outcome_field, s$age_field, s$pgs_z_field,
      exposure_col = s$carrier_field, any_carrier_col = if (subtype) "carrier_any_cm" else NULL,
      outcome_label = s$outcome)
  })
  base_spline <- lapply(seq_len(nrow(interaction_spec)), function(i) {
    s <- interaction_spec[i, ]
    subtype <- s$outcome %in% c("DCM", "HCM")
    fit_spline_interaction(data, s$outcome_field, s$age_field, s$pgs_percentile_field,
      exposure_col = s$carrier_field, any_carrier_col = if (subtype) "carrier_any_cm" else NULL,
      outcome_label = s$outcome, include_departure = subtype)
  })
  classes <- c("class_ttn", "class_sarcomeric", "class_desmosomal", "class_other_dcm")
  class_continuous <- unlist(lapply(seq_len(nrow(primary)), function(i) {
    s <- primary[i, ]
    lapply(classes, function(exposure) fit_continuous_interaction(data, s$outcome_field,
      s$age_field, s$pgs_z_field, exposure_col = exposure, any_carrier_col = "carrier_any_cm",
      outcome_label = s$outcome))
  }), recursive = FALSE)
  class_spline <- unlist(lapply(seq_len(nrow(primary)), function(i) {
    s <- primary[i, ]
    lapply(classes, function(exposure) fit_spline_interaction(data, s$outcome_field,
      s$age_field, s$pgs_percentile_field, exposure_col = exposure,
      any_carrier_col = "carrier_any_cm", outcome_label = s$outcome))
  }), recursive = FALSE)
  outputs$continuous_interactions <- sanitize_result(
    .bind_rows(c(base_continuous, class_continuous)), "continuous_interaction")
  outputs$spline_interactions <- sanitize_result(
    .bind_rows(c(base_spline, class_spline)), "spline_interaction")

  outputs$km_fixed_age <- sanitize_result(.bind_rows(lapply(seq_len(nrow(primary)), function(i) {
    s <- primary[i, ]
    estimate_km_at_ages(data, s$outcome_field, s$age_field, s$outcome,
      population_col = "carrier_any_cm", population_value = 1L)
  })), "km")
  outputs$aalen_johansen_fixed_age <- sanitize_result(.bind_rows(lapply(seq_len(nrow(primary)), function(i) {
    s <- primary[i, ]
    estimate_aalen_johansen_at_ages(data, s$outcome_field, s$age_field, s$outcome,
      population_col = "carrier_any_cm", population_value = 1L)
  })), "aalen_johansen")

  sensitivities <- run_required_sensitivities(data, metadata, model_spec)
  outputs$sensitivity_entry <- sensitivities$entry
  outputs$sensitivity_relatedness <- sensitivities$relatedness
  outputs$sensitivity_scn5a <- sensitivities$scn5a
  outputs$sensitivity_dcm_definition <- sensitivities$dcm_definition
  outputs$sensitivity_cardiometabolic <- sensitivities$cardiometabolic
  outputs$sensitivity_pc <- sensitivities$pc_adjustment
  outputs$sensitivity_code_threshold <- sensitivities$code_threshold

  release_metrics <- build_release_metrics(data, metadata, model_spec, outputs)
  manifest <- check_release_outputs(outputs, release_metrics, metadata$minimum_cell)
  if (any(manifest$release_status != "PASS")) stop("DISCLOSURE_WITHHOLD", call. = FALSE)
  outputs$release_manifest <- manifest

  staging <- owned$path
  for (i in seq_along(outputs)) {
    name <- names(outputs)[i]
    .write_canonical_csv(outputs[[name]], file.path(staging, paste0(name, ".csv")))
    if (fault == "write_after_first" && i == 1L) stop("WRITE_FAILED", call. = FALSE)
  }
  csv_names <- paste0(names(outputs), ".csv")
  sums <- vapply(file.path(staging, csv_names), .file_sha256, character(1))
  if (fault == "checksum") stop("WRITE_FAILED", call. = FALSE)
  writeLines(paste(sums, csv_names), file.path(staging, "OUTPUT_SHA256SUMS.txt"), sep = "\n",
             useBytes = TRUE)
  if (fault %in% c("commit_empty", "commit_populated")) {
    if (!dir.create(output)) stop("WRITE_FAILED", call. = FALSE)
    if (fault == "commit_populated") writeLines("CONCURRENT_DESTINATION", file.path(output, "sentinel.txt"))
  }
  if (!.commit_owned_staging(owned, output)) {
    stop("WRITE_FAILED", call. = FALSE)
  }
  unlink(file.path(output, ".runner-owner"))
  complete <- TRUE
  invisible(TRUE)
}

options(warn = 2, digits = 17, scipen = 999)
paths <- .parse_runner_args(commandArgs(trailingOnly = TRUE))
root <- .runner_root()
tryCatch({
  .run_release(paths, root)
  cat("RUNNER_PASS\n")
}, error = function(e) {
  .runner_exit("RUNNER_FAILED", 1L)
})
