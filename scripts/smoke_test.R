#!/usr/bin/env Rscript

.smoke_stop <- function() stop("SMOKE_FAILED", call. = FALSE)

.smoke_root <- function() {
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(file_arg) != 1L) .smoke_stop()
  normalizePath(file.path(dirname(sub("^--file=", "", file_arg)), ".."), mustWork = TRUE)
}

.smoke_files <- c(
  "primary_carrier_cox.csv", "primary_joint_cox.csv", "percentile_contrasts.csv",
  "continuous_interactions.csv", "spline_interactions.csv", "km_fixed_age.csv",
  "aalen_johansen_fixed_age.csv", "sensitivity_entry.csv",
  "sensitivity_relatedness.csv", "sensitivity_scn5a.csv",
  "sensitivity_dcm_definition.csv", "sensitivity_cardiometabolic.csv",
  "sensitivity_pc.csv", "sensitivity_code_threshold.csv", "release_manifest.csv",
  "OUTPUT_SHA256SUMS.txt"
)

.run_child <- function(script, args, stdout, stderr) {
  status <- system2("Rscript", c("--vanilla", script, args), stdout = stdout, stderr = stderr)
  if (!identical(as.integer(status), 0L)) .smoke_stop()
  invisible(TRUE)
}

.read_csv <- function(path) {
  value <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE, na.strings = "NA")
  integer_fields <- intersect(c("n_pcs_used", "minimum_codes"), names(value))
  for (field in integer_fields) value[[field]] <- as.integer(value[[field]])
  value
}

smoke_compare_outputs <- function(actual, expected, atol = 1e-8, rtol = 1e-7) {
  if (!identical(sort(list.files(actual)), sort(.smoke_files))) .smoke_stop()
  for (name in grep("[.]csv$", .smoke_files, value = TRUE)) {
    observed <- .read_csv(file.path(actual, name))
    reference <- .read_csv(file.path(expected, name))
    if (!identical(names(observed), names(reference)) || nrow(observed) != nrow(reference)) {
      .smoke_stop()
    }
    for (field in names(reference)) {
      left <- observed[[field]]
      right <- reference[[field]]
      if (!identical(typeof(left), typeof(right)) || !identical(is.na(left), is.na(right))) {
        .smoke_stop()
      }
      present <- !is.na(left)
      if (is.numeric(left)) {
        if (any(abs(left[present] - right[present]) > atol + rtol * abs(right[present]))) .smoke_stop()
      } else if (!identical(left, right)) .smoke_stop()
    }
  }
  expected_sums <- readLines(file.path(expected, "EXPECTED_SHA256SUMS.txt"), warn = FALSE)
  actual_sums <- readLines(file.path(actual, "OUTPUT_SHA256SUMS.txt"), warn = FALSE)
  if (!identical(actual_sums, expected_sums)) .smoke_stop()
  invisible(TRUE)
}

smoke_compare_checksum_files <- function(left, right) {
  if (!file.exists(left) || !file.exists(right) ||
      !identical(readLines(left, warn = FALSE), readLines(right, warn = FALSE))) .smoke_stop()
  invisible(TRUE)
}

.scan_public_artifacts <- function(paths) {
  forbidden <- paste(c(
    "subject_id", "participant_id", "DEMO[0-9]", "CANARY", "carrier_n", "event_n",
    "release_metrics", "coxph", "survfit", "model_frame", "residual", "prediction",
    "gs://", "allofus", "workbench", "SharePoint", "\\bwarning\\b", "\\berror\\b",
    "/mnt/", "/home/", "[A-Za-z]:\\\\"
  ), collapse = "|")
  for (path in paths) {
    if (!file.exists(path)) next
    raw <- readBin(path, "raw", n = file.info(path)$size)
    text <- rawToChar(raw, multiple = FALSE)
    if (grepl(forbidden, text, ignore.case = TRUE, perl = TRUE)) .smoke_stop()
  }
  invisible(TRUE)
}

run_smoke <- function(root = .smoke_root()) {
  started <- proc.time()[["elapsed"]]
  td <- tempfile("cmp-smoke-")
  if (!dir.create(td, mode = "0700")) .smoke_stop()
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  input <- file.path(td, "input")
  output <- file.path(td, "output")
  generate_out <- file.path(td, "generate.stdout")
  generate_err <- file.path(td, "generate.stderr")
  runner_out <- file.path(td, "runner.stdout")
  runner_err <- file.path(td, "runner.stderr")
  .run_child(file.path(root, "scripts", "generate_synthetic_data.R"),
    c(input, "104729", "6000"), generate_out, generate_err)
  .run_child(file.path(root, "analysis", "run_models.R"), c(
    "--data", file.path(input, "synthetic_cohort.rds"),
    "--metadata", file.path(input, "synthetic_metadata.rds"),
    "--output", output), runner_out, runner_err)
  if (length(readLines(generate_out, warn = FALSE)) || length(readLines(generate_err, warn = FALSE)) ||
      !identical(readLines(runner_out, warn = FALSE), "RUNNER_PASS") ||
      length(readLines(runner_err, warn = FALSE))) .smoke_stop()
  smoke_compare_outputs(output, file.path(root, "expected-outputs"))
  .scan_public_artifacts(c(generate_out, generate_err, runner_out, runner_err,
                           file.path(output, list.files(output, full.names = FALSE))))
  unexpected <- setdiff(list.files(td), c("input", "output", "generate.stdout", "generate.stderr",
                                          "runner.stdout", "runner.stderr"))
  if (length(unexpected) || dir.exists(paste0(output, ".staging"))) .smoke_stop()
  checksum_target <- Sys.getenv("CMP_SMOKE_CHECKSUM_FILE", unset = "")
  if (nzchar(checksum_target)) {
    if (!grepl("^/", checksum_target) || file.exists(checksum_target) ||
        !dir.exists(dirname(checksum_target))) .smoke_stop()
    if (!file.copy(file.path(output, "OUTPUT_SHA256SUMS.txt"), checksum_target, overwrite = FALSE)) {
      .smoke_stop()
    }
  }
  elapsed <- proc.time()[["elapsed"]] - started
  cat(sprintf("SMOKE_PASS runtime_seconds=%.2f\n", elapsed))
  invisible(TRUE)
}

if (sys.nframe() == 0L) {
  options(warn = 2, digits = 17, scipen = 999)
  tryCatch(run_smoke(), error = function(e) {
    cat("SMOKE_FAILED\n", file = stderr())
    quit(save = "no", status = 1L, runLast = FALSE)
  })
}
