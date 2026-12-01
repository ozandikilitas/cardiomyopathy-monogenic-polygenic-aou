.task11_root <- normalizePath(".", mustWork = TRUE)

.task11_outputs <- c(
  "primary_carrier_cox.csv", "primary_joint_cox.csv", "percentile_contrasts.csv",
  "continuous_interactions.csv", "spline_interactions.csv", "km_fixed_age.csv",
  "aalen_johansen_fixed_age.csv", "sensitivity_entry.csv",
  "sensitivity_relatedness.csv", "sensitivity_scn5a.csv",
  "sensitivity_dcm_definition.csv", "sensitivity_cardiometabolic.csv",
  "sensitivity_pc.csv", "sensitivity_code_threshold.csv", "release_manifest.csv",
  "OUTPUT_SHA256SUMS.txt"
)

.run_task11 <- function(args, root = .task11_root, env = character()) {
  stdout <- tempfile("task11-out-")
  stderr <- tempfile("task11-err-")
  on.exit(unlink(c(stdout, stderr)), add = TRUE)
  command_args <- c("--vanilla", file.path(root, "analysis", "run_models.R"), args)
  status <- suppressWarnings(system2("Rscript", shQuote(command_args), env = env,
                    stdout = stdout, stderr = stderr))
  list(status = status, text = c(readLines(stdout, warn = FALSE), readLines(stderr, warn = FALSE)))
}

.assert_runner_failure <- function(result, label) {
  assert_identical(as.integer(result$status), 2L, label)
  assert_identical(result$text, "RUNNER_ARGUMENTS", paste(label, "is privacy safe"))
}

test_runner_models <- function() {
  root <- normalizePath(".", mustWork = TRUE)
  runner <- file.path(root, "analysis", "run_models.R")
  assert_true(file.exists(runner), "public runner exists")

  missing <- .run_task11(character(), root)
  assert_identical(as.integer(missing$status), 2L, "missing arguments use CLI code")
  assert_identical(missing$text, "RUNNER_ARGUMENTS", "missing arguments do not echo paths")

  unknown <- .run_task11(c("--data", "/tmp/a.rds", "--metadata", "/tmp/b.rds",
                           "--output", "/tmp/c", "--other", "x"), root)
  assert_identical(as.integer(unknown$status), 2L, "unknown argument uses CLI code")
  assert_identical(unknown$text, "RUNNER_ARGUMENTS", "unknown argument remains private")

  repeated <- .run_task11(c("--data", "/tmp/a.rds", "--data", "/tmp/a.rds",
                            "--metadata", "/tmp/b.rds", "--output", "/tmp/c"), root)
  assert_identical(as.integer(repeated$status), 2L, "repeated argument is rejected")

  relative <- .run_task11(c("--data", "a.rds", "--metadata", "/tmp/b.rds",
                            "--output", "/tmp/c"), root)
  assert_identical(as.integer(relative$status), 2L, "relative path is rejected")
  assert_true(!any(grepl("a[.]rds", relative$text)), "unsafe path is not echoed")

  for (key in c("--data", "--metadata", "--output")) {
    for (bad in c("/tmp/value;touch_x", "/tmp/value$(touch_x)", "/tmp/value`touch_x`",
                  "/tmp/value\nCANARY_PATH")) {
      values <- c(`--data` = "/tmp/a.rds", `--metadata` = "/tmp/b.rds", `--output` = "/tmp/c")
      values[[key]] <- bad
      args <- unlist(Map(c, names(values), unname(values)), use.names = FALSE)
      .assert_runner_failure(.run_task11(args, root), paste("unsafe", sub("^--", "", key), "value"))
    }
  }

  td <- tempfile("task11-input-")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  source(file.path(root, "scripts", "generate_synthetic_data.R"), local = TRUE)
  input <- file.path(td, "input")
  generate_synthetic_cohort(104729L, 6000L, input)
  output <- file.path(td, "output")
  sibling <- paste0(output, ".staging")
  similar <- paste0(output, ".staging.other")
  dir.create(sibling)
  dir.create(similar)
  writeBin(charToRaw("SENTINEL_ONE"), file.path(sibling, "sentinel.bin"))
  writeBin(charToRaw("SENTINEL_TWO"), file.path(similar, "sentinel.bin"))
  run <- .run_task11(c("--data", file.path(input, "synthetic_cohort.rds"),
                       "--metadata", file.path(input, "synthetic_metadata.rds"),
                       "--output", output), root)
  assert_identical(as.integer(run$status), 0L, "synthetic complete run succeeds")
  assert_identical(run$text, "RUNNER_PASS", "successful runner prints one stable line")
  assert_identical(sort(list.files(output)), sort(.task11_outputs),
                   "runner writes the exact aggregate output set")
  continuous <- utils::read.csv(file.path(output, "continuous_interactions.csv"),
                                stringsAsFactors = FALSE)
  spline <- utils::read.csv(file.path(output, "spline_interactions.csv"),
                            stringsAsFactors = FALSE)
  classes <- c("class_ttn", "class_sarcomeric", "class_desmosomal", "class_other_dcm")
  expected_order <- as.vector(t(outer(c("ACHF", "NIHF", "NICM"), classes, paste, sep = ":")))
  class_continuous <- continuous[continuous$exposure %in% classes, ]
  class_spline <- spline[spline$exposure %in% classes, ]
  assert_identical(paste(class_continuous$outcome, class_continuous$exposure, sep = ":"),
                   expected_order, "continuous class interactions have fixed 12-row order")
  assert_identical(paste(class_spline$outcome, class_spline$exposure, sep = ":"),
                   expected_order, "spline class interactions have fixed 12-row order")
  assert_true(all(class_continuous$df == 1) && all(class_spline$df == 2),
              "all 24 class interactions use reviewed degrees of freedom")
  assert_true(file.exists(file.path(sibling, "sentinel.bin")) &&
    identical(rawToChar(readBin(file.path(sibling, "sentinel.bin"), "raw", 100L)), "SENTINEL_ONE"),
    "successful run preserves pre-existing staging sibling")
  assert_true(file.exists(file.path(similar, "sentinel.bin")) &&
    identical(rawToChar(readBin(file.path(similar, "sentinel.bin"), "raw", 100L)), "SENTINEL_TWO"),
    "successful run preserves similarly named sibling")
  residue <- list.files(td, pattern = "[.]cmp-stage-", full.names = TRUE)
  assert_identical(residue, character(), "successful run removes only owned unique staging")

  occupied <- file.path(td, "occupied")
  dir.create(occupied)
  failed <- .run_task11(c("--data", file.path(input, "synthetic_cohort.rds"),
                          "--metadata", file.path(input, "synthetic_metadata.rds"),
                          "--output", occupied), root)
  assert_identical(as.integer(failed$status), 2L, "existing destination is rejected")
  assert_identical(list.files(occupied), character(), "failed run does not partially write")

  malformed <- file.path(td, "malformed.rds")
  writeLines("CANARY_MALFORMED_RDS", malformed)
  failed_output <- file.path(td, "failed-output")
  malformed_run <- .run_task11(c("--data", malformed,
    "--metadata", file.path(input, "synthetic_metadata.rds"), "--output", failed_output), root)
  assert_identical(as.integer(malformed_run$status), 1L, "malformed RDS fails runner")
  assert_identical(malformed_run$text, "RUNNER_FAILED", "malformed RDS canary is not echoed")
  assert_true(!dir.exists(failed_output) &&
    !length(list.files(td, pattern = "[.]cmp-stage-", full.names = TRUE)),
    "malformed input leaves no destination or owned staging")

  condition_rds <- file.path(td, "condition.rds")
  saveRDS(simpleWarning("CANARY_RDS_CONDITION"), condition_rds)
  condition_output <- file.path(td, "condition-output")
  condition_run <- .run_task11(c("--data", condition_rds,
    "--metadata", file.path(input, "synthetic_metadata.rds"), "--output", condition_output), root)
  assert_identical(as.integer(condition_run$status), 1L, "condition-bearing RDS fails runner")
  assert_identical(condition_run$text, "RUNNER_FAILED", "condition RDS canary is not echoed")
  assert_true(!dir.exists(condition_output) &&
    !length(list.files(td, pattern = "[.]cmp-stage-", full.names = TRUE)),
    "condition-bearing input cleans owned staging")

  for (fault in c("model", "warning", "condition", "signal_term", "signal_int",
                  "write_after_first", "checksum", "commit_empty", "commit_populated")) {
    fault_output <- file.path(td, paste0("fault-", fault))
    protected_sibling <- paste0(fault_output, ".staging")
    dir.create(protected_sibling)
    writeLines("SIBLING_SENTINEL", file.path(protected_sibling, "sentinel.txt"))
    fault_run <- .run_task11(c("--data", file.path(input, "synthetic_cohort.rds"),
      "--metadata", file.path(input, "synthetic_metadata.rds"), "--output", fault_output),
      root, paste0("CMP_RUNNER_TEST_FAULT=", fault))
    assert_identical(as.integer(fault_run$status), 1L, paste(fault, "fault exits nonzero"))
    assert_identical(fault_run$text, "RUNNER_FAILED", paste(fault, "fault has stable channel"))
    commit_fault <- fault %in% c("commit_empty", "commit_populated")
    assert_true(if (commit_fault) dir.exists(fault_output) else !dir.exists(fault_output),
                paste(fault, "fault preserves destination state"))
    if (fault == "commit_populated") {
      assert_identical(readLines(file.path(fault_output, "sentinel.txt")), "CONCURRENT_DESTINATION",
                       "populated concurrent destination bytes are unchanged")
    } else if (fault == "commit_empty") {
      assert_identical(list.files(fault_output), character(),
                       "empty concurrent destination remains empty")
    }
    assert_identical(readLines(file.path(protected_sibling, "sentinel.txt")), "SIBLING_SENTINEL",
                     paste(fault, "fault preserves unrelated sibling"))
    assert_true(!length(list.files(td, pattern = "[.]cmp-stage-", full.names = TRUE)),
                paste(fault, "fault removes owned staging"))
  }
}

test_staging_ownership <- function() {
  lines <- readLines(file.path(.task11_root, "analysis", "run_models.R"), warn = FALSE)
  boundary <- grep("^options[(]", lines)[1L] - 1L
  environment <- new.env(parent = baseenv())
  eval(parse(text = lines[seq_len(boundary)]), envir = environment)
  td <- tempfile("staging-owner-")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)
  first <- environment$.make_owned_staging(file.path(td, "output"))
  second <- environment$.make_owned_staging(file.path(td, "output"))
  assert_true(first$path != second$path && dir.exists(first$path) && dir.exists(second$path),
              "concurrent staging allocations are unique")
  writeLines("FOREIGN", first$marker)
  assert_identical(environment$.cleanup_owned_staging(first), invisible(FALSE),
                   "foreign marker prevents cleanup")
  assert_true(dir.exists(first$path), "foreign staging content is preserved")
  assert_identical(environment$.cleanup_owned_staging(second), invisible(TRUE),
                   "owned staging is removed")

  for (content in c("", "CONCURRENT_SENTINEL")) {
    destination <- file.path(td, paste0("destination-", nchar(content)))
    owned <- environment$.make_owned_staging(destination)
    if (nzchar(content)) {
      dir.create(destination)
      writeLines(content, file.path(destination, "sentinel.txt"))
    } else dir.create(destination)
    assert_identical(environment$.commit_owned_staging(owned, destination), invisible(FALSE),
                     "atomic no-replace commit rejects concurrent destination")
    assert_true(dir.exists(destination) &&
      (!nzchar(content) || identical(readLines(file.path(destination, "sentinel.txt")), content)),
      "concurrent destination remains unchanged")
    assert_identical(environment$.cleanup_owned_staging(owned), invisible(TRUE),
                     "failed commit leaves owned staging for marker-checked cleanup")
  }
}
