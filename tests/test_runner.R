make_runner_sandbox <- function(fixtures) {
  root <- tempfile("runner-")
  dir.create(file.path(root, "config"), recursive = TRUE)
  dir.create(file.path(root, "tests"))
  dir.create(file.path(root, "R"))
  file.copy("tests/run_tests.R", file.path(root, "tests", "run_tests.R"))
  file.copy("tests/helpers.R", file.path(root, "tests", "helpers.R"))
  writeLines("model_spec <- data.frame()", file.path(root, "config", "model_spec.R"))
  for (target in names(fixtures)) {
    file.copy(file.path("tests", "runner-fixtures", fixtures[[target]]),
              file.path(root, "tests", target))
  }
  root
}

run_runner_fixture <- function(fixtures, group = NULL, env = character()) {
  root <- make_runner_sandbox(fixtures)
  output <- tempfile("runner-output-")
  args <- c("--vanilla", file.path(root, "tests", "run_tests.R"), group)
  status <- system2(file.path(R.home("bin"), "Rscript"), args, stdout = output, stderr = output,
                    env = env)
  list(status = status, output = readLines(output, warn = FALSE), root = root)
}

assert_runner_failure <- function(result, code, label) {
  ok <- identical(result$status, 1L) && identical(result$output, code) &&
    !any(grepl("CANARY", result$output, fixed = TRUE))
  record_assertion(ok, label)
}

test_runner <- function() {
  unknown <- run_runner_fixture(c(test_input_contract.R = "pass.R"), "unknown_group")
  record_assertion(identical(unknown$status, 2L) &&
                     identical(unknown$output, "RUNNER_UNKNOWN_GROUP"),
                   "unknown group has stable failure")

  source_warning <- run_runner_fixture(c(test_input_contract.R = "source_warning.R"))
  assert_runner_failure(source_warning, "RUNNER_SOURCE_WARNING", "source warning is fatal")

  source_error <- run_runner_fixture(c(test_input_contract.R = "source_error.R"))
  assert_runner_failure(source_error, "RUNNER_SOURCE_ERROR", "source error is stable")

  group_warning <- run_runner_fixture(c(test_input_contract.R = "group_warning.R"))
  assert_runner_failure(group_warning, "RUNNER_GROUP_WARNING", "group warning is fatal")

  zero <- run_runner_fixture(c(test_input_contract.R = "zero_assertions.R"))
  assert_runner_failure(zero, "RUNNER_ZERO_ASSERTIONS", "zero assertions are fatal")

  mixed <- run_runner_fixture(c(test_input_contract.R = "mixed_assertions.R"))
  mixed_ok <- identical(mixed$status, 1L) &&
    any(mixed$output == "FAIL expected fixture failure") &&
    any(mixed$output == "PASS fixture continues") &&
    any(mixed$output == "GROUP FAIL input_contract: 1/2 assertions failed")
  record_assertion(mixed_ok, "group records failed and passed assertions")

  marker <- tempfile("later-marker-")
  stopped <- run_runner_fixture(c(test_a_first.R = "first_failure.R",
                                  test_z_later.R = "later_marker.R"),
                                env = paste0("RUNNER_MARKER=", marker))
  stopped_ok <- identical(stopped$status, 1L) && !file.exists(marker) &&
    any(stopped$output == "GROUP FAIL a_first: 1/1 assertions failed") &&
    !any(grepl("later group ran", stopped$output, fixed = TRUE))
  record_assertion(stopped_ok, "failed group stops later group")

}
