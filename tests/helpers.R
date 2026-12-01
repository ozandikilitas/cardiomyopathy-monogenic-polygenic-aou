.test_state <- new.env(parent = emptyenv())

reset_group <- function() {
  .test_state$assertions <- 0L
  .test_state$failures <- character()
}

record_assertion <- function(ok, label) {
  .test_state$assertions <- .test_state$assertions + 1L
  if (isTRUE(ok)) {
    cat(sprintf("PASS %s\n", label))
  } else {
    .test_state$failures <- c(.test_state$failures, label)
    cat(sprintf("FAIL %s\n", label))
  }
  invisible(ok)
}

assert_true <- function(value, label) record_assertion(identical(value, TRUE), label)
assert_identical <- function(value, expected, label) record_assertion(identical(value, expected), label)

capture_error <- function(expression) {
  tryCatch({
    force(expression)
    NULL
  }, error = function(e) conditionMessage(e))
}

assert_error_code <- function(expression, code, label, absent = character()) {
  message <- capture_error(expression)
  ok <- is.character(message) && length(message) == 1L &&
    grepl(paste0("^", code, "(?:$|:| )"), message) &&
    !any(vapply(absent, grepl, logical(1), x = message, fixed = TRUE))
  record_assertion(ok, label)
}

run_group <- function(name, function_name) {
  reset_group()
  warned <- FALSE
  output <- capture.output(tryCatch(
    withCallingHandlers(get(function_name, mode = "function")(), warning = function(w) {
      warned <<- TRUE
      invokeRestart("muffleWarning")
    }),
    error = function(e) record_assertion(FALSE, paste0(name, " group execution"))
  ))
  if (warned) return(list(runner_code = "RUNNER_GROUP_WARNING"))
  cat(sprintf("GROUP %s\n", name), paste0(output, "\n"), sep = "")
  list(assertions = .test_state$assertions, failures = .test_state$failures,
       runner_code = NULL)
}
