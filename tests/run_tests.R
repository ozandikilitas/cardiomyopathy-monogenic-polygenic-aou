args <- commandArgs(trailingOnly = TRUE)
requested <- if (length(args)) args[[1L]] else NULL

script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_path <- if (length(script_arg)) sub("^--file=", "", script_arg[[1L]]) else "tests/run_tests.R"
root <- normalizePath(file.path(dirname(script_path), ".."), mustWork = TRUE)

runner_stop <- function(code, status = 1L) {
  cat(code, "\n", sep = "")
  quit(status = status)
}

source_checked <- function(file) {
  warned <- FALSE
  failed <- FALSE
  withCallingHandlers(
    tryCatch(source(file, local = .GlobalEnv), error = function(e) failed <<- TRUE),
    warning = function(w) {
      warned <<- TRUE
      invokeRestart("muffleWarning")
    }
  )
  if (failed) runner_stop("RUNNER_SOURCE_ERROR")
  if (warned) runner_stop("RUNNER_SOURCE_WARNING")
}

source_checked(file.path(root, "config", "model_spec.R"))
source_checked(file.path(root, "tests", "helpers.R"))

production_files <- sort(list.files(file.path(root, "R"), pattern = "[.]R$", full.names = TRUE))
for (file in production_files) source_checked(file)

test_files <- sort(list.files(file.path(root, "tests"), pattern = "^test_.*[.]R$", full.names = TRUE))
for (file in test_files) source_checked(file)

functions <- sort(ls(.GlobalEnv, pattern = "^test_"))
functions <- functions[vapply(functions, function(x) is.function(get(x, envir = .GlobalEnv)), logical(1))]
groups <- setNames(functions, sub("^test_", "", functions))
if (!is.null(requested)) {
  if (!requested %in% names(groups)) {
    runner_stop("RUNNER_UNKNOWN_GROUP", 2L)
  }
  groups <- groups[requested]
}

total <- 0L
for (name in names(groups)) {
  group_output <- capture.output(result <- run_group(name, unname(groups[[name]])))
  if (!is.null(result$runner_code)) runner_stop(result$runner_code)
  if (result$assertions == 0L) runner_stop("RUNNER_ZERO_ASSERTIONS")
  cat(paste0(group_output, "\n"), sep = "")
  total <- total + result$assertions
  if (length(result$failures)) {
    cat(sprintf("GROUP FAIL %s: %d/%d assertions failed\n", name,
                length(result$failures), result$assertions))
    quit(status = 1L)
  }
  cat(sprintf("GROUP PASS %s: %d assertions\n", name, result$assertions))
}
cat(sprintf("ALL PASS: %d assertions\n", total))
