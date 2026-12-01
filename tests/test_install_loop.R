test_install_loop <- function() {
  output <- tempfile("install-loop-")
  status <- system2("sh", "tests/test_install_fail_fast.sh", stdout = output, stderr = output)
  record_assertion(identical(status, 0L) &&
                     identical(readLines(output, warn = FALSE), "install-fail-fast: OK"),
                   "package install loop fails fast")
}
