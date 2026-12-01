# fig_48_small_cell_check.R
# Purpose: Small-cell check on every CSV in outputs/figures/ (the exported plotted values). Prints only
#          file names, shapes and PASS/FAIL; never a value.
# Reported in: Source Data (disclosure check of the plotted-value files)
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/fig_48_small_cell_check.R
.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages(library(tidyverse))
MIN_CELL <- 20
D <- "outputs/figures"
files <- list.files(D, pattern = "\\.csv$", full.names = TRUE)
count_like <- function(nm) grepl("^n$|^n_|_n$|count|risk|carrier|event|case", nm, ignore.case = TRUE)
all_ok <- TRUE
for (f in files) {
  d <- read_csv(f, col_types = cols(.default = "c"), na = character())
  bad <- 0L
  # 1. no identifier-like columns
  if (any(grepl("person|participant|research_id|sample", names(d), ignore.case = TRUE))) bad <- bad + 1L
  # 2. count-like columns: every cell is >= 20, 0, a ">=N"/">N" bound with N >= 20, or empty
  for (nm in names(d)[count_like(names(d))]) {
    v <- gsub(",", "", d[[nm]])
    if (nm %in% c("carrier_status")) next
    num <- suppressWarnings(as.numeric(v))
    bnd <- str_match(v, "^>=?\\s*([0-9.]+)$")[, 2]
    ok <- (v == "") | (!is.na(num) & (num == 0 | num >= MIN_CELL)) |
          (!is.na(bnd) & as.numeric(bnd) >= MIN_CELL)
    bad <- bad + sum(!ok)
  }
  # 3. no "<20"-style strings anywhere (suppressed cells must not be listed as such with values)
  if (any(vapply(d, function(x) any(grepl("^<\\s*[0-9]", x)), logical(1)))) bad <- bad + 1L
  cat(sprintf("%-45s %5d rows x %2d cols  count-like cols: %-40s %s\n", basename(f), nrow(d), ncol(d),
              paste(setdiff(names(d)[count_like(names(d))], "carrier_status"), collapse = ","),
              if (bad == 0) "PASS" else paste("FAIL", bad)))
  all_ok <- all_ok && bad == 0
}
cat("SMALL-CELL CHECK:", if (all_ok) "PASS" else "FAIL", "on", length(files), "files\n")
stopifnot(all_ok)
