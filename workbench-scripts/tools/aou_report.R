# aou_report.R
# Purpose: Reporting, small-cell suppression and provenance helpers for the analysis scripts.
# Run from workbench-scripts/ in the All of Us Researcher Workbench: source()d by the analysis scripts (source("tools/aou_report.R"))
#
# report() prints summary lines prefixed with MARKER; all other output stays in the
# full run log. Counts below MIN_CELL must never be reported: suppress() masks them,
# and agg_ok() refuses to let a table through.
#
# PROVENANCE: every table passed to report_table() is also written to
#   outputs/<script>__<slug>.csv
# with a header comment naming the table, the script and the run timestamp. So each
# reported number can be traced to a file, and each file to the script and run that
# produced it.

MARKER   <- "@@AOU@@"
MIN_CELL <- 20
OUT_DIR  <- "outputs"

# Columns whose name looks like a participant count but is not. Variants, ICD/CPT
# codes and degrees of freedom are public metadata: a gene with 5 curated P/LP
# variants discloses nothing about any participant. Without this list, masking
# them would corrupt real result tables (10_curation_transparency.R,
# 12_ancestry_prs_performance.R) and agg_ok() would abort those scripts.
#
# Add to this list only for things that genuinely do not count people.
NOT_PARTICIPANT_COLS <- c(
  "n_variants", "n_downgraded_to_vus", "n_classes", "n_codes", "n_genes",
  "distinct_codes", "distinct_codes_observed", "df_interaction", "min_codes",
  # 19_ancestry_case_breakdown.R: how many ancestry GROUPS were pooled into the
  # `other_pooled` row. Counts categories, not people.
  "n_pooled_groups",
  # 20_fig3_binned_incidence.R: counts of age-grid bins and of ancestry strata.
  # Grid points and strata are analysis metadata, not participants.
  "n_bins_computed", "n_bins_releasable", "n_strata",
  # How many ancestry GROUPS entered an omnibus test. Counts categories, not
  # people - and it is 5, so without this entry the masker would rewrite the
  # test's own degrees of freedom as "<20".
  "n_groups_tested",
  # How many principal COMPONENTS survived the within-stratum variance check
  # in a PC-adjusted fit. It is at most 16, so without these entries the
  # masker rewrites every one as "<20" - which destroys exactly the column that
  # says how much within-ancestry structure each stratified fit could adjust for.
  # Both pivoted names are listed because the predicate matches whole names, not
  # stems, and pivot_wider() renames the column per arm.
  "n_pcs_used", "n_pcs_used_no_pcs", "n_pcs_used_with_pcs"
)

#' Does this column hold a count of participants?
#'
#' One predicate, used by report_table(), save_table() and agg_ok(), so a column
#' such as `n_before_first_ehr` is masked in the report, masked in the file written
#' to outputs/, and checked by agg_ok() alike.
.is_participant_count <- function(nm) {
  grepl("^n$|^n_|_n$|count", nm, ignore.case = TRUE) &&
    !(tolower(nm) %in% tolower(NOT_PARTICIPANT_COLS))
}

# Name of the running script, for stamping outputs.
.script_name <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) tools::file_path_sans_ext(basename(f[1])) else "interactive"
})

.run_stamp <- format(Sys.time(), "%Y-%m-%dT%H:%M:%S")

report <- function(...) {
  cat(MARKER, paste0(..., collapse = " "), "\n")
}

#' Mask a count that would disclose fewer than MIN_CELL participants.
suppress <- function(n) {
  ifelse(is.na(n), "NA", ifelse(n > 0 & n < MIN_CELL, paste0("<", MIN_CELL), format(n, big.mark = ",")))
}

#' Percentage, suppressed when its numerator is a small cell.
pct <- function(n, d, digits = 2) {
  ifelse(is.na(n) | is.na(d) | d == 0, "NA",
         ifelse(n > 0 & n < MIN_CELL, "*", sprintf(paste0("%.", digits, "f%%"), 100 * n / d)))
}

.slug <- function(x) {
  x |>
    tolower() |>
    gsub("[^a-z0-9]+", "_", x = _) |>
    gsub("^_+|_+$", "", x = _) |>
    substr(1, 60)
}

#' Mask every participant-count column in a data frame.
#'
#' Some scripts write a second, fixed-name deliverable alongside the provenance
#' copy (the filenames the figure inputs use). A bare readr::write_csv() on those
#' would bypass this masking (masked on screen, raw in the file), so anything
#' writing to outputs/ goes through here or through save_table().
mask_small_counts <- function(df) {
  for (nm in names(df)) {
    if (.is_participant_count(nm) && is.numeric(df[[nm]])) {
      v <- df[[nm]]
      if (any(!is.na(v) & v > 0 & v < MIN_CELL)) {
        df[[nm]] <- ifelse(is.na(v), NA_character_,
                           ifelse(v > 0 & v < MIN_CELL, paste0("<", MIN_CELL),
                                  as.character(v)))
      }
    }
  }
  df
}

#' Write a named deliverable to outputs/, masked, with no provenance header.
#'
#' Use for the fixed figure-input filenames; report_table() still writes the
#' provenance-stamped copy under its own name.
write_gated_csv <- function(df, path) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  utils::write.csv(mask_small_counts(df), path, row.names = FALSE, na = "")
  path
}

#' Write a result table to outputs/ with a provenance header.
#' Called automatically by report_table(); exported for direct use.
save_table <- function(df, label) {
  dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
  path <- file.path(OUT_DIR, paste0(.script_name, "__", .slug(label), ".csv"))

  # Suppress before writing, not just before printing. outputs/*.csv is what gets
  # downloaded and what becomes the Source Data file, so it is a disclosure
  # surface in its own right - masking only the console was never sufficient.
  df <- mask_small_counts(df)

  con <- file(path, "w")
  writeLines(c(
    paste0("# table: ", label),
    paste0("# script: analysis/", .script_name, ".R"),
    paste0("# run: ", .run_stamp),
    paste0("# cohort: see script header; all cells >= ", MIN_CELL, " or suppressed")
  ), con)
  close(con)
  suppressWarnings(write.table(df, path, sep = ",", row.names = FALSE,
                               append = TRUE, col.names = TRUE, qmethod = "double"))
  path
}

#' Report a data frame row by row, masking any column that looks like a count,
#' and persist the same table to outputs/ for review.
report_table <- function(df, label) {
  report(label)
  for (i in seq_len(nrow(df))) {
    cells <- vapply(names(df), function(nm) {
      v <- df[[nm]][i]
      if (.is_participant_count(nm) && is.numeric(v)) v <- suppress(v)
      else if (is.numeric(v)) v <- format(round(v, 4), big.mark = ",")
      paste0(nm, "=", v)
    }, character(1))
    report("  ", paste(cells, collapse = "  "))
  }
  p <- save_table(df, label)
  report("  [saved]", p)
  invisible(p)
}

#' Stop before reporting if any participant-count cell is between 1 and MIN_CELL.
#'
#' Use this when a table is expected to contain NO small cells - it is a tripwire,
#' not a masker. Where small cells are expected and acceptable once masked, skip
#' agg_ok() and let report_table()/save_table() suppress them.
agg_ok <- function(df) {
  for (nm in names(df)) {
    if (.is_participant_count(nm)) {
      v <- df[[nm]]
      if (!is.numeric(v)) next
      bad <- v[!is.na(v) & v > 0 & v < MIN_CELL]
      if (length(bad)) {
        stop(sprintf("column '%s' has %d cell(s) below %d; collapse or filter before reporting",
                     nm, length(bad), MIN_CELL))
      }
    }
  }
  invisible(TRUE)
}
