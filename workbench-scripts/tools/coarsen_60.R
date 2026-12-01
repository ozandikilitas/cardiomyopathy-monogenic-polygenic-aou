# coarsen_60.R
# Purpose: Complementary suppression of the script 60 outputs (Tables S5i, S11, S14 and S16): non-primary event counts in
#          the interaction-decomposition, Harrell's C, return-of-results and MYBPC3/MYH7 sensitivity tables are written as
#          >=20 or <20 so that no count below 20 can be derived by subtraction from the primary rows.
# Run from workbench-scripts/ in the All of Us Researcher Workbench: source()d at the end of analysis/60_interaction_ancestry_censoring.R

suppressPackageStartupMessages(library(tidyverse))
coarse <- function(x) { v <- suppressWarnings(as.integer(gsub("[^0-9]", "", x)))
  case_when(is.na(x) | grepl("<", x) ~ x, v == 0 ~ "0", TRUE ~ ">=20") }

fix <- function(pattern, keep_exact, cols) {
  f <- list.files("outputs", pattern = pattern, full.names = TRUE)
  stopifnot(length(f) == 1)
  lines <- readLines(f); hdr <- lines[startsWith(lines, "#")]
  d <- read_csv(f, comment = "#", col_types = cols(.default = "c"))
  keep <- keep_exact(d)
  d <- d |> mutate(across(all_of(cols), ~ if_else(keep, .x, coarse(.x))))
  writeLines(c(hdr, "# complementary suppression: non-primary counts coarsened to >=20 / <20"), f)
  write_csv(d, f, append = TRUE, col_names = TRUE, na = "NA")
  cat("coarsened", basename(f), "\n")
}

fix("^60_interaction_ancestry_censoring__carrier_x_pgs_interaction_decomposition", \(d) startsWith(d$analysis, "all carriers"), "carrier_events")
fix("^60_interaction_ancestry_censoring__harrell_s_c_by_ancestry", \(d) d$ancestry == "all", c("n_events", "carrier_events"))
fix("^60_interaction_ancestry_censoring__return_of_results_calendar", \(d) d$set == "primary", "carrier_events")
fix("^60_interaction_ancestry_censoring__sensitivity_mybpc3", \(d) d$set == "primary", "carrier_events")
