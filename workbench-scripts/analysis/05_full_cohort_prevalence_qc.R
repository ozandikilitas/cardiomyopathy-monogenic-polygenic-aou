# 05_full_cohort_prevalence_qc.R
# Purpose: Carrier prevalence in the full genotyped cohort, overall and by genetic ancestry, by analysis set.
# Reported in: Tables S3a and S5a
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/05_full_cohort_prevalence_qc.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(rms)
})

source("tools/aou_report.R")

BACKUP <- Sys.getenv("CMP_BACKUP_DIR", unset = "cohort_inputs")
AUX <- Sys.getenv("AOU_AUX_DIR", unset = "aou_aux")

geno <- fread("cache/genotype_matrix.csv", sep = "\t",
              select = c("person_id", "genetic_ancestry", "carrier",
                         "DCM_carrier", "HCM_carrier", "ACM_carrier"))

qc_flagged  <- fread(file.path(AUX, "qc/flagged_samples.tsv"), select = "s")$s
rel_flagged <- fread(file.path(AUX, "relatedness/samples_relatedness_flagged_samples.tsv"),
                     select = "sample_id")$sample_id

geno <- geno |>
  mutate(qc_fail = person_id %in% qc_flagged,
         rel_fail = person_id %in% rel_flagged)

sets <- list(
  all_samples = geno,
  primary      = geno |> filter(!qc_fail),
  unrelated    = geno |> filter(!qc_fail, !rel_fail)
)

report("QC-flagged in full genotyped cohort:", sum(geno$qc_fail),
       "| relatedness-flagged:", sum(geno$rel_fail))

sizes <- tibble(analysis_set = names(sets),
                n = map_int(sets, nrow),
                n_carriers = map_int(sets, ~ sum(.x$carrier, na.rm = TRUE)))
agg_ok(sizes)
report_table(sizes, "FULL-COHORT ANALYSIS SETS")

overall <- imap_dfr(sets, function(df, label) {
  fit <- glm(carrier ~ 1, data = df, family = binomial())
  co <- coef(summary(fit))["(Intercept)", c("Estimate", "Std. Error")]
  z  <- qnorm(0.975)
  p  <- plogis(co[1])
  tibble(analysis_set = label, n = nrow(df), n_carriers = sum(df$carrier),
         prevalence_pct = round(100 * p, 3),
         lo = round(100 * plogis(co[1] - z * co[2]), 3),
         hi = round(100 * plogis(co[1] + z * co[2]), 3),
         one_in = round(1 / p))
})
agg_ok(overall)
report_table(overall, "OVERALL CARRIER PREVALENCE, FULL COHORT (Abstract)")

anc_prev <- function(df, label) {
  d <- df |>
    transmute(genetic_ancestry = factor(genetic_ancestry),
              carrier = as.integer(carrier > 0))
  assign("dd", datadist(d), envir = .GlobalEnv)
  options(datadist = "dd")
  fit <- lrm(carrier ~ genetic_ancestry, data = d, x = TRUE, y = TRUE, penalty = 1)

  counts <- d |> group_by(genetic_ancestry) |>
    summarise(n = n(), n_carriers = sum(carrier), .groups = "drop")

  Predict(fit, genetic_ancestry, fun = plogis, conf.int = 0.95) |>
    as_tibble() |>
    transmute(genetic_ancestry = as.character(genetic_ancestry),
              prevalence_pct = round(100 * yhat, 3),
              lo = round(100 * lower, 3), hi = round(100 * upper, 3)) |>
    left_join(counts |> mutate(genetic_ancestry = as.character(genetic_ancestry)),
              by = "genetic_ancestry") |>
    mutate(analysis_set = label, .before = 1) |>
    arrange(desc(n))
}

by_anc <- bind_rows(anc_prev(sets$all_samples, "all_samples"),
                    anc_prev(sets$primary, "primary"))

small <- by_anc |> filter(n_carriers > 0, n_carriers < MIN_CELL)
if (nrow(small)) {
  report("ancestry groups withheld (carrier count below", MIN_CELL, "):", nrow(small), "rows")
  by_anc <- by_anc |> filter(is.na(n_carriers) | n_carriers == 0 | n_carriers >= MIN_CELL)
}

agg_ok(by_anc)
report_table(by_anc, "CARRIER PREVALENCE BY ANCESTRY, FULL COHORT")

s4 <- by_anc |>
  filter(analysis_set == "primary") |>
  select(genetic_ancestry, n, n_carriers, prevalence_pct, lo, hi) |>
  arrange(desc(n))

agg_ok(s4)
report("Supp S4: ", nrow(s4), "ancestry rows on the primary full-cohort set")
write_gated_csv(s4, "outputs/suppS4_carrier_prevalence_by_ancestry_primary.csv")
report("wrote outputs/suppS4_carrier_prevalence_by_ancestry_primary.csv")

report("done")
