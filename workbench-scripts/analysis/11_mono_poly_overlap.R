# 11_mono_poly_overlap.R
# Purpose: Co-occurrence of carrier status and high polygenic score, and high-PGS cases by phenotype.
# Reported in: Table S9a
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/11_mono_poly_overlap.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
})

source("tools/aou_report.R")

AUX <- Sys.getenv("AOU_AUX_DIR", unset = "aou_aux")
qc_flagged <- fread(file.path(AUX, "qc/flagged_samples.tsv"), select = "s")$s

cohort <- readRDS("cache/cohort.rds") |>
  filter(!person_id %in% qc_flagged) |>
  rename(Z_PGS = Z_MostSimilarPop_PGS_HF,
         perc_PGS = percentile_MostSimilarPop_PGS_HF) |>
  filter(!is.na(Z_PGS), !is.na(perc_PGS)) |>
  mutate(high_PGS = as.integer(perc_PGS >= 95),
         low_PGS  = as.integer(perc_PGS <= 5))

report("cohort with PGS:", nrow(cohort), "| carriers:", sum(cohort$carrier))

thresholds <- cohort |>
  group_by(genetic_ancestry) |>
  summarise(n = n(),
            z_at_p50 = round(quantile(Z_PGS, .50, na.rm = TRUE), 3),
            z_at_p95 = round(quantile(Z_PGS, .95, na.rm = TRUE), 3),
            .groups = "drop") |>
  filter(n >= MIN_CELL) |>
  arrange(desc(n))

agg_ok(thresholds)
report_table(thresholds, "PGS THRESHOLDS BY ANCESTRY, z-SCALE")

dist <- cohort |>
  group_by(carrier) |>
  summarise(n = n(),
            mean_Z = round(mean(Z_PGS), 4),
            sd_Z   = round(sd(Z_PGS), 4),
            p05 = round(quantile(Z_PGS, .05), 3),
            p25 = round(quantile(Z_PGS, .25), 3),
            p50 = round(quantile(Z_PGS, .50), 3),
            p75 = round(quantile(Z_PGS, .75), 3),
            p95 = round(quantile(Z_PGS, .95), 3),
            .groups = "drop")

agg_ok(dist)
report_table(dist, "PGS_HF DISTRIBUTION BY CARRIER STATUS")

tt <- t.test(Z_PGS ~ carrier, data = cohort)
wt <- wilcox.test(Z_PGS ~ carrier, data = cohort)
report("carriers vs non-carriers, mean Z difference =",
       round(diff(rev(tt$estimate)), 4),
       "| 95% CI", round(tt$conf.int[1], 4), "to", round(tt$conf.int[2], 4),
       "| t-test p =", format.pval(tt$p.value, digits = 3),
       "| Wilcoxon p =", format.pval(wt$p.value, digits = 3))

ct <- cor.test(cohort$carrier, cohort$perc_PGS)
report("correlation(carrier, PGS percentile) r =", round(ct$estimate, 5),
       "| 95% CI", round(ct$conf.int[1], 5), "to", round(ct$conf.int[2], 5),
       "| p =", format.pval(ct$p.value, digits = 3))

n_tot <- nrow(cohort)
p_carrier <- mean(cohort$carrier)
p_high    <- mean(cohort$high_PGS)

cooc <- cohort |>
  count(carrier, high_PGS, name = "n_observed") |>
  mutate(
    expected_independent = round(n_tot *
      if_else(carrier == 1, p_carrier, 1 - p_carrier) *
      if_else(high_PGS == 1, p_high, 1 - p_high), 1),
    ratio_obs_exp = round(n_observed / expected_independent, 3),
    pct_of_cohort = round(100 * n_observed / n_tot, 3)
  )

agg_ok(cooc)
report_table(cooc, "CO-OCCURRENCE OF CARRIER STATUS AND HIGH PGS")

chi <- chisq.test(table(cohort$carrier, cohort$high_PGS))
report("independence test: chisq =", round(chi$statistic, 3),
       ", df =", chi$parameter, ", p =", format.pval(chi$p.value, digits = 3))

report("carriers who also have high PGS:",
       sum(cohort$carrier == 1 & cohort$high_PGS == 1),
       "of", sum(cohort$carrier),
       sprintf("= %.1f%% (expected %.1f%% under independence)",
               100 * mean(cohort$high_PGS[cohort$carrier == 1]), 100 * p_high))

outcomes <- c(has_hf = "ACHF", has_nonischemic_hf = "NIHF", has_cmp = "NICM")

partition <- map_dfr(names(outcomes), function(y) {
  cases <- cohort |> filter(.data[[y]])
  cases |>
    count(carrier, high_PGS, name = "n_cases") |>
    mutate(outcome = outcomes[[y]],
           risk_group = case_when(carrier == 0 & high_PGS == 0 ~ "neither",
                                  carrier == 0 & high_PGS == 1 ~ "high PGS only",
                                  carrier == 1 & high_PGS == 0 ~ "carrier only",
                                  TRUE                          ~ "both"),
           pct_of_cases = round(100 * n_cases / nrow(cases), 2),
           .before = 1) |>
    select(outcome, risk_group, n_cases, pct_of_cases)
})

agg_ok(partition)
report_table(partition, "HOW CASES PARTITION ACROSS RISK GROUPS")

HIGH_PGS_ROWS <- tribble(
  ~phenotype, ~outcome_col,         ~score,                ~pct_col,
  "ACHF",     "has_hf",             "HF PGS",              "perc_PGS",
  "NIHF",     "has_nonischemic_hf", "HF PGS",              "perc_PGS",
  "NICM",     "has_cmp",            "HF PGS",              "perc_PGS",
  "HCM",      "has_hcm",            "HF PGS",              "perc_PGS",
  "HCM",      "has_hcm",            "matched subtype PGS", "percentile_MostSimilarPop_PGS_HCM",
  "DCM",      "has_dcm",            "HF PGS",              "perc_PGS",
  "DCM",      "has_dcm",            "matched subtype PGS", "percentile_MostSimilarPop_PGS_DCM"
)

high_among_cases <- pmap_dfr(HIGH_PGS_ROWS, function(phenotype, outcome_col, score, pct_col) {
  stopifnot(pct_col %in% names(cohort))
  cases <- cohort |> filter(.data[[outcome_col]], !is.na(.data[[pct_col]]))
  tibble(phenotype, score,
         n_cases = nrow(cases),
         n_high_pgs_cases = sum(cases[[pct_col]] >= 95),
         pct_high_pgs = round(100 * mean(cases[[pct_col]] >= 95), 1))
})

agg_ok(high_among_cases)
report_table(high_among_cases, "HIGH PGS AMONG CASES BY PHENOTYPE")


by_anc <- cohort |>
  filter(genetic_ancestry %in% c("eur", "afr", "amr")) |>
  group_by(genetic_ancestry) |>
  summarise(n = n(),
            n_carriers = sum(carrier),
            n_carrier_high_pgs = sum(carrier == 1 & high_PGS == 1),
            pct_carriers_with_high_pgs = round(100 * mean(high_PGS[carrier == 1]), 1),
            pct_noncarriers_with_high_pgs = round(100 * mean(high_PGS[carrier == 0]), 1),
            .groups = "drop")

agg_ok(by_anc)
report_table(by_anc, "CO-OCCURRENCE BY ANCESTRY")

report("done")
