# 19_ancestry_case_breakdown.R
# Purpose: Case and genotype-positive counts by ancestry for the cardiomyopathy subtypes, with disclosure-safe pooling.
# Reported in: Table S4b
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/19_ancestry_case_breakdown.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
})

source("tools/aou_report.R")

AUX <- Sys.getenv("AOU_AUX_DIR", unset = "aou_aux")

cohort <- readRDS("cache/cohort.rds")

qc_flagged <- fread(file.path(AUX, "qc/flagged_samples.tsv"), select = "s")$s
cohort <- cohort |> mutate(in_primary = !(person_id %in% qc_flagged))

ANC_LEVELS <- c("eur", "afr", "amr", "eas", "mid", "sas")

PHENOS <- tribble(
  ~phenotype, ~pheno_col, ~geno_col,
  "NICM",     "has_cmp",  "carrier",
  "HCM",      "has_hcm",  "HCM_carrier",
  "DCM",      "has_dcm",  "DCM_carrier"
)

stopifnot(all(unique(as.character(cohort$genetic_ancestry)) %in% ANC_LEVELS))

breakdown <- function(df) {
  pmap_dfr(PHENOS, function(phenotype, pheno_col, geno_col) {
    cases <- df |> filter(.data[[pheno_col]] == TRUE)
    tibble(
      ancestry   = factor(as.character(cases$genetic_ancestry), levels = ANC_LEVELS),
      geno_pos   = cases[[geno_col]] > 0
    ) |>
      group_by(ancestry, .drop = FALSE) |>
      summarise(n_cases = n(), n_geno_pos = sum(geno_pos, na.rm = TRUE), .groups = "drop") |>
      mutate(phenotype = phenotype, ancestry = as.character(ancestry), .before = 1)
  })
}

six_analytic <- breakdown(cohort)
six_primary      <- breakdown(cohort |> filter(in_primary))

partition <- six_analytic |>
  group_by(phenotype) |>
  summarise(n_summed_over_ancestries = sum(n_cases),
            n_geno_pos_summed        = sum(n_geno_pos), .groups = "drop") |>
  mutate(
    n_frame_total = map_int(phenotype, ~ {
      col <- PHENOS$pheno_col[PHENOS$phenotype == .x]
      sum(cohort[[col]], na.rm = TRUE)
    }),
    partition_exact = n_summed_over_ancestries == n_frame_total
  )

if (!all(partition$partition_exact)) {
  stop("ancestry cells do not sum to the frame's phenotype total - not a partition")
}
report("CHECK 1 partition exact (sum over 6 ancestries == frame total): PASS for all 3 phenotypes")

six_out <- six_analytic |>
  mutate(ancestry = factor(ancestry, levels = ANC_LEVELS)) |>
  arrange(factor(phenotype, levels = PHENOS$phenotype), ancestry) |>
  mutate(ancestry = as.character(ancestry),
         pct_geno_pos = pct(n_geno_pos, n_cases, digits = 1),
         analysis_set = "all_samples", .before = 1)

n_masked <- sum(six_out$n_cases > 0 & six_out$n_cases < MIN_CELL) +
  sum(six_out$n_geno_pos > 0 & six_out$n_geno_pos < MIN_CELL)
report("six-way table:", nrow(six_out), "rows;", n_masked,
       "count cells fall below MIN_CELL and are masked on write")

report_table(six_out, "Cases and matched genotype-positive by ancestry, analytic cohort")

violates <- function(v) any(v > 0 & v < MIN_CELL)

collapse_one <- function(d) {
  keep <- d
  pool <- d[0, ]
  repeat {
    bad <- violates(keep$n_cases) || violates(keep$n_geno_pos)
    if (!bad || nrow(keep) == 0) break
    i <- which.min(keep$n_cases)
    pool <- bind_rows(pool, keep[i, ])
    keep <- keep[-i, ]
  }
  if (nrow(pool)) {
    pooled_row <- tibble(
      phenotype  = d$phenotype[1],
      ancestry   = "other_pooled",
      n_cases    = sum(pool$n_cases),
      n_geno_pos = sum(pool$n_geno_pos),
      n_pooled_groups = nrow(pool)
    )
    cat("[log-only] pooled into other_pooled for", d$phenotype[1], ":",
        paste(pool$ancestry, collapse = " "), "\n")
    keep <- keep |> mutate(n_pooled_groups = NA_integer_)
    out <- bind_rows(keep, pooled_row)
  } else {
    out <- keep |> mutate(n_pooled_groups = NA_integer_)
  }
  out
}

collapsed <- six_analytic |>
  group_split(phenotype) |>
  map_dfr(collapse_one) |>
  arrange(factor(phenotype, levels = PHENOS$phenotype), desc(n_cases)) |>
  mutate(pct_geno_pos = pct(n_geno_pos, n_cases, digits = 1),
         analysis_set = "all_samples", .before = 1)

if (violates(collapsed$n_cases) || violates(collapsed$n_geno_pos)) {
  report("WARNING collapsed table still holds a sub-MIN_CELL cell; it will be masked")
} else {
  report("collapsed table: every cell is 0 or >=", MIN_CELL, "- no masking needed")
}

chk <- collapsed |>
  group_by(phenotype) |>
  summarise(n_sum = sum(n_cases), gp_sum = sum(n_geno_pos), .groups = "drop") |>
  left_join(partition |> select(phenotype, n_frame_total, n_geno_pos_summed), by = "phenotype")
stopifnot(all(chk$n_sum == chk$n_frame_total), all(chk$gp_sum == chk$n_geno_pos_summed))
report("collapsed table still sums to the frame totals: PASS")

report_table(collapsed, "Collapsed releasable ancestry partition, analytic cohort")

shares <- function(d, label) {
  d |>
    group_by(phenotype) |>
    mutate(share_pct = 100 * n_cases / sum(n_cases)) |>
    ungroup() |>
    transmute(phenotype, ancestry, analysis_set = label, share_pct)
}

qc_cmp <- shares(six_analytic, "all_samples") |>
  rename(share_all_samples = share_pct) |>
  left_join(shares(six_primary, "primary") |>
              select(phenotype, ancestry, share_primary = share_pct),
            by = c("phenotype", "ancestry")) |>
  mutate(abs_shift_pp = abs(share_primary - share_all_samples))

qc_summary <- qc_cmp |>
  group_by(phenotype) |>
  summarise(max_abs_share_shift_pp = round(max(abs_shift_pp, na.rm = TRUE), 3),
            mean_abs_share_shift_pp = round(mean(abs_shift_pp, na.rm = TRUE), 3),
            .groups = "drop") |>
  mutate(n_cases_all_samples = partition$n_frame_total[match(phenotype, partition$phenotype)],
         n_cases_primary = map_int(phenotype, ~ {
           col <- PHENOS$pheno_col[PHENOS$phenotype == .x]
           sum(cohort[[col]][cohort$in_primary], na.rm = TRUE)
         })) |>
  mutate(n_dropped_by_qc = n_cases_all_samples - n_cases_primary)

MATERIAL_PP <- 0.5
if (max(qc_summary$max_abs_share_shift_pp) > MATERIAL_PP) {
  report("CHECK 3 QC robustness: FAIL - an ancestry share moves more than",
         MATERIAL_PP, "pp between the full analytic cohort and the primary QC-applied set")
} else {
  report("CHECK 3 QC robustness: PASS - largest ancestry-share shift is",
         max(qc_summary$max_abs_share_shift_pp), "pp (threshold", MATERIAL_PP, "pp)")
}

report_table(qc_summary, "QC robustness of the ancestry partition")

primary_out <- six_primary |>
  mutate(ancestry = factor(ancestry, levels = ANC_LEVELS)) |>
  arrange(factor(phenotype, levels = PHENOS$phenotype), ancestry) |>
  mutate(ancestry = as.character(ancestry),
         pct_geno_pos = pct(n_geno_pos, n_cases, digits = 1),
         analysis_set = "primary", .before = 1)
report_table(primary_out, "Ancestry breakdown on the primary QC-applied set")

report("done")
