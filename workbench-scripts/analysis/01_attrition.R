# 01_attrition.R
# Purpose: Cohort attrition cascade from the genotyped cohort to the EHR-linked analytic cohort, with retained-versus-excluded
#          comparisons, on all samples and on the primary (QC-flagged samples excluded) basis.
# Reported in: Table S5a and Table S17 context
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/01_attrition.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
})

source("tools/aou_report.R")

BACKUP <- Sys.getenv("CMP_BACKUP_DIR", unset = "cohort_inputs")
AUX <- Sys.getenv("AOU_AUX_DIR", unset = "aou_aux")

load(file.path(BACKUP, "phenotyping_intermediate_space.RData"))

geno_all <- fread("cache/genotype_matrix.csv",
                  sep = "\t",
                  select = c("person_id", "genetic_ancestry", "carrier"))

pgs <- fread(file.path(BACKUP, "calc_results/NatGen_HeartFailure/aou/score/aou_pgs.txt.gz"),
             select = c("IID")) |>
  distinct(person_id = as.integer(IID))

qc_flagged <- fread(file.path(AUX, "qc/flagged_samples.tsv"), select = "s")$s

phen_all <- final_phen_df |> distinct(person_id, .keep_all = TRUE)

run_cascade <- function(drop_qc) {
  geno <- if (drop_qc) geno_all |> filter(!person_id %in% qc_flagged) else geno_all
  step2 <- if (drop_qc) phen_all |> filter(!person_id %in% qc_flagged) else phen_all

  step3  <- step2 |> filter((last_ehr_age - first_ehr_age) > 1)
  step4a <- step3 |> inner_join(geno, by = "person_id")
  step4b <- step4a |> inner_join(pgs, by = "person_id")

  cascade <- tibble(
    step = c("1_wgs_participants",
             "2_has_coded_event",
             "3_ehr_span_gt_1yr",
             "4a_genotype_available",
             "4b_pgs_available"),
    n_remaining = c(nrow(geno), nrow(step2), nrow(step3), nrow(step4a), nrow(step4b))
  ) |>
    mutate(n_dropped  = lag(n_remaining) - n_remaining,
           pct_of_wgs = round(100 * n_remaining / nrow(geno), 1))

  carrier <- geno |>
    mutate(group = if_else(person_id %in% step4b$person_id, "retained", "excluded")) |>
    group_by(group) |>
    summarise(n = n(), n_carriers = sum(carrier, na.rm = TRUE), .groups = "drop") |>
    mutate(carrier_pct = round(100 * n_carriers / n, 3))

  tst <- prop.test(carrier$n_carriers, carrier$n)

  list(geno = geno, step2 = step2, step4b = step4b,
       cascade = cascade, carrier = carrier, test = tst)
}

all_set <- run_cascade(FALSE)
prim   <- run_cascade(TRUE)

report("primary cascade endpoints: WGS", nrow(prim$geno),
       "-> analytic", nrow(prim$step4b), "| PASS")

step2   <- prim$step2
step4b  <- prim$step4b
geno    <- prim$geno
cascade <- prim$cascade

agg_ok(cascade)
report_table(cascade, "ATTRITION CASCADE")

included_ids <- step4b$person_id

compare <- step2 |>
  mutate(across(starts_with("prev_"), ~ replace_na(.x, FALSE)),
         group = if_else(person_id %in% included_ids, "retained", "excluded")) |>
  group_by(group) |>
  summarise(
    n                = n(),
    median_enroll_age = median(enroll_age, na.rm = TRUE),
    pct_female       = round(100 * mean(sex_at_birth == "Female", na.rm = TRUE), 1),
    median_ehr_span  = median(last_ehr_age - first_ehr_age, na.rm = TRUE),
    pct_prev_hf      = round(100 * mean(prev_hf), 2),
    pct_prev_cmp     = round(100 * mean(prev_cmp), 2),
    pct_any_hf       = round(100 * mean(has_hf), 2),
    pct_any_cmp      = round(100 * mean(has_cmp), 2),
    pct_died         = round(100 * mean(!is.na(death_age)), 2),
    .groups = "drop"
  )

agg_ok(compare)
report_table(compare, "RETAINED vs EXCLUDED")

carrier_by_group <- prim$carrier

agg_ok(carrier_by_group)
report_table(carrier_by_group, "CARRIER PREVALENCE, RETAINED vs EXCLUDED")

tst <- prim$test
report("SELECTION TEST: carrier prevalence retained vs excluded,",
       "chisq =", round(tst$statistic, 2),
       ", p =", format.pval(tst$p.value, digits = 3),
       ", diff =", round(100 * diff(rev(tst$estimate)), 3), "percentage points")

fu <- step4b |>
  mutate(inc_FU = as.numeric(interval(enroll_date, last_ehr_date) / years(1))) |>
  summarise(
    n                 = n(),
    n_negative_fu     = sum(inc_FU < 0, na.rm = TRUE),
    n_under_1yr_fu    = sum(inc_FU >= 0 & inc_FU < 1, na.rm = TRUE),
    median_fu_years   = round(median(inc_FU, na.rm = TRUE), 2),
    q25_fu_years      = round(quantile(inc_FU, .25, na.rm = TRUE), 2),
    q75_fu_years      = round(quantile(inc_FU, .75, na.rm = TRUE), 2)
  )

agg_ok(fu)
report_table(fu, "POST-ENROLLMENT FOLLOW-UP IN ANALYTIC COHORT")

casc_at <- function(res, s, col) res$cascade[[col]][res$cascade$step == s]

base_diff <- tibble(
  quantity = c("wgs_participants",
               "n_dropped_no_coded_record",
               "pct_dropped_no_coded_record",
               "n_has_coded_event",
               "n_dropped_ehr_span_le_1yr",
               "pct_dropped_ehr_span_le_1yr",
               "n_ehr_span_gt_1yr",
               "n_analytic_cohort",
               "n_carriers_retained",
               "carrier_pct_retained",
               "n_carriers_excluded",
               "carrier_pct_excluded",
               "selection_test_chisq",
               "selection_test_p"),
  all_samples = c(
    casc_at(all_set, "1_wgs_participants", "n_remaining"),
    casc_at(all_set, "2_has_coded_event", "n_dropped"),
    round(100 * casc_at(all_set, "2_has_coded_event", "n_dropped") /
            casc_at(all_set, "1_wgs_participants", "n_remaining"), 1),
    casc_at(all_set, "2_has_coded_event", "n_remaining"),
    casc_at(all_set, "3_ehr_span_gt_1yr", "n_dropped"),
    round(100 * casc_at(all_set, "3_ehr_span_gt_1yr", "n_dropped") /
            casc_at(all_set, "1_wgs_participants", "n_remaining"), 1),
    casc_at(all_set, "3_ehr_span_gt_1yr", "n_remaining"),
    casc_at(all_set, "4b_pgs_available", "n_remaining"),
    all_set$carrier$n_carriers[all_set$carrier$group == "retained"],
    all_set$carrier$carrier_pct[all_set$carrier$group == "retained"],
    all_set$carrier$n_carriers[all_set$carrier$group == "excluded"],
    all_set$carrier$carrier_pct[all_set$carrier$group == "excluded"],
    round(unname(all_set$test$statistic), 2),
    signif(all_set$test$p.value, 3)),
  primary = c(
    casc_at(prim, "1_wgs_participants", "n_remaining"),
    casc_at(prim, "2_has_coded_event", "n_dropped"),
    round(100 * casc_at(prim, "2_has_coded_event", "n_dropped") /
            casc_at(prim, "1_wgs_participants", "n_remaining"), 1),
    casc_at(prim, "2_has_coded_event", "n_remaining"),
    casc_at(prim, "3_ehr_span_gt_1yr", "n_dropped"),
    round(100 * casc_at(prim, "3_ehr_span_gt_1yr", "n_dropped") /
            casc_at(prim, "1_wgs_participants", "n_remaining"), 1),
    casc_at(prim, "3_ehr_span_gt_1yr", "n_remaining"),
    casc_at(prim, "4b_pgs_available", "n_remaining"),
    prim$carrier$n_carriers[prim$carrier$group == "retained"],
    prim$carrier$carrier_pct[prim$carrier$group == "retained"],
    prim$carrier$n_carriers[prim$carrier$group == "excluded"],
    prim$carrier$carrier_pct[prim$carrier$group == "excluded"],
    round(unname(prim$test$statistic), 2),
    signif(prim$test$p.value, 3))
)

is_count <- !grepl("^pct_|^carrier_pct|^selection_test", base_diff$quantity)
stopifnot(all(base_diff$all_samples[is_count] >= MIN_CELL),
          all(base_diff$primary[is_count] >= MIN_CELL))

report_table(base_diff, "ATTRITION base diff all samples vs primary")

report("done")
