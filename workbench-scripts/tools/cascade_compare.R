# cascade_compare.R
# Purpose: Attrition cascade, from the same inputs, of the cohort construction restricted to self-reported
#          White, Black or Hispanic participants and of the full construction (all genetic ancestries);
#          primary cohort by genetic ancestry; participants added by self-reported category.
# Reported in: Supplementary Tables S5a and S17
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript tools/cascade_compare.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({ library(tidyverse); library(data.table) })
source("tools/aou_report.R"); source("tools/surv_helpers.R")
BACKUP <- Sys.getenv("CMP_BACKUP_DIR", unset = "cohort_inputs")

qc   <- fread(file.path(AUX_DIR, "qc/flagged_samples.tsv"), select = "s")$s
geno <- fread("cache/genotype_matrix.csv", sep = "\t",
              select = c("person_id", "genetic_ancestry", "carrier")) |>
  as_tibble() |> mutate(person_id = as.numeric(person_id)) |> filter(!person_id %in% qc)
demog <- fread("cache/demographics_all_wgs.csv") |> as_tibble() |> mutate(person_id = as.numeric(person_id))
sr3  <- demog$person_id[demog$self_reported_category_concept_id %in% c(8516, 1586147, 8527)]
phen <- readRDS("cache/final_phen_df_full.rds") |> distinct(person_id, .keep_all = TRUE) |>
  mutate(person_id = as.numeric(person_id))
coded <- phen$person_id
span  <- phen$person_id[(phen$last_ehr_age - phen$first_ehr_age) > 1]
prim  <- load_primary_cohort()$person_id

g <- geno |> mutate(in_sr3 = person_id %in% sr3, coded = person_id %in% coded,
                    span = person_id %in% span, prim = person_id %in% prim)
stopifnot(all(g$prim == (g$coded & g$span)))

step <- function(df, lbl) df |> summarise(step = lbl, n = n(), carriers = sum(carrier))
casc <- bind_rows(
  step(g, "1 genotyped, QC-clean"),
  step(g |> filter(in_sr3), "S2 race/ethnicity-restricted: self-report White/Black/Hispanic"),
  step(g |> filter(in_sr3, coded), "S3 race/ethnicity-restricted: + >=1 dated condition/procedure"),
  step(g |> filter(in_sr3, coded, span), "S4 race/ethnicity-restricted: + EHR span >1 y"),
  step(g |> filter(coded), "N2 no race/ethnicity restriction: >=1 dated condition/procedure"),
  step(g |> filter(coded, span), "N3 no race/ethnicity restriction: + EHR span >1 y  [primary]")) |>
  mutate(pct_of_genotyped = round(100 * n / n[1], 1), carrier_pct = round(100 * carriers / n, 3),
         across(c(n, carriers), suppress))
report_table(casc, "ATTRITION restricted vs full cohort (RData pipeline)")

anc <- g |> group_by(genetic_ancestry) |>
  summarise(genotyped = n(), sub_primary = sum(in_sr3 & prim), new_primary = sum(prim),
            added = new_primary - sub_primary,
            sub_carriers = sum(in_sr3 & prim & carrier == 1), new_carriers = sum(prim & carrier == 1),
            .groups = "drop") |>
  mutate(pct_sub = round(100 * sub_primary / genotyped, 1), pct_new = round(100 * new_primary / genotyped, 1),
         across(c(genotyped, sub_primary, new_primary, added, sub_carriers, new_carriers), suppress))
report_table(anc, "PRIMARY COHORT BY GENETIC ANCESTRY restricted vs full cohort")

added <- g |> filter(prim, !in_sr3) |> left_join(demog |> select(person_id, self_reported_category), by = "person_id") |>
  count(self_reported_category, name = "n") |> arrange(desc(n)) |> mutate(n = suppress(n))
report_table(added, "ADDED PARTICIPANTS by self-reported category")
