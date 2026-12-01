# 09_gene_class.R
# Purpose: Gene-class carrier analyses, carriers by number of gene classes carried, and TTN variant-level concentration.
# Reported in: Table S8a
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/09_gene_class.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(rms)
})

source("tools/aou_report.R")

BACKUP <- Sys.getenv("CMP_BACKUP_DIR", unset = "cohort_inputs")
AUX <- Sys.getenv("AOU_AUX_DIR", unset = "aou_aux")

qc_flagged <- fread(file.path(AUX, "qc/flagged_samples.tsv"), select = "s")$s
cohort <- readRDS("cache/cohort.rds") |> filter(!person_id %in% qc_flagged)

CLASSES <- list(
  TTN          = "TTN",
  Sarcomeric   = c("MYH7", "MYBPC3", "TNNT2", "TNNI3", "TPM1", "MYL2", "MYL3",
                   "ACTC1", "TNNC1"),
  Desmosomal   = c("PKP2", "DSP", "DSC2", "DSG2"),
  Other_DCM    = c("LMNA", "FLNC", "BAG3", "DES", "SCN5A", "PRKAG2", "TMEM43")
)

for (cl in names(CLASSES)) {
  cols <- paste0(CLASSES[[cl]], "_carrier")
  cols <- cols[cols %in% names(cohort)]
  cohort[[paste0("class_", cl)]] <- as.integer(rowSums(cohort[, cols, drop = FALSE],
                                                       na.rm = TRUE) > 0)
}

class_sizes <- tibble(
  class = names(CLASSES),
  genes = map_chr(CLASSES, ~ paste(.x, collapse = " ")),
  n_carriers = map_int(names(CLASSES), ~ sum(cohort[[paste0("class_", .x)]]))
)
agg_ok(class_sizes)
report_table(class_sizes, "GENE CLASSES")

report("total carriers:", sum(cohort$carrier),
       "| sum across classes:", sum(class_sizes$n_carriers))

class_cols <- paste0("class_", names(CLASSES))
n_classes_per_carrier <- rowSums(cohort[cohort$carrier == 1, class_cols, drop = FALSE])

multiplicity <- tibble(gene_classes_carried = as.character(sort(unique(n_classes_per_carrier)))) |>
  mutate(n_carriers = map_int(gene_classes_carried,
                              ~ sum(n_classes_per_carrier == as.numeric(.x))),
         pct_of_carriers = pct(n_carriers, sum(cohort$carrier == 1), 1))

report_table(multiplicity, "carriers by number of gene classes carried")

excess <- sum(class_sizes$n_carriers) - sum(cohort$carrier == 1)
report("reconciliation: sum of class counts", sum(class_sizes$n_carriers),
       "- unique carriers", sum(cohort$carrier == 1), "= excess of",
       suppress(excess),
       "| the excess is the double-counting of participants who carry variants in",
       "two disjoint gene classes, not shared genes between classes")

outcomes <- c(has_hf = "ACHF", has_nonischemic_hf = "NIHF", has_cmp = "NICM")

class_model <- function(cl, y, label) {
  v <- paste0("class_", cl)
  d <- cohort |>
    filter(.data[[v]] == 1 | carrier == 0) |>
    filter(!is.na(.data[[y]]), !is.na(enroll_age), !is.na(sex_at_birth)) |>
    rename(perc_PGS = percentile_MostSimilarPop_PGS_HF)

  n_case_carrier <- sum(d[[y]] & d[[v]] == 1, na.rm = TRUE)
  if (n_case_carrier < MIN_CELL) {
    return(tibble(class = cl, outcome = label, n_class_cases = n_case_carrier,
                  OR = NA, lo = NA, hi = NA, p_interaction = NA))
  }

  assign("dd", datadist(d), envir = .GlobalEnv)
  options(datadist = "dd")

  f <- as.formula(sprintf("%s ~ rcs(enroll_age, 3) + sex_at_birth + %s + rcs(perc_PGS, 3)",
                          y, v))
  fit <- lrm(f, data = d, x = TRUE, y = TRUE)
  est <- unname(coef(fit)[v]); se <- unname(sqrt(vcov(fit)[v, v]))

  f_int <- as.formula(sprintf("%s ~ rcs(enroll_age, 3) + sex_at_birth + %s * rcs(perc_PGS, 3)",
                              y, v))
  fit_int <- lrm(f_int, data = d, x = TRUE, y = TRUE)
  a <- anova(fit_int)
  int_rows <- grep("All Interactions", rownames(a))
  p_int <- if (length(int_rows)) a[int_rows[1], "P"] else NA_real_

  tibble(class = cl, outcome = label, n_class_cases = n_case_carrier,
         OR = round(exp(est), 2),
         lo = round(exp(est - 1.96 * se), 2),
         hi = round(exp(est + 1.96 * se), 2),
         p_interaction = signif(p_int, 3))
}

class_results <- map_dfr(names(CLASSES), function(cl) {
  map_dfr(names(outcomes), ~ class_model(cl, .x, outcomes[[.x]]))
})

agg_ok(class_results)
report_table(class_results, "CARRIER OR BY GENE CLASS, WITH CLASS x PGS INTERACTION")

geno_cols <- names(fread("cache/genotype_matrix.csv", sep = "\t", nrows = 1))

parsed <- tibble(col = geno_cols) |>
  filter(str_detect(col, "^2-[0-9]+-")) |>
  mutate(pos = as.numeric(str_split_i(col, "-", 2))) |>
  filter(pos >= 178525989, pos <= 178830802)

report("TTN-locus variant columns found:", nrow(parsed))

ttn <- fread("cache/genotype_matrix.csv", sep = "\t",
             select = c("person_id", parsed$col)) |>
  filter(person_id %in% cohort$person_id)

carrier_counts <- tibble(
  variant = parsed$col,
  pos = parsed$pos,
  n_carriers = map_dbl(parsed$col, ~ sum(ttn[[.x]] > 0, na.rm = TRUE))
) |>
  filter(n_carriers > 0) |>
  arrange(desc(n_carriers))

report("distinct TTN variants observed in the analytic cohort:", nrow(carrier_counts))
report("TTN carriers (any):", sum(cohort$TTN_carrier, na.rm = TRUE))

tot <- sum(carrier_counts$n_carriers)
conc <- tibble(
  measure = c("variants seen once", "variants seen 2-4 times",
              "variants seen 5+ times", "share of carrier-alleles in top 10 variants"),
  value = c(sum(carrier_counts$n_carriers == 1),
            sum(carrier_counts$n_carriers >= 2 & carrier_counts$n_carriers <= 4),
            sum(carrier_counts$n_carriers >= 5),
            round(100 * sum(head(carrier_counts$n_carriers, 10)) / tot, 1))
)
report_table(conc, "TTN VARIANT-LEVEL CONCENTRATION")

median_pos <- median(parsed$pos)
ttn_pos <- ttn |>
  mutate(
    lower_half = as.integer(rowSums(across(all_of(carrier_counts$variant[carrier_counts$pos <  median_pos])), na.rm = TRUE) > 0),
    upper_half = as.integer(rowSums(across(all_of(carrier_counts$variant[carrier_counts$pos >= median_pos])), na.rm = TRUE) > 0)
  ) |>
  select(person_id, lower_half, upper_half)

d_ttn <- cohort |> inner_join(ttn_pos, by = "person_id")

ttn_or <- map_dfr(c("lower_half", "upper_half"), function(half) {
  map_dfr(names(outcomes), function(y) {
    d <- d_ttn |> filter(.data[[half]] == 1 | carrier == 0)
    n_c <- sum(d[[y]] & d[[half]] == 1, na.rm = TRUE)
    if (n_c < MIN_CELL) return(NULL)
    assign("dd", datadist(d), envir = .GlobalEnv); options(datadist = "dd")
    fit <- lrm(as.formula(sprintf("%s ~ rcs(enroll_age,3) + sex_at_birth + %s", y, half)),
               data = d, x = TRUE, y = TRUE)
    est <- unname(coef(fit)[half]); se <- unname(sqrt(vcov(fit)[half, half]))
    tibble(region = half, outcome = outcomes[[y]], n_cases = n_c,
           OR = round(exp(est), 2),
           lo = round(exp(est - 1.96 * se), 2),
           hi = round(exp(est + 1.96 * se), 2))
  })
})

agg_ok(ttn_or)
report_table(ttn_or, "TTN BY LOCUS POSITION - PROXY ONLY, NOT EXON/PSI-ANNOTATED")

report("done")
