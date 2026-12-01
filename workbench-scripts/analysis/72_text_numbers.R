# 72_text_numbers.R
# Purpose: values quoted in the text and supplementary tables that no other script outputs; each
#          block reuses the construction of the script named below.
# Reported in: Tables S1c, S3a, S8a, S9a; text
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/72_text_numbers.R
#   A  non-carrier penetrance at 50/70 (KM, entry at first EHR = Figure 3 scheme; 20_/07_ build_scheme)
#   B  PGS mean difference carriers vs non-carriers (Welch t-test; as in 11_mono_poly_overlap.R)
#   C  carrier x high-PGS (>=95th pct) independence chi-square (as in 11_mono_poly_overlap.R)
#   D  omnibus carrier-prevalence homogeneity across ancestry (as in 13_; groups with <20 carriers dropped)
#   E  TTN variant chain: curated -> genotype-matrix column -> >=1 carrier (as in 48_sensitivity_batch.R),
#      TTN complex allele excluded
# Counts are of variants or are >= MIN_CELL; nothing participant-level is written.
# Block letters match the report_table() labels below.
.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({ library(tidyverse); library(data.table); library(survival) })
source("tools/aou_report.R"); source("tools/surv_helpers.R")
AUX <- Sys.getenv("AOU_AUX_DIR", unset = "aou_aux")
qc <- fread(file.path(AUX, "qc/flagged_samples.tsv"), select = "s")$s
cohort <- readRDS("cache/cohort.rds") |> filter(!person_id %in% qc)
report("analytic cohort:", nrow(cohort))

# ---- A: non-carrier penetrance, Figure 3 scheme (entry at first EHR) ----------
km_at <- function(outcome, age_col, carr) {
  d <- cohort |> filter(carrier == carr) |>
    mutate(event = as.integer(.data[[outcome]]), event_age = .data[[age_col]],
           entry = first_ehr_age, stop = coalesce(event_age, FU_age)) |>
    filter(stop > entry) |>
    mutate(event = if_else(stop > 90, 0L, coalesce(event, 0L)), stop = pmin(stop, 90)) |>
    filter(!is.na(entry), !is.na(stop), stop > entry)
  s <- summary(survfit(Surv(entry, stop, event) ~ 1, data = d), times = c(50, 70), extend = TRUE)
  tibble(age = s$time, n_at_risk = s$n.risk, cum_inc_pct = round(100 * (1 - s$surv), 1),
         lo = round(100 * (1 - s$upper), 1), hi = round(100 * (1 - s$lower), 1))
}
SPECS <- tribble(~outcome, ~age_col, ~label,
  "has_hf", "age_hf", "ACHF", "has_nonischemic_hf", "age_hf", "NIHF", "has_cmp", "age_cmp", "NICM")
pen <- pmap_dfr(SPECS, function(outcome, age_col, label)
  bind_rows(km_at(outcome, age_col, 1) |> mutate(group = "carriers"),
            km_at(outcome, age_col, 0) |> mutate(group = "non-carriers")) |> mutate(outcome = label, .before = 1)) |>
  mutate(n_at_risk = suppress(n_at_risk))
report_table(pen, "A penetrance at 50 and 70, carriers and non-carriers, entry at first EHR (Figure 3 scheme)")

# ---- B, C: PGS orthogonality (script 11 construction) -------------------------
o <- cohort |> mutate(Z_PGS = Z_MostSimilarPop_PGS_HF, perc_PGS = percentile_MostSimilarPop_PGS_HF) |>
  filter(!is.na(Z_PGS)) |> mutate(high_PGS = as.integer(perc_PGS >= 95))
tt <- t.test(Z_PGS ~ carrier, data = o)
chi <- chisq.test(table(o$carrier, o$high_PGS))
bc <- tibble(test = c("PGS mean difference (carriers - non-carriers), Welch t", "carrier x high PGS (>=95th) chi-square"),
             estimate = c(round(unname(diff(tt$estimate)), 4), round(unname(chi$statistic), 3)),
             p = signif(c(tt$p.value, chi$p.value), 2),
             pct_high_in_carriers = c(NA, round(100 * mean(o$high_PGS[o$carrier == 1]), 1)),
             pct_high_overall = c(NA, round(100 * mean(o$high_PGS), 1)))
report_table(bc, "B C PGS orthogonality tests (analytic cohort)")

# ---- D: ancestry homogeneity of carrier prevalence ----------------------------
g <- fread("cache/genotype_matrix.csv", sep = "\t", select = c("person_id", "genetic_ancestry", "carrier")) |>
  as_tibble() |> filter(!person_id %in% qc) |> mutate(carrier = as.integer(carrier > 0))
keep <- g |> group_by(genetic_ancestry) |> summarise(nc = sum(carrier)) |> filter(nc >= MIN_CELL) |> pull(genetic_ancestry)
gk <- g |> filter(genetic_ancestry %in% keep)
chi_a <- chisq.test(table(gk$genetic_ancestry, gk$carrier))
report_table(tibble(test = "carrier prevalence homogeneity across ancestry (groups with >=20 carriers)",
                    n_groups = length(keep), chisq = round(unname(chi_a$statistic), 2),
                    df = unname(chi_a$parameter), p = signif(chi_a$p.value, 2)),
             "D ancestry homogeneity chi-square")

# ---- E: TTN variant chain (as in 48_), complex allele excluded ----------------
V <- "variants"
vcf <- fread(cmd = paste("zcat", shQuote(file.path(V, "final_plp_variant_curation_gene.vcf.gz"))),
             skip = "#CHROM", sep = "\t") |> as_tibble() |>
  mutate(gene = str_match(INFO, "GENE=([^;]+)")[, 2])
TTN_PAIR <- c("2-178532669-C-CCCCAA", "2-178532670-GGT-G")
ttn <- vcf |> filter(gene == "TTN", !ID %in% TTN_PAIR) |> pull(ID)
gcols <- names(fread("cache/genotype_matrix.csv", sep = "\t", nrows = 1))
present <- intersect(ttn, gcols)
gt <- fread("cache/genotype_matrix.csv", sep = "\t", select = unique(c("person_id", present))) |>
  filter(!person_id %in% qc)
any_carrier <- function(df) sum(vapply(present, function(v) any(df[[v]] > 0, na.rm = TRUE), logical(1)))
report_table(tibble(bucket = c("curated P/LP TTN variants (complex allele excluded)",
                               "present as a genotype-matrix column",
                               "present with >= 1 carrier, genotyped cohort",
                               "present with >= 1 carrier, analytic cohort"),
                    n_variants = c(length(ttn), length(present), any_carrier(gt),
                                   any_carrier(gt |> filter(person_id %in% cohort$person_id)))),
             "E TTN variant chain")
report("done")
