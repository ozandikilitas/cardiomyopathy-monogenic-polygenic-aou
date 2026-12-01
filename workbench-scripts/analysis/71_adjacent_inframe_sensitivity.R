# 71_adjacent_inframe_sensitivity.R
# Purpose: sensitivity analysis recoding as non-carriers the participants whose only P/LP evidence is
#          one of the 15 adjacent in-frame candidate pairs from script 69.
# Reported in: Methods (TTN complex-allele reclassification)
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/71_adjacent_inframe_sensitivity.R
# Recoded: both pair members carried, no other P/LP variant, no lone frameshift. Reported: carrier
# prevalence (full genotyped cohort) and carrier-only / joint (carrier + PGS) HRs for the five outcomes
# (analytic cohort), primary vs recoded. Same survival construction as 60_interaction_ancestry_censoring.R
# (tools/surv_helpers.R build_surv; age time scale, delayed entry, death competing).
# Every released count >= 20, else suppressed.
.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({ library(tidyverse); library(survival); library(data.table) })
source("tools/aou_report.R"); source("tools/surv_helpers.R")

INFRAME <- fread("controlled-input/adjacent_inframe_pairs.tsv")  # columns a, b (variant IDs);
# controlled input, not distributed: the pairs are rare variants with fewer than 20 carriers each.

# ---- who would be recoded (full genotyped cohort) ----------------------------
qc <- fread(file.path(AUX_DIR, "qc/flagged_samples.tsv"), select = "s")$s
g  <- fread("cache/genotype_matrix.csv", sep = "\t")
g  <- g[!person_id %in% qc]
vcols <- grep("^[0-9XY]+-[0-9]+-[ACGT]+-[ACGT]+$", names(g), value = TRUE)
stopifnot(nrow(g) == 413843L, all(c(INFRAME$a, INFRAME$b) %in% vcols))
X <- as.matrix(g[, ..vcols]); X[is.na(X)] <- 0L; X <- X > 0
pair_hit <- Reduce(`|`, map2(INFRAME$a, INFRAME$b, ~ X[, .x] & X[, .y]))
involved <- unique(c(INFRAME$a, INFRAME$b))
other <- rowSums(X[, setdiff(vcols, involved), drop = FALSE]) > 0
lone  <- Reduce(`|`, map2(INFRAME$a, INFRAME$b, ~ xor(X[, .x], X[, .y])))
recode_ids <- g$person_id[pair_hit & !other & !lone]
report("recoded to non-carrier (genotyped):", suppress(length(recode_ids)))

# Overall only: per-ancestry primary-vs-recoded counts would differ by <20 and allow
# recovery of small cells by subtraction (complementary disclosure).
n_rec <- length(recode_ids)
if (n_rec >= MIN_CELL) {
  report("carrier prevalence, genotyped cohort: primary", round(100 * sum(g$carrier) / nrow(g), 3),
         "% -> recoded", round(100 * (sum(g$carrier) - n_rec) / nrow(g), 3), "%")
} else report("recoded n < 20: prevalence change not released")
rm(X, g); invisible(gc())

# ---- HRs (analytic cohort), same construction as script 60 -------------------
cohort <- load_primary_cohort()
specs <- tribble(~label, ~outcome, ~age_col, ~pgs,
  "ACHF", "has_hf", "age_hf", "HF", "NIHF", "has_nonischemic_hf", "age_hf", "HF",
  "NICM", "has_cmp", "age_cmp", "HF", "HCM", "has_hcm", "age_hcm", "HCM", "DCM", "has_dcm", "age_dcm", "DCM")
prep <- function(df, outcome, age_col, pgs) {
  build_surv(df, outcome, age_col) |>
    mutate(Z_PGS = .data[[paste0("Z_MostSimilarPop_PGS_", pgs)]], ev = as.integer(status == 1)) |>
    filter(!is.na(sex_at_birth), !is.na(Z_PGS), stop - entry > 1e-6)
}
ci <- function(fit, term) {
  b <- coef(fit)[term]; se <- sqrt(diag(vcov(fit)))[term]
  tibble(HR = signif(exp(b), 3), lo = signif(exp(b - 1.96 * se), 3), hi = signif(exp(b + 1.96 * se), 3))
}
hr <- pmap_dfr(specs, function(label, outcome, age_col, pgs) {
  map_dfr(c("primary", "adjacent in-frame pairs recoded"), function(set) {
    df <- if (set == "primary") cohort else cohort |> mutate(carrier = if_else(person_id %in% recode_ids, 0L, as.integer(carrier)))
    d <- prep(df, outcome, age_col, pgs); nc <- sum(d$ev == 1 & d$carrier == 1)
    if (nc < MIN_CELL) return(tibble(outcome = label, set = set, carrier_events = "<20"))
    ce <- if (set == "primary") suppress(nc) else ">=20"
    bind_rows(ci(coxph(Surv(entry, stop, ev) ~ carrier + sex_at_birth, data = d), "carrier") |> mutate(model = "carrier-only"),
              ci(coxph(Surv(entry, stop, ev) ~ carrier + Z_PGS + sex_at_birth, data = d), "carrier") |> mutate(model = "joint")) |>
      mutate(outcome = label, set = set, carrier_events = ce, .before = 1)
  })
})
report_table(hr, "Carrier HRs with adjacent in-frame candidate pairs recoded as non-carriers")
report("done")
