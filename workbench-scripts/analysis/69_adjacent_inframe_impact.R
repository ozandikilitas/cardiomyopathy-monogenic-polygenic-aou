# 69_adjacent_inframe_impact.R
# Purpose: descriptive count of carriers touched by adjacent P/LP pairs that could be single in-frame
#          complex alleles (no reclassification).
# Reported in: Methods (TTN complex-allele reclassification)
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/69_adjacent_inframe_impact.R
# Script 68 found 28 adjacent P/LP pairs (besides the TTN pair) with co-carriers. Pairs whose combined
# length change is a multiple of 3 could be single in-frame complex alleles, as the TTN pair was.
#   n_cocarriers   : people carrying both members of at least one in-frame pair
#   n_only_via_pair: of those, people with no other P/LP variant (would stop being
#                    carriers if every such pair were reclassified)
# Totals over pairs, overall and in the analytic cohort; each >= 20 or "<20".
.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({ library(tidyverse); library(data.table) })
source("tools/aou_report.R"); source("tools/surv_helpers.R")

INFRAME <- fread("controlled-input/adjacent_inframe_pairs.tsv")  # columns a, b (variant IDs);
# controlled input, not distributed: the pairs are rare variants with fewer than 20 carriers each.

qc <- fread(file.path(AUX_DIR, "qc/flagged_samples.tsv"), select = "s")$s
g  <- fread("cache/genotype_matrix.csv", sep = "\t")
g  <- g[!person_id %in% qc]
vcols <- grep("^[0-9XY]+-[0-9]+-[ACGT]+-[ACGT]+$", names(g), value = TRUE)
stopifnot(all(c(INFRAME$a, INFRAME$b) %in% vcols))
X <- as.matrix(g[, ..vcols]); X[is.na(X)] <- 0L; X <- X > 0

pair_hit <- Reduce(`|`, map2(INFRAME$a, INFRAME$b, ~ X[, .x] & X[, .y]))
involved <- unique(c(INFRAME$a, INFRAME$b))
other <- rowSums(X[, setdiff(vcols, involved), drop = FALSE]) > 0
# carriers of a pair variant without its partner keep that variant as a frameshift
lone <- Reduce(`|`, map2(INFRAME$a, INFRAME$b, ~ xor(X[, .x], X[, .y])))
only_pair <- pair_hit & !other & !lone

an <- g$person_id %in% load_primary_cohort()$person_id
gene <- if_else(str_starts(involved, "2-"), "TTN", if_else(str_starts(involved, "3-"), "SCN5A", "FLNC"))
out <- tibble(
  cohort = c("QC-clean genotyped (413,843)", "analytic cohort"),
  carriers_total = c(suppress(sum(g$carrier)), suppress(sum(g$carrier & an))),
  n_cocarriers_inframe_pair = c(suppress(sum(pair_hit)), suppress(sum(pair_hit & an))),
  n_would_lose_carrier_status = c(suppress(sum(only_pair)), suppress(sum(only_pair & an))))
report("in-frame candidate pairs:", nrow(INFRAME), "| genes:", paste(names(table(gene)), table(gene), collapse = "; "))
report_table(out, "Carriers touched by adjacent in-frame candidate pairs (descriptive)")
report("done")
