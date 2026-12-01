# 68_adjacent_plp_pairs.R
# Purpose: screen for adjacent P/LP variant pairs that, like the TTN pair 2-178532669-C-CCCCAA +
#          2-178532670-GGT-G, might be one complex allele annotated as two.
# Reported in: Methods (TTN complex-allele reclassification)
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/68_adjacent_plp_pairs.R
# Lists every pair of P/LP variants within 25 bp of each other in the genotype file, with carriers of
# each and of both (QC-clean genotyped cohort). Variant IDs are public coordinates; counts are released
# only if >= 20 or 0.
.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({ library(tidyverse); library(data.table) })
source("tools/aou_report.R"); source("tools/surv_helpers.R")

qc <- fread(file.path(AUX_DIR, "qc/flagged_samples.tsv"), select = "s")$s
g  <- fread("cache/genotype_matrix.csv", sep = "\t")
g  <- g[!person_id %in% qc]
vcols <- grep("^[0-9XY]+-[0-9]+-[ACGT]+-[ACGT]+$", names(g), value = TRUE)
TTN_PAIR <- c("2-178532669-C-CCCCAA", "2-178532670-GGT-G")
report("variant columns:", length(vcols), "| TTN pair columns present (reclassified, kept in file):",
       sum(TTN_PAIR %in% names(g)))

v <- tibble(variant = vcols) |>
  separate(variant, c("chr", "pos", "ref", "alt"), sep = "-", remove = FALSE, convert = TRUE) |>
  mutate(end = pos + nchar(ref) - 1) |> arrange(chr, pos)
pairs <- v |> inner_join(v, by = "chr", suffix = c("_a", "_b"), relationship = "many-to-many") |>
  filter(pos_a < pos_b | (pos_a == pos_b & variant_a < variant_b), pos_b - end_a <= 25)
report("adjacent pairs (<= 25 bp):", nrow(pairs))

X <- as.matrix(g[, ..vcols]); X[is.na(X)] <- 0L; X <- X > 0
out <- pairs |> rowwise() |> mutate(
  n_a = sum(X[, variant_a]), n_b = sum(X[, variant_b]), n_both = sum(X[, variant_a] & X[, variant_b]),
  share_of_a_with_b = if (n_a > 0) n_both / n_a else NA_real_) |> ungroup() |>
  mutate(is_ttn_pair = variant_a %in% TTN_PAIR & variant_b %in% TTN_PAIR,
         flag = n_both > 0 & share_of_a_with_b >= 0.5) |>
  transmute(variant_a, variant_b, gap_bp = pos_b - end_a, is_ttn_pair, flag,
            share_of_a_with_b = if_else(n_both >= MIN_CELL, round(share_of_a_with_b, 2), NA_real_),
            n_a = suppress(n_a), n_b = suppress(n_b), n_both = suppress(n_both))
report("pairs with any co-carriers:", sum(out$n_both != "0"), "| flagged (>=50% of carriers of the first carry both):",
       sum(out$flag), "| of which the known TTN pair:", sum(out$flag & out$is_ttn_pair))
report_table(out |> filter(n_both != "0" | flag), "Adjacent P/LP variant pairs with co-carriers")
report("done")
