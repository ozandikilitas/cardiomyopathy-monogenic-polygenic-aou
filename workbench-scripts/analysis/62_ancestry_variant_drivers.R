# 62_ancestry_variant_drivers.R
# Purpose: Variants and genes underlying ancestry differences in carrier prevalence: whether the higher prevalence
#          in under-represented groups could reflect population-specific benign variants misclassified as pathogenic
#          (Manrai et al., NEJM 2016), and which variants drive it in South Asian- and African-ancestry participants.
# Reported in: Table S11
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/62_ancestry_variant_drivers.R
#
# Basis: the full QC-clean genotyped cohort (413,843) - the prevalence analysis.
# Released: per-variant carrier counts by ancestry ONLY where >= 20; variant IDs
# (public coordinates) for variants meeting that in some ancestry; prevalence with
# the leading variants removed. gnomAD frequencies are joined outside the Workbench.

.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({ library(tidyverse); library(data.table) })
source("tools/aou_report.R"); source("tools/surv_helpers.R")
BACKUP <- Sys.getenv("CMP_BACKUP_DIR", unset = "cohort_inputs")

qc <- fread(file.path(AUX_DIR, "qc/flagged_samples.tsv"), select = "s")$s
g  <- fread("cache/genotype_matrix.csv", sep = "\t")
g  <- g[!person_id %in% qc]
stopifnot(nrow(g) == 413843L)   # genotyped carrier total is checked in the Workbench and not stated in released code
vcols <- grep("^[0-9XY]+-[0-9]+-[ACGT]+-[ACGT]+$", names(g), value = TRUE)
report("variant columns:", length(vcols))

vcf <- fread(cmd = paste("zcat", shQuote("variants/final_plp_variant_curation_gene.vcf.gz")), skip = "#CHROM") |>
  as_tibble() |>
  transmute(variant = paste(sub("^chr", "", `#CHROM`), POS, REF, ALT, sep = "-"),
            gene = str_match(INFO, "GENE=([^;]+)")[, 2], cava = str_match(INFO, "CAVA=([^;]+)")[, 2],
            class = str_match(INFO, "CLASS=([^;]+)")[, 2])

X <- as.matrix(g[, ..vcols]); X[is.na(X)] <- 0L; X <- X > 0
anc <- g$genetic_ancestry
stopifnot(all((rowSums(X) > 0) == (g$carrier == 1)))   # carrier flag = any P/LP variant

tot <- tibble(ancestry = anc, carrier = g$carrier) |> group_by(ancestry) |>
  summarise(n = n(), carriers = sum(carrier), .groups = "drop") |> mutate(prev_pct = 100 * carriers / n)

# per-variant x ancestry carrier counts (long), joined to gene/class
cnt <- map_dfr(unique(anc), function(a) {
  tibble(variant = vcols, ancestry = a, n_carriers = colSums(X[anc == a, , drop = FALSE]))
}) |> left_join(tot |> select(ancestry, n_anc = n, carriers_anc = carriers), by = "ancestry") |>
  mutate(carrier_freq_pct = 100 * n_carriers / n_anc, share_of_anc_carriers_pct = 100 * n_carriers / carriers_anc)

eur <- cnt |> filter(ancestry == "eur") |> select(variant, eur_carriers = n_carriers, eur_freq_pct = carrier_freq_pct)

drivers <- cnt |> filter(ancestry %in% c("sas", "afr"), n_carriers >= MIN_CELL) |>
  left_join(eur, by = "variant") |> left_join(vcf, by = "variant") |>
  mutate(eur_carriers = suppress(eur_carriers),
         eur_freq_pct = if_else(eur_carriers == paste0("<", MIN_CELL) | eur_carriers == "0", NA_real_, eur_freq_pct),
         fold_vs_eur = carrier_freq_pct / eur_freq_pct) |>
  arrange(ancestry, desc(n_carriers)) |>
  transmute(ancestry, variant, gene, cava, class, n_carriers, carrier_freq_pct = signif(carrier_freq_pct, 3),
            share_of_anc_carriers_pct = round(share_of_anc_carriers_pct, 1), eur_carriers,
            eur_freq_pct = signif(eur_freq_pct, 3), fold_vs_eur = signif(fold_vs_eur, 3))
report_table(drivers, "Variants with >=20 carriers in South Asian or African ancestry")

# prevalence with the leading (>=20-carrier) variants removed, every ancestry
drop_prev <- map_dfr(c("sas", "afr"), function(a) {
  lead <- drivers$variant[drivers$ancestry == a]
  keep <- setdiff(vcols, lead)
  still <- rowSums(X[, keep, drop = FALSE]) > 0
  tibble(ancestry = unique(anc), removed_for = a) |>
    mutate(prev_all_pct = map_dbl(ancestry, ~ 100 * mean(g$carrier[anc == .x])),
           prev_without_pct = map_dbl(ancestry, ~ 100 * mean(still[anc == .x])),
           carriers_without = map_int(ancestry, ~ sum(still[anc == .x])),
           n_variants_removed = length(lead))
}) |>
  # complementary suppression: the removed count (all - without) must itself be 0 or >= MIN_CELL, else differencing reveals a small cell
  mutate(carriers_all = map_int(ancestry, ~ sum(g$carrier[anc == .x])), removed = carriers_all - carriers_without,
         ok = ancestry == removed_for & carriers_without >= MIN_CELL & (removed == 0 | removed >= MIN_CELL),  # other ancestries: removed count = sum of per-variant cells, some < MIN_CELL
         prev_all_pct = if_else(carriers_all >= MIN_CELL, round(prev_all_pct, 3), NA_real_),
         prev_without_pct = if_else(ok, round(prev_without_pct, 3), NA_real_),
         carriers_without = if_else(ok, format(carriers_without, big.mark = ","), "suppressed")) |>
  select(-carriers_all, -removed, -ok)
report_table(drop_prev, "Carrier prevalence (%) by ancestry with the SAS- or AFR-leading variants removed")

report_table(tot |> mutate(prev_pct = if_else(carriers >= MIN_CELL, round(prev_pct, 3), NA_real_), across(c(n, carriers), suppress)),
             "Carrier prevalence by ancestry (full genotyped cohort)")
# gene-level carriers by ancestry (a participant counts once per gene)
gene_of <- vcf$gene[match(vcols, vcf$variant)]
genes <- sort(unique(na.omit(gene_of)))
G <- sapply(genes, function(gn) rowSums(X[, which(gene_of == gn), drop = FALSE]) > 0)
by_gene <- map_dfr(c("eur", "afr", "amr", "eas", "sas", "mid"), function(a) {
  i <- anc == a
  tibble(ancestry = a, gene = genes, carriers = colSums(G[i, , drop = FALSE]), n = sum(i))
}) |> mutate(freq_per_1000 = if_else(carriers >= MIN_CELL, round(1000 * carriers / n, 2), NA_real_),
             carriers = suppress(carriers)) |> select(-n)
report_table(by_gene |> pivot_wider(names_from = ancestry, values_from = c(carriers, freq_per_1000)),
             "Gene-level carriers and carriers per 1,000 by ancestry")
report("done")
