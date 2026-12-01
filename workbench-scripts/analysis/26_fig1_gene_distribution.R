# 26_fig1_gene_distribution.R
# Purpose: Per-gene variant and carrier counts and per-gene carrier rates by ancestry in the full genotyped cohort (QC-flagged samples excluded).
# Reported in: Fig. 1 inputs; Source Data, Fig. 1
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/26_fig1_gene_distribution.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
})

source("tools/aou_report.R")
source("tools/fig_style.R")

BACKUP <- Sys.getenv("CMP_BACKUP_DIR", unset = "cohort_inputs")
AUX <- Sys.getenv("AOU_AUX_DIR", unset = "aou_aux")

GENES_22 <- c("PKP2", "DSP", "DSC2", "TMEM43", "DSG2",
              "TNNT2", "LMNA", "FLNC", "TTN", "BAG3", "DES", "RBM20", "TNNC1", "SCN5A",
              "MYH7", "MYBPC3", "TNNI3", "TPM1", "MYL3", "ACTC1", "PRKAG2", "MYL2")

geno_cols <- names(fread("cache/genotype_matrix.csv", sep = "\t", nrows = 1))
keep_cols <- c("person_id", "genetic_ancestry", "carrier",
               intersect(paste0(GENES_22, "_carrier"), geno_cols))

cohort <- fread("cache/genotype_matrix.csv", sep = "\t",
                select = keep_cols) |>
  as_tibble()

qc_flagged <- fread(file.path(AUX, "qc/flagged_samples.tsv"), select = "s")$s
cohort <- cohort |> filter(!person_id %in% qc_flagged)

N_TOTAL <- nrow(cohort)
report("FULL genotyped cohort (QC-applied):", N_TOTAL,
       "| carriers:", sum(cohort$carrier > 0, na.rm = TRUE))


ANC <- cohort |>
  count(genetic_ancestry, name = "n") |>
  filter(n >= MIN_CELL) |>
  arrange(desc(n)) |>
  pull(genetic_ancestry) |>
  as.character()
report("ancestry groups in the full genotyped cohort:", paste(ANC, collapse = " "))

vcf <- fread(cmd = paste("zcat", shQuote("variants/final_plp_variant_curation_gene.vcf.gz")),
             skip = "#CHROM", sep = "\t") |>
  as_tibble() |>
  mutate(gene = str_match(INFO, "GENE=([^;]+)")[, 2])

n_variants_total <- nrow(vcf)
report("curated P/LP variants:", n_variants_total, "| genes:", n_distinct(vcf$gene))

variants_by_gene <- vcf |> count(gene, name = "n_variants")

extra <- setdiff(variants_by_gene$gene, GENES_22)
if (length(extra)) stop("VCF carries genes outside the 22-gene panel: ", paste(extra, collapse = " "))

gene_cols  <- paste0(GENES_22, "_carrier")
have_gene  <- GENES_22[gene_cols %in% names(cohort)]
absent     <- setdiff(GENES_22, have_gene)
report("per-gene carrier columns:", length(have_gene), "of 22 |",
       if (length(absent)) paste("absent (no curated P/LP variant):", paste(absent, collapse = " "))
       else "none absent")

carriers_by_gene <- tibble(
  gene = have_gene,
  n_carriers = map_int(have_gene, ~ sum(cohort[[paste0(.x, "_carrier")]] == 1, na.rm = TRUE))
)

per_gene_raw <- variants_by_gene |>
  full_join(carriers_by_gene, by = "gene") |>
  mutate(n_variants = replace_na(n_variants, 0L),
         n_carriers = replace_na(n_carriers, 0L))

pooled_genes <- per_gene_raw |> filter(n_carriers > 0, n_carriers < MIN_CELL) |> pull(gene)
zero_genes   <- per_gene_raw |> filter(n_carriers == 0) |> pull(gene)

report("genes pooled into 'Other genes' (1-19 carriers):",
       if (length(pooled_genes)) paste(sort(pooled_genes), collapse = " ") else "none")
report("genes with zero carriers in the primary set:",
       if (length(zero_genes)) paste(sort(zero_genes), collapse = " ") else "none")

per_gene <- per_gene_raw |>
  mutate(gene_reported = if_else(gene %in% c(pooled_genes, zero_genes), "Other genes", gene)) |>
  group_by(gene = gene_reported) |>
  summarise(n_variants = sum(n_variants),
            n_carriers = sum(n_carriers),
            .groups = "drop") |>
  mutate(pct_of_variants    = round(100 * n_variants / n_variants_total, 2),
         carrier_pct_cohort = round(100 * n_carriers / N_TOTAL, 4)) |>
  arrange(desc(n_carriers)) |>
  select(gene, n_variants, pct_of_variants, n_carriers, carrier_pct_cohort)

pooled_n <- per_gene |> filter(gene == "Other genes") |> pull(n_carriers)
if (length(pooled_n) && pooled_n > 0 && pooled_n < MIN_CELL) {
  stop("the pooled 'Other genes' row has ", pooled_n, " carriers, below ", MIN_CELL,
       " - widen the pool before emitting")
}

agg_ok(per_gene)
report("variant total across reported rows:", sum(per_gene$n_variants),
       "| expected", n_variants_total,
       "|", if (sum(per_gene$n_variants) == n_variants_total) "PASS" else "FAIL")
stopifnot(sum(per_gene$n_variants) == n_variants_total)

report_table(per_gene, "FIG1 per-gene variant and carrier distribution")
write_gated_csv(per_gene, "outputs/fig1_per_gene.csv")
report("wrote outputs/fig1_per_gene.csv")

anc_n <- cohort |> filter(genetic_ancestry %in% ANC) |> count(genetic_ancestry, name = "n_ancestry")
report("ancestry denominators:",
       paste(sprintf("%s=%d", anc_n$genetic_ancestry, anc_n$n_ancestry), collapse = " "))

reported_genes <- setdiff(per_gene$gene, "Other genes")

by_anc_raw <- map_dfr(ANC, function(a) {
  sub <- cohort |> filter(genetic_ancestry == a)
  n_a <- nrow(sub)
  bind_rows(
    tibble(
      gene = reported_genes,
      ancestry = a,
      n_carriers = map_int(reported_genes, ~ sum(sub[[paste0(.x, "_carrier")]] == 1, na.rm = TRUE))
    ),
    tibble(
      gene = "Other genes",
      ancestry = a,
      n_carriers = sum(rowSums(sapply(c(pooled_genes, zero_genes),
                                      function(g) {
                                        cl <- paste0(g, "_carrier")
                                        if (cl %in% names(sub)) sub[[cl]] == 1 else rep(FALSE, nrow(sub))
                                      }), na.rm = TRUE) > 0)
    )
  ) |>
    mutate(n_ancestry = n_a)
})

kept    <- by_anc_raw |> filter(n_carriers >= MIN_CELL)
dropped <- by_anc_raw |> filter(n_carriers < MIN_CELL)

report("gene x ancestry cells computed:", nrow(by_anc_raw),
       "| releasable:", nrow(kept),
       "| suppressed for n_carriers <", MIN_CELL, ":", nrow(dropped))
if (nrow(dropped)) {
  drop_lab <- dropped |> group_by(ancestry) |>
    summarise(genes = paste(sort(gene), collapse = " "), .groups = "drop")
  for (i in seq_len(nrow(drop_lab))) {
    report("  suppressed in", drop_lab$ancestry[i], ":", drop_lab$genes[i])
  }
}

by_anc <- kept |>
  mutate(carrier_rate_pct = round(100 * n_carriers / n_ancestry, 4)) |>
  select(gene, ancestry, carrier_rate_pct, n_carriers) |>
  arrange(gene, ancestry)

agg_ok(by_anc)
report_table(by_anc, "FIG1 gene by ancestry carrier rate")
write_gated_csv(by_anc, "outputs/fig1_gene_by_ancestry.csv")
report("wrote outputs/fig1_gene_by_ancestry.csv")

fig1_meta <- bind_rows(
  tibble(quantity = "full genotyped cohort, QC-flagged excluded",
         stratum = "all", n_participants = N_TOTAL),
  tibble(quantity = "carriers of any P/LP variant in the 22-gene panel",
         stratum = "all", n_participants = sum(cohort$carrier > 0, na.rm = TRUE)),
  anc_n |> transmute(quantity = "full genotyped cohort by genetic ancestry",
                     stratum = as.character(genetic_ancestry),
                     n_participants = n_ancestry)
) |>
  mutate(n_curated_plp_variants = n_variants_total,
         n_genes_with_curated_variants = n_distinct(vcf$gene),
         min_cell = MIN_CELL)

agg_ok(fig1_meta)
report_table(fig1_meta, "FIG1 source data denominators and metadata")
write_gated_csv(fig1_meta, "outputs/fig1_source_data_metadata.csv")
report("wrote outputs/fig1_source_data_metadata.csv")

gene_order <- per_gene |> arrange(carrier_pct_cohort) |> pull(gene)

p1 <- per_gene |>
  mutate(gene = factor(gene, levels = gene_order)) |>
  ggplot(aes(x = carrier_pct_cohort, y = gene)) +
  geom_col(fill = COL_TEAL, width = 0.68) +
  scale_x_continuous(labels = function(v) paste0(v, "%"),
                     expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Carriers as % of cohort", y = NULL) +
  theme_fig()

p2 <- by_anc |>
  mutate(gene = factor(gene, levels = gene_order),
         ancestry = factor(unname(LAB_ANCESTRY[ancestry]),
                           levels = intersect(ANCESTRY_LEVELS,
                                              unname(LAB_ANCESTRY[ANC])))) |>
  ggplot(aes(x = carrier_rate_pct, y = gene, fill = ancestry)) +
  geom_point(size = 2.8, shape = 21, stroke = 0.5, colour = STROKE_NEUTRAL,
             position = position_dodge(width = 0.55)) +
  scale_fill_manual(values = PAL_ANCESTRY, drop = TRUE, name = NULL) +
  scale_x_continuous(labels = function(v) paste0(v, "%")) +
  labs(x = "Carrier rate within ancestry group", y = NULL) +
  theme_fig()

paths <- c(save_fig(p1, "Fig1_gene_carrier_prevalence", width = 8, height = 6.5),
           save_fig(p2, "Fig1_gene_by_ancestry", width = 8.5, height = 6.5))
report("wrote", paste(paths, collapse = " "))
report("done")
