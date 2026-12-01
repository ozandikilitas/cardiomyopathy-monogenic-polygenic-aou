# 65_scn5a_truncating_count.R
# Purpose: Number of SCN5A carriers whose P/LP allele is truncating (stop-gained, frameshift, canonical splice
#          donor or acceptor), complementing the SCN5A-exclusion sensitivity analysis. Counts in the full QC-clean
#          genotyped cohort (413,843) and the analytic cohort; released only if >= 20, else "<20".
# Reported in: Table S5j
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/65_scn5a_truncating_count.R
.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({ library(tidyverse); library(data.table) })
source("tools/aou_report.R"); source("tools/surv_helpers.R")

qc <- fread(file.path(AUX_DIR, "qc/flagged_samples.tsv"), select = "s")$s
g  <- fread("cache/genotype_matrix.csv", sep = "\t")
g  <- g[!person_id %in% qc]
stopifnot(nrow(g) == 413843L)
vcols <- grep("^[0-9XY]+-[0-9]+-[ACGT]+-[ACGT]+$", names(g), value = TRUE)

vcf <- fread(cmd = paste("zcat", shQuote("variants/final_plp_variant_curation_gene.vcf.gz")), skip = "#CHROM") |>
  as_tibble() |>
  transmute(variant = paste(sub("^chr", "", `#CHROM`), POS, REF, ALT, sep = "-"),
            gene = str_match(INFO, "GENE=([^;]+)")[, 2], cava = str_match(INFO, "CAVA=([^;]+)")[, 2])
TRUNC <- "stop_gained|frameshift_variant|splice_donor_variant|splice_acceptor_variant"
scn <- vcf |> filter(gene == "SCN5A", variant %in% vcols)
scn_tr <- scn |> filter(str_detect(cava, TRUNC), !str_detect(cava, "splice_donor_5th_base"))
report("SCN5A P/LP variants in genotype file:", nrow(scn), "| truncating:", nrow(scn_tr))

X  <- as.matrix(g[, ..vcols]); X[is.na(X)] <- 0L; X <- X > 0
any_scn <- rowSums(X[, scn$variant, drop = FALSE]) > 0
any_tr  <- rowSums(X[, scn_tr$variant, drop = FALSE]) > 0

analytic <- load_primary_cohort()$person_id
in_an <- g$person_id %in% analytic
out <- tibble(
  cohort = c("QC-clean genotyped (413,843)", "analytic cohort"),
  scn5a_carriers = c(suppress(sum(any_scn)), suppress(sum(any_scn & in_an))),
  scn5a_truncating_carriers = c(suppress(sum(any_tr)), suppress(sum(any_tr & in_an))),
  scn5a_nontruncating_only = c(suppress(sum(any_scn & !any_tr)), suppress(sum(any_scn & !any_tr & in_an))))
report_table(out, "SCN5A carriers with a truncating P/LP allele")
report("done")
