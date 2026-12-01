# 10_curation_transparency.R
# Purpose: Variant curation summaries: PVS1 rules as applied, manual curation outcomes, TTN exon regions (complex allele excluded), SCN5A-only carriers.
# Reported in: Tables S1a-S1c and S8a; Supplementary Fig. S1 counts
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/10_curation_transparency.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(readxl)
  library(rms)
})

source("tools/aou_report.R")

V <- "variants"
BACKUP <- Sys.getenv("CMP_BACKUP_DIR", unset = "cohort_inputs")
AUX <- Sys.getenv("AOU_AUX_DIR", unset = "aou_aux")

vcf <- fread(cmd = paste("zcat", shQuote(file.path(V, "final_plp_variant_curation_gene.vcf.gz"))),
             skip = "#CHROM", sep = "\t") |>
  as_tibble() |>
  rename(CHROM = `#CHROM`) |>
  mutate(
    gene  = str_match(INFO, "GENE=([^;]+)")[, 2],
    cava  = str_match(INFO, "CAVA=([^;]+)")[, 2],
    class = str_match(INFO, "CLASS=([^;]+)")[, 2]
  ) |>
  select(variant = ID, gene, cava, class)

report("curated P/LP variants:", nrow(vcf), "| genes:", n_distinct(vcf$gene))

rd <- function(sheet) {
  read_excel(file.path(V, "SAVI_report_manual curation.xlsx"), sheet = sheet) |>
    rename_with(~ str_replace_all(.x, "[^A-Za-z0-9_]", "_"))
}

final_plp <- rd("Final P_LP variants")
reclass   <- rd("Reclassified variants")
reclass_v <- rd("Reclassified variants_VUS")

id_col <- function(d) {
  nm <- names(d)[str_detect(names(d), "CHR.POS.REF.ALT")]
  if (!length(nm)) stop("no variant-id column found")
  d[[nm[1]]]
}

curation <- tibble(
  stage = c("Final P/LP after curation",
            "Reclassified during manual curation (any)",
            "Downgraded to VUS"),
  n_variants = c(n_distinct(id_col(final_plp)),
                 n_distinct(id_col(reclass)),
                 n_distinct(id_col(reclass_v)))
)
report_table(curation, "MANUAL CURATION OUTCOMES")

n_final <- n_distinct(id_col(final_plp))
n_vus   <- n_distinct(id_col(reclass_v))
report("algorithm-prioritised entering manual review:", n_final + n_vus,
       "| retained P/LP:", n_final,
       "| downgraded to VUS:", n_vus,
       sprintf("(%.1f%% downgrade rate)", 100 * n_vus / (n_final + n_vus)))

gene_col <- function(d) d[[names(d)[str_detect(names(d), "CAVA_GENE")][1]]]
downgrade_by_gene <- tibble(gene = gene_col(reclass_v)) |>
  count(gene, name = "n_downgraded_to_vus") |>
  arrange(desc(n_downgraded_to_vus)) |>
  filter(n_downgraded_to_vus >= 5)
report_table(downgrade_by_gene, "DOWNGRADES TO VUS BY GENE, >=5")

scn5a <- vcf |> filter(gene == "SCN5A") |> count(cava, name = "n_variants") |>
  arrange(desc(n_variants))
report_table(scn5a, "SCN5A P/LP VARIANTS BY CONSEQUENCE")

lof <- c("frameshift_variant", "stop_gained", "splice_donor_variant",
         "splice_acceptor_variant")

is_lof <- function(cava) {
  vapply(strsplit(cava, "|", fixed = TRUE),
         function(parts) any(parts %in% lof), logical(1))
}

scn5a_all <- vcf |> filter(gene == "SCN5A")
report("SCN5A total P/LP:", nrow(scn5a_all),
       "| predicted LoF:", sum(is_lof(scn5a_all$cava)),
       sprintf("(%.0f%%)", 100 * mean(is_lof(scn5a_all$cava))))
report("  (an exact-match consequence test would give",
       sum(scn5a_all$cava %in% lof), "- it misses compound consequences)")

pvs1 <- read_excel(file.path(V, "Final HCM-DCM PVS1 strength criteria.xlsx"))
report_table(as_tibble(pvs1), "PVS1 STRENGTH CRITERIA AS APPLIED")

lof_by_gene <- vcf |>
  mutate(lof_flag = is_lof(cava)) |>
  group_by(gene) |>
  summarise(n_variants = n(), n_lof = sum(lof_flag), .groups = "drop") |>
  mutate(pct_lof = round(100 * n_lof / n_variants, 1)) |>
  filter(n_variants >= 20) |>
  arrange(desc(pct_lof))

report("variants scored LoF across all genes, compound consequences parsed:",
       sum(is_lof(vcf$cava)), "vs", sum(vcf$cava %in% lof),
       "under an exact-match test")
report_table(lof_by_gene, "LoF SHARE OF P/LP BY GENE, GENES WITH >=20 VARIANTS")

loc_col <- names(final_plp)[str_detect(names(final_plp), "CAVA_LOCATION")][1]
cls_col <- names(final_plp)[str_detect(names(final_plp), "CAVA_CLASS")][1]

ttn_ann <- tibble(variant = id_col(final_plp),
                  gene = gene_col(final_plp),
                  location = final_plp[[loc_col]],
                  cava_class = final_plp[[cls_col]]) |>
  filter(gene == "TTN") |>
  mutate(
    exon = as.integer(str_match(location, "^Ex(\\d+)")[, 2]),
    exon = coalesce(exon, as.integer(str_match(location, "^In(\\d+)")[, 2])),
    region = case_when(is.na(exon)                  ~ "unassigned",
                       exon >= 251 & exon <= 358    ~ "A-band (Ex251-358)",
                       TRUE                         ~ "non-A-band"),
    truncating = cava_class %in% c("FS", "SG", "ESS")
  ) |>
  left_join(vcf |> filter(gene == "TTN") |>
              transmute(variant, cava, truncating_vcf = is_lof(cava)),
            by = "variant")

n0 <- nrow(ttn_ann)
ttn_ann <- ttn_ann |> filter(!variant %in% c("2-178532669-C-CCCCAA", "2-178532670-GGT-G"))
stopifnot(n0 - nrow(ttn_ann) == 2)
stopifnot(sum(is.na(ttn_ann$truncating_vcf)) == 0)
report("TTN P/LP variants:", nrow(ttn_ann),
       "| truncating by curation class (FS/SG/ESS):", sum(ttn_ann$truncating),
       "| truncating by VCF consequence:", sum(ttn_ann$truncating_vcf),
       "| the two disagree on:", sum(ttn_ann$truncating != ttn_ann$truncating_vcf))

ttn_summary <- ttn_ann |>
  count(region, truncating, truncating_vcf, name = "n_variants") |>
  mutate(pct_of_ttn_plp = round(100 * n_variants / nrow(ttn_ann), 1)) |>
  arrange(region, desc(truncating))
report_table(ttn_summary, "TTN P/LP VARIANTS BY EXON REGION AND TYPE")

qc_flagged <- fread(file.path(AUX, "qc/flagged_samples.tsv"), select = "s")$s
cohort <- readRDS("cache/cohort.rds") |> filter(!person_id %in% qc_flagged)

geno_cols <- names(fread("cache/genotype_matrix.csv", sep = "\t", nrows = 1))

grp <- function(reg) {
  v <- ttn_ann |> filter(region == reg, truncating) |> pull(variant)
  intersect(v, geno_cols)
}
ab_cols  <- grp("A-band (Ex251-358)")
nab_cols <- grp("non-A-band")
report("TTNtv variant columns available - A-band:", length(ab_cols),
       "| non-A-band:", length(nab_cols))

need <- unique(c("person_id", ab_cols, nab_cols))
ttn_g <- fread("cache/genotype_matrix.csv", sep = "\t", select = need)

ttn_g <- ttn_g |>
  mutate(ttntv_aband    = as.integer(rowSums(across(all_of(ab_cols)),  na.rm = TRUE) > 0),
         ttntv_non_aband = as.integer(rowSums(across(all_of(nab_cols)), na.rm = TRUE) > 0)) |>
  select(person_id, ttntv_aband, ttntv_non_aband)

d_all <- cohort |> inner_join(ttn_g, by = "person_id")

report("carriers of A-band TTNtv:", sum(d_all$ttntv_aband),
       "| non-A-band TTNtv:", sum(d_all$ttntv_non_aband))

outcomes <- c(has_hf = "ACHF", has_nonischemic_hf = "NIHF", has_cmp = "NICM")

ttn_or <- map_dfr(c("ttntv_aband", "ttntv_non_aband"), function(g) {
  map_dfr(names(outcomes), function(y) {
    d <- d_all |> filter(.data[[g]] == 1 | carrier == 0)
    n_c <- sum(d[[y]] & d[[g]] == 1, na.rm = TRUE)
    if (n_c < MIN_CELL) {
      return(tibble(group = g, outcome = outcomes[[y]], n_cases = n_c,
                    OR = NA, lo = NA, hi = NA))
    }
    assign("dd", datadist(d), envir = .GlobalEnv); options(datadist = "dd")
    fit <- lrm(as.formula(sprintf("%s ~ rcs(enroll_age,3) + sex_at_birth + %s", y, g)),
               data = d, x = TRUE, y = TRUE)
    est <- unname(coef(fit)[g]); se <- unname(sqrt(vcov(fit)[g, g]))
    tibble(group = g, outcome = outcomes[[y]], n_cases = n_c,
           OR = round(exp(est), 2),
           lo = round(exp(est - 1.96 * se), 2),
           hi = round(exp(est + 1.96 * se), 2))
  })
})

agg_ok(ttn_or)
report_table(ttn_or, "TTNtv BY EXON REGION: A-BAND vs NON-A-BAND")

gene_cols <- names(cohort)[str_detect(names(cohort), "_carrier$")]
other_genes <- setdiff(gene_cols, c("SCN5A_carrier", "DCM_carrier", "HCM_carrier",
                                    "ACM_carrier"))

d_scn <- cohort |>
  mutate(
    n_other_genes = rowSums(across(all_of(other_genes)), na.rm = TRUE),
    scn5a_only    = as.integer(SCN5A_carrier == 1 & n_other_genes == 0),
    carrier_excl_scn5a = as.integer(carrier == 1 & scn5a_only == 0)
  )

report("SCN5A carriers:", sum(d_scn$SCN5A_carrier, na.rm = TRUE),
       "| SCN5A-only carriers (no other CM gene):", sum(d_scn$scn5a_only),
       sprintf("= %.1f%% of all carriers", 100 * sum(d_scn$scn5a_only) / sum(d_scn$carrier)))

prev_scn <- tibble(
  definition = c("carrier (as published)", "carrier excluding SCN5A-only"),
  n = nrow(d_scn),
  n_carriers = c(sum(d_scn$carrier), sum(d_scn$carrier_excl_scn5a))
) |>
  mutate(prevalence_pct = round(100 * n_carriers / n, 3))
agg_ok(prev_scn)
report_table(prev_scn, "CARRIER PREVALENCE WITH AND WITHOUT SCN5A-ONLY")

scn_or <- map_dfr(names(outcomes), function(y) {
  map_dfr(c("carrier", "carrier_excl_scn5a"), function(cv) {
    d <- d_scn |> filter(.data[[cv]] == 1 | carrier == 0)
    n_c <- sum(d[[y]] & d[[cv]] == 1, na.rm = TRUE)
    if (n_c < MIN_CELL) return(NULL)
    assign("dd", datadist(d), envir = .GlobalEnv); options(datadist = "dd")
    fit <- lrm(as.formula(sprintf("%s ~ rcs(enroll_age,3) + sex_at_birth + %s", y, cv)),
               data = d, x = TRUE, y = TRUE)
    est <- unname(coef(fit)[cv]); se <- unname(sqrt(vcov(fit)[cv, cv]))
    tibble(outcome = outcomes[[y]], definition = cv, n_cases = n_c,
           OR = round(exp(est), 2),
           lo = round(exp(est - 1.96 * se), 2),
           hi = round(exp(est + 1.96 * se), 2))
  })
})
agg_ok(scn_or)
report_table(scn_or, "CARRIER ORs WITH AND WITHOUT SCN5A-ONLY CARRIERS")

report("done")
