# 00d_ttn_reclass.R
# Purpose: Cohort build, step 4: reclassifies the TTN complex allele (2-178532669-C-CCCCAA with 2-178532670-GGT-G) as
#          not P/LP in the genotype matrix, the curated variant VCF and cache/cohort.rds, and adds the sens_mybpc3_myh7
#          and sens_mybpc3_myh7_only flags (carriers of MYBPC3 11-47333189-C-G or MYH7 14-23424842-C-T, and those with
#          no other P/LP variant).
# Reported in: Methods (TTN complex-allele reclassification); MYBPC3/MYH7 variant sensitivity in
#              60_interaction_ancestry_censoring.R (Table S11)
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/00d_ttn_reclass.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({ library(tidyverse); library(data.table) })
source("tools/aou_report.R")
BACKUP <- Sys.getenv("CMP_BACKUP_DIR", unset = "cohort_inputs")
VARIANTS <- Sys.getenv("CMP_VARIANT_DIR", unset = "variants")
PAIR <- c("2-178532669-C-CCCCAA", "2-178532670-GGT-G")
SENS <- c("11-47333189-C-G", "14-23424842-C-T")

g <- fread("cache/genotype_matrix.csv", sep = "\t")
has <- function(v) !is.na(g[[v]]) & g[[v]] > 0
a <- has(PAIR[1]); b <- has(PAIR[2])
stopifnot(identical(a, b), all(g$carrier_sum[a] == 2))
flagcols <- grep("_carrier$", names(g), value = TRUE)
report("pair carriers (all genotyped, pre-QC):", sum(a), "| flag columns zeroed:", paste(flagcols, collapse = " "))
for (v in PAIR) set(g, which(a), v, 0L)
set(g, which(a), "carrier_sum", 0L); set(g, which(a), "carrier", 0L)
for (fc in flagcols) set(g, which(a), fc, 0L)
sens_ids <- g$person_id[has(SENS[1]) | has(SENS[2])]
sens_only <- g$person_id[(has(SENS[1]) | has(SENS[2])) & g$carrier_sum == 1]
fwrite(g, "cache/genotype_matrix.csv", sep = "\t")
report("genotyped carriers after reclass (pre-QC):", sum(g$carrier), "| sensitivity-variant carriers:", suppress(length(sens_ids)),
       "| of whom no other P/LP:", suppress(length(sens_only)))

dir.create("variants_reclassified", showWarnings = FALSE)
for (f in list.files(VARIANTS, full.names = TRUE))
  if (!grepl("final_plp_variant_curation_gene.vcf.gz$", f) && !file.exists(file.path("variants_reclassified", basename(f)))) file.symlink(f, file.path("variants_reclassified", basename(f)))
system(paste("zcat", shQuote(file.path(VARIANTS, "final_plp_variant_curation_gene.vcf.gz")), "|",
             "awk -F'\\t' '!( ($1==\"chr2\"||$1==\"2\") && (($2==178532669 && $4==\"C\" && $5==\"CCCCAA\") ||",
             "($2==178532670 && $4==\"GGT\" && $5==\"G\")) )' | gzip > variants_reclassified/final_plp_variant_curation_gene.vcf.gz"))
n_new <- as.integer(system("zcat variants_reclassified/final_plp_variant_curation_gene.vcf.gz | grep -vc '^#'", intern = TRUE))
report("P/LP variants in curation VCF after removing the pair:", n_new, "(1,296 before)")
stopifnot(n_new == 1294L)

co <- readRDS("cache/cohort.rds")
fix <- co$person_id %in% g$person_id[a]
co$carrier[fix] <- 0L; co$carrier_sum[fix] <- 0L
for (fc in intersect(flagcols, names(co))) co[[fc]][fix] <- 0L
co$sens_mybpc3_myh7 <- as.integer(co$person_id %in% sens_ids)
co$sens_mybpc3_myh7_only <- as.integer(co$person_id %in% sens_only)
saveRDS(co, "cache/cohort.rds")
report("cohort.rds (pre-QC): pair carriers reclassified:", suppress(sum(fix)), "| carriers now:", sum(co$carrier))
report("done")
