# 13_ancestry_equity.R
# Purpose: Pairwise carrier-prevalence contrasts against European ancestry.
# Reported in: Table S3b
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/13_ancestry_equity.R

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

fmt_p <- function(p) {
  if (is.na(p)) return(NA_character_)
  if (p < 1e-300) return("<1e-300")
  sprintf("%.2e", p)
}

geno <- fread("cache/genotype_matrix.csv", sep = "\t",
              select = c("person_id", "genetic_ancestry", "carrier")) |>
  as_tibble() |>
  filter(!person_id %in% qc_flagged) |>
  mutate(carrier = as.integer(carrier > 0),
         genetic_ancestry = as.character(genetic_ancestry))

report("full genotyped cohort after QC:", nrow(geno),
       "| carriers:", sum(geno$carrier))

grp <- geno |> count(genetic_ancestry, name = "n") |>
  left_join(geno |> group_by(genetic_ancestry) |>
              summarise(n_carriers = sum(carrier), .groups = "drop"),
            by = "genetic_ancestry")

keep_anc <- grp |> filter(n_carriers >= MIN_CELL) |> pull(genetic_ancestry)
report("ancestry groups tested:", length(keep_anc),
       "| dropped (carrier count below", MIN_CELL, "):",
       nrow(grp) - length(keep_anc))

g <- geno |> filter(genetic_ancestry %in% keep_anc)

tab <- table(g$genetic_ancestry, g$carrier)
chi <- chisq.test(tab)
report("GLOBAL test of prevalence homogeneity: chisq =", round(chi$statistic, 2),
       ", df =", chi$parameter, ", p =", fmt_p(chi$p.value))

ref <- "eur"
others <- setdiff(keep_anc, ref)

pairwise <- map_dfr(others, function(a) {
  d <- g |> filter(genetic_ancestry %in% c(ref, a)) |>
    mutate(is_a = as.integer(genetic_ancestry == a))
  ft <- fisher.test(table(d$is_a, d$carrier))
  n_a <- sum(d$is_a == 1); k_a <- sum(d$carrier[d$is_a == 1])
  n_r <- sum(d$is_a == 0); k_r <- sum(d$carrier[d$is_a == 0])
  tibble(ancestry = a,
         prevalence_pct = round(100 * k_a / n_a, 3),
         eur_prevalence_pct = round(100 * k_r / n_r, 3),
         OR_vs_eur = round(unname(ft$estimate), 3),
         lo = round(ft$conf.int[1], 3), hi = round(ft$conf.int[2], 3),
         p_raw = ft$p.value)
}) |>
  mutate(p_holm = p.adjust(p_raw, method = "holm"),
         p_vs_eur = map_chr(p_raw, fmt_p),
         p_vs_eur_holm = map_chr(p_holm, fmt_p),
         significant = p_holm < 0.05) |>
  select(-p_raw, -p_holm) |>
  arrange(desc(prevalence_pct))

report_table(pairwise, "CARRIER PREVALENCE vs EUROPEAN ANCESTRY, PAIRWISE")

rng <- pairwise |> summarise(min_pct = min(c(prevalence_pct, eur_prevalence_pct)),
                            max_pct = max(c(prevalence_pct, eur_prevalence_pct)))
report("prevalence range across tested groups:", rng$min_pct, "% to", rng$max_pct, "%",
       sprintf("(%.2f-fold)", rng$max_pct / rng$min_pct))

cohort <- readRDS("cache/cohort.rds") |>
  filter(!person_id %in% qc_flagged) |>
  filter(!is.na(enroll_age), !is.na(sex_at_birth), !is.na(EHR_length)) |>
  mutate(genetic_ancestry = as.character(genetic_ancestry))

outcomes <- c(has_hf = "ACHF", has_nonischemic_hf = "NIHF", has_cmp = "NICM")

carriers <- cohort |> filter(carrier > 0)

diag_rates <- map_dfr(names(outcomes), function(y) {
  carriers |>
    group_by(genetic_ancestry) |>
    summarise(n_carriers = n(),
              n_diagnosed = sum(.data[[y]], na.rm = TRUE),
              pct_diagnosed = round(100 * mean(.data[[y]], na.rm = TRUE), 2),
              median_EHR_years = round(median(EHR_length, na.rm = TRUE), 1),
              .groups = "drop") |>
    mutate(outcome = outcomes[[y]], .before = 1)
}) |>
  filter(n_diagnosed >= MIN_CELL, n_carriers >= MIN_CELL) |>
  arrange(outcome, desc(n_carriers))

report_table(diag_rates, "DIAGNOSED PROPORTION AMONG CARRIERS BY ANCESTRY")

adj <- map_dfr(names(outcomes), function(y) {
  d <- cohort |>
    filter(genetic_ancestry %in% keep_anc) |>
    transmute(y = as.integer(.data[[y]]),
              carrier = as.integer(carrier > 0),
              enroll_age, EHR_length,
              sex_at_birth = droplevels(factor(sex_at_birth)),
              anc = relevel(droplevels(factor(genetic_ancestry)), ref = "eur"))

  fit_in <- function(dd, label) {
    ok <- dd |> group_by(anc) |>
      summarise(n = n(), k = sum(y), .groups = "drop") |>
      filter(n >= MIN_CELL, k >= MIN_CELL) |> pull(anc) |> as.character()
    if (!"eur" %in% ok || length(ok) < 2) {
      report("skipped", outcomes[[y]], "|", label,
             "- fewer than two ancestry groups clear the disclosure threshold")
      return(tibble())
    }
    dd <- dd |>
      filter(as.character(anc) %in% ok) |>
      mutate(anc = relevel(droplevels(factor(as.character(anc))), ref = "eur")) |>
      select(-carrier)

    assign("dd_dist", datadist(dd), envir = .GlobalEnv)
    options(datadist = "dd_dist")
    f <- tryCatch(
      lrm(y ~ rcs(enroll_age, 3) + sex_at_birth + rcs(EHR_length, 3) + anc, data = dd),
      error = function(e) NULL)
    if (is.null(f) || isTRUE(f$fail)) {
      report("model did not converge:", outcomes[[y]], "|", label)
      return(tibble())
    }
    vc <- tryCatch(vcov(f), error = function(e) NULL)
    if (is.null(vc)) {
      report("no variance-covariance matrix:", outcomes[[y]], "|", label)
      return(tibble())
    }
    cf <- coef(f)
    terms <- grep("^anc=", names(cf), value = TRUE)
    map_dfr(terms, function(t) {
      b <- unname(cf[t]); se <- unname(sqrt(vc[t, t]))
      tibble(outcome = outcomes[[y]], population = label,
             ancestry = sub("^anc=", "", t),
             OR_vs_eur = round(exp(b), 3),
             lo = round(exp(b - 1.96 * se), 3),
             hi = round(exp(b + 1.96 * se), 3),
             p = fmt_p(2 * pnorm(-abs(b / se))))
    })
  }

  bind_rows(fit_in(d |> filter(carrier == 1), "carriers only"),
            fit_in(d, "whole cohort"))
})

report_table(adj, "ADJUSTED ODDS OF RECORDED DIAGNOSIS vs EUROPEAN ANCESTRY")

age_cols <- c(ACHF = "age_hf", NICM = "age_cmp")
age_at_dx <- map_dfr(names(age_cols), function(lbl) {
  col <- age_cols[[lbl]]
  if (!col %in% names(cohort)) {
    report("SKIP age at diagnosis - no column", col)
    return(tibble())
  }
  cohort |>
    filter(!is.na(.data[[col]])) |>
    group_by(genetic_ancestry) |>
    summarise(n_cases = n(),
              p25 = round(quantile(.data[[col]], .25, na.rm = TRUE), 1),
              median = round(median(.data[[col]], na.rm = TRUE), 1),
              p75 = round(quantile(.data[[col]], .75, na.rm = TRUE), 1),
              .groups = "drop") |>
    mutate(outcome = lbl, .before = 1) |>
    filter(n_cases >= MIN_CELL)
}) |> arrange(outcome, desc(n_cases))

report_table(age_at_dx, "AGE AT FIRST RECORDED DIAGNOSIS BY ANCESTRY")

report("done")
