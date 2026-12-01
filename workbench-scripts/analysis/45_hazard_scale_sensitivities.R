# 45_hazard_scale_sensitivities.R
# Purpose: Hazard-scale sensitivity analyses: cardiometabolic adjustment, TTN exon region, gene class by PGS, PGS-percentile curves, principal-component adjustment, code-count thresholds.
# Reported in: Tables S4a, S5f, S5h, S8b and S8c; Supplementary Figs S2 and S3
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/45_hazard_scale_sensitivities.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(tidyverse)
  library(data.table)
  library(survival)
  library(rms)
  library(readxl)
})

source("tools/aou_report.R")
source("tools/surv_helpers.R")

EPS   <- 1e-6
ALPHA <- 0.05

BACKUP <- Sys.getenv("CMP_BACKUP_DIR", unset = "cohort_inputs")
V      <- "variants"

cohort0 <- load_primary_cohort()
report("primary (QC-applied) cohort:", nrow(cohort0), "| carriers:", sum(cohort0$carrier))

specs <- tribble(
  ~outcome,             ~age_col,  ~label,
  "has_hf",             "age_hf",  "ACHF",
  "has_nonischemic_hf", "age_hf",  "NIHF",
  "has_cmp",            "age_cmp", "NICM"
)

prep <- function(df, outcome, age_col, tag = "") {
  d  <- build_surv(df, outcome, age_col) |> filter(!is.na(sex_at_birth))
  n0 <- nrow(d)
  d  <- d |> filter(stop - entry > EPS)
  if (nrow(d) < n0)
    report("  zero-length intervals dropped", tag, ":", suppress(n0 - nrow(d)))
  d
}

hr_row <- function(fit, term, outcome, model) {
  s <- summary(fit)$coefficients
  if (!(term %in% rownames(s))) return(NULL)
  tibble(outcome = outcome, model = model, term = term,
         HR = round(exp(s[term, "coef"]), 2),
         lo = round(exp(s[term, "coef"] - 1.96 * s[term, "se(coef)"]), 2),
         hi = round(exp(s[term, "coef"] + 1.96 * s[term, "se(coef)"]), 2),
         p  = signif(s[term, "Pr(>|z|)"], 3))
}

twin <- function(df, label, clean_path, echo = TRUE) {
  if (echo) {
    report_table(df, label)
  } else {
    p <- save_table(df, label)
    report("  [saved]", p, "(", nrow(df), "rows, not echoed)")
  }
  write_gated_csv(df, clean_path)
  report("  [clean]", clean_path)
  invisible(df)
}

anchors <- list()
add_anchor <- function(item, quantity, got, expected, tol) {
  anchors[[length(anchors) + 1]] <<- tibble(
    item = item, quantity = quantity,
    got = round(got, 3), expected = round(expected, 3), tol = tol,
    agrees = !is.na(got) & !is.na(expected) & abs(got - expected) < tol)
  invisible(NULL)
}

spline_basis <- function(x, at) {
  kn   <- attr(rcspline.eval(x, nk = 3, inclx = TRUE), "knots")
  Ball <- rcspline.eval(c(x, at), knots = kn, inclx = TRUE)
  n    <- length(x)
  list(B    = Ball[seq_len(n), , drop = FALSE],
       Bat  = Ball[n + seq_along(at), , drop = FALSE],
       nb   = ncol(Ball),
       bn   = paste0("s", seq_len(ncol(Ball))))
}

contrast_curve <- function(fit, bs, ref_idx, carrier_var, cv, grid) {
  bet <- coef(fit); Vc <- vcov(fit); nm <- names(bet)
  map_dfr(seq_along(grid), function(i) {
    v <- setNames(rep(0, length(bet)), nm)
    for (k in seq_len(bs$nb)) {
      if (bs$bn[k] %in% nm)
        v[bs$bn[k]] <- as.numeric(bs$Bat[i, k] - bs$Bat[ref_idx, k])
    }
    if (carrier_var %in% nm) v[carrier_var] <- cv
    e  <- sum(v * bet)
    se <- sqrt(as.numeric(t(v) %*% Vc %*% v))
    tibble(pgs_percentile = grid[i],
           HR = exp(e), lo = exp(e - 1.96 * se), hi = exp(e + 1.96 * se))
  })
}

report("=== Cardiometabolic adjustment on the hazard scale ===")

COVARS <- c("prev_htn", "prev_dm", "prev_hld", "prev_cad", "prev_valve")

covars_for <- function(label) if (label == "NIHF") setdiff(COVARS, "prev_cad") else COVARS

item_B <- pmap_dfr(specs, function(outcome, age_col, label) {
  cvs <- covars_for(label)

  d <- prep(cohort0, outcome, age_col, paste("cardiometabolic", label)) |> filter(!is.na(Z_PGS))

  f_base <- Surv(entry, stop, status == 1) ~ carrier + Z_PGS + sex_at_birth
  f_adj  <- as.formula(paste("Surv(entry, stop, status == 1) ~ carrier + Z_PGS +",
                             "sex_at_birth +", paste(cvs, collapse = " + ")))
  fit0 <- coxph(f_base, data = d)
  fit1 <- coxph(f_adj,  data = d)

  shift <- tibble(
    term = c("carrier", "Z_PGS"),
    pct_change_in_log_HR = round(100 * (coef(fit1)[c("carrier", "Z_PGS")] -
                                        coef(fit0)[c("carrier", "Z_PGS")]) /
                                       coef(fit0)[c("carrier", "Z_PGS")], 1))

  bind_rows(
    hr_row(fit0, "carrier", label, "age scale + sex"),
    hr_row(fit1, "carrier", label, "+ cardiometabolic"),
    hr_row(fit0, "Z_PGS",   label, "age scale + sex"),
    hr_row(fit1, "Z_PGS",   label, "+ cardiometabolic")
  ) |>
    left_join(shift, by = "term") |>
    mutate(covariate_set = paste(cvs, collapse = "+"),
           n_events = sum(d$status == 1),
           n_carrier_events = sum(d$status == 1 & d$carrier == 1))
})

agg_ok(item_B)
twin(item_B, "cardiometabolic adjusted carrier and PGS hazard ratios",
     "outputs/45_hazard_scale_sensitivities_cardiometabolic_hr.csv")

report("Cardiometabolic: the PGS row is a mediation-flavoured sensitivity analysis, NOT an",
       "improved estimate - a heart-failure PGS plausibly acts THROUGH hypertension,",
       "diabetes and dyslipidaemia, so adjusting for them is over-adjustment. The",
       "carrier row is an ordinary confounding check.")
report("Cardiometabolic: NIHF is fitted WITHOUT prev_cad, so its rows are not",
       "comparable with ACHF/NICM on the covariate set.")

report("=== TTN A-band vs non-A-band on the hazard scale ===")

item_C <- NULL
vcf_path <- file.path(V, "final_plp_variant_curation_gene.vcf.gz")
xls_path <- file.path(V, "SAVI_report_manual curation.xlsx")

if (!file.exists(vcf_path) || !file.exists(xls_path)) {
  report("TTN region analysis SKIPPED: curation files absent -", vcf_path, "/", xls_path)
} else {

  vcf <- fread(cmd = paste("zcat", shQuote(vcf_path)), skip = "#CHROM", sep = "\t") |>
    as_tibble() |>
    rename(CHROM = `#CHROM`) |>
    mutate(gene = str_match(INFO, "GENE=([^;]+)")[, 2]) |>
    select(variant = ID, gene)

  final_plp <- read_excel(xls_path, sheet = "Final P_LP variants") |>
    rename_with(~ str_replace_all(.x, "[^A-Za-z0-9_]", "_"))

  id_col   <- function(d) d[[names(d)[str_detect(names(d), "CHR.POS.REF.ALT")][1]]]
  gene_col <- function(d) d[[names(d)[str_detect(names(d), "CAVA_GENE")][1]]]
  loc_col  <- names(final_plp)[str_detect(names(final_plp), "CAVA_LOCATION")][1]
  cls_col  <- names(final_plp)[str_detect(names(final_plp), "CAVA_CLASS")][1]

  ttn_ann <- tibble(variant    = id_col(final_plp),
                    gene       = gene_col(final_plp),
                    location   = final_plp[[loc_col]],
                    cava_class = final_plp[[cls_col]]) |>
    filter(gene == "TTN") |>
    mutate(
      exon   = as.integer(str_match(location, "^Ex(\\d+)")[, 2]),
      exon   = coalesce(exon, as.integer(str_match(location, "^In(\\d+)")[, 2])),
      region = case_when(is.na(exon)               ~ "unassigned",
                         exon >= 251 & exon <= 358 ~ "A-band (Ex251-358)",
                         TRUE                      ~ "non-A-band"),
      truncating = cava_class %in% c("FS", "SG", "ESS"))

  report("TTN region: TTN P/LP variants annotated:", nrow(ttn_ann),
         "| truncating (FS/SG/ESS):", sum(ttn_ann$truncating))

  geno_cols <- names(fread("cache/genotype_matrix.csv", sep = "\t", nrows = 1))
  grp <- function(reg) intersect(ttn_ann |> filter(region == reg, truncating) |> pull(variant),
                                 geno_cols)
  ab_cols  <- grp("A-band (Ex251-358)")
  nab_cols <- grp("non-A-band")
  report("TTN region: TTNtv variant columns - A-band:", length(ab_cols),
         "| non-A-band:", length(nab_cols))
  stopifnot(length(ab_cols) > 0, length(nab_cols) > 0)

  ttn_g <- fread("cache/genotype_matrix.csv", sep = "\t",
                 select = unique(c("person_id", ab_cols, nab_cols))) |>
    mutate(ttntv_aband     = as.integer(rowSums(across(all_of(ab_cols)),  na.rm = TRUE) > 0),
           ttntv_non_aband = as.integer(rowSums(across(all_of(nab_cols)), na.rm = TRUE) > 0)) |>
    select(person_id, ttntv_aband, ttntv_non_aband)

  cohort_ttn <- cohort0 |> inner_join(ttn_g, by = "person_id")
  report("TTN region: A-band TTNtv carriers:", sum(cohort_ttn$ttntv_aband),
         "| non-A-band:", sum(cohort_ttn$ttntv_non_aband))

  item_C <- map_dfr(c("ttntv_aband", "ttntv_non_aband"), function(flag) {
    pmap_dfr(specs, function(outcome, age_col, label) {
      d <- cohort_ttn |> filter(.data[[flag]] == 1 | carrier == 0)
      d <- prep(d, outcome, age_col, paste("TTN", flag, label))
      n_reg    <- sum(d[[flag]] == 1, na.rm = TRUE)
      n_events <- sum(d$status == 1 & d[[flag]] == 1, na.rm = TRUE)

      if (n_events < MIN_CELL) {
        report("  SUPPRESS TTN region", flag, "x", label,
               ": events among region carriers below", MIN_CELL)
        return(tibble(outcome = label, model = flag, term = flag,
                      HR = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_,
                      n_region_carriers = n_reg, n_region_events = n_events))
      }
      fit <- coxph(as.formula(sprintf(
        "Surv(entry, stop, status == 1) ~ %s + sex_at_birth", flag)), data = d)
      hr_row(fit, flag, label, flag) |>
        mutate(n_region_carriers = n_reg, n_region_events = n_events)
    })
  })

  twin(item_C, "TTNtv by exon region A band vs non A band hazard scale",
       "outputs/45_hazard_scale_sensitivities_ttn_aband_hr.csv")

  report("TTN region: the corresponding NICM odds ratios are 5.10 (A-band) and",
         "4.96 (non-A-band). Read the NICM rows above against those two.")
}

report("=== Gene-class hazard ratios + class x PGS interaction ===")

CLASSES <- list(
  TTN        = "TTN",
  Sarcomeric = c("MYH7", "MYBPC3", "TNNT2", "TNNI3", "TPM1", "MYL2", "MYL3",
                 "ACTC1", "TNNC1"),
  Desmosomal = c("PKP2", "DSP", "DSC2", "DSG2"),
  Other_DCM  = c("LMNA", "FLNC", "BAG3", "DES", "SCN5A", "PRKAG2", "TMEM43")
)

cohort_D <- cohort0
for (cl in names(CLASSES)) {
  cols <- paste0(CLASSES[[cl]], "_carrier")
  cols <- cols[cols %in% names(cohort_D)]
  cohort_D[[paste0("class_", cl)]] <-
    as.integer(rowSums(cohort_D[, cols, drop = FALSE], na.rm = TRUE) > 0)
}

class_dep <- pmap_dfr(specs, function(outcome, age_col, label) {
  map_dfr(names(CLASSES), function(cl) {
    v   <- paste0("class_", cl)
    tag <- paste("class", cl, label)

    d <- cohort_D |>
      filter(.data[[v]] == 1 | carrier == 0) |>
      rename(pgs_pct = percentile_MostSimilarPop_PGS_HF) |>
      filter(!is.na(pgs_pct))
    d <- prep(d, outcome, age_col, tag)

    n_class  <- sum(d[[v]] == 1, na.rm = TRUE)
    n_events <- sum(d$status == 1 & d[[v]] == 1, na.rm = TRUE)

    base <- tibble(outcome = label, model = "gene-class Cox", term = v, class = cl,
                   HR = NA_real_, lo = NA_real_, hi = NA_real_, p = NA_real_,
                   p_lrt_spline_interaction = NA_real_,
                   p_interaction_continuous = NA_real_,
                   interaction_supported = NA,
                   n_class_carriers = n_class, n_class_events = n_events)

    if (n_events < MIN_CELL) {
      report("  SUPPRESS gene class", cl, "x", label, ": events among class carriers below", MIN_CELL)
      return(base)
    }

    bs <- spline_basis(d$pgs_pct, at = numeric(0))
    for (j in seq_len(bs$nb)) d[[bs$bn[j]]] <- bs$B[, j]
    rhs <- paste(bs$bn, collapse = " + ")

    add <- try(coxph(as.formula(sprintf(
      "Surv(entry, stop, status == 1) ~ %s + %s + sex_at_birth", v, rhs)), data = d),
      silent = TRUE)
    int <- try(coxph(as.formula(sprintf(
      "Surv(entry, stop, status == 1) ~ %s * (%s) + sex_at_birth", v, rhs)), data = d),
      silent = TRUE)
    if (inherits(add, "try-error") || inherits(int, "try-error")) {
      report("  MODEL FAILED gene class", tag); return(base)
    }
    p_lrt <- anova(add, int)[2, "Pr(>|Chi|)"]

    dz <- d |> filter(!is.na(Z_PGS))
    p_cont <- NA_real_
    if (sum(dz$status == 1 & dz[[v]] == 1) >= MIN_CELL) {
      a2 <- try(coxph(as.formula(sprintf(
        "Surv(entry, stop, status == 1) ~ %s + Z_PGS + sex_at_birth", v)), data = dz), silent = TRUE)
      i2 <- try(coxph(as.formula(sprintf(
        "Surv(entry, stop, status == 1) ~ %s * Z_PGS + sex_at_birth", v)), data = dz), silent = TRUE)
      if (!inherits(a2, "try-error") && !inherits(i2, "try-error"))
        p_cont <- anova(a2, i2)[2, "Pr(>|Chi|)"]
    }

    hr_row(add, v, label, "gene-class Cox") |>
      mutate(class = cl,
             p_lrt_spline_interaction = signif(p_lrt,  3),
             p_interaction_continuous = signif(p_cont, 3),
             interaction_supported = !is.na(p_lrt) & !is.na(p_cont) &
                                     p_lrt < ALPHA & p_cont < ALPHA,
             n_class_carriers = n_class, n_class_events = n_events)
  })
})

twin(class_dep, "carrier HR by gene class with class x PGS interaction",
     "outputs/45_hazard_scale_sensitivities_gene_class_hr.csv")

report("Gene class: interaction_supported applies the conjunctive rule -",
       "the omnibus spline LRT AND the 1-df continuous class x PGS",
       "test must both clear", ALPHA, ". A class whose flag is FALSE must not be",
       "written up as showing an interaction. Qualifying rows:",
       if (any(class_dep$interaction_supported, na.rm = TRUE))
         paste(class_dep$class[which(class_dep$interaction_supported)],
               class_dep$outcome[which(class_dep$interaction_supported)], collapse = "; ")
       else "NONE")
report("Gene class: these are 09_'s FOUR GENE classes, not the DCM/HCM/ACM disease",
       "panels. The four gene sets are disjoint, but a participant carrying",
       "variants in two of them appears in two rows - class counts do not sum to",
       "the carrier total.")

report("=== PGS-percentile hazard curves (Fig S2 / S3) ===")

GRID     <- seq(0, 100, by = 2)
REF_PCT  <- 50
AT       <- c(GRID, REF_PCT)
REF_IDX  <- length(GRID) + 1L
STRATA_F <- c(overall = "Overall", eur = "European",
              amr = "Admixed American", afr = "African")

pgs_curves <- function(d, carrier_var, tag) {
  n_ev_carrier <- sum(d$status == 1 & d[[carrier_var]] == 1)
  n_ev_non     <- sum(d$status == 1 & d[[carrier_var]] == 0)
  keep_c <- n_ev_carrier >= MIN_CELL
  keep_n <- n_ev_non     >= MIN_CELL
  if (!keep_c) report("  SUPPRESS", tag, "/ Carrier: events below", MIN_CELL)
  if (!keep_n) report("  SUPPRESS", tag, "/ Non-carrier: events below", MIN_CELL)
  if (!keep_c && !keep_n) return(tibble())

  bs <- spline_basis(d$pgs_pct, at = AT)
  for (j in seq_len(bs$nb)) d[[bs$bn[j]]] <- bs$B[, j]
  rhs <- paste(bs$bn, collapse = " + ")

  fit <- try(coxph(as.formula(sprintf(
    "Surv(entry, stop, status == 1) ~ %s + %s + sex_at_birth", rhs, carrier_var)),
    data = d), silent = TRUE)
  if (inherits(fit, "try-error")) { report("  MODEL FAILED", tag); return(tibble()) }

  map_dfr(c(if (keep_n) 0, if (keep_c) 1), function(cv) {
    contrast_curve(fit, bs, REF_IDX, carrier_var, cv, GRID) |>
      mutate(carrier = if (cv == 1) "Carrier" else "Non-carrier", .before = 1)
  })
}

figS2_hr <- map_dfr(names(STRATA_F), function(k) {
  pmap_dfr(specs, function(outcome, age_col, label) {
    d <- cohort0
    if (k != "overall") d <- d |> filter(genetic_ancestry == k)
    d <- d |>
      rename(pgs_pct = percentile_MostSimilarPop_PGS_HF) |>
      filter(!is.na(pgs_pct))
    d <- prep(d, outcome, age_col, paste("S2", STRATA_F[[k]], label))
    if (nrow(d) == 0) return(tibble())
    pgs_curves(d, "carrier", paste("S2", STRATA_F[[k]], label)) |>
      mutate(outcome = label, ancestry = STRATA_F[[k]], .before = 1)
  })
}) |>
  mutate(across(c(HR, lo, hi), ~ round(.x, 4))) |>
  arrange(outcome, ancestry, carrier, pgs_percentile)

report("S2 rows:", nrow(figS2_hr), "| curves:",
       nrow(distinct(figS2_hr, outcome, ancestry, carrier)),
       "of", length(STRATA_F) * nrow(specs) * 2, "possible")

s2_96 <- figS2_hr |> filter(pgs_percentile == 96, ancestry == "Overall", carrier == "Carrier")
for (i in seq_len(nrow(s2_96)))
  report("  S2 overall", s2_96$outcome[i], "carrier HR at the 96th percentile:",
         round(s2_96$HR[i], 2), "(", round(s2_96$lo[i], 2), "-", round(s2_96$hi[i], 2), ")")

agg_ok(figS2_hr)
twin(figS2_hr, "FigS2 pgs percentile hazard ratio by ancestry and carrier status",
     "outputs/45_hazard_scale_sensitivities_figS2_pgs_percentile_hr.csv", echo = FALSE)

S3_SPECS <- tribble(
  ~phenotype, ~pheno_col, ~age_col,  ~carrier_col,  ~pgs_col,
  "DCM",      "has_dcm",  "age_dcm", "DCM_carrier", "percentile_MostSimilarPop_PGS_DCM",
  "HCM",      "has_hcm",  "age_hcm", "HCM_carrier", "percentile_MostSimilarPop_PGS_HCM"
)
stopifnot(all(c(S3_SPECS$pheno_col, S3_SPECS$age_col,
                S3_SPECS$carrier_col, S3_SPECS$pgs_col) %in% names(cohort0)))

figS3_hr <- pmap_dfr(S3_SPECS, function(phenotype, pheno_col, age_col, carrier_col, pgs_col) {
  d <- cohort0 |>
    rename(pgs_pct = all_of(pgs_col), dis_carrier = all_of(carrier_col)) |>
    filter(!is.na(pgs_pct))
  d <- prep(d, pheno_col, age_col, paste("S3", phenotype))
  if (nrow(d) == 0) return(tibble())
  pgs_curves(d, "dis_carrier", paste("S3", phenotype)) |>
    mutate(phenotype = phenotype, .before = 1)
}) |>
  mutate(across(c(HR, lo, hi), ~ round(.x, 4))) |>
  arrange(phenotype, carrier, pgs_percentile)

report("S3 rows:", nrow(figS3_hr), "| curves:",
       nrow(distinct(figS3_hr, phenotype, carrier)))

s3_96 <- figS3_hr |> filter(pgs_percentile == 96, carrier == "Carrier")
for (i in seq_len(nrow(s3_96)))
  report("  S3", s3_96$phenotype[i], "carrier HR at the 96th percentile:",
         round(s3_96$HR[i], 2), "(", round(s3_96$lo[i], 2), "-", round(s3_96$hi[i], 2), ")")

agg_ok(figS3_hr)
twin(figS3_hr, "FigS3 pgs percentile hazard ratio by matched score and carrier status",
     "outputs/45_hazard_scale_sensitivities_figS3_pgs_percentile_hr.csv", echo = FALSE)

report("PGS curves: these are HAZARD ratios against a fixed reference of the 50th",
       "percentile NON-CARRIER, on a grid of 0-100 by 2. They are relative",
       "hazards, not absolute-risk curves. Panel letters for S3: a = DCM, b = HCM.")

report("=== PC-adjustment sensitivity on the hazard scale ===")

PRED    <- file.path(AUX_DIR, "ancestry/echo_v4_r2.ancestry_preds.tsv")
N_PCS   <- 16
PC_COLS <- paste0("PC", seq_len(N_PCS))

preds <- fread(PRED, select = c("research_id", "pca_features"))
pc_mat <- preds$pca_features |>
  str_remove_all("\\[|\\]") |>
  str_split_fixed(",", N_PCS) |>
  apply(2, as.numeric)
colnames(pc_mat) <- PC_COLS
pcs <- bind_cols(tibble(person_id = preds$research_id), as_tibble(pc_mat))
rm(preds, pc_mat)

cohort_G <- cohort0 |> inner_join(pcs, by = "person_id")
report("PC adjustment: cohort after PC join:", nrow(cohort_G),
       "| complete PC rows:", sum(complete.cases(cohort_G[PC_COLS])))

OUTCOMES_A <- tribble(~outcome, ~age_col, ~label,
  "has_hf", "age_hf", "ACHF", "has_nonischemic_hf", "age_hf", "NIHF",
  "has_cmp", "age_cmp", "NICM", "has_arm", "age_arm", "Arrhythmia")
OUTCOMES_B <- specs
STRATA_G <- c(overall = "Overall", eur = "European",
              afr = "African", amr = "Admixed American")

fit_pc <- function(stratum_key, y, age_col, label, family, use_pcs) {
  arm <- if (use_pcs) "with_PCs" else "no_PCs"
  tag <- paste(STRATA_G[[stratum_key]], label, family, arm)

  d <- cohort_G
  if (stratum_key != "overall") d <- d |> filter(genetic_ancestry == stratum_key)
  d <- prep(d, y, age_col, tag)
  if (family == "joint") d <- d |> filter(!is.na(Z_PGS))

  n_carrier_events <- sum(d$status == 1 & d$carrier == 1)
  base <- tibble(stratum = STRATA_G[[stratum_key]], outcome = label,
                 model_family = family, arm = arm,
                 n_carrier_events = n_carrier_events, n_pcs_used = 0L,
                 carrier_HR = NA_real_, carrier_lo = NA_real_, carrier_hi = NA_real_,
                 pgs_HR_per_SD = NA_real_)

  if (n_carrier_events < MIN_CELL) {
    report("  SUPPRESS PC adjustment", tag, ": events among carriers below", MIN_CELL)
    return(base)
  }

  pcs_here <- character(0)
  if (use_pcs) {
    sds <- vapply(PC_COLS, function(p) sd(d[[p]], na.rm = TRUE), numeric(1))
    pcs_here <- PC_COLS[is.finite(sds) & sds > 1e-8]
    dropped  <- setdiff(PC_COLS, pcs_here)
    if (length(dropped))
      cat("[log-only]", tag, "- PCs dropped for no within-stratum variance:",
          paste(dropped, collapse = " "), "\n")
  }
  base$n_pcs_used <- length(pcs_here)

  rhs <- c("carrier", if (family == "joint") "Z_PGS", "sex_at_birth", pcs_here)
  fit <- try(coxph(as.formula(paste("Surv(entry, stop, status == 1) ~",
                                    paste(rhs, collapse = " + "))), data = d),
             silent = TRUE)
  if (inherits(fit, "try-error")) { report("  MODEL FAILED PC adjustment", tag); return(base) }

  s <- summary(fit)$coefficients
  base$carrier_HR <- round(exp(s["carrier", "coef"]), 3)
  base$carrier_lo <- round(exp(s["carrier", "coef"] - 1.96 * s["carrier", "se(coef)"]), 3)
  base$carrier_hi <- round(exp(s["carrier", "coef"] + 1.96 * s["carrier", "se(coef)"]), 3)

  if (family == "joint" && "Z_PGS" %in% rownames(s))
    base$pgs_HR_per_SD <- round(exp(s["Z_PGS", "coef"]), 3)
  base
}

run_family_G <- function(family, oc) {
  map_dfr(names(STRATA_G), function(k) {
    pmap_dfr(oc, function(outcome, age_col, label) {
      map_dfr(c(FALSE, TRUE), function(u) fit_pc(k, outcome, age_col, label, family, u))
    })
  })
}

res_G <- bind_rows(run_family_G("carrier_only", OUTCOMES_A),
                   run_family_G("joint",        OUTCOMES_B))

item_G <- res_G |>
  pivot_wider(id_cols = c(stratum, outcome, model_family, n_carrier_events),
              names_from = arm,
              values_from = c(carrier_HR, carrier_lo, carrier_hi,
                              pgs_HR_per_SD, n_pcs_used)) |>
  mutate(
    carrier_HR_pct_change = round(100 * (carrier_HR_with_PCs - carrier_HR_no_PCs) /
                                        carrier_HR_no_PCs, 2),
    pgs_HR_pct_change = round(100 * (pgs_HR_per_SD_with_PCs - pgs_HR_per_SD_no_PCs) /
                                    pgs_HR_per_SD_no_PCs, 2),
    within_unadjusted_CI = carrier_HR_with_PCs >= carrier_lo_no_PCs &
                           carrier_HR_with_PCs <= carrier_hi_no_PCs) |>
  arrange(model_family, outcome, stratum)

report("PC adjustment: cells produced:", nrow(item_G), "(expected 28)")

twin(item_G |>
       select(stratum, outcome, model_family, n_carrier_events,
              carrier_HR_no_PCs, carrier_lo_no_PCs, carrier_hi_no_PCs,
              carrier_HR_with_PCs, carrier_lo_with_PCs, carrier_hi_with_PCs,
              carrier_HR_pct_change, within_unadjusted_CI,
              pgs_HR_per_SD_no_PCs, pgs_HR_per_SD_with_PCs, pgs_HR_pct_change,
              n_pcs_used_with_PCs),
     "PC adjustment sensitivity carrier and PGS hazard ratios",
     "outputs/45_hazard_scale_sensitivities_pc_adjustment_hr.csv")

est_G <- item_G |> filter(!is.na(carrier_HR_pct_change))
if (nrow(est_G)) {
  report("PC adjustment SUMMARY: estimable cells:", nrow(est_G),
         "| carrier HR moves by at most",
         round(max(abs(est_G$carrier_HR_pct_change), na.rm = TRUE), 2), "%",
         "| median move", round(median(abs(est_G$carrier_HR_pct_change), na.rm = TRUE), 2), "%")
  report("PC adjustment SUMMARY: PC-adjusted carrier HR stays inside the unadjusted 95% CI in",
         sum(est_G$within_unadjusted_CI, na.rm = TRUE), "of", nrow(est_G), "cells")
}
pgs_G <- item_G |> filter(!is.na(pgs_HR_pct_change))
if (nrow(pgs_G))
  report("PC adjustment NEGATIVE CONTROL: per-SD PGS HR moves by at most",
         round(max(abs(pgs_G$pgs_HR_pct_change), na.rm = TRUE), 2), "%",
         "- expected small, the score is already residualised on PCs")
report("PC adjustment LIMITATION: these are GLOBAL PCs. Recomputing PCA within",
       "each ancestry stratum would be the stricter check within the most",
       "represented ancestry groups; that needs variant-level genotypes and LD pruning.")

report("=== Carrier HR by code-count case definition ===")

OUTCOMES_I <- tribble(
  ~label,       ~outcome,             ~age_col,  ~count_col,
  "ACHF",       "has_hf",             "age_hf",  "n_hf_code",
  "NIHF",       "has_nonischemic_hf", "age_hf",  "n_hf_code",
  "NICM",       "has_cmp",            "age_cmp", "n_cmp_code",
  "HCM",        "has_hcm",            "age_hcm", "n_hcm_code",
  "DCM",        "has_dcm",            "age_dcm", "n_dcm_code",
  "Arrhythmia", "has_arm",            "age_arm", "n_arm_code"
)
stopifnot(all(c(OUTCOMES_I$outcome, OUTCOMES_I$age_col,
                OUTCOMES_I$count_col) %in% names(cohort0)))

item_I <- pmap_dfr(OUTCOMES_I, function(label, outcome, age_col, count_col) {
  map_dfr(c(1L, 2L, 3L), function(k) {
    d <- cohort0 |>
      mutate(!!outcome := .data[[outcome]] & coalesce(.data[[count_col]], 0L) >= k)
    d <- prep(d, outcome, age_col, paste("codes", label, "k =", k))

    n_events         <- sum(d$status == 1)
    n_carrier_events <- sum(d$status == 1 & d$carrier == 1)

    base <- tibble(outcome = label, min_codes = k, model = ">=k-code definition",
                   term = "carrier", HR = NA_real_, lo = NA_real_, hi = NA_real_,
                   p = NA_real_, n_events = n_events,
                   n_carrier_events = n_carrier_events)
    if (n_carrier_events < MIN_CELL) {
      report("  SUPPRESS code count", label, "k =", k,
             ": events among carriers below", MIN_CELL)
      return(base)
    }
    fit <- coxph(Surv(entry, stop, status == 1) ~ carrier + sex_at_birth, data = d)
    hr_row(fit, "carrier", label, sprintf(">=%d-code definition", k)) |>
      mutate(min_codes = k, n_events = n_events, n_carrier_events = n_carrier_events)
  })
})

twin(item_I, "carrier hazard ratio by code count case definition",
     "outputs/45_hazard_scale_sensitivities_two_code_definition_hr.csv")

shrink_I <- item_I |>
  select(outcome, min_codes, n_events) |>
  pivot_wider(names_from = min_codes, values_from = n_events, names_prefix = "n_events_ge_") |>
  mutate(pct_retained_at_2 = round(100 * n_events_ge_2 / n_events_ge_1, 1),
         pct_retained_at_3 = round(100 * n_events_ge_3 / n_events_ge_1, 1))

twin(shrink_I, "incident event count by code count threshold",
     "outputs/45_hazard_scale_sensitivities_event_count_by_threshold.csv")

report("Code count: n_events counts INCIDENT post-entry events on the delayed-entry",
       "scale, not prevalent cases. It is necessarily smaller than 02_'s n_cases",
       "at every threshold and the two tables must not be read as the same column.")
report("Code count LIMITATION: under a >=2-code definition the event age is",
       "still the age at the FIRST code - the cohort carries no age-at-nth-code",
       "column. A case confirmed by a later code therefore enters at its first",
       "code's age, so only the case set changes between thresholds.")

report("=== ANCHOR CHECKS ===")

A1 <- "outputs/08_time_to_event__cause_specific_cox_hazard_ratios.csv"
if (file.exists(A1)) {
  a1 <- read_csv(A1, skip = 4, show_col_types = FALSE) |>
    filter(term == "carrier") |> transmute(outcome, expected_HR = as.numeric(HR))
  g1 <- item_G |> filter(model_family == "joint", stratum == "Overall") |>
    transmute(outcome, got = carrier_HR_no_PCs)
  j1 <- a1 |> left_join(g1, by = "outcome")
  for (i in seq_len(nrow(j1)))
    add_anchor("joint no-PC Overall vs 08", j1$outcome[i], j1$got[i], j1$expected_HR[i], 0.02)
} else report("  anchor A1 skipped: no", A1)

A2 <- "outputs/38_fig2_fig4_timetoevent_unified__fig2_carrier_hr_by_variant_class_both_adjustment_sets_cause_.csv"
if (file.exists(A2)) {
  a2 <- read_csv(A2, skip = 4, show_col_types = FALSE) |>
    filter(variant_class == "Any CM", adj == "sex") |>
    transmute(outcome, expected_HR = as.numeric(HR))
  g2 <- item_G |> filter(model_family == "carrier_only", stratum == "Overall") |>
    transmute(outcome, got = carrier_HR_no_PCs)
  j2 <- a2 |> inner_join(g2, by = "outcome")
  for (i in seq_len(nrow(j2)))
    add_anchor("carrier-only no-PC Overall vs 38", j2$outcome[i], j2$got[i], j2$expected_HR[i], 0.02)

  i1 <- item_I |> filter(min_codes == 1L) |> transmute(outcome, got = HR)
  j3 <- a2 |> inner_join(i1, by = "outcome")
  for (i in seq_len(nrow(j3)))
    add_anchor("code count k=1 vs 38 Any-CM sex-adjusted", j3$outcome[i], j3$got[i], j3$expected_HR[i], 0.02)
} else report("  anchor A2/A3 skipped: no", A2)

anchor_tbl <- bind_rows(anchors)
if (nrow(anchor_tbl)) {
  for (i in seq_len(nrow(anchor_tbl)))
    report("  ANCHOR", anchor_tbl$item[i], "|", anchor_tbl$quantity[i],
           ": got", anchor_tbl$got[i], "| expected", anchor_tbl$expected[i],
           "|", if (isTRUE(anchor_tbl$agrees[i])) "MATCH" else "MISMATCH")
  agg_ok(anchor_tbl)
  twin(anchor_tbl, "ANCHOR CHECKS against 08 and 38",
       "outputs/45_hazard_scale_sensitivities_anchor_checks.csv")
  if (!all(anchor_tbl$agrees))
    stop("ANCHOR MISMATCH - the tables above are written but the Cox time scale ",
         "does not reproduce 08/38. Do not merge until this is explained.")
  report("ANCHOR CHECKS: all", nrow(anchor_tbl), "PASS")
}

report("45_hazard_scale_sensitivities.R done - all hazard-scale sensitivities written.")
