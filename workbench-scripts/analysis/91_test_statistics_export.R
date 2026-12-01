# 91_test_statistics_export.R
# Purpose: test statistic and degrees of freedom ("statistic(df) = value") for each reported P value,
#          refitting the same models on the same cohort objects as the source scripts.
# Reported in: Tables and text reporting P values
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/91_test_statistics_export.R
# Model specifications are unchanged; the test statistic, its degrees of freedom and the
# recomputed P are exported next to the published P for comparison. Model-building code follows the
# source script named in each block, with line ranges.
#
# Test numbers (test_id) index the reported tests:
#   Block B  Welch t, PGS_HF mean difference (72_text_numbers.R block B)  test 10
#   Block C  carrier x high-PGS 2x2 chi-square, Yates and uncorrected (72 block C) test 11
#   Block S10b/S10c  1-df carrier x continuous PGS_HF LRT (43 and 44)              tests 14, 15, 26
#   Block F4  2-df carrier x PGS_HF spline LRT, overall and by ancestry (44, 38)   tests 13, 27
#   Block SUB 2-df matched-class x matched-score spline LRT, DCM/HCM (42)          tests 20, 28
#   Block S14 Wald z for the carrier x per-SD PGS product terms (60)               tests 16, 17
#   Block S8c gene-class 2-df spline and 1-df continuous LRT (45 gene-class models) test 9 (+ S8c)
#   Test 29 (score x ancestry test type) is a code check only; no refit (see the
#   report() line at the end).
#
# Output: one row per test via report_table(): test identifiers, table_ref, source, description,
# statistic_name, statistic (4 significant digits), df, p_value (2 significant digits), published_p,
# p_matches, note. No participant counts are reported anywhere; event-count gates from the source
# scripts are applied silently (a gated test returns a "not estimable" row with no count).
# Numbers are pre-formatted as character because report_table() rounds numerics
# to 4 decimals, which would print small P values as 0.
# Progress lines go to stderr via message().

.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({
  library(tidyverse); library(data.table); library(survival); library(rms)
})
source("tools/aou_report.R"); source("tools/surv_helpers.R")

EPS    <- 1e-6          # 38, 42, 44, 45
PGS_LO <- 50; PGS_HI <- 95   # 38, 42

# ---- formatting and row helpers ----------------------------------------------
f_stat <- function(x) if (length(x) == 0 || is.na(x)) NA_character_ else
  formatC(signif(unname(x), 4), digits = 4, format = "g", flag = "#")
f_p <- function(x) if (length(x) == 0 || is.na(x)) NA_character_ else
  formatC(signif(unname(x), 2), digits = 2, format = "g", flag = "#")
f_df_int <- function(x) if (length(x) == 0 || is.na(x)) NA_character_ else
  as.character(round(unname(x)))
f_df_welch <- function(x) if (length(x) == 0 || is.na(x)) NA_character_ else
  sprintf("%.1f", unname(x))

ROWS <- list()
add_row <- function(test_id, source_item, table_ref, source, description,
                    statistic_name, statistic = NA_real_, df = NA_character_,
                    p = NA_real_, published_p = NA_real_, note = "",
                    p_compare = NULL) {
  pv  <- f_p(p)
  pub <- f_p(published_p)
  # p_compare lets a block mimic a double rounding in the source export
  # (45 stored signif(p, 3) before the table builder printed 2 digits).
  cmp <- if (is.null(p_compare)) pv else f_p(p_compare)
  r <- tibble(test_id = test_id, source_item = source_item, table_ref = table_ref,
              source = source, description = description,
              statistic_name = statistic_name, statistic = f_stat(statistic),
              df = df, p_value = pv, published_p = pub,
              p_matches = !is.na(cmp) & !is.na(pub) & identical(cmp, pub),
              note = note)
  ROWS[[length(ROWS) + 1]] <<- r
  invisible(r)
}
err_row <- function(test_id, source_item, table_ref, source, description,
                    statistic_name, published_p, e) {
  add_row(test_id, source_item, table_ref, source, description, statistic_name,
          published_p = published_p,
          note = paste("ERROR:", substr(conditionMessage(e), 1, 200)))
}
lrt_parts <- function(add, int) {
  a <- anova(add, int)
  list(chisq = a[2, "Chisq"], df = a[2, "Df"], p = a[2, "Pr(>|Chi|)"])
}
block_rows <- function(prefix) bind_rows(Filter(function(r) startsWith(r$source, prefix), ROWS))

# ---- shared cohort (identical to 72 lines 19-20 and surv_helpers::load_primary_cohort) ----
message("[setup] loading primary cohort")
cohort <- load_primary_cohort()

# =============================================================================
# Block B and C: 72_text_numbers.R lines 43-52 (construction of script 11)
# =============================================================================
message("[B/C] Welch t-test and 2x2 chi-square (72 block B, C)")
o <- tryCatch(
  cohort |> mutate(Z_PGS = Z_MostSimilarPop_PGS_HF, perc_PGS = percentile_MostSimilarPop_PGS_HF) |>
    filter(!is.na(Z_PGS)) |> mutate(high_PGS = as.integer(perc_PGS >= 95)),   # 72 lines 44-45
  error = function(e) e)

tryCatch({
  if (inherits(o, "error")) stop(o)
  tt <- t.test(Z_PGS ~ carrier, data = o)                                     # 72 line 46
  # t.test(y ~ carrier) estimates mean(carrier 0) - mean(carrier 1). The manuscript
  # reports carriers minus non-carriers (+0.015 SD), so the sign of t is flipped.
  t_c_minus_nc <- -unname(tt$statistic)
  add_row("10", "1", "S9a rows 12-13; Results P43", "72_text_numbers.R lines 44-46",
          "PGS_HF mean difference, carriers minus non-carriers, Welch two-sample t-test",
          "t", t_c_minus_nc, f_df_welch(tt$parameter), tt$p.value, 0.49,
          note = paste0("Satterthwaite df; sign = carriers minus non-carriers; mean difference ",
                        sprintf("%.3f", unname(diff(tt$estimate))), " SD (published 0.015)"))
}, error = function(e) err_row("10", "1", "S9a rows 12-13", "72_text_numbers.R lines 44-46",
                               "PGS_HF mean difference, Welch t", "t", 0.49, e))

tryCatch({
  if (inherits(o, "error")) stop(o)
  chi <- chisq.test(table(o$carrier, o$high_PGS))                             # 72 line 47 (default correct = TRUE)
  add_row("11a", "2", "S9a rows 10-11; Results P43", "72_text_numbers.R line 47",
          "carrier x high PGS_HF (>=95th percentile) 2x2 chi-square, Yates continuity correction (as published)",
          "chisq", chi$statistic, f_df_int(chi$parameter), chi$p.value, 1.0,
          note = "chisq.test default; this is the published test")
}, error = function(e) err_row("11a", "2", "S9a rows 10-11", "72_text_numbers.R line 47",
                               "2x2 chi-square, Yates", "chisq", 1.0, e))

tryCatch({
  if (inherits(o, "error")) stop(o)
  chi0 <- chisq.test(table(o$carrier, o$high_PGS), correct = FALSE)          # same table, no Yates correction
  add_row("11b", "2", "S9a rows 10-11; Results P43", "72_text_numbers.R line 47 (correct = FALSE)",
          "carrier x high PGS_HF (>=95th percentile) 2x2 chi-square, no continuity correction",
          "chisq", chi0$statistic, f_df_int(chi0$parameter), chi0$p.value, 1.0,
          note = "published P (1.0) came from the Yates-corrected test; compared for reference only")
}, error = function(e) err_row("11b", "2", "S9a rows 10-11", "72_text_numbers.R line 47 (correct = FALSE)",
                               "2x2 chi-square, uncorrected", "chisq", 1.0, e))
rm(o); invisible(gc())
report_table(block_rows("72_"), "B C Welch t and 2x2 chi-square")

# =============================================================================
# Block S10b: 43_pgs_effect_within_carrier_strata.R lines 19-23, 44-49
#   d <- build_surv(cohort, ...) |> filter(!is.na(Z_PGS)); additive vs carrier * Z_PGS
# =============================================================================
message("[S10b] 1-df carrier x continuous PGS_HF LRT, script 43 construction")
specs <- tribble(
  ~outcome,             ~age_col,  ~label,
  "has_hf",             "age_hf",  "ACHF",
  "has_nonischemic_hf", "age_hf",  "NIHF",
  "has_cmp",            "age_cmp", "NICM")
PUB_1DF <- c(ACHF = 0.30, NIHF = 0.86, NICM = 0.0015)          # S10b col F / S10c rows 27-29
ID_1DF  <- c(ACHF = "15", NIHF = "15", NICM = "14,26")
ENC_1DF <- c(ACHF = "3", NIHF = "4", NICM = "4")

for (i in seq_len(nrow(specs))) {
  oc <- specs$outcome[i]; ac <- specs$age_col[i]; lab <- specs$label[i]
  message("[S10b]   ", lab)
  tryCatch({
    d <- build_surv(cohort, oc, ac) |> filter(!is.na(Z_PGS))                            # 43 line 45
    add <- coxph(Surv(entry, stop, status == 1) ~ carrier + Z_PGS + sex_at_birth, data = d)  # 43 line 47
    int <- coxph(Surv(entry, stop, status == 1) ~ carrier * Z_PGS + sex_at_birth, data = d)  # 43 line 48
    l <- lrt_parts(add, int)                                                             # 43 line 49
    add_row(paste0(ID_1DF[[lab]], " (S10b)"), ENC_1DF[[lab]], paste0("S10b ", lab, " 1-df interaction LRT P"),
            "43_pgs_effect_within_carrier_strata.R lines 44-49",
            paste0(lab, ": carrier x continuous PGS_HF, 1-df likelihood-ratio test"),
            "chisq", l$chisq, f_df_int(l$df), l$p, PUB_1DF[[lab]])
    rm(d, add, int); invisible(gc())
  }, error = function(e) err_row(paste0(ID_1DF[[lab]], " (S10b)"), ENC_1DF[[lab]], paste0("S10b ", lab),
                                 "43_pgs_effect_within_carrier_strata.R lines 44-49",
                                 paste0(lab, ": carrier x continuous PGS_HF, 1-df LRT"), "chisq",
                                 PUB_1DF[[lab]], e))
}
report_table(block_rows("43_"), "S10b 1-df continuous interaction LRT, script 43 construction")

# =============================================================================
# Blocks S10c and F4: 44_lrt_additive_vs_interaction.R lines 19-21, 32-59 and
# 38_fig2_fig4_timetoevent_unified.R lines 46-53, 191-250 (fig4_stratum).
# The Overall 2-df spline model is the same filter chain in 44 and 38 (cohort with a
# PGS_HF percentile -> build_surv -> non-missing sex -> positive interval), so it is
# fitted once and serves S10c row 30 and Source Data Fig 4 Overall. Knots are
# computed within each stratum, as in 38.
# =============================================================================
cohort_pgs <- cohort |>
  rename(pgs_pct = percentile_MostSimilarPop_PGS_HF) |>
  filter(!is.na(pgs_pct))                                                                # 44 lines 19-21; 38 lines 191-193

prep38 <- function(df, outcome, age_col) {                                               # 38 lines 46-53 (report lines dropped)
  build_surv(df, outcome, age_col) |> filter(!is.na(sex_at_birth)) |> filter(stop - entry > EPS)
}

# ---- S10c 1-df continuous (44 lines 56-59) ----
message("[S10c] 1-df carrier x continuous PGS_HF LRT, script 44 construction")
for (i in seq_len(nrow(specs))) {
  oc <- specs$outcome[i]; ac <- specs$age_col[i]; lab <- specs$label[i]
  message("[S10c]   ", lab)
  tryCatch({
    d  <- build_surv(cohort_pgs, oc, ac) |> filter(!is.na(sex_at_birth), stop - entry > EPS)   # 44 lines 33-34
    dz <- d |> filter(!is.na(Z_PGS))                                                           # 44 line 56
    add_c <- coxph(Surv(entry, stop, status == 1) ~ carrier + Z_PGS + sex_at_birth, data = dz)   # 44 line 57
    int_c <- coxph(Surv(entry, stop, status == 1) ~ carrier * Z_PGS + sex_at_birth, data = dz)   # 44 line 58
    l <- lrt_parts(add_c, int_c)                                                               # 44 line 59
    add_row(paste0(ID_1DF[[lab]], " (S10c)"), ENC_1DF[[lab]], paste0("S10c ", lab, " continuous PGS_HF, 1 df"),
            "44_lrt_additive_vs_interaction.R lines 32-34, 56-59",
            paste0(lab, ": carrier x continuous PGS_HF, 1-df likelihood-ratio test (S10c cohort filters)"),
            "chisq", l$chisq, f_df_int(l$df), l$p, PUB_1DF[[lab]])
    rm(d, dz, add_c, int_c); invisible(gc())
  }, error = function(e) err_row(paste0(ID_1DF[[lab]], " (S10c)"), ENC_1DF[[lab]], paste0("S10c ", lab),
                                 "44_lrt_additive_vs_interaction.R lines 32-34, 56-59",
                                 paste0(lab, ": carrier x continuous PGS_HF, 1-df LRT"), "chisq",
                                 PUB_1DF[[lab]], e))
}
report_table(block_rows("44_"), "S10c 1-df continuous interaction LRT, script 44 construction")

# ---- F4 2-df spline by stratum (38 fig4_stratum lines 209-250; Overall = 44 lines 36-54) ----
message("[F4] 2-df carrier x PGS_HF spline LRT, overall and by ancestry")
STRATA <- c(overall = "Overall", eur = "European", amr = "Admixed American", afr = "African")  # 38 lines 197-199 (published strata)
PUB_F4 <- list(                                                                            # Source Data Fig 4 col M
  Overall            = c(ACHF = 0.32, NIHF = 0.96, NICM = 0.0032),
  European           = c(ACHF = 0.14, NIHF = 0.67, NICM = 0.0049),
  `Admixed American` = c(ACHF = 0.50, NIHF = 0.38, NICM = 0.18),
  African            = c(ACHF = 0.64, NIHF = 0.56, NICM = 0.66))
f4_id <- function(stratum, lab) {
  if (stratum == "Overall" && lab == "NICM") return(c("27", "4", "S10c row 30; Source Data Fig 4 Overall NICM; Fig. 4 legend"))
  if (stratum != "Overall" && lab == "NICM") return(c("13", "4", paste0("Source Data Fig 4 ", stratum, " NICM")))
  c("opt", "4 (optional)", paste0("Source Data Fig 4 ", stratum, " ", lab))
}

for (k in names(STRATA)) for (i in seq_len(nrow(specs))) {
  oc <- specs$outcome[i]; ac <- specs$age_col[i]; lab <- specs$label[i]; sl <- STRATA[[k]]
  ids <- f4_id(sl, lab)
  src <- if (k == "overall") "44_lrt_additive_vs_interaction.R lines 32-54 (= 38 fig4_stratum Overall)" else
                             "38_fig2_fig4_timetoevent_unified.R lines 209-250"
  desc <- paste0(lab, ", ", sl, ": carrier x PGS_HF three-knot percentile spline, 2-df likelihood-ratio test")
  message("[F4]   ", sl, " / ", lab)
  tryCatch({
    d <- cohort_pgs
    if (k != "overall") d <- d |> filter(genetic_ancestry == k)                           # 38 line 211
    d <- prep38(d, oc, ac)                                                                 # 38 line 212
    n_cases_noncarrier <- sum(d$status == 1 & d$carrier == 0)                              # 38 line 215
    if (n_cases_noncarrier < MIN_CELL) {                                                   # 38 line 228 gate
      add_row(ids[1], ids[2], ids[3], src, desc, "chisq", published_p = PUB_F4[[sl]][[lab]],
              note = "not estimable under the source-script event gate")
    } else {
      kn   <- attr(rcspline.eval(d$pgs_pct, nk = 3, inclx = TRUE), "knots")                # 38 line 230
      Ball <- rcspline.eval(c(d$pgs_pct, PGS_LO, PGS_HI), knots = kn, inclx = TRUE)        # 38 line 231
      nb   <- ncol(Ball); nrow_d <- nrow(d)
      bn   <- paste0("s", seq_len(nb))
      for (j in seq_len(nb)) d[[bn[j]]] <- Ball[seq_len(nrow_d), j]                        # 38 lines 232-236
      rhs <- paste(bn, collapse = " + ")
      fit <- coxph(as.formula(sprintf(
        "Surv(entry, stop, status == 1) ~ carrier + %s + sex_at_birth", rhs)), data = d)   # 38 lines 239-241
      fit_i <- coxph(as.formula(sprintf(
        "Surv(entry, stop, status == 1) ~ carrier * (%s) + sex_at_birth", rhs)), data = d) # 38 lines 246-248
      l <- lrt_parts(fit, fit_i)                                                           # 38 line 250
      add_row(ids[1], ids[2], ids[3], src, desc, "chisq", l$chisq, f_df_int(l$df), l$p,
              PUB_F4[[sl]][[lab]])
      rm(fit, fit_i)
    }
    rm(d); invisible(gc())
  }, error = function(e) err_row(ids[1], ids[2], ids[3], src, desc, "chisq", PUB_F4[[sl]][[lab]], e))
}
report_table(bind_rows(Filter(function(r) grepl("^(44_lrt_additive_vs_interaction.R lines 32-54|38_)", r$source), ROWS)),
             "F4 2-df spline interaction LRT overall and by ancestry")

# =============================================================================
# Block SUB: 42_subtype_interaction_direction.R lines 21-26, 34-74 (Overall rows,
# outcome == class: DCM with PGS_DCM, HCM with PGS_HCM)
# =============================================================================
message("[SUB] 2-df matched-class x matched-score spline LRT, DCM and HCM")
specs42 <- tribble(
  ~class, ~outcome_col, ~age_col,  ~carrier_col,  ~pgs_col,                              ~pub,
  "DCM",  "has_dcm",    "age_dcm", "DCM_carrier", "percentile_MostSimilarPop_PGS_DCM",   0.95,
  "HCM",  "has_hcm",    "age_hcm", "HCM_carrier", "percentile_MostSimilarPop_PGS_HCM",   0.36)
for (i in seq_len(nrow(specs42))) {
  s <- specs42[i, ]
  desc <- paste0(s$class, ": ", s$class, "-gene carriers vs non-carriers x PGS_", s$class,
                 " three-knot percentile spline, 2-df likelihood-ratio test")
  src  <- "42_subtype_interaction_direction.R lines 40-74"
  ref  <- paste0("S10c row ", if (s$class == "DCM") 31 else 32, "; S9b note; Suppl. Fig. S3 legend")
  message("[SUB]   ", s$class)
  tryCatch({
    d <- cohort |>
      filter(.data[[s$carrier_col]] == 1 | carrier == 0) |>
      rename(pgs_pct = all_of(s$pgs_col)) |>
      filter(!is.na(pgs_pct))                                                              # 42 lines 40-43
    d <- build_surv(d, s$outcome_col, s$age_col) |>
      filter(!is.na(sex_at_birth), stop - entry > EPS) |>
      mutate(cls = as.integer(.data[[s$carrier_col]] > 0))                                 # 42 lines 47-49
    n_carrier_events <- sum(d$status == 1 & d$cls == 1)                                    # 42 line 51
    if (n_carrier_events < MIN_CELL) {                                                     # 42 lines 52-55 gate
      add_row("20,28", "4", ref, src, desc, "chisq", published_p = s$pub,
              note = "not estimable under the source-script event gate")
    } else {
      kn   <- attr(rcspline.eval(d$pgs_pct, nk = 3, inclx = TRUE), "knots")                # 42 line 57
      Ball <- rcspline.eval(c(d$pgs_pct, PGS_LO, PGS_HI), knots = kn, inclx = TRUE)        # 42 line 58
      nb   <- ncol(Ball); n <- nrow(d)
      bn   <- paste0("s", seq_len(nb))
      for (j in seq_len(nb)) d[[bn[j]]] <- Ball[seq_len(n), j]                             # 42 lines 59-62
      rhs <- paste(bn, collapse = " + ")
      add <- coxph(as.formula(sprintf(
        "Surv(entry, stop, status == 1) ~ cls + %s + sex_at_birth", rhs)), data = d)       # 42 lines 65-67
      int <- coxph(as.formula(sprintf(
        "Surv(entry, stop, status == 1) ~ cls * (%s) + sex_at_birth", rhs)), data = d)     # 42 lines 68-70
      l <- lrt_parts(add, int)                                                             # 42 line 74
      add_row("20,28", "4", ref, src, desc, "chisq", l$chisq, f_df_int(l$df), l$p, s$pub)
      rm(add, int)
    }
    rm(d); invisible(gc())
  }, error = function(e) err_row("20,28", "4", ref, src, desc, "chisq", s$pub, e))
}
report_table(block_rows("42_"), "SUB 2-df subtype interaction LRT DCM HCM")

# =============================================================================
# Block S14: 60_interaction_ancestry_censoring.R lines 30-33 (sarc flag), 45-56 (prep, ci), 183-203 (inter)
# Wald z = coef / se for the carrier x per-SD PGS product term (model-based vcov,
# exactly as ci() in 60). Z_PGS is the score named in each analysis (60 prep()).
# =============================================================================
message("[S14] Wald z for carrier x per-SD PGS product terms (60)")
SARC <- c("MYH7", "MYBPC3", "TNNT2", "TNNI3", "TPM1", "MYL2", "MYL3", "ACTC1", "TNNC1")   # 60 line 31
sarc_ok <- tryCatch({
  cohort$sarc <- as.integer(rowSums(cohort[paste0(SARC, "_carrier")] > 0, na.rm = TRUE) > 0) # 60 line 32
  stopifnot(all(cohort$sarc <= cohort$carrier))                                             # 60 line 33
  TRUE
}, error = function(e) { message("[S14] sarc flag failed: ", conditionMessage(e)); FALSE })

prep60 <- function(df, outcome, age_col, pgs = "HF") {                                    # 60 lines 45-51
  build_surv(df, outcome, age_col) |>
    mutate(Z_PGS = .data[[paste0("Z_MostSimilarPop_PGS_", pgs)]],
           pct_PGS = .data[[paste0("percentile_MostSimilarPop_PGS_", pgs)]],
           ev = as.integer(status == 1)) |>
    filter(!is.na(sex_at_birth), !is.na(Z_PGS), stop - entry > 1e-6)
}

S14 <- tribble(                                                                            # 60 lines 195-203; P from S14
  ~id,   ~ref,          ~set,                                    ~subset,      ~outcome,  ~age_col,  ~pgs,  ~flag,     ~lab,   ~pub,
  "opt", "S14 row 7",   "all carriers (reference)",              "all",        "has_cmp", "age_cmp", "HF",  "carrier", "NICM", 0.0015,
  "16",  "S14 row 10",  "excluding sarcomeric carriers",         "nonsarc",    "has_cmp", "age_cmp", "HF",  "carrier", "NICM", 0.35,
  "opt", "S14 row 13",  "sarcomeric vs non-carriers",            "sarc_or_nc", "has_cmp", "age_cmp", "HF",  "sarc",    "NICM", 8.4e-6,
  "17",  "S14 row 16",  "sarcomeric vs non-carriers, HCM PGS",   "sarc_or_nc", "has_hcm", "age_hcm", "HCM", "sarc",    "HCM",  0.62,
  "opt", "S14 row 17",  "sarcomeric vs non-carriers, DCM PGS",   "sarc_or_nc", "has_dcm", "age_dcm", "DCM", "sarc",    "DCM",  NA,
  "opt", "S14 row 20",  "sarcomeric vs non-carriers, HF PGS",    "sarc_or_nc", "has_hcm", "age_hcm", "HF",  "sarc",    "HCM",  0.099,
  "opt", "S14 row 21",  "sarcomeric vs non-carriers, HF PGS",    "sarc_or_nc", "has_dcm", "age_dcm", "HF",  "sarc",    "DCM",  NA,
  "opt", "S14 row 24",  "all carriers, HCM PGS",                 "all",        "has_hcm", "age_hcm", "HCM", "carrier", "HCM",  0.36,
  "opt", "S14 row 27",  "all carriers, DCM PGS",                 "all",        "has_dcm", "age_dcm", "DCM", "carrier", "DCM",  0.22)

for (i in seq_len(nrow(S14))) {
  s <- S14[i, ]
  desc <- paste0(s$lab, ", ", s$set, ": carrier x per-SD PGS_", s$pgs, " product term, Wald test")
  src  <- "60_interaction_ancestry_censoring.R lines 45-56, 184-203"
  enc  <- if (s$id %in% c("16", "17")) "5" else "5 (optional)"
  message("[S14]   ", s$ref)
  tryCatch({
    if (!sarc_ok) stop("sarcomeric flag construction (60 lines 31-33) failed")
    base <- switch(s$subset,
                   all        = cohort,
                   nonsarc    = cohort |> filter(sarc == 0),
                   sarc_or_nc = cohort |> filter(sarc == 1 | carrier == 0))
    d <- prep60(base, s$outcome, s$age_col, s$pgs)
    d$x <- d[[s$flag]]                                                                     # 60 line 185
    n1 <- sum(d$ev == 1 & d$x == 1)                                                        # 60 line 186
    if (n1 < MIN_CELL) {                                                                   # 60 line 187 gate
      add_row(s$id, enc, s$ref, src, desc, "z", published_p = s$pub,
              note = "not estimable under the source-script event gate (published as not estimable)")
    } else {
      f <- coxph(Surv(entry, stop, ev) ~ x * Z_PGS + sex_at_birth, data = d)               # 60 line 188
      b <- coef(f)["x:Z_PGS"]; se <- sqrt(diag(vcov(f)))["x:Z_PGS"]                         # 60 lines 52-55
      z <- unname(b / se)
      add_row(s$id, enc, s$ref, src, desc, "z", z, NA_character_, 2 * pnorm(-abs(z)), s$pub,
              note = paste0("Wald z for the product term; interaction HR ratio ",
                            formatC(signif(exp(unname(b)), 3), digits = 3, format = "g", flag = "#")))
      rm(f)
    }
    rm(base, d); invisible(gc())
  }, error = function(e) err_row(s$id, enc, s$ref, src, desc, "z", s$pub, e))
}
report_table(block_rows("60_"), "S14 Wald z for carrier x PGS product terms")

# =============================================================================
# Block S8c: 45_hazard_scale_sensitivities.R lines 36-43 (prep), 76-84 (spline_basis),
# 238-304 (gene-class models). Sarcomeric NICM first (test 9), then the other 11
# class x outcome cells for completeness of S8c.
# 45 stored signif(p, 3) and the table builder then printed 2 digits, so
# p_matches compares against that double rounding.
# =============================================================================
message("[S8c] gene-class 2-df spline and 1-df continuous LRT (45 gene-class models)")
spline_basis <- function(x, at) {                                                          # 45 lines 76-84
  kn   <- attr(rcspline.eval(x, nk = 3, inclx = TRUE), "knots")
  Ball <- rcspline.eval(c(x, at), knots = kn, inclx = TRUE)
  n    <- length(x)
  list(B    = Ball[seq_len(n), , drop = FALSE],
       Bat  = Ball[n + seq_along(at), , drop = FALSE],
       nb   = ncol(Ball),
       bn   = paste0("s", seq_len(ncol(Ball))))
}
CLASSES <- list(                                                                           # 45 lines 238-244
  TTN        = "TTN",
  Sarcomeric = c("MYH7", "MYBPC3", "TNNT2", "TNNI3", "TPM1", "MYL2", "MYL3",
                 "ACTC1", "TNNC1"),
  Desmosomal = c("PKP2", "DSP", "DSC2", "DSG2"),
  Other_DCM  = c("LMNA", "FLNC", "BAG3", "DES", "SCN5A", "PRKAG2", "TMEM43"))
for (cl in names(CLASSES)) tryCatch({                                                      # 45 lines 246-252 (on cohort, not a copy)
  cols <- paste0(CLASSES[[cl]], "_carrier")
  cols <- cols[cols %in% names(cohort)]
  cohort[[paste0("class_", cl)]] <-
    as.integer(rowSums(cohort[, cols, drop = FALSE], na.rm = TRUE) > 0)
}, error = function(e) message("[S8c] class flag ", cl, " failed: ", conditionMessage(e)))
PUB_S8C <- tribble(                                                                        # S8c rows 31-42
  ~class,       ~label, ~p2,     ~p1,
  "Sarcomeric", "NICM", 3.8e-5,  9.4e-6,
  "TTN",        "ACHF", 0.87,    0.63,
  "Sarcomeric", "ACHF", 0.44,    0.23,
  "Desmosomal", "ACHF", 0.082,   0.36,
  "Other_DCM",  "ACHF", 0.82,    0.59,
  "TTN",        "NIHF", 0.68,    0.42,
  "Sarcomeric", "NIHF", 0.98,    0.72,
  "Desmosomal", "NIHF", 0.24,    0.26,
  "Other_DCM",  "NIHF", 0.93,    0.82,
  "TTN",        "NICM", 0.80,    0.58,
  "Desmosomal", "NICM", 0.39,    0.15,
  "Other_DCM",  "NICM", 0.33,    0.17)
DO_ALL_S8C <- Sys.getenv("S8C_ALL", unset = "1") == "1"    # set S8C_ALL=0 to run sarcomeric NICM only
if (!DO_ALL_S8C) PUB_S8C <- PUB_S8C[1, ]

for (i in seq_len(nrow(PUB_S8C))) {
  cl <- PUB_S8C$class[i]; lab <- PUB_S8C$label[i]
  sp <- specs[specs$label == lab, ]
  v  <- paste0("class_", cl)
  is9 <- cl == "Sarcomeric" && lab == "NICM"
  id  <- if (is9) "9" else "opt"; enc <- if (is9) "4" else "4 (optional)"
  ref <- paste0("S8c ", cl, " ", lab)
  src <- "45_hazard_scale_sensitivities.R lines 254-304"
  message("[S8c]   ", cl, " / ", lab)
  d <- tryCatch({
    dd <- cohort |>
      filter(.data[[v]] == 1 | carrier == 0) |>
      rename(pgs_pct = percentile_MostSimilarPop_PGS_HF) |>
      filter(!is.na(pgs_pct))                                                              # 45 lines 259-262
    prep38(dd, sp$outcome, sp$age_col)                                                     # 45 line 263 (prep = 45 lines 36-43)
  }, error = function(e) e)
  gate_ok <- !inherits(d, "error") && sum(d$status == 1 & d[[v]] == 1, na.rm = TRUE) >= MIN_CELL  # 45 lines 266, 275

  # 2-df spline (45 lines 280-293)
  tryCatch({
    if (inherits(d, "error")) stop(d)
    if (!gate_ok) {
      add_row(id, enc, paste(ref, "2-df"), src, paste0(cl, " class, ", lab, ": class x PGS_HF spline, 2-df LRT"),
              "chisq", published_p = PUB_S8C$p2[i], note = "not estimable under the source-script event gate")
    } else {
      ds <- d
      bs <- spline_basis(ds$pgs_pct, at = numeric(0))
      for (j in seq_len(bs$nb)) ds[[bs$bn[j]]] <- bs$B[, j]
      rhs <- paste(bs$bn, collapse = " + ")
      add <- coxph(as.formula(sprintf(
        "Surv(entry, stop, status == 1) ~ %s + %s + sex_at_birth", v, rhs)), data = ds)
      int <- coxph(as.formula(sprintf(
        "Surv(entry, stop, status == 1) ~ %s * (%s) + sex_at_birth", v, rhs)), data = ds)
      l <- lrt_parts(add, int)
      add_row(id, enc, paste(ref, "2-df spline LRT P"), src,
              paste0(cl, " class vs non-carriers, ", lab, ": class x PGS_HF three-knot percentile spline, 2-df likelihood-ratio test"),
              "chisq", l$chisq, f_df_int(l$df), l$p, PUB_S8C$p2[i], p_compare = signif(l$p, 3))
      rm(ds, add, int)
    }
  }, error = function(e) err_row(id, enc, paste(ref, "2-df"), src,
                                 paste0(cl, " class, ", lab, ": 2-df spline LRT"), "chisq", PUB_S8C$p2[i], e))

  # 1-df continuous (45 lines 295-304)
  tryCatch({
    if (inherits(d, "error")) stop(d)
    dz <- if (gate_ok) d |> filter(!is.na(Z_PGS)) else NULL
    if (!gate_ok || sum(dz$status == 1 & dz[[v]] == 1) < MIN_CELL) {                       # 45 line 298 gate
      add_row(id, enc, paste(ref, "1-df"), src, paste0(cl, " class, ", lab, ": class x continuous PGS_HF, 1-df LRT"),
              "chisq", published_p = PUB_S8C$p1[i], note = "not estimable under the source-script event gate")
    } else {
      a2 <- coxph(as.formula(sprintf(
        "Surv(entry, stop, status == 1) ~ %s + Z_PGS + sex_at_birth", v)), data = dz)
      i2 <- coxph(as.formula(sprintf(
        "Surv(entry, stop, status == 1) ~ %s * Z_PGS + sex_at_birth", v)), data = dz)
      l <- lrt_parts(a2, i2)
      add_row(if (is9) "9" else "opt", enc, paste(ref, "1-df continuous interaction LRT P"), src,
              paste0(cl, " class vs non-carriers, ", lab, ": class x continuous PGS_HF, 1-df likelihood-ratio test"),
              "chisq", l$chisq, f_df_int(l$df), l$p, PUB_S8C$p1[i], p_compare = signif(l$p, 3))
      rm(a2, i2)
    }
    rm(dz)
  }, error = function(e) err_row(id, enc, paste(ref, "1-df"), src,
                                 paste0(cl, " class, ", lab, ": 1-df continuous LRT"), "chisq", PUB_S8C$p1[i], e))
  rm(d); invisible(gc())
}
report_table(block_rows("45_"), "S8c gene-class interaction LRT")

# =============================================================================
# All rows together, and the test-29 code check
# =============================================================================
message("[final] combined table")
report_table(bind_rows(ROWS), "ALL test statistics for published P values")

report(paste("Test 29 code check (no refit): 12_ancestry_prs_performance.R lines 150-158 fit",
             "lrm(y ~ rcs(enroll_age, 3) + sex_at_birth + z * anc) and take the 'All Interactions'",
             "row of rms::anova(fit) with no test argument; anova.rms defaults to Wald statistics,",
             "so the score x ancestry chi-square (5 df) is a Wald test."))
report("done")
message("[done]")
