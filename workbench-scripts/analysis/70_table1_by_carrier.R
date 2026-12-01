# 70_table1_by_carrier.R
# Purpose: Table 1 (carriers vs non-carriers) in the genotyped and EHR-linked cohorts, with
#          complementary suppression.
# Reported in: Table 1
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/70_table1_by_carrier.R
#   genotyped columns   full genotyped cohort, QC-applied (413,843)
#   EHR-linked columns  analytic cohort (cache/cohort.rds, QC-flagged removed; as in script 22)
# Output (long): outputs/70_table1_by_carrier.csv  block | characteristic | column | value
# Counts < MIN_CELL print "<20" and their percentages "*". Continuous: median (IQR) only.
.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({ library(tidyverse); library(data.table) })
source("tools/aou_report.R")

BACKUP <- Sys.getenv("CMP_BACKUP_DIR", unset = "cohort_inputs")
AUX <- Sys.getenv("AOU_AUX_DIR", unset = "aou_aux")
qc_flagged <- fread(file.path(AUX, "qc/flagged_samples.tsv"), select = "s")$s
ANC <- c(eur = "European", afr = "African", amr = "Admixed American",
         eas = "East Asian", sas = "South Asian", mid = "Middle Eastern")

nfmt <- function(n) suppress(n)
npct <- function(n, d, digits = 1)
  ifelse(n > 0 & n < MIN_CELL, "<20", sprintf(paste0("%s (%.", digits, "f)"), format(n, big.mark = ","), 100 * n / d))
miqr <- function(x, sep = ", ") {
  q <- quantile(x, c(.5, .25, .75), na.rm = TRUE)
  sprintf("%.1f (%.1f%s%.1f)", q[1], q[2], sep, q[3])
}
grp <- function(carrier, prefix) if_else(carrier == 1, paste(prefix, "carriers"), paste(prefix, "non-carriers"))

# ---- genotyped cohort -------------------------------------------------------
full <- fread("cache/genotype_matrix.csv", sep = "\t",
              select = c("person_id", "genetic_ancestry", "carrier")) |>
  as_tibble() |> filter(!person_id %in% qc_flagged) |>
  mutate(person_id = as.numeric(person_id), carrier = as.integer(carrier > 0),
         column = grp(carrier, "Genotyped"))
stopifnot(nrow(full) == 413843L)

e <- new.env(); load(file.path(BACKUP, "phenotyping_intermediate_space.RData"), envir = e)
# DOB and sex from the unrestricted pull (sql/demographics_all_wgs.sql), as in 00b. The RData's
# demog_phen_df came from the self-report-restricted export and covers only 273,019 genotyped people.
demog <- fread("cache/demographics_all_wgs.csv", select = c("person_id", "date_of_birth", "sex_at_birth"),
               colClasses = list(character = "date_of_birth")) |> as_tibble() |>
  transmute(person_id = as.numeric(person_id),
            date_of_birth = as.Date(substr(date_of_birth, 1, 10)),
            sex_at_birth = as.character(sex_at_birth))
enrol <- get("enroll_df", envir = e) |> as_tibble() |>
  transmute(person_id = as.numeric(person_id),
            consent_date = as.Date(substr(as.character(primary_consent_date), 1, 10)))
full <- full |> left_join(demog, by = "person_id") |> left_join(enrol, by = "person_id") |>
  mutate(age = as.numeric(consent_date - date_of_birth) / 365.25)

# ---- EHR-linked analytic cohort --------------------------------------------
coh <- readRDS("cache/cohort.rds") |> filter(!person_id %in% qc_flagged) |>
  mutate(carrier = as.integer(carrier > 0), column = grp(carrier, "EHR-linked"),
         sex_at_birth = as.character(sex_at_birth), age = enroll_age,
         fu_post = FU_age - enroll_age)
N_GENO <- nrow(full); N_EHR <- nrow(coh)
report("genotyped with DOB and sex:", sum(!is.na(full$date_of_birth) & !is.na(full$sex_at_birth)), "|")
report("genotyped:", N_GENO, "| EHR-linked analytic:", N_EHR)

yes <- function(x) as.integer(x) > 0 & !is.na(x)

rows <- list()
add <- function(block, characteristic, df) rows[[length(rows) + 1]] <<- df |>
  transmute(block, characteristic, column, value)

for (d in list(full, coh)) {
  tot <- nrow(d)
  add("N", "N", d |> count(column) |> mutate(value = npct(n, tot, 2)))
  for (a in names(ANC))
    add("Genetic ancestry, n", ANC[[a]],
        d |> group_by(column) |> summarise(n = sum(genetic_ancestry == a, na.rm = TRUE), .groups = "drop") |>
          mutate(value = nfmt(n)))
  dd <- if (identical(d, full)) d |> filter(!is.na(date_of_birth), !is.na(sex_at_birth)) else d
  add("Clinical characteristics", "Age at consent, y, median (IQR)",
      dd |> group_by(column) |> summarise(value = miqr(age), .groups = "drop"))
  add("Clinical characteristics", "Sex, female (%)",
      dd |> group_by(column) |> summarise(n = sum(sex_at_birth == "Female"), t = n(), .groups = "drop") |>
        mutate(value = npct(n, t)))
  add("Clinical characteristics", "Sex, other (%)",
      dd |> group_by(column) |> summarise(n = sum(!sex_at_birth %in% c("Female", "Male")), t = n(), .groups = "drop") |>
        mutate(value = npct(n, t)))
}

ehr_col <- function(x) coh |> group_by(column) |> summarise(value = miqr(.data[[x]], "-"), .groups = "drop")
add("Clinical characteristics", "EHR span, y, median (IQR)", ehr_col("EHR_length"))
add("Clinical characteristics", "Follow-up after enrollment, y, median (IQR)", ehr_col("fu_post"))

bin <- function(block, label, col) add(block, label,
  coh |> group_by(column) |> summarise(n = sum(yes(.data[[col]])), t = n(), .groups = "drop") |>
    mutate(value = npct(n, t)))
COMORB <- c("Coronary artery disease" = "cad", Hypertension = "htn", Hyperlipidemia = "hld",
            "Diabetes mellitus" = "dm", "Valve disease" = "valve")
iwalk(COMORB, \(v, k) bin("Comorbidity, at enrollment (%)", k, paste0("prev_", v)))
OUTC <- c("Heart failure" = "hf", "Non-ischemic heart failure" = "nonischemic_hf",
          "Non-ischemic cardiomyopathy" = "cmp", "Hypertrophic cardiomyopathy" = "hcm",
          "Dilated cardiomyopathy" = "dcm", "Arrhythmia" = "arm")
iwalk(OUTC, \(v, k) {
  bin("Outcomes, total (%)", k, paste0("has_", v))
  bin("Outcomes, total (%)", paste0(k, ": at enrollment (%)"), paste0("prev_", v))
})

out <- bind_rows(rows)
stopifnot(!anyDuplicated(out[c("block", "characteristic", "column")]))

# ---- complementary suppression (All of Us dissemination policy) ----
# Every participant has one of the six ancestry labels and the column Ns are exact in the text, so a
# "<20" ancestry cell could be recovered by subtraction. For each cohort with a masked ancestry cell,
# show as lower bounds ("> x"): the masked row's other cell, and the European cell in both columns.
# Each bound sits >= 20 below the true value (rounded down to 100), so no masked cell is recoverable.
num <- function(v) as.numeric(gsub("[^0-9]", "", sub("\\(.*$", "", v)))  # count before any "(pct)"
lower_bound <- function(v) { n <- num(v); paste0(">", format(floor((n - 20) / 100) * 100, big.mark = ",", trim = TRUE)) }
anc <- out$block == "Genetic ancestry, n"
for (pre in c("Genotyped", "EHR-linked")) {
  cols <- paste(pre, c("carriers", "non-carriers"))
  masked <- unique(out$characteristic[anc & out$column %in% cols & trimws(out$value) == "<20"])
  if (!length(masked)) next
  hit <- anc & out$column %in% cols & (out$characteristic %in% masked | out$characteristic == "European") &
    trimws(out$value) != "<20"
  # Genotyped totals are not stated exactly in the text (0.89%) while the per-ancestry carrier counts
  # are, so the genotyped N row is the cell bounded there; EHR-linked Ns (2,502) are exact in the text.
  if (pre == "Genotyped") hit <- hit | (out$block == "N" & out$column %in% cols)
  out$value[hit] <- lower_bound(out$value[hit])
  # A count with its percentage would recover the column N, so in the bounded genotyped columns the
  # sex rows show an integer percentage only.
  if (pre == "Genotyped") {
    sx <- out$column %in% cols & str_detect(out$characteristic, "^Sex")
    out$value[sx] <- as.character(round(as.numeric(str_match(out$value[sx], "\\(([0-9.]+)\\)")[, 2])))
  }
  report(pre, ": masked", paste(masked, collapse = ", "), "-> lower bounds on", sum(hit), "cells")
}
# ---- differencing check across tables ----
# Any-carrier HF and NIHF case counts lie within 20 of the incident carrier-event counts (S5b, S10b), and
# any-carrier HCM and DCM case counts lie within 20 of the gene-matched counts (S4a, text) and of the
# carrier event counts in other tables, so the EHR-linked carrier AND non-carrier cells of those two rows
# are shown as lower bounds with the percentage masked (the column totals 1,262 / 2,361 would otherwise
# undo a carrier-only bound). Bounds sit >= 20 below the true value (rounded down to 10, or 100 if >= 1,000).
lb_diff <- function(v) { n <- num(v); st <- ifelse(n >= 1000, 100, 10); paste0(">", format(floor((n - 20) / st) * st, big.mark = ",", trim = TRUE), " (*)") }
hd <- out$block == "Outcomes, total (%)" & out$characteristic %in% c("Heart failure", "Non-ischemic heart failure", "Hypertrophic cardiomyopathy", "Dilated cardiomyopathy") &
  str_detect(out$column, "^EHR-linked") & trimws(out$value) != "<20"
out$value[hd] <- lb_diff(out$value[hd])
report("HCM/DCM outcome cells bounded:", sum(hd))
utils::write.csv(out, "outputs/70_table1_by_carrier.csv", row.names = FALSE)
report("wrote outputs/70_table1_by_carrier.csv:", nrow(out), "cells;",
       sum(out$value == "<20"), "masked")
