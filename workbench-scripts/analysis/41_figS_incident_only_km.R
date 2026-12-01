# 41_figS_incident_only_km.R
# Purpose: Incident-only cumulative probability compared with the primary specification.
# Reported in: Source Data, Supplementary Fig. S6
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/41_figS_incident_only_km.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({
  library(tidyverse); library(data.table); library(survival)
})
source("tools/aou_report.R")
source("tools/fig_style.R")

AUX <- Sys.getenv("AOU_AUX_DIR", unset = "aou_aux")
qc <- fread(file.path(AUX, "qc/flagged_samples.tsv"), select = "s")$s
cohort <- readRDS("cache/cohort.rds") |> filter(!person_id %in% qc)
report("primary (QC-applied) cohort:", nrow(cohort), "| carriers:", sum(cohort$carrier))

PLOT_BIN <- 1
PLOT_ROUND <- 0.5

SPECS <- tribble(
  ~outcome,             ~age_col,   ~label,
  "has_hf",             "age_hf",   "ACHF",
  "has_nonischemic_hf", "age_hf",   "NIHF",
  "has_cmp",            "age_cmp",  "NICM")
ANC <- c("eur", "afr", "amr")

build_incident <- function(df, outcome, age_col, carrier_val = 1) {
  df |>
    filter(carrier == carrier_val) |>
    mutate(event = as.integer(.data[[outcome]]), event_age = .data[[age_col]],
           entry = enroll_age,
           stop  = coalesce(event_age, FU_age)) |>
    filter(stop > entry) |>
    mutate(event = if_else(stop > 90, 0L, coalesce(event, 0L)),
           stop  = pmin(stop, 90)) |>
    filter(!is.na(entry), !is.na(stop), stop > entry)
}

curve_of <- function(d, outcome_label, stratum) {
  if (nrow(d) == 0 || sum(d$event) == 0) return(tibble())
  fit <- survfit(Surv(entry, stop, event) ~ 1, data = d)
  origin <- min(d$entry, na.rm = TRUE)
  bind_rows(
    tibble(outcome = outcome_label, stratum = stratum, age = origin,
           n_risk = sum(d$entry <= origin & d$stop > origin),
           cum_inc = 0, ci_lo = 0, ci_hi = 0),
    tibble(outcome = outcome_label, stratum = stratum,
           age = fit$time, n_risk = fit$n.risk,
           cum_inc = 100 * (1 - fit$surv),
           ci_lo   = 100 * (1 - fit$upper),
           ci_hi   = 100 * (1 - fit$lower)))
}

curves <- pmap_dfr(SPECS, function(outcome, age_col, label) {
  map_dfr(c(1, 0), function(cv) {
    d <- build_incident(cohort, outcome, age_col, carrier_val = cv)
    bind_rows(curve_of(d, label, "overall"),
              map_dfr(ANC, function(a)
                curve_of(d |> filter(genetic_ancestry == a), label, a))) |>
      mutate(carrier_status = if_else(cv == 1, "Carrier", "Non-carrier"))
  })
})

A <- "outputs/07_penetrance_sensitivity__penetrance_at_age_50_by_scheme.csv"
if (file.exists(A)) {
  anchor <- read_csv(A, skip = 4, show_col_types = FALSE) |>
    filter(scheme == "as_published", age == 50) |>
    transmute(outcome, expected = as.numeric(cum_inc_pct))
  got <- pmap_dfr(SPECS, function(outcome, age_col, label) {
    d <- build_incident(cohort, outcome, age_col)
    s <- summary(survfit(Surv(entry, stop, event) ~ 1, data = d), times = 50,
                 extend = TRUE)
    tibble(outcome = label, got = round(100 * (1 - s$surv), 1))
  })
  chk <- anchor |> left_join(got, by = "outcome") |>
    mutate(agrees = !is.na(got) & abs(got - expected) < 0.15)
  for (i in seq_len(nrow(chk)))
    report("  ANCHOR incident-only @50", chk$outcome[i], ": got", chk$got[i],
           "| 07 says", chk$expected[i], "|",
           if (isTRUE(chk$agrees[i])) "MATCH" else "MISMATCH")
  if (!all(chk$agrees, na.rm = TRUE))
    stop("this is not 07's as_published scheme - do not use")
  report("ANCHOR: reproduces the incident-only (as_published) scheme of 07_penetrance_sensitivity.R: PASS")
} else {
  report("ANCHOR SKIPPED - no", A)
}

quantise <- function(x) round(x / PLOT_ROUND) * PLOT_ROUND
grid_eval <- function(df, grid) {
  cn <- function(col, yl) approx(df$age, col, xout = grid, method = "constant",
                                 yleft = yl, rule = 2)$y
  tibble(age = grid, cum_inc = cn(df$cum_inc, 0), ci_lo = cn(df$ci_lo, 0),
         ci_hi = cn(df$ci_hi, 0), n_risk = cn(df$n_risk, NA_real_))
}

age_lo <- floor(min(curves$age) / PLOT_BIN) * PLOT_BIN
age_hi <- ceiling(max(curves$age) / PLOT_BIN) * PLOT_BIN
GRID   <- seq(age_lo, age_hi, by = PLOT_BIN)

binned <- curves |>
  group_by(outcome, stratum, carrier_status) |>
  group_modify(~ grid_eval(.x |> arrange(age), GRID)) |>
  ungroup() |>
  mutate(series = if_else(stratum == "overall", "Overall",
                          unname(LAB_ANCESTRY[stratum])),
         series = factor(series, levels = ANCESTRY_LEVELS),
         outcome = factor(outcome, levels = SPECS$label,
                          labels = unname(LAB_OUTCOME_LONG[SPECS$label])),
         across(c(cum_inc, ci_lo, ci_hi), quantise)) |>
  mutate(series = droplevels(series))
assert_mapped(binned$series, "FigS incident-only series colour")

d_any <- build_incident(cohort, "has_hf", "age_hf")
GG <- seq(age_lo, age_hi, by = 0.5)

support <- function(d) {
  n  <- vapply(GG, function(x) sum(d$entry <= x & d$stop > x), integer(1))
  ok <- n >= MIN_CELL
  if (!any(ok)) return(c(NA_real_, NA_real_))
  r <- rle(ok); idx <- cumsum(c(0, r$lengths))
  lens <- r$lengths; lens[!r$values] <- -1L
  k <- which.max(lens)
  c(GG[idx[k] + 1], GG[idx[k + 1]])
}

sup <- map_dfr(c("overall", ANC), function(a) {
  d <- if (a == "overall") d_any else d_any |> filter(genetic_ancestry == a)
  s <- support(d)
  tibble(stratum = a, supported_from = s[1], supported_to = s[2])
})
report_table(sup, "Incident-only: age interval over which each stratum clears the floor")

drop_strata <- sup |> filter(is.na(supported_from)) |> pull(stratum)
if (length(drop_strata))
  report("DROPPED from the incident-only figure (never clears", MIN_CELL,
         "under observation at any age):", paste(drop_strata, collapse = " "),
         "- this is a known limitation of the incident-only design")

RELIABLE_FROM <- 20

report("POOLED ONLY: ancestry strata are not estimable under the incident-only",
       "design (see the support table above) and are omitted; the legend states",
       "this. Scheme B remains the only design whose ancestry strata are drawable.")

binned <- binned |> filter(stratum == "overall") |> mutate(series = droplevels(series))

overall_df <- binned |> filter(carrier_status == "Carrier")

p <- ggplot(binned, aes(x = age, y = cum_inc, colour = series,
                        linetype = carrier_status)) +
  geom_ribbon(data = overall_df, aes(ymin = ci_lo, ymax = ci_hi),
              fill = COL_OVERALL, alpha = 0.15, colour = NA, show.legend = FALSE) +
  geom_step(linewidth = 1.1, na.rm = TRUE) +
  scale_colour_manual(values = c(PAL_ANCESTRY, "Overall" = COL_OVERALL), drop = TRUE) +
  scale_linetype_manual(values = c("Carrier" = "solid", "Non-carrier" = "22"), name = NULL) +
  guides(colour = "none",
         linetype = guide_legend(override.aes = list(colour = COL_OVERALL))) +
  scale_x_continuous(breaks = seq(0, age_hi, by = 20)) +
  scale_y_continuous(breaks = seq(0, 90, by = 10),
                     expand = expansion(mult = c(0, 0.02))) +
  coord_cartesian(xlim = c(age_lo, age_hi), ylim = c(0, 92)) +
  facet_wrap(~ outcome, nrow = 1) +
  labs(x = "Age (years)", y = "Cumulative probability of diagnosis (%)") +
  theme_fig(base_size = 14) +
  theme(legend.position = "inside",
        legend.position.inside = c(0.015, 0.985),
        legend.justification.inside = c(0, 1),
        legend.background = element_rect(fill = alpha("white", 0.72), colour = "grey80", linewidth = 0.3),
        legend.key = element_blank(),
        legend.key.size = unit(0.85, "lines"),
        legend.text = element_text(size = rel(0.78)))

paths <- save_fig(p, "FigS_incident_only_km", width = 15, height = 6)
report("wrote", paste(paths, collapse = " "))

cmp <- pmap_dfr(SPECS, function(outcome, age_col, label) {
  inc <- build_incident(cohort, outcome, age_col)
  b   <- cohort |> filter(carrier == 1) |>
    mutate(event = as.integer(.data[[outcome]]), event_age = .data[[age_col]],
           entry = first_ehr_age, stop = coalesce(event_age, FU_age)) |>
    filter(stop > entry) |>
    mutate(event = if_else(stop > 90, 0L, coalesce(event, 0L)),
           stop = pmin(stop, 90)) |>
    filter(!is.na(entry), !is.na(stop), stop > entry)
  at <- function(d, t) {
    s <- summary(survfit(Surv(entry, stop, event) ~ 1, data = d), times = t,
                 extend = TRUE)
    round(100 * (1 - s$surv), 1)
  }
  nc <- build_incident(cohort, outcome, age_col, carrier_val = 0)
  tibble(outcome = label,
         incident_only_50 = at(inc, 50), scheme_b_50 = at(b, 50),
         incident_only_70 = at(inc, 70), scheme_b_70 = at(b, 70),
         noncarrier_incident_only_50 = at(nc, 50),
         noncarrier_incident_only_70 = at(nc, 70),
         n_events_incident_only = sum(inc$event), n_events_scheme_b = sum(b$event),
         n_events_noncarrier_incident_only = sum(nc$event))
}) |>
  mutate(difference_at_50 = scheme_b_50 - incident_only_50,
         difference_at_70 = scheme_b_70 - incident_only_70)

report_table(cmp, "FigS incident-only vs Scheme B penetrance and event counts")
write_gated_csv(cmp, "outputs/41_figS_incident_only__vs_scheme_b_comparison.csv")
report("done")
