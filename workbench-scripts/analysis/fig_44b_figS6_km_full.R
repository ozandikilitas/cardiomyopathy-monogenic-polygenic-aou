# fig_44b_figS6_km_full.R
# Purpose: Supplementary Fig. S6 curves over the full age range (companion to fig_44); exports the plotted values.
# Reported in: Supplementary Fig. S6; Source Data, Fig. S6
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/fig_44b_figS6_km_full.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({
  library(tidyverse); library(data.table); library(survival)
})
source("tools/aou_report.R")
source("tools/fig_style.R")
source("analysis/fig_42_km_gate_helpers.R")

OUTDIR <- "outputs/figures"
dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)

AUX <- Sys.getenv("AOU_AUX_DIR", unset = "aou_aux")
qc <- fread(file.path(AUX, "qc/flagged_samples.tsv"), select = "s")$s
cohort <- readRDS("cache/cohort.rds") |> filter(!person_id %in% qc)
report("cohort loaded:", ncol(cohort), "columns")

PLOT_ROUND <- 0.5
quantise <- function(x) round(x / PLOT_ROUND) * PLOT_ROUND

SPECS <- tribble(
  ~outcome,             ~age_col,   ~label,
  "has_hf",             "age_hf",   "ACHF",
  "has_nonischemic_hf", "age_hf",   "NIHF",
  "has_cmp",            "age_cmp",  "NICM")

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
curve_of <- function(d) {
  fit <- survfit(Surv(entry, stop, event) ~ 1, data = d)
  bind_rows(tibble(age = min(d$entry), cum_inc = 0, ci_lo = 0, ci_hi = 0),
            tibble(age = fit$time, cum_inc = 100 * (1 - fit$surv),
                   ci_lo = 100 * (1 - fit$upper), ci_hi = 100 * (1 - fit$lower)))
}

A <- "outputs/07_penetrance_sensitivity__penetrance_at_age_50_by_scheme.csv"
anchor <- read_csv(A, skip = 4, show_col_types = FALSE) |>
  filter(scheme == "as_published", age == 50) |>
  transmute(outcome, expected = as.numeric(cum_inc_pct))
got <- pmap_dfr(SPECS, function(outcome, age_col, label) {
  d <- build_incident(cohort, outcome, age_col)
  s <- summary(survfit(Surv(entry, stop, event) ~ 1, data = d), times = 50, extend = TRUE)
  tibble(outcome = label, got = round(100 * (1 - s$surv), 1))
})
ok <- anchor |> left_join(got, by = "outcome") |> mutate(a = abs(got - expected) < 0.15)
report("ANCHOR vs 07 as_published @50:", if (all(ok$a)) "PASS" else "FAIL")
stopifnot(all(ok$a))

full_window <- function(d) {
  if (nrow(d) == 0) return(c(NA_real_, NA_real_))
  c(floor(min(d$entry)), min(90, floor(max(d$stop))))
}
pts <- list()
for (i in seq_len(nrow(SPECS))) for (cv in c(1, 0)) {
  d <- build_incident(cohort, SPECS$outcome[i], SPECS$age_col[i], carrier_val = cv)
  w <- full_window(d)
  if (anyNA(w) || w[2] < w[1]) next
  cs <- if (cv == 1) "Carrier" else "Non-carrier"
  g <- grid_eval_window(curve_of(d), w[1], w[2])
  pts[[length(pts) + 1]] <- g |> mutate(outcome = SPECS$label[i], carrier_status = cs)
}
pts <- bind_rows(pts)

binned <- pts |>
  mutate(series = factor("Overall", levels = "Overall"),
         outcome = factor(outcome, levels = SPECS$label,
                          labels = unname(LAB_OUTCOME_LONG[SPECS$label])),
         across(c(cum_inc, ci_lo, ci_hi), quantise))
overall_df <- binned |> filter(carrier_status == "Carrier")
x_lo <- floor(min(binned$age) / 10) * 10; x_hi <- 90
tags <- tibble(outcome = factor(levels(binned$outcome), levels = levels(binned$outcome)),
               lab = paste0(letters[1:3], "."))

p <- ggplot(binned, aes(x = age, y = cum_inc, colour = series, linetype = carrier_status)) +
  geom_ribbon(data = overall_df, aes(ymin = ci_lo, ymax = ci_hi),
              fill = COL_OVERALL, alpha = 0.15, colour = NA, show.legend = FALSE) +
  geom_step(linewidth = 1.1, na.rm = TRUE) +
  geom_text(data = tags, aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE,
            hjust = -0.3, vjust = 1.3, fontface = "bold", size = 5.6, colour = "black") +
  scale_colour_manual(values = c("Overall" = COL_OVERALL)) +
  scale_linetype_manual(values = c("Carrier" = "solid", "Non-carrier" = "22"), name = NULL) +
  guides(colour = "none", linetype = guide_legend(override.aes = list(colour = COL_OVERALL))) +
  scale_x_continuous(breaks = seq(0, x_hi, by = 20)) +
  scale_y_continuous(breaks = seq(0, 100, by = 20), expand = expansion(mult = c(0, 0.02))) +
  coord_cartesian(xlim = c(x_lo, x_hi), ylim = c(0, 100)) +
  facet_wrap(~ outcome, nrow = 1) +
  labs(x = "Age (years)", y = "Cumulative probability of diagnosis (%)") +
  theme_fig(base_size = 14) +
  theme(legend.position = "inside",
        legend.position.inside = c(0.04, 0.985),
        legend.justification.inside = c(0, 1),
        legend.background = element_rect(fill = alpha("white", 0.72), colour = "grey80", linewidth = 0.3),
        legend.key = element_blank(),
        legend.key.size = unit(0.85, "lines"),
        legend.text = element_text(size = rel(0.78)))

n_curves <- nrow(distinct(pts, outcome, carrier_status))
report("SELF-CHECK any plotted estimate or CI bound > 100:",
       any(c(binned$cum_inc, binned$ci_lo, binned$ci_hi) > 100, na.rm = TRUE))
report("SELF-CHECK any curve drawn beyond age 90:", any(binned$age > 90, na.rm = TRUE))
report("SELF-CHECK curves built:", n_curves)

ggsave(file.path(OUTDIR, "FigS6_incident_only_km_full.png"), p, width = 15, height = 6, units = "in", dpi = 300, bg = "white")
ggsave(file.path(OUTDIR, "FigS6_incident_only_km_full.pdf"), p, width = 15, height = 6, units = "in", device = cairo_pdf, bg = "white")
report("wrote FigS6 full png/pdf")

sd <- pts |>
  transmute(outcome, carrier_status, stratum = "Overall", age,
            cum_inc_pct = quantise(cum_inc), ci_lo_pct = quantise(ci_lo), ci_hi_pct = quantise(ci_hi)) |>
  arrange(outcome, carrier_status, age)
stopifnot(!any(grepl("risk|event|count|^n_", names(sd), ignore.case = TRUE)))
write_csv(sd, file.path(OUTDIR, "SourceData_FigS6_full_curves.csv"))
report("SourceData FigS6 full:", nrow(sd), "rows x", ncol(sd), "cols:", paste(names(sd), collapse = ","))

report("done")
