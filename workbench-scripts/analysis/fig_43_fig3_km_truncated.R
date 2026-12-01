# fig_43_fig3_km_truncated.R
# Purpose: Draws Fig. 3 (Kaplan-Meier cumulative probability by age for carriers and non-carriers,
#          pooled and by genetic ancestry) and exports the plotted values.
# Reported in: Fig. 3; Source Data, Fig. 3
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/fig_43_fig3_km_truncated.R
#
# Risk set: Scheme B (entry at first coded record), estimator not truncated,
# follow-up capped at age 90. Every curve (carrier and non-carrier, pooled and by
# ancestry, each outcome) is DRAWN only over the window where >= 20 participants
# are at risk at both ends (and >= 20 cumulative events at the lower end, the
# Source Data gate) - see fig_42_km_gate_helpers.R. Panel letters a-f. The plotted
# series is exported with the number at risk as a lower bound rounded down to the
# nearest 10.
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
cohort <- readRDS("cache/cohort.rds")
qc_flagged <- fread(file.path(AUX, "qc/flagged_samples.tsv"), select = "s")$s
cohort <- cohort |> filter(!person_id %in% qc_flagged)
report("cohort loaded:", ncol(cohort), "columns")

START_AGE  <- -Inf   # estimator NOT truncated
PLOT_ROUND <- 0.5
quantise <- function(x) round(x / PLOT_ROUND) * PLOT_ROUND

# --- risk set (Scheme B) and KM curve ------------------------------------------
build_scheme_b <- function(df, outcome, age_col, anchor = START_AGE,
                           carrier_val = 1) {
  df |>
    filter(carrier == carrier_val) |>
    mutate(event     = as.integer(.data[[outcome]]),
           event_age = .data[[age_col]]) |>
    mutate(entry = pmax(first_ehr_age, anchor),
           stop  = coalesce(event_age, FU_age)) |>
    filter(stop > entry) |>
    mutate(event = if_else(stop > 90, 0L, coalesce(event, 0L)),
           stop  = pmin(stop, 90)) |>
    filter(!is.na(entry), !is.na(stop), stop > entry)
}
SPECS <- tribble(
  ~outcome,             ~age_col,   ~label,
  "has_hf",             "age_hf",   "ACHF",
  "has_nonischemic_hf", "age_hf",   "NIHF",
  "has_cmp",            "age_cmp",  "NICM")
ANC <- c("eur", "afr", "amr")
curve_of <- function(d) {
  fit <- survfit(Surv(entry, stop, event) ~ 1, data = d)
  origin <- min(d$entry, na.rm = TRUE)
  bind_rows(tibble(age = origin, cum_inc = 0, ci_lo = 0, ci_hi = 0),
            tibble(age = fit$time, cum_inc = 100 * (1 - fit$surv),
                   ci_lo = 100 * (1 - fit$upper), ci_hi = 100 * (1 - fit$lower)))
}
# Self-check: overall ACHF carriers at 50 must match the released Source Data
# "Fig 3" coordinate (entry_at_first_ehr, overall, age 50 = 27.02%).
d0 <- build_scheme_b(cohort, "has_hf", "age_hf")
s0 <- summary(survfit(Surv(entry, stop, event) ~ 1, data = d0), times = 50, extend = TRUE)
chk <- round(100 * (1 - s0$surv), 2)
report("SELF-CHECK overall ACHF carriers @50 = 27.02 (Source Data Fig 3):", if (abs(chk - 27.02) < 0.006) "PASS" else "FAIL")
stopifnot(abs(chk - 27.02) < 0.006)

# --- gated curves --------------------------------------------------------------
windows <- list(); pts <- list()
for (i in seq_len(nrow(SPECS))) for (cv in c(1, 0)) {
  d_all <- build_scheme_b(cohort, SPECS$outcome[i], SPECS$age_col[i], carrier_val = cv)
  for (st in c("overall", ANC)) {
    d <- if (st == "overall") d_all else d_all |> filter(genetic_ancestry == st)
    w <- gate_window(d)
    cs <- if (cv == 1) "Carrier" else "Non-carrier"
    windows[[length(windows) + 1]] <- tibble(outcome = SPECS$label[i], carrier_status = cs,
                                             stratum = st, age_from = w[1], age_to = w[2])
    if (anyNA(w)) next
    g <- grid_eval_window(curve_of(d), w[1], w[2])
    g$n_risk <- risk_counts(d, g$age)$n_risk
    stopifnot(all(g$n_risk >= MIN_CELL))
    pts[[length(pts) + 1]] <- g |> mutate(outcome = SPECS$label[i], carrier_status = cs, stratum = st)
  }
}
windows <- bind_rows(windows); pts <- bind_rows(pts)
for (k in seq_len(nrow(windows)))
  report("  window", windows$outcome[k], windows$carrier_status[k], windows$stratum[k], ":",
         if (is.na(windows$age_from[k])) "NOT DRAWN" else paste0(windows$age_from[k], "-", windows$age_to[k]))
write_csv(windows, file.path(OUTDIR, "fig3_plotted_age_windows.csv"))

binned <- pts |>
  mutate(series = if_else(stratum == "overall", "Overall", unname(LAB_ANCESTRY[stratum])),
         series = factor(series, levels = ANCESTRY_LEVELS),
         outcome = factor(outcome, levels = SPECS$label,
                          labels = unname(LAB_OUTCOME_LONG[SPECS$label])),
         across(c(cum_inc, ci_lo, ci_hi), quantise)) |>
  mutate(series = droplevels(series))
assert_mapped(binned$series, "Fig 3 series colour")

ROW_POOLED <- "Pooled (95% CI)"; ROW_ANC <- "By genetic ancestry"
plot_2row <- bind_rows(
  binned |> filter(series == "Overall") |> mutate(row_panel = ROW_POOLED),
  binned |> filter(series != "Overall") |> mutate(row_panel = ROW_ANC)) |>
  mutate(row_panel = factor(row_panel, levels = c(ROW_POOLED, ROW_ANC)))
overall_df <- binned |> filter(series == "Overall", carrier_status == "Carrier") |>
  mutate(row_panel = factor(ROW_POOLED, levels = c(ROW_POOLED, ROW_ANC)))

x_lo <- floor(min(plot_2row$age) / 5) * 5; x_hi <- 90
tags <- expand_grid(row_panel = factor(c(ROW_POOLED, ROW_ANC), levels = c(ROW_POOLED, ROW_ANC)),
                    outcome = factor(levels(plot_2row$outcome), levels = levels(plot_2row$outcome))) |>
  arrange(row_panel, outcome) |> mutate(lab = paste0(letters[seq_len(n())], "."))

p <- ggplot(plot_2row, aes(x = age, y = cum_inc, colour = series, linetype = carrier_status)) +
  geom_ribbon(data = overall_df, aes(ymin = ci_lo, ymax = ci_hi), fill = COL_OVERALL,
              alpha = 0.15, colour = NA, show.legend = FALSE) +
  geom_step(linewidth = 1.1, na.rm = TRUE) +
  geom_text(data = tags, aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE,
            hjust = -0.3, vjust = 1.3, fontface = "bold", size = 5.6, colour = "black") +
  scale_colour_manual(values = c(PAL_ANCESTRY, "Overall" = COL_OVERALL), drop = TRUE, name = NULL) +
  scale_linetype_manual(values = c("Carrier" = "solid", "Non-carrier" = "22"), name = NULL) +
  guides(colour = guide_legend(order = 1, override.aes = list(linetype = "solid")),
         linetype = guide_legend(order = 2, override.aes = list(colour = COL_OVERALL))) +
  scale_x_continuous(breaks = seq(0, x_hi, by = 20)) +
  scale_y_continuous(breaks = seq(0, 90, by = 10), expand = expansion(mult = c(0, 0.02))) +
  coord_cartesian(xlim = c(x_lo, x_hi), ylim = c(0, 92)) +
  facet_grid(row_panel ~ outcome) +
  labs(x = "Age (years)", y = "Cumulative probability of diagnosis (%)") +
  theme_fig(base_size = 14) +
  theme(legend.position = "inside",
        legend.position.inside = c(0.04, 0.985),
        legend.justification.inside = c(0, 1),
        legend.background = element_rect(fill = alpha("white", 0.72), colour = "grey80", linewidth = 0.3),
        legend.key = element_blank(),
        legend.key.size = unit(0.9, "lines"),
        legend.text = element_text(size = rel(0.72)),
        legend.spacing.y = unit(0.05, "lines"))

ggsave(file.path(OUTDIR, "Fig3_penetrance_km_ancestry.png"), p, width = 15, height = 10, units = "in", dpi = 300, bg = "white")
ggsave(file.path(OUTDIR, "Fig3_penetrance_km_ancestry.pdf"), p, width = 15, height = 10, units = "in", device = cairo_pdf, bg = "white")
report("wrote Fig3 png/pdf; x axis from", x_lo)

# --- Source Data series: exactly the plotted vertices -------------------------
sd <- pts |>
  transmute(outcome, carrier_status,
            stratum = unname(LAB_ANCESTRY[stratum]),
            age,
            cum_inc_pct = quantise(cum_inc), ci_lo_pct = quantise(ci_lo), ci_hi_pct = quantise(ci_hi),
            ci_drawn = carrier_status == "Carrier" & stratum == "Overall",
            n_risk) |>
  arrange(outcome, carrier_status, stratum, age)
stopifnot(all(sd$n_risk >= MIN_CELL))
sd <- sd |> mutate(at_risk_lower_bound = at_risk_bound(n_risk)) |> select(-n_risk)
stopifnot(!any(grepl("^n_|count", names(sd))))
write_csv(sd, file.path(OUTDIR, "SourceData_Fig3_plotted_curves.csv"))
report("SourceData Fig3:", nrow(sd), "rows x", ncol(sd), "cols; all at-risk >= 20: PASS")
report("done")
