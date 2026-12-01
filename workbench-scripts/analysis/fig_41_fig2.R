# fig_41_fig2.R
# Purpose: Draws Fig. 2: per outcome (ACHF, NIHF, NICM), a table of cumulative probability by ages 50
#          and 70 and carrier hazard ratios beside a forest plot, with a non-carrier reference row;
#          exports the non-carrier reference rows as printed.
# Reported in: Fig. 2; Source Data, Fig. 2
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/fig_41_fig2.R
#
# Hazard ratios: cause-specific Cox models, age time scale, delayed entry, adjusted
# for sex; cumulative probabilities: Kaplan-Meier (script 38). "—" in a table cell =
# suppressed or not estimated (cell < 20). Reads outputs/*.csv only.
.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({ library(tidyverse); library(patchwork) })
source("tools/fig_style_local.R")   # PAL_OUTCOME (Kandinsky, source of truth) — do not hardcode outcome colours

OUT <- "outputs"; FIG <- "outputs/figures"; dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
rd <- function(f) {
  p <- file.path(OUT, f)
  skip <- if (startsWith(readLines(p, n = 1, warn = FALSE), "# table:")) 4L else 0L
  read_csv(p, skip = skip, show_col_types = FALSE, na = character())
}

# Carrier HR + penetrance@50/70 by class; and the by-age table for the NON-carrier
# reference penetrance (only place it lives).
hr  <- rd("38_fig2_timetoevent__carrier_hr_and_penetrance_by_class.csv") |>
  mutate(across(c(HR, lo, hi, pen50_penetrance_pct, pen50_lo, pen50_hi,
                  pen70_penetrance_pct, pen70_lo, pen70_hi), as.numeric))
pen <- rd("38_fig2_fig4_timetoevent_unified__fig2_penetrance_by_age_30_50_70_by_variant_class_delayed_ent.csv") |>
  mutate(across(c(age, penetrance_pct, lo, hi), as.numeric))

CLASSES <- c("Any CM", "DCM", "HCM", "ACM")
YMAP <- c("Non-Carriers of CM variants" = 6, "Any CM" = 4, "DCM" = 3, "HCM" = 2, "ACM" = 1)
fmt_pen <- function(p, lo, hi) ifelse(is.na(p), "—", sprintf("%.1f (%.1f–%.1f)", p, lo, hi))

panel_data <- function(oc) {
  h <- hr |> filter(outcome == oc) |>
    mutate(variant_class = factor(variant_class, CLASSES)) |> arrange(variant_class)
  ncp <- pen |> filter(outcome == oc, group == "non-carrier", variant_class == "Any CM")
  n50 <- ncp |> filter(age == 50); n70 <- ncp |> filter(age == 70)
  nc <- tibble(y = 6, group = "Non-carriers",
               pen50 = fmt_pen(n50$penetrance_pct, n50$lo, n50$hi),
               pen70 = fmt_pen(n70$penetrance_pct, n70$lo, n70$hi),
               hr_text = "1.00 (Reference)", HR = 1, lo = NA_real_, hi = NA_real_)
  cls <- h |> transmute(
    y = unname(YMAP[as.character(variant_class)]),
    group = paste0(variant_class, " variants"),
    pen50 = fmt_pen(pen50_penetrance_pct, pen50_lo, pen50_hi),
    pen70 = fmt_pen(pen70_penetrance_pct, pen70_lo, pen70_hi),
    hr_text = sprintf("%.2f (%.2f–%.2f)", HR, lo, hi), HR, lo, hi)
  bind_rows(nc, cls)
}

# Table-column x anchors (right-aligned numeric columns). Three data columns
# (pen50, pen70, HR), spread to clear the group labels.
X_G <- 0; X_P50 <- 3.5; X_P70 <- 5.9; X_HR <- 8.0; X_MAX <- 8.1

build_panel <- function(oc, title, xmax, brks, col, show_legend = FALSE) {
  d <- panel_data(oc); yl <- c(0.4, 7.35)
  tab <- ggplot(d) +
    annotate("text", x = X_G,   y = 7.15, label = "Group", hjust = 0, fontface = "bold", size = 3.2) +
    annotate("text", x = X_P50, y = 7.15, label = "Cumulative probability, 50 y", hjust = 1, fontface = "bold", size = 2.5) +
    annotate("text", x = X_P50, y = 6.72, label = "(%, 95% CI)", hjust = 1, fontface = "bold", size = 2.7) +
    annotate("text", x = X_P70, y = 7.15, label = "Cumulative probability, 70 y", hjust = 1, fontface = "bold", size = 2.5) +
    annotate("text", x = X_P70, y = 6.72, label = "(%, 95% CI)", hjust = 1, fontface = "bold", size = 2.7) +
    annotate("text", x = X_HR,  y = 7.15, label = "Hazard Ratio", hjust = 1, fontface = "bold", size = 2.85) +
    annotate("text", x = X_HR,  y = 6.72, label = "(95% CI)", hjust = 1, fontface = "bold", size = 2.7) +
    annotate("text", x = X_G,   y = 5, label = "Carriers of CM variants", hjust = 0, fontface = "bold", size = 3.1) +
    geom_text(aes(x = X_G,   y = y, label = group), hjust = 0, size = 3.0) +
    geom_text(aes(x = X_P50, y = y, label = pen50), hjust = 1, size = 2.85) +
    geom_text(aes(x = X_P70, y = y, label = pen70), hjust = 1, size = 2.85) +
    geom_text(aes(x = X_HR,  y = y, label = hr_text), hjust = 1, size = 2.85) +
    scale_x_continuous(limits = c(0, X_MAX)) + scale_y_continuous(limits = yl) +
    theme_void() + theme(plot.margin = margin(4, 2, 4, 6))
  forest <- ggplot(d) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55", linewidth = 0.4) +
    geom_segment(aes(x = lo, xend = hi, y = y, yend = y), colour = col, linewidth = 0.8, na.rm = TRUE) +
    geom_point(aes(y = y, x = HR), shape = 16, size = 2.9, colour = col, na.rm = TRUE) +
    scale_y_continuous(limits = yl) +
    scale_x_log10("Hazard ratio (95% CI)", limits = c(0.9, xmax), breaks = brks) +
    theme_bw(base_size = 12) +
    theme(panel.grid.minor = element_blank(),
          axis.text.y = element_blank(), axis.title.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.x = element_text(colour = "black"), axis.title.x = element_text(size = rel(0.9)),
          plot.margin = margin(4, 8, 4, 0))
  if (show_legend) {
    # Outcome colour key as a NATIVE ggplot legend styled like Fig 4:
    # translucent white box with a grey80 hairline, placed inside the panel's clear
    # upper-right. Each panel is single-coloured (fixed `col`), so there is no natural legend; a
    # zero-alpha dummy layer maps the three outcome labels to PAL_OUTCOME only to generate the guide,
    # and override.aes makes the legend KEYS opaque while the plotted points stay invisible.
    keydf <- tibble(x = 2.62, y = 6.6,
                    lab = factor(c("All-cause heart failure", "Non-ischemic heart failure", "Non-ischemic cardiomyopathy"),
                                 levels = c("All-cause heart failure", "Non-ischemic heart failure", "Non-ischemic cardiomyopathy")))
    # Dummy CI bar + point, both colour-mapped and invisible (alpha 0), so the legend KEY composites a
    # line-through-dot exactly like Fig 4 (which colour-maps its geom_errorbar + geom_point). override.aes
    # makes only the key glyph opaque.
    forest <- forest +
      geom_errorbar(data = keydf, aes(x = x, ymin = y, ymax = y, colour = lab), width = 0, alpha = 0, inherit.aes = FALSE) +
      geom_point(data = keydf, aes(x = x, y = y, colour = lab), alpha = 0, inherit.aes = FALSE) +
      scale_colour_manual(values = setNames(unname(PAL_OUTCOME[c("ACHF", "NIHF", "NICM")]), levels(keydf$lab)), name = NULL) +
      guides(colour = guide_legend(override.aes = list(alpha = 1, size = 2.6, linewidth = 0.9))) +
      theme(legend.position = "inside",
            legend.position.inside = c(0.985, 0.985),
            legend.justification.inside = c(1, 1),
            legend.direction = "vertical",
            legend.background = element_rect(fill = alpha("white", 0.72), colour = "grey80", linewidth = 0.3),
            legend.key = element_blank(),
            legend.key.size = unit(0.85, "lines"),
            legend.text = element_text(size = rel(0.78)),
            legend.margin = margin(2, 4, 2, 4))
  }
  wrap_elements(full = (tab | forest) + plot_layout(widths = c(2.5, 1.35)) +
    plot_annotation(title = title, theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 13))))
}

# Shared x range and breaks across all three panels, so the reader can compare strength of
# association across phenotypes by eye rather than by reading axis numbers.
X_LIM <- 6.6; X_BRK <- c(1, 2, 3, 4, 5, 6)
pA <- build_panel("ACHF", "All-Cause Heart Failure",              X_LIM, X_BRK, PAL_OUTCOME[["ACHF"]], show_legend = TRUE)
pB <- build_panel("NIHF", "Non-Ischemic Heart Failure",   X_LIM, X_BRK, PAL_OUTCOME[["NIHF"]])
pC <- build_panel("NICM", "Non-Ischemic Cardiomyopathy",  X_LIM, X_BRK, PAL_OUTCOME[["NICM"]])

# Three panels stacked vertically; the outcome colour key is inset in panel a upper-right
# (build_panel show_legend).
fig2 <- pA / pB / pC +
  plot_annotation(tag_levels = list(c("a.", "b.", "c.")),
    theme = theme(plot.tag = element_text(face = "bold", size = 15))) &
  theme(plot.tag = element_text(face = "bold", size = 15))   # bold tags (the annotation theme alone did not apply)

ggsave(file.path(FIG, "Fig2_carrier_hr_forest.png"), fig2, width = 10.5, height = 9.5, dpi = 300, bg = "white")
ggsave(file.path(FIG, "Fig2_carrier_hr_forest.pdf"), fig2, width = 10.5, height = 9.5, device = cairo_pdf, bg = "white")
cat("wrote figures/Fig2_carrier_hr_forest.{png,pdf}\n")

# Source Data: non-carrier reference rows exactly as printed in the panels.
nc_sd <- pen |> filter(group == "non-carrier", variant_class == "Any CM",
                       outcome %in% c("ACHF", "NIHF", "NICM"), age %in% c(50, 70)) |>
  transmute(outcome, group = "Non-carriers (reference)", age,
            cum_prob_pct = round(penetrance_pct, 1), lo_pct = round(lo, 1), hi_pct = round(hi, 1),
            as_printed = fmt_pen(penetrance_pct, lo, hi)) |>
  arrange(match(outcome, c("ACHF", "NIHF", "NICM")), age)
stopifnot(nrow(nc_sd) == 6, !anyNA(nc_sd$cum_prob_pct))
write_csv(nc_sd, file.path(FIG, "SourceData_Fig2_noncarrier_rows.csv"))
cat("SourceData Fig2 non-carrier rows:", nrow(nc_sd), "x", ncol(nc_sd), "\n")
