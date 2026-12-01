# fig_46_figS5.R
# Purpose: Draws Supplementary Fig. S5: arrhythmia subtypes (any, ventricular, supraventricular,
#          conduction disease), each a table of cumulative probability by ages 50 and 70 and carrier
#          hazard ratios beside a forest plot on a shared log10 x-axis (Fig. 2 layout); exports the
#          values as printed.
# Reported in: Supplementary Fig. S5; Source Data, Supplementary Fig. S5
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/fig_46_figS5.R
#
# Hazard ratios on the delayed-entry Cox scale (script 39). Tachyarrhythmia (the
# umbrella over the ventricular/supraventricular split) is not drawn. Panels are
# stacked 4 x 1 at 10.5 in wide so the smallest text is >= 6 pt when the figure is
# reduced to 180 mm (scale 7.09/10.5 = 0.675). "—" in a table cell = suppressed or
# not estimated (cell < 20). Reads outputs/*.csv only.
.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({ library(tidyverse); library(patchwork) })

OUT <- "outputs"; FIG <- "outputs/figures"; dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
rd <- function(f) {
  p <- file.path(OUT, f)
  skip <- if (startsWith(readLines(p, n = 1, warn = FALSE), "# table:")) 4L else 0L
  read_csv(p, skip = skip, show_col_types = FALSE, na = character())
}

hr  <- rd("39_supp_arrhythmia__hr_and_penetrance_by_class_and_subtype.csv") |>
  mutate(across(c(HR, lo, hi, pen50_penetrance_pct, pen50_lo, pen50_hi,
                  pen70_penetrance_pct, pen70_lo, pen70_hi), as.numeric))
pen <- rd("39_supp_arrhythmia__penetrance_by_age_long.csv") |>
  mutate(across(c(age, penetrance_pct, lo, hi), as.numeric))

CLASSES <- c("Any CM", "DCM", "HCM", "ACM")
YMAP <- c("Non-carriers" = 6, "Any CM" = 4, "DCM" = 3, "HCM" = 2, "ACM" = 1)
GREEN <- "#009E73"
fmt_pen <- function(p, lo, hi) ifelse(is.na(p), "—", sprintf("%.1f (%.1f–%.1f)", p, lo, hi))

panel_data <- function(sub) {
  h <- hr |> filter(outcome == sub) |>
    mutate(variant_class = factor(variant_class, CLASSES)) |> arrange(variant_class)
  ncp <- pen |> filter(outcome == sub, group == "non-carrier", variant_class == "Any CM")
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

X_G <- 0; X_P50 <- 3.5; X_P70 <- 5.9; X_HR <- 8.0; X_MAX <- 8.1   # match Fig 2

build_panel <- function(sub, title, xmin, xmax, brks) {
  d <- panel_data(sub); yl <- c(0.4, 7.35)
  tab <- ggplot(d) +
    annotate("text", x = X_G,   y = 7.15, label = "Group", hjust = 0, fontface = "bold", size = 3.5) +
    annotate("text", x = X_P50, y = 7.15, label = "By age 50", hjust = 1, fontface = "bold", size = 3.3) +
    annotate("text", x = X_P50, y = 6.72, label = "(%, 95% CI)", hjust = 1, fontface = "bold", size = 3.2) +
    annotate("text", x = X_P70, y = 7.15, label = "By age 70", hjust = 1, fontface = "bold", size = 3.3) +
    annotate("text", x = X_P70, y = 6.72, label = "(%, 95% CI)", hjust = 1, fontface = "bold", size = 3.2) +
    annotate("text", x = X_HR,  y = 7.15, label = "Hazard Ratio", hjust = 1, fontface = "bold", size = 3.3) +
    annotate("text", x = X_HR,  y = 6.72, label = "(95% CI)", hjust = 1, fontface = "bold", size = 3.2) +
    annotate("text", x = X_G,   y = 5, label = "Carriers of CM variants", hjust = 0, fontface = "bold", size = 3.5) +
    geom_text(aes(x = X_G,   y = y, label = group), hjust = 0, size = 3.4) +
    geom_text(aes(x = X_P50, y = y, label = pen50), hjust = 1, size = 3.2) +
    geom_text(aes(x = X_P70, y = y, label = pen70), hjust = 1, size = 3.2) +
    geom_text(aes(x = X_HR,  y = y, label = hr_text), hjust = 1, size = 3.2) +
    scale_x_continuous(limits = c(0, X_MAX)) + scale_y_continuous(limits = yl) +
    theme_void() + theme(plot.margin = margin(4, 2, 4, 6))
  forest <- ggplot(d) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55", linewidth = 0.4) +
    geom_segment(aes(x = lo, xend = hi, y = y, yend = y), colour = GREEN, linewidth = 0.8, na.rm = TRUE) +
    geom_point(aes(y = y, x = HR), shape = 16, size = 2.9, colour = GREEN, na.rm = TRUE) +
    scale_y_continuous(limits = yl) +
    scale_x_log10("Hazard Ratio (95% CI)", limits = c(xmin, xmax), breaks = brks) +
    theme_bw(base_size = 12) +
    theme(panel.grid.minor = element_blank(),
          axis.text.y = element_blank(), axis.title.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text.x = element_text(colour = "black"), axis.title.x = element_text(size = rel(0.9)),
          plot.margin = margin(4, 8, 4, 0))
  wrap_elements(full = (tab | forest) + plot_layout(widths = c(2.5, 1.35)) +
    plot_annotation(title = title, theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 13))))
}

# Tachyarrhythmia (parent of the ventricular / supraventricular split, redundant with its two
# children) is not drawn; the four remaining subtypes share one x-axis.
X_LO <- 0.8; X_HI <- 6.5; X_BRK <- c(1, 2, 3, 4, 5, 6)
pA <- build_panel("Arrhythmia (any)",                "Arrhythmia (any)",                X_LO, X_HI, X_BRK)
pC <- build_panel("Ventricular tachyarrhythmia",     "Ventricular tachyarrhythmia",     X_LO, X_HI, X_BRK)
pD <- build_panel("Supraventricular tachyarrhythmia","Supraventricular tachyarrhythmia",X_LO, X_HI, X_BRK)
pE <- build_panel("Conduction disease",              "Conduction disease",              X_LO, X_HI, X_BRK)

# Four panels stacked vertically (Fig. 2 layout).
figS <- pA / pC / pD / pE +
  plot_annotation(tag_levels = "a", tag_suffix = ".",
    theme = theme(plot.tag = element_text(face = "bold", size = 15))) &
  theme(plot.tag = element_text(face = "bold", size = 15))

ggsave(file.path(FIG, "FigS5_arrhythmia_hr_forest.png"), figS, width = 10.5, height = 13, dpi = 300, bg = "white")
ggsave(file.path(FIG, "FigS5_arrhythmia_hr_forest.pdf"), figS, width = 10.5, height = 13, device = cairo_pdf, bg = "white")
cat("wrote figures/FigS_arrhythmia_hr_forest.{png,pdf}\n")

# Source Data: age-50 / age-70 cumulative probabilities exactly as printed.
SUBS <- c("Arrhythmia (any)", "Ventricular tachyarrhythmia", "Supraventricular tachyarrhythmia", "Conduction disease")
sd <- map_dfr(SUBS, function(sub) panel_data(sub) |> mutate(outcome = sub)) |>
  transmute(outcome, group, by_age_50_as_printed = pen50, by_age_70_as_printed = pen70,
            hr_as_printed = hr_text)
stopifnot(nrow(sd) == 20)
write_csv(sd, file.path(FIG, "SourceData_FigS5_penetrance_50_70.csv"))
cat("SourceData FigS5:", nrow(sd), "x", ncol(sd), "| suppressed cells shown as em dash:",
    sum(sd$by_age_50_as_printed == "\u2014") + sum(sd$by_age_70_as_printed == "\u2014"), "\n")
