# fig_35_fig4.R
# Purpose: Draws Fig. 4 from the script 38 joint hazard ratios by ancestry (aggregate inputs only).
# Reported in: Fig. 4
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/fig_35_fig4.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({ library(tidyverse) })
source("tools/fig_style_local.R")

OUT <- "outputs"
rd <- function(f) {
  p <- file.path(OUT, f)
  skip <- if (startsWith(readLines(p, n = 1, warn = FALSE), "# table:")) 4L else 0L
  read_csv(p, skip = skip, show_col_types = FALSE, na = character())
}

j <- rd("38_fig4_timetoevent__joint_hr_by_ancestry.csv") |>
  mutate(across(c(HR, lo, hi), as.numeric),
         ancestry  = factor(ancestry, levels = intersect(ANCESTRY_LEVELS, unique(ancestry))),
         outcome   = factor(outcome, levels = c("ACHF", "NIHF", "NICM")),
         risk_cell = factor(risk_cell, levels = RISK_CELL_LEVELS),
         phenotype = factor(unname(LAB_OUTCOME_LONG[as.character(outcome)]),
                            levels = names(PAL_PHENOTYPE)))

assert_mapped(j$ancestry, "Fig4 ancestry")
assert_mapped(j$risk_cell, "Fig4 risk_cell")
assert_mapped(j$phenotype, "Fig4 phenotype colour")
stopifnot(all(c("interaction", "additive") %in% j$model))

y_hi <- max(14, ceiling(max(j$hi, na.rm = TRUE) * 1.05))
stopifnot(sum(j$hi > y_hi, na.rm = TRUE) == 0)
y_hi_main <- { jm <- j |> filter(model == "additive"); max(10, ceiling(max(jm$hi, na.rm = TRUE) * 1.05)) }
DODGE <- 0.5

anc_tag_labeller <- function(d) {
  lv <- levels(droplevels(d$ancestry))
  setNames(paste0(letters[seq_along(lv)], ".  ", lv), lv)
}

draw_fig4 <- function(d, stem, yhi = y_hi) {
  d <- d |> filter(!is.na(HR), !is.na(lo), !is.na(hi))
  p <- ggplot(d, aes(x = risk_cell, y = HR, colour = phenotype)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "gray50") +
    geom_errorbar(aes(ymin = lo, ymax = hi), width = 0, linewidth = 0.8,
                  position = position_dodge(width = DODGE)) +
    geom_point(size = 2.4, position = position_dodge(width = DODGE)) +
    scale_y_log10(breaks = { b <- c(0.25, 0.5, 1, 2, 4, 8, 16); b[b <= yhi] }, labels = \(x) as.character(x),
                  limits = c(min(0.8, 0.95 * min(d$lo, na.rm = TRUE)), yhi)) +
    scale_colour_manual(values = PAL_PHENOTYPE) +
    facet_wrap(~ ancestry, labeller = labeller(ancestry = anc_tag_labeller(d))) +
    labs(y = "Hazard ratio (95% CI)", x = NULL) +
    theme_fig(base_size = 16) +
    theme(legend.position = "bottom",
          legend.direction = "horizontal",
          legend.background = element_rect(fill = alpha("white", 0.72), colour = "grey80", linewidth = 0.3),
          legend.key.size = unit(0.85, "lines"),
          legend.text = element_text(size = rel(0.78)),
          strip.text = element_text(hjust = 0, face = "bold"),
          axis.text.x = element_text(angle = 30, hjust = 1),
          plot.margin = margin(2, 5, 2, 24),
          panel.spacing = unit(0.35, "lines"))
  paths <- save_fig(p, stem, width = 11, height = 8)
  cat("wrote", paste(paths, collapse = " "), "\n")
}

j_main <- j |> filter(model == "additive", ancestry %in% c("Overall", "European", "Admixed American", "African"))

draw_fig4(j_main,                              "Fig4_main_additive", yhi = y_hi_main)
