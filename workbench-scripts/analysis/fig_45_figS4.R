# fig_45_figS4.R
# Purpose: Draws Supplementary Fig. S4: HF-PGS hazard ratio per SD by genetic ancestry (script 08,
#          hazard scale), faceted by outcome, annotated with the score x ancestry heterogeneity
#          (I^2, P-interaction) from script 12.
# Reported in: Supplementary Fig. S4
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/fig_45_figS4.R
#
# Style: circle points, cap-less CI, theme_bw, shared ancestry palette; panel
# letters a-c. Reads outputs/*.csv only.
.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({ library(tidyverse) })
source("tools/fig_style_local.R")   # shared ancestry palette — never keep a private copy (it drifts)

OUT <- "outputs"; FIG <- "outputs/figures"; dir.create(FIG, showWarnings = FALSE, recursive = TRUE)
rd <- function(f) read_csv(file.path(OUT, f), skip = 4, show_col_types = FALSE)

# Ancestry colours from the shared PAL_ANCESTRY (all six ancestries; Overall excluded).
PAL_ANC <- PAL_ANCESTRY[ANCESTRY_LEVELS[-1]]
LAB <- c(LAB_ANCESTRY, eur_or_other = "European")  # data code is eur_or_other (floored-separate European); display "European"
OUTC <- c(ACHF = "All-Cause Heart Failure", NIHF = "Non-ischemic Heart Failure", NICM = "Non-ischemic Cardiomyopathy")

# The per-SD polygenic effect is on the primary hazard scale (08_, Z_PGS term).
# The I^2 / P-interaction transferability annotations come from 12_ (logistic; the
# discrimination/heterogeneity companion, which has no hazard-scale analogue).
eff <- rd("08_time_to_event__ancestry_stratified_hazard_ratios.csv") |>
  filter(term == "Z_PGS") |>
  mutate(across(c(HR, lo, hi), as.numeric)) |>
  filter(!is.na(lo), !is.na(hi)) |>   # no CI = not estimable/suppressed; never draw a bare point
  mutate(
         ancestry = factor(unname(LAB[model]), levels = names(PAL_ANC)),
         outcome  = factor(unname(OUTC[outcome]), levels = unname(OUTC)))

tr <- rd("12_ancestry_prs_performance__pgs_transferability_tests_across_ancestry.csv") |>
  filter(score == "PGS_HF") |>
  mutate(outcome = factor(unname(OUTC[outcome]), levels = unname(OUTC)),
         lab = sprintf("italic(I)^2 == '%.0f%%'", as.numeric(I2_pct)),
         pex = floor(log10(as.numeric(p_score_x_ancestry))),
         pmant = round(as.numeric(p_score_x_ancestry) / 10^pex),
         plab = sprintf("italic(P)[int] == %d %%*%% 10^{%d}", pmant, pex))

p <- ggplot(eff, aes(HR, ancestry, colour = ancestry)) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = "grey55", linewidth = 0.4) +
  geom_segment(aes(x = lo, xend = hi, y = ancestry, yend = ancestry), linewidth = 0.8) +
  geom_point(size = 3) +
  geom_text(data = tr, aes(x = Inf, y = length(PAL_ANC) + 0.95, label = lab), parse = TRUE, inherit.aes = FALSE,
            hjust = 1.05, size = 3.2, colour = "grey25") +
  geom_text(data = tr, aes(x = Inf, y = length(PAL_ANC) + 0.45, label = plab), parse = TRUE, inherit.aes = FALSE,
            hjust = 1.05, size = 3.2, colour = "grey25") +
  scale_colour_manual(values = PAL_ANC, drop = TRUE) +
  scale_x_log10("Hazard ratio per SD of polygenic score (95% CI)",
                breaks = c(0.5, 0.75, 1, 1.25, 1.5, 2, 3), limits = range(c(0.98, 1.55, eff$lo, eff$hi))) +
  scale_y_discrete(expand = expansion(add = c(0.6, 1.4))) +
  geom_text(data = tibble(outcome = factor(unname(OUTC), levels = unname(OUTC)), lab = c("a.", "b.", "c.")),
            aes(x = min(c(0.98, eff$lo, eff$hi)), y = Inf, label = lab), inherit.aes = FALSE,
            hjust = -0.3, vjust = 1.3, fontface = "bold", size = 5, colour = "black") +
  facet_wrap(~ outcome, ncol = 1) +
  labs(y = NULL) +
  theme_bw(12) +
  theme(panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "grey92", colour = "grey70"),
        strip.text = element_text(face = "bold"),
        axis.text.y = element_text(colour = "black"),
        # colour key below the panels
        legend.position = "bottom",
        legend.title = element_blank(),
        legend.background = element_rect(fill = alpha("white", 0.72), colour = "grey80", linewidth = 0.3),
        legend.key.size = unit(0.85, "lines"),
        legend.text = element_text(size = rel(0.78)))

ggsave(file.path(FIG, "FigS4_pgs_ancestry_transferability.png"), p, width = 8.5, height = 9.5, dpi = 300, bg = "white")
ggsave(file.path(FIG, "FigS4_pgs_ancestry_transferability.pdf"), p, width = 8.5, height = 9.5, device = cairo_pdf, bg = "white")
cat("wrote figures/FigS4_pgs_ancestry_transferability.{png,pdf}\n")
