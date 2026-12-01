# fig_32_figS2_S3.R
# Purpose: Draws Supplementary Figs S2 and S3 from the script 45 percentile hazard-ratio curves (aggregate inputs only).
# Reported in: Supplementary Figs S2 and S3
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/fig_32_figS2_S3.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({ library(tidyverse); library(patchwork) })

OUT <- "outputs"; FIG <- "figures"; dir.create(FIG, showWarnings = FALSE)
rd <- function(f) {
  p <- file.path(OUT, f)
  skip <- if (startsWith(readLines(p, n = 1, warn = FALSE), "# table:")) 4L else 0L
  read_csv(p, skip = skip, show_col_types = FALSE)
}

PAL <- c("Non-carrier" = "#eeaf61", "Carrier" = "#800000")
ANC <- c("Overall", "European", "Admixed American", "African")

s2 <- rd("45_hazard_scale_sensitivities_figS2_pgs_percentile_hr.csv") |>
  mutate(carrier = factor(carrier, names(PAL)), ancestry = factor(ancestry, ANC),
         outcome = factor(outcome, c("ACHF", "NIHF", "NICM")))

s2_panel <- function(oc, title, show_y, show_legend = FALSE) {
  ggplot(filter(s2, outcome == oc), aes(pgs_percentile, HR, colour = carrier, fill = carrier)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey55") +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.2, colour = NA) +
    geom_line(linewidth = 1) +
    scale_y_log10(breaks = c(0.5, 1, 1.5, 2, 3, 4, 6, 8, 12), limits = c(0.4, 14)) +
    scale_x_continuous(breaks = c(5, 25, 50, 75, 95), limits = c(0, 100)) +
    scale_colour_manual(NULL, values = PAL) + scale_fill_manual(NULL, values = PAL, guide = "none") +
    facet_wrap(~ ancestry, nrow = 2, ncol = 2) +
    labs(title = title, x = "PGS percentile (%)", y = if (show_y) "Hazard Ratio (95% CI)" else NULL) +
    theme_bw(12) +
    theme(panel.grid.minor = element_blank(), plot.title = element_text(hjust = 0.5, face = "bold", size = 13),
          strip.background = element_rect(fill = "grey92", colour = "grey70"),
          legend.position = if (show_legend) "inside" else "none",
          legend.position.inside = c(0.03, 0.97), legend.justification = c(0, 1),
          legend.background = element_rect(fill = alpha("white", 0.72), colour = "grey80", linewidth = 0.3),
          legend.key = element_blank(), legend.key.size = unit(0.9, "lines"),
          plot.margin = margin(4, 6, 4, 4))
}

S2 <- (s2_panel("ACHF", "All-cause Heart Failure", TRUE, show_legend = TRUE) |
       s2_panel("NIHF", "Non-ischemic Heart Failure", FALSE) |
       s2_panel("NICM", "Non-ischemic Cardiomyopathy", FALSE)) +
  plot_annotation(tag_levels = "a", tag_suffix = ".",
    theme = theme(plot.tag = element_text(face = "bold", size = 15)))
ggsave(file.path(FIG, "FigS2_pgs_combined.png"), S2, width = 17, height = 7.5, dpi = 300, bg = "white")
ggsave(file.path(FIG, "FigS2_pgs_combined.pdf"), S2, width = 17, height = 7.5, device = cairo_pdf, bg = "white")

s3 <- rd("45_hazard_scale_sensitivities_figS3_pgs_percentile_hr.csv") |>
  mutate(carrier = factor(carrier, names(PAL)), phenotype = factor(phenotype, c("DCM", "HCM")))
S3 <- ggplot(s3, aes(pgs_percentile, HR, colour = carrier, fill = carrier)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = "grey55") +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 1) +
  scale_y_log10(breaks = c(0.5, 1, 1.5, 2, 3, 4, 6, 8, 12, 24, 48, 96), limits = c(0.5, 100)) +
  scale_x_continuous(breaks = c(5, 25, 50, 75, 95), limits = c(0, 100)) +
  scale_colour_manual(NULL, values = PAL) + scale_fill_manual(NULL, values = PAL, guide = "none") +
  facet_wrap(~ phenotype, labeller = labeller(phenotype = c(DCM = "a.  DCM (I42.0)", HCM = "b.  HCM"))) +
  labs(x = "PGS percentile (%)", y = "Hazard Ratio (95% CI)") +
  theme_bw(12) +
  theme(panel.grid.minor = element_blank(), strip.background = element_rect(fill = "grey92", colour = "grey70"),
        strip.text = element_text(hjust = 0, face = "bold"),
        legend.position = "inside", legend.position.inside = c(0.02, 0.97),
        legend.justification = c(0, 1),
        legend.background = element_rect(fill = alpha("white", 0.72), colour = "grey80", linewidth = 0.3),
        legend.key.size = unit(0.9, "lines"))
ggsave(file.path(FIG, "FigS3_pgs_dcm_hcm.png"), S3, width = 13, height = 6, dpi = 300, bg = "white")
ggsave(file.path(FIG, "FigS3_pgs_dcm_hcm.pdf"), S3, width = 13, height = 6, device = cairo_pdf, bg = "white")
cat("wrote FigS2_pgs_combined.{png,pdf} + FigS3_pgs_dcm_hcm.{png,pdf}\n")
