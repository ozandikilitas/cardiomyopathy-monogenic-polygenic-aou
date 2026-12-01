# fig_style.R
# Purpose: Shared figure palettes, ancestry and outcome labels, and ggplot2 theme (plotting only);
#          save_fig() writes to figures/. See also tools/fig_style_local.R.
# Run from workbench-scripts/ in the All of Us Researcher Workbench: source()d by analysis/26_fig1_gene_distribution.R,
#   41_figS_incident_only_km.R and the Kaplan-Meier figure scripts fig_43, fig_43b, fig_44 and fig_44b
.libPaths(c(path.expand("~/R/library"), .libPaths()))

suppressPackageStartupMessages({
  library(ggplot2)
  library(scales)
})

FIG_DIR <- "figures"
dir.create(FIG_DIR, showWarnings = FALSE, recursive = TRUE)

INK     <- "#22303A"
ACCENT  <- "#1F6F8B"
KM_BLUE <- "#4393C3"
COL_REF <- "gray50"

INK_PRIMARY <- INK
INK_MUTED   <- "grey40"
COL_TEAL    <- ACCENT

PAL_ANCESTRY <- c("European"         = "#88a0dc",
                  "African"          = "#7c4b73",
                  "Admixed American" = "#e78429",
                  "East Asian"       = "#ab3329",
                  "South Asian"      = "#4d8c79",
                  "Middle Eastern"   = "#f9d14a")

STROKE_NEUTRAL <- "#4A5560"

COL_OVERALL <- "#333A40"

PAL_OUTCOME <- c("ACHF" = "#E69F00",
                 "NIHF" = "#56B4E9",
                 "NICM" = "#a60e2d")

RISK_CELL_LEVELS <- c("PGS (-) Carrier (-)", "PGS (+) Carrier (-)",
                      "PGS (-) Carrier (+)", "PGS (+) Carrier (+)")

PAL_CARRIER <- c("Non-carrier" = "#eeaf61", "Carrier" = "#800000")

LAB_ANCESTRY <- c(overall = "Overall", eur = "European",
                  afr = "African", amr = "Admixed American",
                  eas = "East Asian", sas = "South Asian", mid = "Middle Eastern")

ANCESTRY_LEVELS <- c("Overall", "European", "Admixed American", "African",
                     "East Asian", "South Asian", "Middle Eastern")

LAB_OUTCOME_LONG <- c(ACHF = "All-Cause Heart Failure",
                      NIHF = "Non-ischemic Heart Failure",
                      NICM = "Non-ischemic Cardiomyopathy",
                      Arrhythmia = "Arrhythmia")

OUTCOME_LEVELS <- c("ACHF", "NIHF", "NICM", "Arrhythmia")

PAL_PHENOTYPE <- setNames(unname(PAL_OUTCOME[c("ACHF", "NIHF", "NICM")]),
                          unname(LAB_OUTCOME_LONG[c("ACHF", "NIHF", "NICM")]))
stopifnot(!anyNA(PAL_PHENOTYPE), !anyNA(names(PAL_PHENOTYPE)),
          length(PAL_PHENOTYPE) == 3)

assert_mapped <- function(x, what) {
  if (anyNA(x)) {
    stop(sprintf("%s has %d unmatched level(s) - they would render as a grey NA series",
                 what, sum(is.na(x))))
  }
  invisible(TRUE)
}

theme_fig <- function(base_size = 12) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor  = element_blank(),
      strip.background  = element_rect(fill = "grey96", colour = "grey70", linewidth = 0.4),
      strip.text        = element_text(colour = INK, face = "bold", size = rel(0.92)),
      axis.text         = element_text(colour = INK),
      axis.title        = element_text(colour = INK),
      plot.title        = element_blank(),
      plot.subtitle     = element_blank(),
      plot.caption      = element_blank(),
      legend.title      = element_blank(),
      legend.position   = "top",
      legend.key        = element_blank(),
      legend.background = element_blank()
    )
}

or_breaks <- function(rng) {
  cand <- c(0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8, 12, 24, 48, 96)
  cand[cand >= rng[1] * 0.85 & cand <= rng[2] * 1.15]
}

or_forest <- function(df, y, or = "OR", lo = "lo", hi = "hi",
                      facet = NULL, colour = NULL, pal = NULL,
                      x_lab = "Odds Ratio (95% CI)", y_lab = NULL,
                      digits = 2, base_size = 12) {

  d <- as.data.frame(df)
  d$..y  <- d[[y]]
  d$..or <- d[[or]]; d$..lo <- d[[lo]]; d$..hi <- d[[hi]]

  rng <- range(c(d$..lo, d$..hi, d$..or, 1), na.rm = TRUE, finite = TRUE)

  if (is.null(colour)) {
    p <- ggplot(d, aes(y = ..y)) +
      geom_vline(xintercept = 1, linetype = "dashed", colour = COL_REF, linewidth = 0.4) +
      geom_linerange(aes(xmin = ..lo, xmax = ..hi), colour = ACCENT,
                     linewidth = 0.7, na.rm = TRUE) +
      geom_point(aes(x = ..or), colour = ACCENT, size = 2.4, na.rm = TRUE)
  } else {
    d$..col <- d[[colour]]
    p <- ggplot(d, aes(y = ..y)) +
      geom_vline(xintercept = 1, linetype = "dashed", colour = COL_REF, linewidth = 0.4) +
      geom_linerange(aes(xmin = ..lo, xmax = ..hi, colour = ..col), linewidth = 0.7,
                     na.rm = TRUE, position = position_dodge(width = 0.55)) +
      geom_point(aes(x = ..or, colour = ..col), size = 2.4, na.rm = TRUE,
                 position = position_dodge(width = 0.55)) +
      scale_colour_manual(values = pal, drop = TRUE)
  }

  p <- p +
    scale_x_log10(breaks = or_breaks(rng), labels = label_number(drop0trailing = TRUE),
                  expand = expansion(mult = c(0.06, 0.06))) +
    labs(x = x_lab, y = y_lab) +
    theme_fig(base_size)

  if (!is.null(facet)) {
    p <- p + facet_grid(rows = vars(.data[[facet]]), scales = "free_y",
                        space = "free_y", switch = "y")
  }
  p
}

save_fig <- function(plot, stem, width = 9, height = 6.5) {
  png_path <- file.path(FIG_DIR, paste0(stem, ".png"))
  pdf_path <- file.path(FIG_DIR, paste0(stem, ".pdf"))
  ggsave(png_path, plot, width = width, height = height, units = "in",
         dpi = 300, bg = "white")
  ggsave(pdf_path, plot, width = width, height = height, units = "in",
         device = cairo_pdf, bg = "white")
  c(png_path, pdf_path)
}
