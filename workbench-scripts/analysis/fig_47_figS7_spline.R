# fig_47_figS7_spline.R
# Purpose: Draws Supplementary Fig. S7: age-varying carrier and PGS hazard ratios (natural spline) from
#          the aggregate outputs of analysis/80_age_spline.R (gated to >= 20 events). Only images leave.
# Reported in: Supplementary Fig. S7
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/fig_47_figS7_spline.R
#
# The joint (carrier + PGS) curve is dashed grey and drawn under the solid black
# carrier-only curve; panel letters a-j (row-wise).
.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages(library(tidyverse))
source("tools/aou_report.R"); source("tools/fig_style_local.R")

pick_file <- function(pattern, required = TRUE) {
  f <- list.files("outputs", pattern = pattern, full.names = TRUE)
  if (length(f) == 0) {
    if (required) stop("no file matching ", pattern, " in outputs/")
    return(NA_character_)
  }
  if (length(f) > 1) report("several files match", pattern, "; using", basename(f[1]))
  f[1]
}
read_agg <- function(f) {
  lines <- readLines(f, n = 10, warn = FALSE)
  hdr <- which(grepl("outcome", lines, ignore.case = TRUE))[1]
  if (is.na(hdr)) stop("no header row containing 'outcome' in ", basename(f))
  read.csv(f, skip = hdr - 1, check.names = FALSE, stringsAsFactors = FALSE)
}
need <- list(
  outcome = c("outcome"),
  effect  = c("effect", "term", "coef"),
  model   = c("model", "model_type", "fit"),
  age     = c("age", "attained_age", "age_years"),
  HR      = c("HR", "hr", "estimate"),
  lo      = c("lo", "lower", "ci_lo", "lcl", "HR_lo"),
  hi      = c("hi", "upper", "ci_hi", "ucl", "HR_hi")
)
map_cols <- function(d, need) {
  out <- list()
  for (k in names(need)) {
    hit <- intersect(need[[k]], names(d))
    if (length(hit) == 0) stop("column for '", k, "' not found; columns are: ",
                               paste(names(d), collapse = ", "))
    out[[k]] <- d[[hit[1]]]
  }
  as_tibble(out)
}
f_cur <- pick_file("^80_age_spline__.*curves_df3_gated.*\\.csv$")
cur <- map_cols(read_agg(f_cur), need) |>
  mutate(across(c(age, HR, lo, hi), as.numeric)) |>
  filter(!is.na(HR), !is.na(age))
report("curves file:", basename(f_cur), "; effects:", paste(unique(cur$effect), collapse = " | "),
       "; models:", paste(unique(cur$model), collapse = " | "), "; outcomes:", paste(unique(cur$outcome), collapse = " | "))
is_carrier <- function(x) grepl("carrier", x, ignore.case = TRUE)
is_joint   <- function(x) grepl("joint|pgs", x, ignore.case = TRUE)
d <- cur |>
  mutate(panel = if_else(is_carrier(effect), "Carrier vs non-carrier", "PGS, per SD"),
         series = case_when(panel == "PGS, per SD"  ~ "Carrier + PGS (joint)",
                            is_joint(model)         ~ "Carrier + PGS (joint)",
                            TRUE                    ~ "Carrier only"),
         series = factor(series, levels = c("Carrier only", "Carrier + PGS (joint)")),
         outcome = factor(outcome, levels = c("ACHF", "NIHF", "NICM", "HCM", "DCM")))
stopifnot(!anyNA(d$series), !anyNA(d$outcome))
d <- d |> filter(!(panel == "PGS, per SD" & grepl("carrier[- _]?only", model, ignore.case = TRUE)))
# P label as plotmath: "P = 0.017" or "P = 6.1 x 10^-5" (journal style, no e-notation)
pfmt <- function(p) vapply(p, function(x) {
  if (x >= 0.001) return(paste0('"P = ', formatC(x, format = "g", digits = 2), '"'))
  e <- floor(log10(x)); m <- x / 10^e
  if (round(m, 1) >= 10) { m <- m / 10; e <- e + 1 }
  paste0('"P = ', formatC(m, format = "f", digits = 1), '" %*% 10^', e)
}, character(1))

f_lrt <- pick_file("^80_age_spline__.*(lrt|likelihood_ratio).*\\.csv$", required = FALSE)
lab <- NULL
if (!is.na(f_lrt)) {
  l <- read_agg(f_lrt)
  report("LRT columns:", paste(names(l), collapse = ", "))
  pcol <- c(grep("var|age", names(l), value = TRUE, ignore.case = TRUE), "p")
  pcol <- intersect(pcol, names(l))[1]
  ecol <- intersect(c("effect", "term", "coef"), names(l))[1]
  mcol <- intersect(c("model", "model_type", "fit"), names(l))[1]
  if (!is.na(pcol) && !is.na(ecol)) {
    lab <- tibble(outcome = l$outcome, effect = l[[ecol]],
                  model = if (!is.na(mcol)) l[[mcol]] else "joint",
                  p = suppressWarnings(as.numeric(l[[pcol]]))) |>
      filter(!is.na(p)) |>
      mutate(panel = if_else(is_carrier(effect), "Carrier vs non-carrier", "PGS, per SD")) |>
      filter((panel == "Carrier vs non-carrier" & !is_joint(model)) | panel == "PGS, per SD") |>
      group_by(outcome, panel) |> slice(1) |> ungroup() |>
      mutate(outcome = factor(outcome, levels = levels(d$outcome)),
             label = pfmt(p))
    report("P labels from", basename(f_lrt), "column", pcol, ":", nrow(lab), "labels")
  }
}
p <- ggplot(d, aes(age, HR)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = COL_REF) +
  geom_ribbon(data = filter(d, series != "Carrier only"), aes(ymin = lo, ymax = hi, fill = series), alpha = 0.18, colour = NA) +
  geom_ribbon(data = filter(d, series == "Carrier only"), aes(ymin = lo, ymax = hi, fill = series), alpha = 0.18, colour = NA) +
  geom_line(data = filter(d, series != "Carrier only"), aes(colour = series, linetype = series), linewidth = 0.8) +
  geom_line(data = filter(d, series == "Carrier only"), aes(colour = series, linetype = series), linewidth = 0.8) +
  scale_linetype_manual(values = c("Carrier only" = "solid", "Carrier + PGS (joint)" = "22"), breaks = c("Carrier only", "Carrier + PGS (joint)"), name = NULL, drop = TRUE) +
  facet_grid(outcome ~ panel, scales = "free_y") +
  scale_y_log10() +
  scale_colour_manual(values = c("Carrier only" = "black", "Carrier + PGS (joint)" = "grey55"), breaks = c("Carrier only", "Carrier + PGS (joint)"), name = NULL, drop = TRUE) +
  scale_fill_manual(values = c("Carrier only" = "black", "Carrier + PGS (joint)" = "grey55"), guide = "none") +
  labs(x = "Attained age (years)", y = "Hazard ratio (95% CI, log scale)") +
  theme_fig() + theme(legend.position = "bottom")
if (!is.null(lab)) {
  p <- p + geom_text(data = lab, aes(x = Inf, y = Inf, label = label), inherit.aes = FALSE, parse = TRUE,
                     hjust = 1.1, vjust = 1.5, size = 3, colour = INK)
}
tags <- expand_grid(outcome = factor(levels(d$outcome), levels = levels(d$outcome)),
                    panel = sort(unique(d$panel))) |>
  filter(outcome %in% unique(d$outcome)) |>
  arrange(outcome, panel) |> mutate(lab = paste0(letters[seq_len(n())], "."))
p <- p + geom_text(data = tags, aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE,
                   hjust = -0.3, vjust = 1.3, fontface = "bold", size = 4.6, colour = "black")
OUTDIR <- "outputs/figures"; dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
ggsave(file.path(OUTDIR, "FigS7_age_varying_hr_spline.png"), p, width = 9, height = 12, units = "in", dpi = 300, bg = "white")
ggsave(file.path(OUTDIR, "FigS7_age_varying_hr_spline.pdf"), p, width = 9, height = 12, units = "in", device = cairo_pdf, bg = "white")
paths <- c("FigS7_age_varying_hr_spline.png", "FigS7_age_varying_hr_spline.pdf")
report("saved", paste(basename(paths), collapse = ", "))
report("done")
