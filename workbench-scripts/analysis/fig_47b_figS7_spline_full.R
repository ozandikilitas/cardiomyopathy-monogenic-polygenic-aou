# fig_47b_figS7_spline_full.R
# Purpose: Refits the script 80 natural-spline (3 df) hazard-ratio curves over the full attained-age range
#          and exports the plotted values (outputs/figures/SourceData_FigS7_full_curves.csv).
# Reported in: Supplementary Fig. S7; Source Data, Supplementary Fig. S7
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/fig_47b_figS7_spline_full.R

.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({ library(tidyverse); library(survival); library(splines) })
source("tools/aou_report.R"); source("tools/surv_helpers.R"); source("tools/fig_style_local.R")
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
cohort <- load_primary_cohort()
specs <- tribble(~label, ~outcome, ~age_col, ~pgs,
  "ACHF", "has_hf",             "age_hf",  "HF",
  "NIHF", "has_nonischemic_hf", "age_hf",  "HF",
  "NICM", "has_cmp",            "age_cmp", "HF",
  "HCM",  "has_hcm",            "age_hcm", "HCM",
  "DCM",  "has_dcm",            "age_dcm", "DCM")
prep <- function(df, outcome, age_col, pgs = "HF") {
  build_surv(df, outcome, age_col) |>
    mutate(Z_PGS = .data[[paste0("Z_MostSimilarPop_PGS_", pgs)]],
           ev = as.integer(status == 1)) |>
    filter(!is.na(sex_at_birth), !is.na(Z_PGS), stop - entry > 1e-6)
}
GRID <- 20:85
make_basis <- function(ev_age, k) {
  if (k == 0) return(NULL)
  if (k == 1) return(function(x) matrix((x - 50) / 10, ncol = 1))
  bk <- unname(quantile(ev_age, c(0.05, 0.95)))
  kn <- unname(quantile(ev_age, seq(0, 1, length.out = k + 1)[2:k]))
  function(x) { b <- ns(x, knots = kn, Boundary.knots = bk); matrix(as.numeric(b), nrow = length(x)) }
}
out_curve <- list()
for (i in seq_len(nrow(specs))) {
  sp <- specs[i, ]; label <- sp$label
  d <- prep(cohort, sp$outcome, sp$age_col, sp$pgs) |> mutate(t0 = entry, t1 = stop)
  if (sum(d$ev[d$carrier == 1]) < MIN_CELL) next
  s <- survSplit(Surv(t0, t1, ev) ~ carrier + Z_PGS + sex_at_birth, data = d,
                 cut = 1:89, start = "t0", end = "t1") |>
    mutate(a = floor(t0) + 0.5)
  rm(d); gc()
  ev_c <- s$a[s$ev == 1 & s$carrier == 1]
  ev_all <- s$a[s$ev == 1]
  bases <- lapply(0:4, function(k) make_basis(ev_c, k))
  bases_p <- lapply(0:4, function(k) make_basis(ev_all, k))
  ua <- sort(unique(s$a)); idx <- match(s$a, ua)
  fit <- function(kc, kp = NA) {
    cn <- character(0)
    if (kc > 0) { B <- bases[[kc + 1]](ua)[idx, , drop = FALSE]
      for (j in seq_len(kc)) { nm <- paste0("cB", j); s[[nm]] <<- s$carrier * B[, j]; cn <- c(cn, nm) } }
    pn <- character(0)
    if (!is.na(kp) && kp > 0) { B <- bases_p[[kp + 1]](ua)[idx, , drop = FALSE]
      for (j in seq_len(kp)) { nm <- paste0("pB", j); s[[nm]] <<- s$Z_PGS * B[, j]; pn <- c(pn, nm) } }
    rhs <- c("carrier", cn, "sex_at_birth", if (!is.na(kp)) c("Z_PGS", pn))
    f <- coxph(as.formula(paste("Surv(t0, t1, ev) ~", paste(rhs, collapse = " + "))), data = s)
    for (nm in c(cn, pn)) s[[nm]] <<- NULL
    list(f = f, kc = kc, kp = kp)
  }
  hr_at <- function(m, effect, x) {
    k <- if (effect == "carrier") m$kc else m$kp
    main <- if (effect == "carrier") "carrier" else "Z_PGS"
    pre <- if (effect == "carrier") "cB" else "pB"
    nms <- c(main, if (k > 0) paste0(pre, seq_len(k)))
    bs <- if (effect == "carrier") bases else bases_p
    L <- cbind(1, if (k > 0) bs[[k + 1]](x))
    b <- coef(m$f)[nms]; V <- vcov(m$f)[nms, nms, drop = FALSE]
    est <- drop(L %*% b); se <- sqrt(rowSums((L %*% V) * L))
    tibble(age = x, HR = exp(est), lo = exp(est - 1.96 * se), hi = exp(est + 1.96 * se))
  }
  co3 <- fit(3); jt3 <- fit(3, 3)
  out_curve[[label]] <- bind_rows(
    hr_at(co3, "carrier", GRID) |> mutate(model = "carrier-only", effect = "carrier"),
    hr_at(jt3, "carrier", GRID) |> mutate(model = "joint (+PGS spline)", effect = "carrier"),
    hr_at(jt3, "PGS", GRID) |> mutate(model = "joint (+PGS spline)", effect = "PGS per SD")) |>
    mutate(outcome = label, .before = 1)
  rm(s, co3, jt3); gc()
  report(label, "refit done")
}
rm(cohort); gc()
cur <- bind_rows(out_curve) |> mutate(across(c(HR, lo, hi), ~ signif(.x, 3))) |>
  filter(!is.na(HR), !is.na(age))
report("full-range curves:", length(unique(cur$outcome)), "outcomes")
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
ggsave(file.path(OUTDIR, "FigS7_age_varying_hr_spline_full.png"), p, width = 9, height = 12, units = "in", dpi = 300, bg = "white")
ggsave(file.path(OUTDIR, "FigS7_age_varying_hr_spline_full.pdf"), p, width = 9, height = 12, units = "in", device = cairo_pdf, bg = "white")
paths <- c("FigS7_age_varying_hr_spline_full.png", "FigS7_age_varying_hr_spline_full.pdf")
report("saved", paste(basename(paths), collapse = ", "))
sd <- d |>
  transmute(outcome = as.character(outcome), panel, model, age, hr = HR, ci_lo = lo, ci_hi = hi) |>
  arrange(outcome, panel, model, age)
stopifnot(!any(grepl("risk|event|count|^n_", names(sd), ignore.case = TRUE)))
write_csv(sd, file.path(OUTDIR, "SourceData_FigS7_full_curves.csv"))
report("SourceData FigS7 full:", nrow(sd), "rows x", ncol(sd), "cols:", paste(names(sd), collapse = ","))

report("done")
