# 80_age_spline.R
# Purpose: carrier and PGS hazard ratios varying with attained age, as a natural cubic spline, with
#          likelihood-ratio tests.
# Reported in: Table S12; Supplementary Fig. S7; text
# Run from workbench-scripts/ in the All of Us Researcher Workbench: Rscript analysis/80_age_spline.R
# Age-varying carrier and PGS effects as a natural cubic spline in attained age
# (df = 3 prespecified; AIC for df 0-4 reported as support, not for selection).
# Same cohort, outcomes, scores and 1-year attained-age cells (fixed cell midpoint) as 78_age_trend.R.
# log HR(a) = b0 + sum_j b_j B_j(a); B = ns basis with interior knots at quantiles of carrier event ages
# and boundary knots at their 5th/95th percentiles (PGS spline: same rule on all event ages) (knot locations are internal and never written out).
# df = 0: constant HR; df = 1: linear per-decade trend; df >= 2: natural spline.
# Curves/HRs are released only over ages with >= MIN_CELL relevant events at or below and at or above the age.
# Aggregate HRs, LRTs and AIC only.
.libPaths(c(path.expand("~/R/library"), .libPaths()))
suppressPackageStartupMessages({ library(tidyverse); library(survival); library(splines) })
source("tools/aou_report.R"); source("tools/surv_helpers.R")
st <- function(...) invisible(NULL)   # progress log (no-op)
st("start")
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
r3 <- function(x) signif(x, 3)
AGES <- c(40, 50, 60, 70)
GRID <- 20:85
PRIMARY <- 3

# basis maker for df k, built from carrier event ages (internal knots never reported)
make_basis <- function(ev_age, k) {
  if (k == 0) return(NULL)
  if (k == 1) return(function(x) matrix((x - 50) / 10, ncol = 1))
  bk <- unname(quantile(ev_age, c(0.05, 0.95)))
  kn <- unname(quantile(ev_age, seq(0, 1, length.out = k + 1)[2:k]))
  function(x) { b <- ns(x, knots = kn, Boundary.knots = bk); matrix(as.numeric(b), nrow = length(x)) }
}
# released age range: >= MIN_CELL events at ages <= x and >= x
rel_range <- function(ev_age) {
  ok <- vapply(GRID, function(x) sum(ev_age <= x) >= MIN_CELL && sum(ev_age >= x) >= MIN_CELL, logical(1))
  if (!any(ok)) return(c(NA, NA))
  range(GRID[ok])
}

out_hr <- list(); out_test <- list(); out_aic <- list(); out_curve <- list(); out_range <- list()

for (i in seq_len(nrow(specs))) {
  sp <- specs[i, ]; label <- sp$label
  d <- prep(cohort, sp$outcome, sp$age_col, sp$pgs) |> mutate(t0 = entry, t1 = stop)
  if (sum(d$ev[d$carrier == 1]) < MIN_CELL) { st(label, " skipped (<20 carrier events)"); next }
  s <- survSplit(Surv(t0, t1, ev) ~ carrier + Z_PGS + sex_at_birth, data = d,
                 cut = 1:89, start = "t0", end = "t1") |>
    mutate(a = floor(t0) + 0.5)
  rm(d); gc()
  ev_c <- s$a[s$ev == 1 & s$carrier == 1]
  ev_all <- s$a[s$ev == 1]
  rng_c <- rel_range(ev_c); rng_p <- rel_range(ev_all)
  out_range[[label]] <- tibble(outcome = label, effect = c("carrier", "PGS per SD"),
                               age_from = c(rng_c[1], rng_p[1]), age_to = c(rng_c[2], rng_p[2]),
                               n_carrier_events = length(ev_c))
  bases <- lapply(0:4, function(k) make_basis(ev_c, k))      # carrier spline: knots from carrier event ages
  bases_p <- lapply(0:4, function(k) make_basis(ev_all, k))  # PGS spline: knots from all event ages
  ua <- sort(unique(s$a)); idx <- match(s$a, ua)

  # fit with carrier spline df kc and (optionally) PGS spline df kp; columns added/removed in place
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
  # HR(x) with CI for effect "carrier" (coef carrier + cB*) or "PGS" (Z_PGS + pB*)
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
  lrt <- function(m1, m0) {
    chi <- 2 * (m1$f$loglik[2] - m0$f$loglik[2]); df <- length(coef(m1$f)) - length(coef(m0$f))
    c(chisq = chi, df = df, p = pchisq(chi, df, lower.tail = FALSE))
  }
  inr <- function(x, r) !is.na(r[1]) & x >= r[1] & x <= r[2]

  # carrier-only: df 0..4
  co <- lapply(0:4, function(k) fit(k)); st(label, " carrier-only fits done")
  # joint: carrier and PGS both df k (0..4), plus carrier df3 with PGS df0/1 and PGS df3 with carrier df0/1
  jt <- lapply(0:4, function(k) fit(k, k))
  j30 <- fit(3, 0); j31 <- fit(3, 1); j03 <- fit(0, 3); j13 <- fit(1, 3)
  st(label, " joint fits done")

  out_aic[[label]] <- bind_rows(
    tibble(model = "carrier-only", df = 0:4, AIC = sapply(co, function(m) AIC(m$f))),
    tibble(model = "joint (carrier and PGS splines, same df)", df = 0:4, AIC = sapply(jt, function(m) AIC(m$f)))) |>
    group_by(model) |> mutate(dAIC_vs_df3 = AIC - AIC[df == PRIMARY], best_df = df[which.min(AIC)]) |>
    ungroup() |> mutate(outcome = label, .before = 1)

  t <- rbind(
    c(lrt(co[[4]], co[[1]]), model = 0, effect = 0, test = 0),
    c(lrt(co[[4]], co[[2]]), model = 0, effect = 0, test = 1),
    c(lrt(jt[[4]], j03), model = 1, effect = 0, test = 0),
    c(lrt(jt[[4]], j13), model = 1, effect = 0, test = 1),
    c(lrt(jt[[4]], j30), model = 1, effect = 1, test = 0),
    c(lrt(jt[[4]], j31), model = 1, effect = 1, test = 1))
  out_test[[label]] <- as_tibble(t) |> mutate(
    outcome = label,
    model = c("carrier-only", "joint (+PGS spline)")[model + 1],
    effect = c("carrier", "PGS per SD")[effect + 1],
    test = c("df3 spline vs constant HR", "df3 spline vs linear trend (non-linearity)")[test + 1]) |>
    select(outcome, model, effect, test, chisq, df, p)

  hrs <- list()
  for (k in 2:4) {
    hrs[[length(hrs) + 1]] <- hr_at(co[[k + 1]], "carrier", AGES) |> mutate(model = "carrier-only", effect = "carrier", df = k)
    hrs[[length(hrs) + 1]] <- hr_at(jt[[k + 1]], "carrier", AGES) |> mutate(model = "joint (+PGS spline)", effect = "carrier", df = k)
    hrs[[length(hrs) + 1]] <- hr_at(jt[[k + 1]], "PGS", AGES) |> mutate(model = "joint (+PGS spline)", effect = "PGS per SD", df = k)
  }
  out_hr[[label]] <- bind_rows(hrs) |>
    mutate(released = if_else(effect == "carrier", inr(age, rng_c), inr(age, rng_p)),
           across(c(HR, lo, hi), ~ if_else(released, .x, NA_real_))) |>
    mutate(outcome = label, .before = 1)

  out_curve[[label]] <- bind_rows(
    hr_at(co[[4]], "carrier", GRID[inr(GRID, rng_c)]) |> mutate(model = "carrier-only", effect = "carrier"),
    hr_at(jt[[4]], "carrier", GRID[inr(GRID, rng_c)]) |> mutate(model = "joint (+PGS spline)", effect = "carrier"),
    hr_at(jt[[4]], "PGS", GRID[inr(GRID, rng_p)]) |> mutate(model = "joint (+PGS spline)", effect = "PGS per SD")) |>
    mutate(outcome = label, .before = 1)

  rm(s, co, jt, j30, j31, j03, j13); gc()
  st(i, "/", nrow(specs), " ", label, " done")
  report(label, "done")
}

report_table(bind_rows(out_hr) |> mutate(across(c(HR, lo, hi), r3)),
             "spline HR at ages 40 50 60 70 (df 3 primary, df 2 and 4 sensitivity)")
report_table(bind_rows(out_test) |> mutate(chisq = round(chisq, 2), p = signif(p, 2)),
             "spline likelihood ratio tests")
report_table(bind_rows(out_aic) |> mutate(across(c(AIC, dAIC_vs_df3), ~ round(.x, 1))),
             "spline AIC by df")
report_table(bind_rows(out_range), "spline released age range")
report_table(bind_rows(out_curve) |> mutate(across(c(HR, lo, hi), r3)),
             "spline curves df3 gated")
st("COMPLETE")
