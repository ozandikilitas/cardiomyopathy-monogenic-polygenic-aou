# fig_42_km_gate_helpers.R
# Purpose: Shared disclosure gate for the Kaplan-Meier figures (Fig. 3 and Supplementary Fig. S6).
# Run from workbench-scripts/ in the All of Us Researcher Workbench: source()d by fig_43, fig_43b, fig_44 and fig_44b
#
# For every drawn curve (outcome x carrier status x stratum) the plotted age range
# is the window over which the curve is supported by >= MIN_CELL participants at
# risk, at BOTH ends:
#   upper end  last age of the longest contiguous run with >= MIN_CELL at risk;
#   lower end  first age inside that run at which >= MIN_CELL at risk AND
#              >= MIN_CELL cumulative events have accrued. The second condition is
#              the same pair of gates 20_fig3_binned_incidence.R applies to the
#              Source Data coordinates; without it the height at which a curve
#              enters the window can be a single early step (e.g. 1/8) that
#              inverts to a sub-20 risk set.
# The ESTIMATOR is unchanged (no truncation of person-time or events); only the
# displayed range is windowed. Plotted vertices are integer ages inside the
# window, values rounded to the nearest 0.5 percentage point.
# Nothing here prints participant-level values; only ages and pass/fail.

GATE_STEP <- 0.1   # fine grid (years) on which the risk set is checked

#' At-risk and cumulative-event counts at times t, using survfit's convention
#' for counting-process data: at risk at t if entry < t <= stop.
risk_counts <- function(d, t) {
  e  <- sort(d$entry); s <- sort(d$stop); ev <- sort(d$stop[d$event == 1])
  n_entry_lt <- findInterval(t, e, left.open = TRUE)          # entry <  t
  n_stop_lt  <- findInterval(t, s, left.open = TRUE)          # stop  <  t
  list(n_risk = n_entry_lt - n_stop_lt,
       n_ev   = findInterval(t, ev))                          # events with stop <= t
}

longest_true_run <- function(ok) {
  if (!any(ok)) return(c(NA_integer_, NA_integer_))
  r <- rle(ok); idx <- cumsum(c(0, r$lengths))
  lens <- r$lengths; lens[!r$values] <- -1L
  k <- which.max(lens)
  c(idx[k] + 1L, idx[k + 1L])
}

#' Plotting window c(lo, hi) for one stratum, or c(NA, NA) if it never clears.
gate_window <- function(d, min_cell = MIN_CELL, cap = 90) {
  if (nrow(d) == 0 || sum(d$event) == 0) return(c(NA_real_, NA_real_))
  GG <- seq(floor(min(d$entry)), cap, by = GATE_STEP)
  rc <- risk_counts(d, GG)
  run <- longest_true_run(rc$n_risk >= min_cell)
  if (anyNA(run)) return(c(NA_real_, NA_real_))
  in_run <- seq(run[1], run[2])
  ok_lo  <- in_run[rc$n_ev[in_run] >= min_cell]
  if (!length(ok_lo)) return(c(NA_real_, NA_real_))
  lo <- ceiling(GG[ok_lo[1]] - 1e-9)          # first integer age inside the gate
  hi <- floor(GG[run[2]] + 1e-9)              # last integer age inside the gate
  if (hi < lo) return(c(NA_real_, NA_real_))
  # Independent check with survfit's own risk set at every event time in window.
  fit <- survival::survfit(survival::Surv(entry, stop, event) ~ 1, data = d)
  w <- fit$time >= lo & fit$time <= hi
  if (any(fit$n.risk[w] < min_cell)) {
    # shrink the upper end to the last event time with an adequate risk set
    bad <- fit$time[w][fit$n.risk[w] < min_cell]
    hi <- floor(min(bad) - 1e-9)
    if (hi < lo) return(c(NA_real_, NA_real_))
  }
  # Fine-grid re-check over the final window (both conditions must hold).
  g2 <- seq(lo, hi, by = GATE_STEP); rc2 <- risk_counts(d, g2)
  stopifnot(all(rc2$n_risk >= min_cell), rc2$n_ev[1] >= min_cell)
  c(lo, hi)
}

#' Evaluate a step curve (age, cum_inc, ci_lo, ci_hi) on integer ages in [lo, hi].
grid_eval_window <- function(curve, lo, hi) {
  g <- seq(lo, hi, by = 1)
  cn <- function(col) approx(curve$age, col, xout = g, method = "constant",
                             yleft = 0, rule = 2, ties = "ordered")$y
  tibble(age = g, cum_inc = cn(curve$cum_inc), ci_lo = cn(curve$ci_lo),
         ci_hi = cn(curve$ci_hi))
}

#' Lower bound for an at-risk count, rounded DOWN to the nearest 10 (>= MIN_CELL).
at_risk_bound <- function(n) {
  stopifnot(all(n >= MIN_CELL))
  b <- pmax(MIN_CELL, floor(n / 10) * 10)
  paste0(">=", format(b, big.mark = ",", trim = TRUE))
}
