# =============================================================================
# ccw_functions.R -- ALL functions for the clone-censor-weight (CCW) target-trial
# emulation
#
# Companion to the tte-guide book, whose worked example walks through them in order on simulated
# data with a KNOWN true answer. This file only DEFINES functions and default
# settings; it runs nothing.
#
# Contents
#   0. Default settings         (i_study, i_spline, i_cohort)
#   1. Utilities                logging, schema checks, small-cell-safe formatting, result cache
#   2. Clone                    f_clone
#   3. Panel                    f_grid, f_panel, f_panel_checks
#   4. Estimator                IPCW weights, cause-specific rate models, standardized CIF
#   5. Bootstrap                Bayesian bootstrap, paired replicates, checkpointing
#   6. Contrasts                RD / RR / RRR / NNT with percentile intervals
#   7. Balance diagnostics      SMDs targeted at the CCW pseudo-populations
#   8. Simulation               known-truth data-generating process
#   9. Empirical calibration    negative-control null model
#  10. Bias analysis            E-value
# =============================================================================
suppressPackageStartupMessages({
  library(data.table)
})


# =============================================================================
# 0. Default settings (override BEFORE sourcing by defining i_study etc.)
# =============================================================================

# Only defined if the caller has not already defined them, so a project-level
# config (e.g. a params.R file) takes precedence.
if (!exists('i_study')) {
  i_study <- list(
    horizon = 1080L, # days of follow-up (analysis horizon, ~3 yrs)
    interval = 30L, # base discrete-time interval width (days)
    min_cell = 11L, # small-cell suppression threshold (counts 1..min_cell-1 shown as <min_cell)
    tie_rule = 'event_first', # same-day ties: outcome > death > artificial censor > admin end
    allow_time0 = FALSE, # stop if any clone has zero follow-up
    seed = 20260803L # bootstrap seed (replicate b uses seed + b)
  )
}
# Natural cubic spline on the interval midpoint (interior knots tk, boundary bk)
if (!exists('i_spline')) {
  i_spline <- list(tk = c(180, 360, 720), bk = c(0, 1080))
}
# =============================================================================
# 1. Utilities
# =============================================================================

# Log to console. NEVER pass row-level data / patient identifiers to this.
f_log <- function(...) message(format(Sys.time(), '%H:%M:%S'), ' | ', ...)
f_check_cols <- function(d, cols, what) {
  miss <- setdiff(cols, names(d))
  if (length(miss)) {
    stop(
      sprintf(
        '%s is missing %d required column(s): %s',
        what,
        length(miss),
        paste(miss, collapse = ', ')
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

# Write-then-rename so a killed job never leaves a half-written file
f_save_atomic <- function(x, path) {
  tmp <- paste0(path, '.tmp')
  saveRDS(x, tmp)
  if (file.exists(path)) {
    file.remove(path)
  }
  file.rename(tmp, path)
}

# ---- Result cache (used by the worked example, chapters 9-12) ------------
# Short hash of a set of files. The worked example keys its cache directory on its settings, its build
# steps and this library, so changing any of them starts a new, empty cache.
f_cache_key <- function(files) {
  stopifnot(all(file.exists(files)))
  tmp <- tempfile()
  on.exit(unlink(tmp))
  writeLines(unname(tools::md5sum(files)), tmp)
  substr(unname(tools::md5sum(tmp)), 1, 12)
}

# Return the object saved as <dir>/<name>.rds; if absent, evaluate `expr`, save the result and return it.
# `expr` is a promise: it is evaluated (in the caller's environment) only when the file is missing, so the
# code that builds a result and the code that reuses it are the same call.
f_cache <- function(name, expr, dir = cache_dir) {
  path <- file.path(dir, paste0(name, '.rds'))
  if (file.exists(path)) {
    return(readRDS(path))
  }
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  f_log('cache: building ', name)
  x <- expr
  f_save_atomic(x, path)
  x
}

# ---- Small-cell-safe formatting (suppress counts 1..min_cell-1; optional) --
f_is_supp <- function(n) !is.na(n) & n > 0 & n < i_study$min_cell

f_fmt_n <- function(n) {
  ifelse(
    f_is_supp(n),
    paste0('<', i_study$min_cell),
    formatC(n, format = 'd', big.mark = ',')
  )
}

f_fmt_npct <- function(n, N, digits = 1) {
  ifelse(
    f_is_supp(n),
    paste0('<', i_study$min_cell),
    sprintf(
      '%s (%s%%)',
      formatC(n, format = 'd', big.mark = ','),
      formatC(100 * n / N, format = 'f', digits = digits)
    )
  )
}

f_fmt_msd <- function(x, digits = 2) {
  sprintf(
    '%s (%s)',
    formatC(mean(x, na.rm = TRUE), format = 'f', digits = digits),
    formatC(sd(x, na.rm = TRUE), format = 'f', digits = digits)
  )
}

# proportion-scale estimate + CI -> "x.x% (lo, hi)"
f_fmt_pct_ci <- function(est, lo, hi, digits = 1) {
  f <- function(z) formatC(100 * z, format = 'f', digits = digits)
  sprintf('%s%% (%s, %s)', f(est), f(lo), f(hi))
}

# ratio-scale estimate + CI (as percent, e.g. relative risk reduction) -> same format
f_fmt_num_ci <- function(est, lo, hi, digits = 1) {
  f <- function(z) formatC(z, format = 'f', digits = digits)
  sprintf('%s (%s, %s)', f(est), f(lo), f(hi))
}

# Mann-Whitney AUC (no extra package)
f_auc <- function(y, p) {
  n1 <- sum(y == 1)
  n0 <- sum(y == 0)
  if (n1 == 0 || n0 == 0) {
    return(NA_real_)
  }
  r <- rank(p)
  (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

# =============================================================================
# 2. Clone
# =============================================================================

# =============================================================================
# clone.R -- clone step of clone-censor-weight
#
# One row per eligible person per strategy (the "clone"). Follow-up ends at the
# first of: outcome, death, artificial censoring (strategy deviation), or
# administrative end / analysis horizon.
#
# Same-day ties (tie_rule = 'event_first', default):
#     outcome > death > artificial censor > administrative end
# 'art_first' gives artificial censoring priority over death (legacy behavior
# when treatment initiation and death share a day). The number of ties is returned as
# attr(., 'tie_diag') so the choice can be reviewed.
#
# Flags (mutually exclusive, sum to 1): event, cens_death, cens_art, cens_end
#   For outcome == 't_death', death IS the event and cens_death is always 0.
# =============================================================================

f_clone <- function(
  x,
  outcome,
  type,
  grace = NA_real_,
  horizon = i_study$horizon,
  tie_rule = i_study$tie_rule
) {
  stopifnot(
    tie_rule %in% c('event_first', 'art_first'),
    type %in% c('natural', 'never', 'deadline')
  )

  d <- data.table::copy(data.table::as.data.table(x))
  f_check_cols(
    d,
    c('id', 't_end', 't_death', 't_trt', outcome),
    'baseline cohort'
  )

  # Inf = "never happened" is legal; NA is not
  for (v in unique(c(outcome, 't_end', 't_death', 't_trt'))) {
    if (anyNA(d[[v]])) {
      stop('NA in event-time column ', v, '; recode to Inf', call. = FALSE)
    }
  }
  if (any(d$t_trt < 0)) {
    warning('t_trt < 0 present (treatment before time zero?)')
  }

  d[, t_outc := as.numeric(get(outcome))]
  d[, t_adm := pmin(as.numeric(t_end), horizon)]
  d[,
    t_art := switch(
      type,
      natural = Inf,
      never = as.numeric(t_trt),
      deadline = data.table::fifelse(
        as.numeric(t_trt) > grace,
        as.numeric(grace),
        Inf
      )
    )
  ]

  d[, time := pmin(t_outc, t_death, t_adm, t_art)]
  if (any(!is.finite(d$time)) || any(d$time < 0)) {
    stop(
      'Non-finite or negative follow-up time; check t_end / t_death',
      call. = FALSE
    )
  }

  # Zero-follow-up clones have no at-risk interval and would silently drop out of ONE arm only (e.g. treated on
  # day 0: censored at day 0 in the never-treated clone, yet present in the treated clone). Exclude them when
  # defining eligibility (event times >= 1 day after time zero); this stop is the safety net.
  # Set i_study$allow_time0 = TRUE to override.
  n0 <- sum(d$time == 0)
  if (n0 > 0L && !isTRUE(i_study$allow_time0)) {
    stop(
      sprintf(
        '%d clone(s) have zero follow-up (event, death, treatment or end at time 0) for outcome %s / type %s. ',
        n0,
        outcome,
        type
      ),
      'Fix the cohort build (event times must be >= 1 day after time zero) or set i_study$allow_time0 = TRUE.',
      call. = FALSE
    )
  }

  d[, event := as.integer(t_outc == time)]
  if (tie_rule == 'event_first') {
    d[, cens_death := as.integer(event == 0L & t_death == time)]
    d[, cens_art := as.integer(event == 0L & cens_death == 0L & t_art == time)]
  } else {
    d[, cens_art := as.integer(event == 0L & t_art == time)]
    d[,
      cens_death := as.integer(event == 0L & cens_art == 0L & t_death == time)
    ]
  }
  d[, cens_end := as.integer(event == 0L & cens_death == 0L & cens_art == 0L)]
  stopifnot(all(d$event + d$cens_death + d$cens_art + d$cens_end == 1L))

  tie <- d[, .(
    n_clones = .N,
    time0 = sum(time == 0),
    tie_event_art = sum(t_outc == time & t_art == time),
    tie_event_death = if (outcome == 't_death') {
      0L
    } else {
      sum(t_outc == time & t_death == time)
    },
    tie_death_art = sum(t_death == time & t_art == time & t_outc != time),
    tie_event_end = sum(t_outc == time & t_adm == time)
  )]
  data.table::setattr(d, 'tie_diag', tie)
  d[]
}

# =============================================================================
# 3. Panel
# =============================================================================

# =============================================================================
# panel.R -- expand clones to discrete-time person-clone-interval records
#
# Interval convention (inclusive days):
#   interval k covers days t_int_srt..t_int_end; width = end - srt + 1
#   observed exposure  ptime = min(end, time) - (srt - 1)
#   midpoint           t_mid = (srt + end) / 2
# A (0,0) bookkeeping row is optionally carried (is_baseline = TRUE) ONLY so that
# Table 1 can read day-0 covariates. It is dropped before any model fit.
# =============================================================================

# Interval grid for one strategy.
#   deadline: 30-d intervals to (grace - final_window), one wide interval ending at
#             `grace`, then 30-d intervals to the horizon.
#   other   : uniform 30-d intervals.
f_grid <- function(
  type,
  grace = NA,
  final_window = NA,
  interval = i_study$interval,
  horizon = i_study$horizon
) {
  stopifnot(horizon %% interval == 0)
  if (type == 'deadline') {
    stopifnot(
      !is.na(grace),
      !is.na(final_window),
      grace %% interval == 0,
      final_window > 0,
      final_window <= grace,
      (grace - final_window) %% interval == 0,
      grace < horizon
    )
    pre <- if (grace - final_window >= interval) {
      seq(interval, grace - final_window, by = interval)
    } else {
      numeric(0)
    }
    ends <- c(pre, grace, seq(grace + interval, horizon, by = interval))
  } else {
    ends <- seq(interval, horizon, by = interval)
  }
  ends <- sort(unique(ends))
  srt <- c(1, utils::head(ends, -1) + 1)
  data.table::data.table(
    t_int_srt = c(0, srt),
    t_int_end = c(0, ends),
    is_baseline = c(TRUE, rep(FALSE, length(ends)))
  )
}

# clones : output of f_clone()
# keep   : extra person-level columns to carry (baseline covariates etc.)
# tv     : optional time-varying panel (data.table keyed by id, t_int_srt, t_int_srt_dt)
# tv_vars: columns to take from `tv`
# row_filter: optional function(pnl) -> pnl, applied BEFORE the tv join (cheap landmark extraction)
# Time-varying covariates are joined on day l_k (t_int_srt). The tv panel must be built so the value for
# day l_k uses only measurements made by day l_k - 1 (convention fixed 2026-12-05; enforced once a
# time-varying DGP exists).
f_panel <- function(
  clones,
  grid,
  keep = character(0),
  tv = NULL,
  tv_vars = character(0),
  row_filter = NULL
) {
  core <- c(
    'id',
    'dt_index',
    'time',
    'event',
    'cens_art',
    'cens_death',
    'cens_end',
    't_death',
    't_end',
    't_trt'
  )
  keep <- unique(c(core, keep))
  f_check_cols(clones, keep, 'clone data')
  id <- clones[, ..keep]

  n <- nrow(id)
  g <- nrow(grid)
  pnl <- id[rep(seq_len(n), each = g)]
  pnl[, `:=`(
    t_int_srt = rep(grid$t_int_srt, times = n),
    t_int_end = rep(grid$t_int_end, times = n),
    is_baseline = rep(grid$is_baseline, times = n)
  )]
  pnl <- pnl[time >= t_int_srt] # at risk at interval start

  pnl[, `:=`(
    t_mid = (t_int_srt + t_int_end) / 2,
    ptime = data.table::fifelse(
      is_baseline,
      NA_real_,
      pmin(t_int_end, time) - (t_int_srt - 1)
    ),
    int_event = as.integer(event == 1L & time <= t_int_end),
    int_art = as.integer(cens_art == 1L & time <= t_int_end),
    int_death = as.integer(cens_death == 1L & time <= t_int_end),
    int_end = as.integer(cens_end == 1L & time <= t_int_end),
    t_int_srt_dt = dt_index + t_int_srt
  )]

  if (!is.null(row_filter)) {
    pnl <- row_filter(pnl)
  }

  if (!is.null(tv) && length(tv_vars)) {
    k <- c('id', 't_int_srt', 't_int_srt_dt')
    f_check_cols(tv, c(k, tv_vars), 'time-varying panel')
    tvk <- unique(c(k, tv_vars))
    tv2 <- tv[, ..tvk]
    if (anyDuplicated(tv2, by = k)) {
      stop('time-varying panel has duplicate keys', call. = FALSE)
    }
    n0 <- nrow(pnl)
    pnl <- merge(pnl, tv2, by = k, all.x = TRUE, sort = FALSE)
    stopifnot(nrow(pnl) == n0)
  }

  data.table::setorder(pnl, id, t_int_srt)
  pnl[]
}

# Invariants every valid panel must satisfy. Stops on failure; returns a 1-row summary.
#  (1) per clone, sum(ptime) == time  (no follow-up lost or double counted)
#  (2) per clone, interval event/censor flags sum to the clone-level flags
#  (3) baseline (0,0) rows carry no events;
#      clones with time == 0 would violate this; they are counted in the summary, and any flag on a
#      baseline row stops.
f_panel_checks <- function(pnl, clones) {
  real <- pnl[is_baseline == FALSE]
  per <- real[,
    .(
      ptime_sum = sum(ptime),
      ev = sum(int_event),
      ca = sum(int_art),
      cd = sum(int_death),
      ce = sum(int_end)
    ),
    by = id
  ]
  chk <- merge(
    clones[
      time >= 1,
      .(id, time, event, cens_art, cens_death, cens_end)
    ],
    per,
    by = 'id',
    all.x = TRUE
  )
  ok <- chk[,
    all(!is.na(ptime_sum)) &&
      all(ptime_sum == time) &&
      all(ev == event) &&
      all(ca == cens_art) &&
      all(cd == cens_death) &&
      all(ce == cens_end)
  ]
  if (!isTRUE(ok)) {
    stop(
      'Panel invariants violated (exposure/flags do not reconcile to clones)',
      call. = FALSE
    )
  }
  base_flags <- if ('is_baseline' %in% names(pnl)) {
    pnl[is_baseline == TRUE, sum(int_event + int_art + int_death + int_end)]
  } else {
    NA_integer_
  }
  if (!is.na(base_flags) && base_flags > 0) {
    stop(
      sprintf(
        'Panel invariants violated: %d end-of-follow-up flag(s) on baseline (0,0) rows ',
        base_flags
      ),
      '(a clone with zero follow-up, or a grid without its bookkeeping row)',
      call. = FALSE
    )
  }
  data.table::data.table(
    n_clones = nrow(clones),
    n_clones_time0 = sum(clones$time == 0),
    n_rows = nrow(real),
    baseline_row_flags = base_flags
  )
}

# =============================================================================
# 4. Estimator
# =============================================================================

# =============================================================================
# estimator.R -- weights, cause-specific outcome models, standardized CIF
#
# Design, per strategy-outcome panel:
#   1. Artificial-censoring weights (IPCW)
#        deadline : ONE binary model at the final grace interval (cloglog, no
#                   time spline/offset). Unstabilized. Weight starts on day g+1
#                   (lagged cumulative product) and then stays fixed. Earlier
#                   initiators keep weight 1.
#        never    : pooled Poisson (piecewise-exponential) initiation model with
#                   log(observed exposure) offset and spline in interval midpoint;
#                   stabilized (numerator: spline and offset, no covariates).
#                   Legacy form applies the through-interval weight to the same
#                   interval (lag_wt = FALSE); lag_wt = TRUE is the sensitivity.
#        natural  : none.
#   2. Optionally truncate weights at the `trunc` quantile of retained rows
#      (re-estimated in every bootstrap replicate). The default, trunc = 1, applies
#      no cap; a cap is a sensitivity analysis (e.g. trunc = 0.999).
#   3. Weighted Poisson/log rate models with offset log(ptime):
#        primary outcome and death before the outcome.
#        All-cause death panel: one model.
#   4. Regression standardization to the FULL baseline cohort (std_pop) in every
#      arm. Aalen-Johansen-type accumulation from piecewise-constant cause-specific rates; net (death-censored) risk from
#      the same outcome rates.
# =============================================================================

# ---- design matrix --------------------------------------------------------------
# Columns: intercept, [ns1..nsK of t_mid], vars.  `d` must be a data.table.
f_make_X <- function(d, tk, bk, vars = character(0), use_time = TRUE) {
  n <- nrow(d)
  X <- matrix(1, n, 1, dimnames = list(NULL, '(Intercept)'))
  if (use_time) {
    Xs <- splines::ns(d$t_mid, knots = tk, Boundary.knots = bk)
    Xs <- matrix(
      as.numeric(Xs),
      nrow = n,
      dimnames = list(NULL, paste0('ns', seq_len(ncol(Xs))))
    )
    X <- cbind(X, Xs)
  }
  if (length(vars)) {
    X <- cbind(X, as.matrix(d[, vars, with = FALSE]))
  }
  X
}

# ---- GLM wrapper (fastglm) with diagnostics ---------------------------------------
# LDLT Cholesky (fastglm method 3), which falls back to pivoted QR when the design is singular.
f_fit_glm <- function(X, y, family, weights, offset = NULL) {
  if (is.null(offset)) {
    offset <- rep(0, length(y))
  }
  fit <- fastglm::fastglm(
    x = X,
    y = as.numeric(y),
    family = family,
    weights = weights,
    offset = offset,
    method = 3
  )
  fit$cols <- colnames(X)
  fit$conv_ok <- isTRUE(fit$converged)
  fit$rank_ok <- fit$rank == ncol(X)
  fit$aliased <- colnames(X)[is.na(fit$coefficients)]
  fit
}

f_tidy <- function(fit) {
  b <- fit$coefficients
  se <- fit$se
  z <- b / se
  data.table::data.table(
    term = fit$cols,
    estimate = b,
    std.error = se,
    z = z,
    p.value = 2 * stats::pnorm(abs(z), lower.tail = FALSE)
  )
}

f_wt_summary <- function(w) {
  q <- stats::quantile(
    w,
    c(0, .01, .25, .5, .75, .99, 1),
    na.rm = TRUE,
    names = FALSE
  )
  data.table::data.table(
    n = length(w),
    mean = mean(w),
    sd = stats::sd(w),
    min = q[1],
    p01 = q[2],
    p25 = q[3],
    median = q[4],
    p75 = q[5],
    p99 = q[6],
    max = q[7],
    ess = sum(w)^2 / sum(w^2),
    n_nonfinite = sum(!is.finite(w))
  )
}

# ---- IPCW: deadline strategies -------------------------------------------------------
# Decision risk set: untreated immediately before the final interval,
# alive / event-free / observed at the deadline g, and either initiated in the final
# interval or still untreated (and so artificially censored) at g.
# Rows of the decision interval for a deadline strategy.
#   require_untreated = TRUE : the DECISION SET: untreated before the final interval, alive / event-free /
#                              observed at the deadline, and either initiated in the window or still untreated
#                              (artificially censored at g). This is the censoring model's risk set.
#   require_untreated = FALSE: the TARGET set: everyone alive / event-free / observed at the deadline irrespective of
#                              when (or whether) they initiated = the population the day-361 pseudo-population is
#                              supposed to represent.
f_decision_rows <- function(dta, g, require_untreated = TRUE) {
  last_start <- unique(dta[t_int_end == g, t_int_srt])
  if (length(last_start) != 1L) {
    stop(
      'Deadline model needs exactly one interval ending at the deadline',
      call. = FALSE
    )
  }
  keep <- dta$t_int_srt == last_start &
    dta$t_int_end == g &
    dta$t_death > g &
    dta$t_end > g &
    (dta$time > g | (dta$time == g & dta$cens_art == 1L))
  if (require_untreated) {
    keep <- keep & dta$t_trt >= last_start
  }
  attr(keep, 'last_start') <- last_start
  keep
}

f_ipcw_deadline <- function(dta, g, ipw_vars, tk, bk) {
  keep <- f_decision_rows(dta, g, TRUE)
  last_start <- attr(keep, 'last_start')

  dta[, row_id := .I]
  d_cens <- dta[as.logical(keep)]
  d_cens[, noinit := as.integer(t_trt > g)]
  if (nrow(d_cens) == 0L || data.table::uniqueN(d_cens$noinit) != 2L) {
    stop(
      'Deadline model needs both recent initiators and deadline-censored clones',
      call. = FALSE
    )
  }

  fit <- f_fit_glm(
    f_make_X(d_cens, tk, bk, ipw_vars, use_time = FALSE),
    y = d_cens$noinit,
    family = stats::binomial(link = 'cloglog'),
    weights = d_cens$bb
  )

  dta[, p_den := 1]
  dta[d_cens$row_id, p_den := 1 - fit$fitted.values] # P(initiate | covariates), decision rows only
  dta[, cum_den := cumprod(p_den), by = id]
  # lag by one interval: update applies from day g+1, not to exposure inside the window
  dta[,
    w_raw_start := 1 / data.table::shift(cum_den, 1L, fill = 1),
    by = id
  ]
  dta[, w_raw_end := w_raw_start]
  dta[, c('row_id', 'cum_den', 'p_den') := NULL]

  list(
    fit = fit,
    info = list(
      window_start = last_start,
      deadline = g,
      n_model = nrow(d_cens),
      n_initiated = sum(d_cens$noinit == 0L),
      n_censored = sum(d_cens$noinit == 1L)
    ),
    # y = 1: censored for failing to initiate; q = model-predicted P(y = 1)
    pred = data.table::data.table(y = d_cens$noinit, q = fit$fitted.values)
  )
}

# ---- IPCW: "never treated" strategy ------------------------------------------------------
# Records are cut short by initiation, the outcome or death, so the initiation model is a Poisson rate with
# offset log(ptime): the exact likelihood for piecewise-constant hazards. A binomial cloglog model is
# designed for grouped times, with censoring at interval ends; it is kept (family = 'cloglog') only for comparisons.
f_ipcw_pooled <- function(dta, ipw_vars, tk, bk, family = c('poisson', 'cloglog')) {
  family <- match.arg(family)
  fam <- if (family == 'poisson') {
    stats::poisson(link = 'log')
  } else {
    stats::binomial(link = 'cloglog')
  }
  fit_den <- f_fit_glm(
    f_make_X(dta, tk, bk, ipw_vars),
    dta$int_art,
    fam,
    dta$bb,
    log(dta$ptime)
  )
  fit_num <- f_fit_glm(
    f_make_X(dta, tk, bk, character(0)),
    dta$int_art,
    fam,
    dta$bb,
    log(dta$ptime)
  )
  # probability of not initiating over the record's observed exposure: exp(-rate * ptime) in both forms
  if (family == 'poisson') {
    dta[, p_den := exp(-fit_den$fitted.values)]
    dta[, p_num := exp(-fit_num$fitted.values)]
  } else {
    dta[, p_den := 1 - fit_den$fitted.values]
    dta[, p_num := 1 - fit_num$fitted.values]
  }
  dta[, w_raw_end := cumprod(p_num) / cumprod(p_den), by = id]
  dta[,
    w_raw_start := data.table::shift(w_raw_end, 1L, fill = 1),
    by = id
  ]
  list(
    fit = fit_den,
    fit_num = fit_num,
    info = list(n_rows = nrow(dta), n_dev = sum(dta$int_art)),
    # y = 1: artificially censored in the interval; q = model-predicted P(y = 1)
    pred = data.table::data.table(y = dta$int_art, q = 1 - dta$p_den)
  )
}

# ---- standardized cumulative incidence ----------------------------------
# fit_d / fit_m : Poisson rate models (outcome, death before outcome; fit_m NULL for death panel)
# pop           : data.table of baseline covariates (one row per person) in om_vars
# bb_pop        : bootstrap weights for pop (all 1 for point estimate)
# grid          : data.table(t_int_srt, t_int_end, t_mid, width), ordered
f_cif_std <- function(fit_d, fit_m, pop, om_vars, bb_pop, grid, tk, bk) {
  Xg <- f_make_X(grid, tk, bk, character(0))
  nt <- ncol(Xg)
  n <- nrow(pop)
  k <- nrow(grid)
  Xp <- if (length(om_vars)) {
    as.matrix(pop[, om_vars, with = FALSE])
  } else {
    matrix(0, n, 0)
  }

  lin <- function(fit) {
    b <- fit$coefficients
    b[is.na(b)] <- 0 # aliased terms contribute nothing
    list(
      time = as.numeric(Xg %*% b[seq_len(nt)]),
      cov = if (length(om_vars)) {
        as.numeric(Xp %*% b[nt + seq_along(om_vars)])
      } else {
        rep(0, n)
      }
    )
  }
  ld_ <- lin(fit_d)
  lm_ <- if (!is.null(fit_m)) lin(fit_m) else NULL

  S <- rep(1, n)
  Fd <- rep(0, n)
  Fm <- rep(0, n)
  Hd <- rep(0, n)
  out <- matrix(
    NA_real_,
    k,
    4,
    dimnames = list(NULL, c('risk_cif', 'risk_net', 'risk_death', 'survival'))
  )
  sw <- sum(bb_pop)
  for (j in seq_len(k)) {
    w <- grid$width[j]
    ld <- exp(ld_$time[j] + ld_$cov)
    lmm <- if (is.null(lm_)) 0 else exp(lm_$time[j] + lm_$cov)
    lt <- ld + lmm
    frac <- ifelse(lt > 0, -expm1(-lt * w) / lt, 0) # (1 - exp(-Lambda w)) / Lambda
    Fd <- Fd + S * ld * frac # event-free-at-start x conditional interval prob
    Fm <- Fm + S * lmm * frac
    S <- S * exp(-lt * w)
    Hd <- Hd + ld * w
    out[j, ] <- c(
      sum(bb_pop * Fd) / sw,
      sum(bb_pop * (-expm1(-Hd))) / sw,
      sum(bb_pop * Fm) / sw,
      sum(bb_pop * S) / sw
    )
  }
  risk <- data.table::as.data.table(out)
  risk[, `:=`(
    t_int_srt = grid$t_int_srt,
    t_int_end = grid$t_int_end,
    t_mid = grid$t_mid
  )]
  if (is.null(fit_m)) {
    risk[, `:=`(risk_net = risk_cif, risk_death = NA_real_)]
  } # all-cause death panel
  base <- data.table::data.table(
    risk_cif = 0,
    risk_net = 0,
    risk_death = if (is.null(fit_m)) NA_real_ else 0,
    survival = 1,
    t_int_srt = 0,
    t_int_end = 0,
    t_mid = 0
  )
  risk <- rbind(base, risk, use.names = TRUE)
  data.table::setcolorder(
    risk,
    c(
      't_int_srt',
      't_int_end',
      't_mid',
      'risk_cif',
      'risk_net',
      'risk_death',
      'survival'
    )
  )
  risk[]
}

# ---- main entry point ---------------------------------------------------------------------------
# file   : panel .rds written by f_prepare_panels()
# spec   : list(strategy, type, grace, final_window, outcome); final_window is required for deadline
#          strategies (the prediction grid is checked against f_grid())
# om_vars: outcome-model covariates (baseline only). character(0) -> unadjusted.
# ipw_vars: censoring-model covariates; used only if ipcw = TRUE
# std_pop: data.table(id, om_vars) for ALL eligible people
# bb_tab : NULL (point estimate) or data.table(id, bb)
# trunc  : quantile of the retained rows' weights at which weights are capped. 1 (default) = no cap
#          (the cap is the maximum); e.g. 0.999 = cap at the 99.9th percentile, a sensitivity analysis.
#          1 is the library default only: an analysis sets its own rule (i_study$trunc in the worked
#          example) and passes it here, because f_estimate() does not read i_study$trunc
# check  : TRUE (default) stops if an outcome-model covariate changes over a person's records. It only validates
#          the input; f_run_all() switches it off in bootstrap replicates, which reuse a panel already checked.
f_estimate <- function(
  file,
  spec,
  om_vars,
  ipw_vars,
  std_pop,
  bb_tab = NULL,
  ipcw = TRUE,
  lag_wt = FALSE,
  trunc = 1,
  tk = i_spline$tk,
  bk = i_spline$bk,
  keep_weights = FALSE,
  check = TRUE
) {
  type <- spec$type
  outcome <- spec$outcome
  is_death_out <- identical(outcome, 't_death')

  # 1. load + validate -----------------------------------------------------------
  need <- unique(c(
    'id',
    't_int_srt',
    't_int_end',
    't_mid',
    'ptime',
    'time',
    'event',
    'cens_art',
    'cens_death',
    'cens_end',
    'int_event',
    'int_art',
    'int_death',
    't_death',
    't_end',
    't_trt',
    om_vars,
    if (ipcw) ipw_vars
  ))
  dta <- data.table::as.data.table(readRDS(file))
  f_check_cols(dta, c('is_baseline', need), basename(file))
  dta <- dta[is_baseline == FALSE, ..need] # (0,0) bookkeeping row never enters a fit
  na_cols <- names(which(unlist(dta[, lapply(.SD, anyNA)])))
  if (length(na_cols)) {
    stop(
      'NA in model columns: ',
      paste(na_cols, collapse = ', '),
      call. = FALSE
    )
  }
  if (check && length(om_vars)) {
    # standardization needs baseline-only covariates
    chg <- dta[,
      lapply(.SD, data.table::uniqueN),
      by = id,
      .SDcols = om_vars
    ][, lapply(.SD, max), .SDcols = om_vars]
    if (any(unlist(chg) > 1L)) {
      stop(
        'om_vars vary within person: ',
        paste(names(chg)[unlist(chg) > 1L], collapse = ', '),
        call. = FALSE
      )
    }
  }

  # 2. Bayesian bootstrap weight ------------------------------------------------------
  if (is.null(bb_tab)) {
    dta[, bb := 1]
    bb_pop <- rep(1, nrow(std_pop))
  } else {
    dta[, bb := bb_tab$bb[match(id, bb_tab$id)]]
    bb_pop <- bb_tab$bb[match(std_pop$id, bb_tab$id)]
    if (anyNA(dta$bb) || anyNA(bb_pop)) {
      stop('bootstrap weights missing for some people', call. = FALSE)
    }
  }
  data.table::setkey(dta, id, t_int_srt)

  # 3. artificial-censoring weights -------------------------------------------------------
  dta[, `:=`(w_raw_start = 1, w_raw_end = 1)]
  cens <- NULL
  if (ipcw && type == 'deadline') {
    cens <- f_ipcw_deadline(dta, spec$grace, ipw_vars, tk, bk)
  } else if (ipcw && type == 'never') {
    cens <- f_ipcw_pooled(dta, ipw_vars, tk, bk)
  }

  cap <- NA_real_
  if (ipcw && type != 'natural') {
    use_end <- (type == 'never' && !lag_wt) # legacy: through-interval weight
    w_s <- if (use_end) dta$w_raw_end else dta$w_raw_start
    if (any(!is.finite(w_s))) {
      stop('non-finite IPCW before truncation', call. = FALSE)
    }
    cap <- stats::quantile(w_s, trunc, names = FALSE)
    data.table::set(dta, j = 'w_ipw', value = pmin(w_s, cap))
    data.table::set(dta, j = 'w_start', value = pmin(dta$w_raw_start, cap)) # weight for the population AT RISK at interval start
  } else {
    dta[, `:=`(w_ipw = 1, w_start = 1)]
  }
  dta[, w_all := w_ipw * bb]

  # 4. cause-specific rate models -------------------------------------------------------------
  X <- f_make_X(dta, tk, bk, om_vars)
  fit_d <- f_fit_glm(
    X,
    dta$int_event,
    stats::poisson(link = 'log'),
    dta$w_all,
    log(dta$ptime)
  )
  fit_m <- if (!is_death_out) {
    f_fit_glm(
      X,
      dta$int_death,
      stats::poisson(link = 'log'),
      dta$w_all,
      log(dta$ptime)
    )
  } else {
    NULL
  }

  # 5. standardize to the full baseline cohort -----------------------------------------------------
  grid <- unique(dta[, .(t_int_srt, t_int_end)])
  data.table::setorder(grid, t_int_srt)
  # The grid comes from the panel. An interval with nobody at risk would be missing from it and silently
  # skipped in the CIF accumulation, so it must equal the strategy's full grid.
  if (type == 'deadline' && (is.null(spec$final_window) || is.na(spec$final_window))) {
    stop('spec$final_window is required for deadline strategies', call. = FALSE)
  }
  g_ref <- f_grid(
    type,
    grace = if (is.null(spec$grace)) NA else spec$grace,
    final_window = if (is.null(spec$final_window)) NA else spec$final_window
  )[is_baseline == FALSE]
  key_pnl <- paste(grid$t_int_srt, grid$t_int_end, sep = '-')
  key_ref <- paste(g_ref$t_int_srt, g_ref$t_int_end, sep = '-')
  if (!identical(key_pnl, key_ref)) {
    miss <- setdiff(key_ref, key_pnl)
    extra <- setdiff(key_pnl, key_ref)
    stop(
      sprintf(
        'Prediction grid from the panel differs from f_grid() for %s (intervals as start-end days). Missing: %s. Extra: %s',
        spec$strategy,
        if (length(miss)) paste(miss, collapse = ', ') else 'none',
        if (length(extra)) paste(extra, collapse = ', ') else 'none'
      ),
      call. = FALSE
    )
  }
  grid[, `:=`(
    t_mid = (t_int_srt + t_int_end) / 2,
    width = t_int_end - (t_int_srt - 1)
  )]
  risk <- f_cif_std(fit_d, fit_m, std_pop, om_vars, bb_pop, grid, tk, bk)

  list(
    spec = spec,
    risk = risk,
    coefs = list(
      outcome = f_tidy(fit_d),
      death = if (!is.null(fit_m)) f_tidy(fit_m) else NULL
    ),
    flags = data.table::data.table(
      outcome_conv = fit_d$conv_ok,
      outcome_rank_ok = fit_d$rank_ok,
      death_conv = if (!is.null(fit_m)) fit_m$conv_ok else NA,
      death_rank_ok = if (!is.null(fit_m)) fit_m$rank_ok else NA,
      aliased = paste(c(fit_d$aliased, fit_m$aliased), collapse = ',')
    ),
    # Censoring-model fits, same layout as `flags`: den = deadline decision model or never-arm denominator,
    # num = never-arm numerator (NA for deadline). NULL when no censoring model is fitted.
    flags_censoring = if (!is.null(cens)) {
      data.table::data.table(
        den_conv = cens$fit$conv_ok,
        den_rank_ok = cens$fit$rank_ok,
        num_conv = if (!is.null(cens$fit_num)) cens$fit_num$conv_ok else NA,
        num_rank_ok = if (!is.null(cens$fit_num)) cens$fit_num$rank_ok else NA,
        aliased = paste(c(cens$fit$aliased, cens$fit_num$aliased), collapse = ',')
      )
    } else {
      NULL
    },
    weights = list(
      cap = cap,
      all = f_wt_summary(dta$w_all),
      ipcw = f_wt_summary(dta$w_ipw),
      panel = if (keep_weights) {
        dta[, .(id, t_int_srt, t_int_end, int_art, w_ipw, w_start, bb)]
      } else {
        NULL
      }
    ),
    censoring = if (!is.null(cens)) {
      list(
        info = cens$info,
        coefs = f_tidy(cens$fit),
        coefs_num = if (!is.null(cens$fit_num)) f_tidy(cens$fit_num) else NULL,
        pred = if (keep_weights) cens$pred else NULL
      )
    } else {
      NULL
    }
  )
}

# =============================================================================
# 5. Bootstrap
# =============================================================================

# =============================================================================
# bootstrap.R -- run every configured (run x strategy x outcome) for ONE
# estimate (point or Bayesian-bootstrap replicate b).
#
# Bayesian bootstrap weights are generated ON THE FLY per replicate
#  replicate b uses set.seed(seed + b), w ~ Exp(1) over the sorted roster, rescaled to sum to N.
# Same weight for a person in every clone/run/outcome in that replicate
# (preserves the dependence between a person's clones). Reproducible
# regardless of how replicates are scheduled across workers.
# =============================================================================

f_bb_tab <- function(ids, b, seed = i_study$seed) {
  set.seed(seed + b)
  w <- stats::rexp(length(ids))
  data.table::data.table(id = ids, bb = w / sum(w) * length(ids))
}

# ctx: list(ids, std_pop, om_vars, ipw_vars, tk, bk, runs, strategies, panel_dir)
# b  : NULL for the point estimate, else integer replicate index
# Returns list(risk = long data.table, diag = list or NULL)
f_run_all <- function(
  b = NULL,
  ctx,
  keep_diag = FALSE,
  on_error = c('stop', 'skip')
) {
  on_error <- match.arg(on_error)
  bb_tab <- if (is.null(b)) NULL else f_bb_tab(ctx$ids, b, ctx$seed)
  risk <- list()
  diag <- list()

  for (i in seq_len(nrow(ctx$runs))) {
    r <- ctx$runs[i, ]
    if (!is.null(b) && b > r$n_boot) {
      next
    } # run has fewer replicates
    for (s in r$strategies[[1]]) {
      for (o in r$outcomes[[1]]) {
        spec <- as.list(ctx$strategies[ctx$strategies$strategy == s, ])
        spec$outcome <- o
        file <- file.path(ctx$panel_dir, sprintf('panel_%s_%s.rds', s, o))
        est <- tryCatch(
          f_estimate(
            file,
            spec,
            # adj = FALSE runs (unadjusted / weights-only) fit the time spline only
            om_vars = if (isFALSE(r$adj)) character(0) else ctx$om_vars,
            ipw_vars = ctx$ipw_vars,
            std_pop = if (!is.null(ctx$std_pop_by_outcome)) {
              ctx$std_pop_by_outcome[[o]]
            } else {
              ctx$std_pop
            },
            bb_tab = bb_tab,
            ipcw = r$ipcw,
            lag_wt = r$lag_wt,
            trunc = r$trunc,
            tk = ctx$tk,
            bk = ctx$bk,
            keep_weights = keep_diag && o == 't_outcome',
            check = is.null(b)
          ),
          error = function(e) {
            if (on_error == 'stop') {
              stop(
                sprintf(
                  '[%s | %s | %s] %s',
                  r$run_id,
                  s,
                  o,
                  conditionMessage(e)
                ),
                call. = FALSE
              )
            }
            f_log(
              'FAILED ',
              r$run_id,
              ' | ',
              s,
              ' | ',
              o,
              ' | rep ',
              b,
              ': ',
              conditionMessage(e)
            )
            NULL
          }
        )
        if (is.null(est)) {
          next
        }
        est$risk[, `:=`(run_id = r$run_id, strategy = s, outcome = o)]
        risk[[length(risk) + 1L]] <- est$risk
        if (keep_diag) {
          est$risk <- NULL
          diag[[paste(r$run_id, s, o, sep = '|')]] <- c(
            list(run_id = r$run_id, strategy = s, outcome = o),
            est
          )
        }
      }
    }
  }
  list(risk = data.table::rbindlist(risk), diag = if (keep_diag) diag else NULL)
}

# Checkpoint path: one file per run x replicate, so adding/rerunning a run never
# collides with completed ones.
f_ckpt_path <- function(ckpt_dir, run_id, b) {
  file.path(ckpt_dir, sprintf('bb_%s_%04d.rds', run_id, b))
}

# One bootstrap replicate -> one checkpoint per run (skips completed). Called inside workers.
f_run_rep <- function(b, ctx, ckpt_dir) {
  ran <- FALSE
  for (rid in ctx$runs$run_id) {
    if (b > ctx$runs$n_boot[ctx$runs$run_id == rid]) {
      next
    }
    out <- f_ckpt_path(ckpt_dir, rid, b)
    if (file.exists(out)) {
      next
    }
    ctx1 <- ctx
    ctx1$runs <- ctx$runs[ctx$runs$run_id == rid, ]
    r <- f_run_all(b, ctx1, keep_diag = FALSE, on_error = 'skip')$risk
    if (!nrow(r)) {
      next
    }
    r[, rep := sprintf('bb_%04d', b)]
    f_save_atomic(r, out)
    ran <- TRUE
  }
  ran
}

# Build the context object once (main process); workers receive it by value.
#   std_pop   : data.table(id, <om_vars>) for ALL eligible persons (the standardization population)
#   runs      : tibble(run_id, strategies <list>, outcomes <list>, ipcw, lag_wt, trunc, adj, n_boot)
#   strategies: tibble(strategy, type, grace, final_window)
#   panel_dir : directory holding panel_<strategy>_<outcome>.rds
f_make_ctx <- function(
  std_pop,
  runs,
  strategies,
  panel_dir,
  om_vars,
  ipw_vars,
  tk = i_spline$tk,
  bk = i_spline$bk,
  seed = i_study$seed
) {
  list(
    ids = sort(unique(std_pop$id)),
    std_pop = std_pop,
    om_vars = om_vars,
    ipw_vars = ipw_vars,
    tk = tk,
    bk = bk,
    seed = seed,
    runs = runs,
    strategies = strategies,
    panel_dir = panel_dir
  )
}

# Run replicates 1..B in parallel (PSOCK cluster: works on Windows and Linux). Each replicate writes its own
# checkpoint, so an interrupted job resumes by calling this again. Workers re-source `fun_file` (this file)
# so they carry the same function definitions; the replicate result does not depend on worker scheduling
# because replicate b always uses set.seed(seed + b).
f_run_bootstrap <- function(ctx, B, ckpt_dir, fun_file, workers = 1L) {
  dir.create(ckpt_dir, showWarnings = FALSE, recursive = TRUE)
  reps <- seq_len(B)
  if (workers <= 1L) {
    return(invisible(lapply(reps, f_run_rep, ctx = ctx, ckpt_dir = ckpt_dir)))
  }
  cl <- parallel::makeCluster(workers)
  on.exit(parallel::stopCluster(cl), add = TRUE)
  parallel::clusterExport(cl, 'fun_file', envir = environment())
  # one data.table thread per worker: avoids oversubscribing cores
  parallel::clusterEvalQ(cl, {
    source(fun_file)
    data.table::setDTthreads(1L)
    NULL
  })
  invisible(parallel::parLapplyLB(
    cl,
    reps,
    f_run_rep,
    ctx = ctx,
    ckpt_dir = ckpt_dir
  ))
}

# Read every checkpoint of one run back into one long table
f_read_ckpt <- function(ckpt_dir, run_id) {
  fs <- list.files(
    ckpt_dir,
    pattern = sprintf('^bb_%s_[0-9]+\\.rds$', run_id),
    full.names = TRUE
  )
  data.table::rbindlist(lapply(fs, readRDS))
}

# =============================================================================
# 6. Contrasts
# =============================================================================

# =============================================================================
# contrasts.R -- paired bootstrap contrasts (RD, RR, RRR, NNT) from est_long
#
# est_long columns: run_id, rep ('pe' = point estimate, 'bb_####' = replicate),
#   strategy, outcome, t_int_end, risk_cif, risk_net, risk_death, survival.
# Contrasts pair reference/treated risks WITHIN a replicate (same person weights).
# Intervals are 2.5th/97.5th percentiles of replicate contrasts.
# =============================================================================

# Long table of per-replicate effects: one row per contrast x outcome x time x rep x measure
f_effect_draws <- function(
  est,
  contrasts = i_contrasts,
  measures = c('risk_cif', 'risk_net')
) {
  keys <- c('rep', 'outcome', 't_int_end')
  out <- lapply(seq_len(nrow(contrasts)), function(i) {
    cc <- contrasts[i, ]
    ref <- est[run_id == cc$ref_run & strategy == cc$ref_strategy]
    trt <- est[run_id == cc$trt_run & strategy == cc$trt_strategy]
    if (!nrow(ref) || !nrow(trt)) {
      return(NULL)
    }
    lapply(measures, function(m) {
      mm <- merge(
        ref[, c(keys, m), with = FALSE],
        trt[, c(keys, m), with = FALSE],
        by = keys,
        suffixes = c('_ref', '_trt')
      )
      data.table::setnames(mm, paste0(m, c('_ref', '_trt')), c('ref', 'trt'))
      mm[, `:=`(
        contrast_id = cc$contrast_id,
        measure = sub('^risk_', '', m),
        rd = trt - ref,
        rr = trt / ref
      )]
      mm[, rrr := 1 - rr]
      mm
    }) |>
      data.table::rbindlist()
  })
  data.table::rbindlist(out)
}

# Point estimate + percentile CI for ref, trt, rd, rr, rrr at every time
f_effect_summary <- function(draws) {
  pe <- draws[rep == 'pe']
  bt <- draws[rep != 'pe']
  q <- function(x, p) stats::quantile(x, p, na.rm = TRUE, names = FALSE)
  ci <- bt[,
    .(
      n_rep = .N,
      ref_lo = q(ref, .025),
      ref_hi = q(ref, .975),
      trt_lo = q(trt, .025),
      trt_hi = q(trt, .975),
      rd_lo = q(rd, .025),
      rd_hi = q(rd, .975),
      rr_lo = q(rr, .025),
      rr_hi = q(rr, .975),
      rrr_lo = q(rrr, .025),
      rrr_hi = q(rrr, .975)
    ),
    by = .(contrast_id, measure, outcome, t_int_end)
  ]
  res <- merge(
    pe[, .(contrast_id, measure, outcome, t_int_end, ref, trt, rd, rr, rrr)],
    ci,
    by = c('contrast_id', 'measure', 'outcome', 't_int_end'),
    all.x = TRUE
  )
  # NNT/NNH (point and bounds) only when the RD interval excludes 0; bounds from the RD interval (monotone
  # transform). Otherwise all NA, including the label.
  res[, excl0 := !is.na(rd_lo) & (rd_lo > 0 | rd_hi < 0)]
  res[, `:=`(
    nnt = data.table::fifelse(excl0, 1 / abs(rd), NA_real_),
    nnt_lo = data.table::fifelse(
      excl0,
      1 / pmax(abs(rd_lo), abs(rd_hi)),
      NA_real_
    ),
    nnt_hi = data.table::fifelse(
      excl0,
      1 / pmin(abs(rd_lo), abs(rd_hi)),
      NA_real_
    ),
    nnt_lab = data.table::fifelse(
      excl0,
      data.table::fifelse(rd < 0, 'NNT', 'NNH'),
      NA_character_
    )
  )]
  res[]
}

# Per-replicate CIF at one landmark time, for bootstrap-count sanity checks
f_rep_counts <- function(est) {
  est[
    rep != 'pe',
    .(n_rep = data.table::uniqueN(rep)),
    by = .(run_id, strategy, outcome)
  ]
}

# =============================================================================
# 7. Balance diagnostics
# =============================================================================

# =============================================================================
# balance.R -- weighted summaries and standardized mean differences (SMD)
# SMD denominator = pooled SD of the two groups, sqrt((s1^2 + s0^2)/2),
# computed from the UNWEIGHTED data (Austin 2009) and used for both the
# unweighted and weighted SMD.
# =============================================================================

f_wmean <- function(x, w = NULL) {
  if (is.null(w)) {
    w <- rep(1, length(x))
  }
  ok <- !is.na(x) & !is.na(w)
  sum(x[ok] * w[ok]) / sum(w[ok])
}

# Absolute SMD between group 1 and group 0 (numeric or 0/1 variables)
f_smd <- function(x1, x0, w1 = NULL, w0 = NULL) {
  den <- sqrt((stats::var(x1, na.rm = TRUE) + stats::var(x0, na.rm = TRUE)) / 2)
  if (!is.finite(den) || den == 0) {
    return(NA_real_)
  }
  abs(f_wmean(x1, w1) - f_wmean(x0, w0)) / den
}

# =============================================================================
# CCW-specific balance diagnostics
#
# The target of the artificial-censoring weights is NOT the baseline cohort and NOT the other arm. It is
#   (a) deadline arm, at the decision point: the weighted initiators in the final grace window should look like
#       ALL clones in the decision set (initiators + the clones censored at the deadline);
#   (b) deadline arm after the deadline: the day-361 pseudo-population (early initiators at weight 1 + weighted
#       window initiators) should look like everyone alive / event-free at day 360, whether or not they
#       initiated (the "target set");
#   (c) never-treated arm: in every interval, the weighted clones that remain uncensored should look like the weighted
#       clones at risk at the start of that interval.
# Comparing to the baseline cohort mixes in survivor selection (conditions that raise mortality fall in BOTH arms by the
# same amount), and comparing the arms at day 361 mixes in strategy-specific survival.
# SMDs here are scaled by the SD of the TARGET (unweighted), so the weighted and unweighted values are comparable.
# =============================================================================

# One variable: |weighted mean (pseudo) - mean (target)| / SD(target)
f_smd_target <- function(x, w, tgt, w_tgt = NULL) {
  den <- stats::sd(tgt, na.rm = TRUE)
  if (!is.finite(den) || den == 0) {
    return(NA_real_)
  }
  abs(f_wmean(x, w) - f_wmean(tgt, w_tgt)) / den
}

# Balance table: pseudo = data.table of the pseudo-population rows (with weights `w`), target = data.table of the target rows
# (optionally weighted by `w_tgt`). Returns one row per variable.
f_balance_target <- function(pseudo, w, target, vars, w_tgt = NULL) {
  data.table::rbindlist(lapply(vars, function(v) {
    x <- as.numeric(pseudo[[v]])
    t <- as.numeric(target[[v]])
    data.table::data.table(
      var = v,
      mean_target = f_wmean(t, w_tgt),
      mean_pseudo_w = f_wmean(x, w),
      mean_pseudo_unw = mean(x, na.rm = TRUE),
      smd_unw = f_smd_target(x, NULL, t, w_tgt),
      smd_w = f_smd_target(x, w, t, w_tgt)
    )
  }))
}

# Interval-wise censoring balance for a "never" (never-treated) panel.
# dta: model panel rows with covariates at interval start (is_baseline already dropped) and columns
#      t_int_srt, int_art (censored in the interval), w_ipw (through-interval weight), w_start (weight at interval start).
# Pooled: weighted uncensored rows vs weighted at-risk rows, stacked over intervals with >= min_n rows at risk.
# Also returns the worst single-interval SMD per variable.
f_balance_never <- function(dta, vars, min_n = 500L) {
  ks <- dta[, .N, by = t_int_srt][N >= min_n, t_int_srt]
  d <- dta[t_int_srt %in% ks]
  unc <- d[int_art == 0L]
  pooled <- data.table::rbindlist(lapply(vars, function(v) {
    t <- as.numeric(d[[v]])
    den <- stats::sd(t)
    tgt_m <- f_wmean(t, d$w_start)
    data.table::data.table(
      var = v,
      smd_unw = if (den > 0) abs(mean(unc[[v]]) - mean(t)) / den else NA_real_,
      smd_w = if (den > 0) {
        abs(f_wmean(as.numeric(unc[[v]]), unc$w_ipw) - tgt_m) / den
      } else {
        NA_real_
      }
    )
  }))
  worst <- data.table::rbindlist(lapply(vars, function(v) {
    per <- d[,
      {
        t <- as.numeric(get(v))
        den <- stats::sd(t)
        u <- int_art == 0L
        .(
          smd_w = if (den > 0) {
            abs(f_wmean(t[u], w_ipw[u]) - f_wmean(t, w_start)) / den
          } else {
            NA_real_
          }
        )
      },
      by = t_int_srt
    ]
    data.table::data.table(
      var = v,
      max_interval_smd_w = suppressWarnings(max(per$smd_w, na.rm = TRUE))
    )
  }))
  merge(pooled, worst, by = 'var', sort = FALSE)
}

# Summary line for a balance table
f_balance_summary <- function(tab, label, thr = 0.1) {
  data.table::data.table(
    comparison = label,
    n_vars = sum(!is.na(tab$smd_w)),
    n_gt_thr_unw = sum(tab$smd_unw > thr, na.rm = TRUE),
    n_gt_thr_w = sum(tab$smd_w > thr, na.rm = TRUE),
    max_smd_unw = max(tab$smd_unw, na.rm = TRUE),
    max_smd_w = max(tab$smd_w, na.rm = TRUE)
  )
}

# =============================================================================
# 8. Simulation: data-generating process with a KNOWN truth
# =============================================================================

# Times are in days; treatment initiation is a latent time observed only if the person is alive.
#   measured   : L1 ~ Bernoulli(.4) (frailty-like), age ~ N(0,1);   unmeasured: U ~ N(0,1)
#   treatment:   constant hazard  rv  = exp(a0 + aL*L1 + aA*age + aU*U)
#   outcome    : hazard lam = exp(d0 + dL*L1 + dA*age + dU*U) * exp(psi_d * 1[t > T_v])
#   death      : hazard mu  = exp(m0 + mL*L1 + mA*age + mU*U) * exp(psi_m * 1[t > T_v])
# psi_* = log hazard ratio after treatment initiation. Non-zero U coefficients create unmeasured confounding.

# Piecewise-constant hazard that switches by `mult` at Tv: invert the cumulative hazard at Exp(1) draw E
f_inv_t <- function(E, r0, mult, Tv) {
  ifelse(E <= r0 * Tv, E / r0, Tv + (E - r0 * Tv) / (r0 * mult))
}

f_draw_cov <- function(n) {
  data.frame(L1 = rbinom(n, 1, .4), age = rnorm(n), U = rnorm(n))
}

# Truth by Monte Carlo (n people from the same population) under the strategies the pipeline targets:
#   never           : T_v = Inf
#   deadline_end    : T* = min(T_v, grace). THE ESTIMAND THE CODE IMPLEMENTS: clones are uncensored and untreated
#                     until `grace`; weights represent clones censored at the deadline by window initiators only AFTER grace.
#   deadline_window : natural time if T_v <= grace - final_window, else natural hazard truncated to the final window
#   deadline_any    : T_v drawn from its natural distribution conditional on T_v <= grace
# window/any are for comparison only: "initiate by day `grace`" does not identify WHEN late initiators start treatment.
f_sim_truth <- function(
  p,
  n = 4e5,
  H = 1080L,
  grace = 360,
  final_window = 120
) {
  x <- f_draw_cov(n)
  rv <- exp(p$a0 + p$aL * x$L1 + p$aA * x$age + p$aU * x$U)
  lam <- exp(p$d0 + p$dL * x$L1 + p$dA * x$age + p$dU * x$U)
  mu <- exp(p$m0 + p$mL * x$L1 + p$mA * x$age + p$mU * x$U)
  Ed <- rexp(n)
  Em <- rexp(n)
  one <- function(Tv) {
    Td <- ceiling(f_inv_t(Ed, lam, exp(p$psi_d), Tv))
    Tm <- ceiling(f_inv_t(Em, mu, exp(p$psi_m), Tv))
    c(outcome = mean(Td <= Tm & Td <= H), death = mean(Tm <= H)) # CIF of the outcome (death competing) and all-cause death
  }
  u <- runif(n)
  u2 <- runif(n)
  w0 <- grace - final_window
  Tv0 <- rexp(n, rv)
  Tv_end <- pmin(Tv0, grace)
  Tv_any <- -log(1 - u * (1 - exp(-rv * grace))) / rv
  Tv_win <- ifelse(
    Tv0 <= w0,
    Tv0,
    w0 - log(1 - u2 * (1 - exp(-rv * final_window))) / rv
  )
  data.frame(
    strategy = rep(
      c('never', 'deadline_end', 'deadline_window', 'deadline_any'),
      each = 2
    ),
    outcome = rep(c('outcome', 'death'), 4),
    truth = c(one(rep(Inf, n)), one(Tv_end), one(Tv_win), one(Tv_any))
  )
}

# One observational dataset in the schema f_clone() expects (Inf = never happened; NA is not allowed)
#   nco: optional negative-control outcomes, one row each: name, n0, nL, nA, nU. Hazard exp(n0 + nL*L1 + nA*age + nU*U),
#        never affected by treatment, with death competing. Adds one column t_<name> per row.
f_sim_gen <- function(p, n, nco = NULL) {
  x <- f_draw_cov(n)
  rv <- exp(p$a0 + p$aL * x$L1 + p$aA * x$age + p$aU * x$U)
  lam <- exp(p$d0 + p$dL * x$L1 + p$dA * x$age + p$dU * x$U)
  mu <- exp(p$m0 + p$mL * x$L1 + p$mA * x$age + p$mU * x$U)
  Tv <- rexp(n, rv)
  Td <- ceiling(f_inv_t(rexp(n), lam, exp(p$psi_d), Tv))
  Tm <- ceiling(f_inv_t(rexp(n), mu, exp(p$psi_m), Tv))
  Tv <- ceiling(Tv)
  out <- data.table::data.table(
    id = sprintf('S%07d', seq_len(n)),
    dt_index = as.Date('2019-01-01'),
    L1 = x$L1,
    age = x$age,
    t_outcome = ifelse(Td <= Tm, Td, Inf), # outcome only observed if before death
    t_death = Tm,
    t_trt = ifelse(Tv < Tm, Tv, Inf), # treatment only observed if alive (strictly before death)
    t_end = 1500
  ) # administrative end beyond the horizon
  if (!is.null(nco)) {
    f_check_cols(nco, c('name', 'n0', 'nL', 'nA', 'nU'), 'nco')
    # Drawn after everything else, so the same seed gives the same people, treatment, outcome and death times with or
    # without negative controls.
    for (k in seq_len(nrow(nco))) {
      haz <- exp(nco$n0[k] + nco$nL[k] * x$L1 + nco$nA[k] * x$age + nco$nU[k] * x$U)
      Tn <- ceiling(rexp(n) / haz)
      data.table::set(out, j = paste0('t_', nco$name[k]), value = ifelse(Tn <= Tm, Tn, Inf)) # as for t_outcome
    }
  }
  out
}

# Clone -> panel -> invariant check -> save, for every strategy x outcome. Returns the panel-check summary.
#   strategies: tibble(strategy, type, grace, final_window);  panel files are panel_<strategy>_<outcome>.rds
f_prepare_panels <- function(
  d,
  strategies,
  outcomes,
  panel_dir,
  keep = character(0)
) {
  dir.create(panel_dir, showWarnings = FALSE, recursive = TRUE)
  chk <- list()
  for (i in seq_len(nrow(strategies))) {
    for (o in outcomes) {
      st <- strategies[i, ]
      cl <- f_clone(d, outcome = o, type = st$type, grace = st$grace)
      pnl <- f_panel(
        cl,
        f_grid(st$type, st$grace, st$final_window),
        keep = keep
      )
      chk[[length(chk) + 1L]] <- cbind(
        strategy = st$strategy,
        outcome = o,
        f_panel_checks(pnl, cl)
      )
      saveRDS(
        pnl,
        file.path(panel_dir, sprintf('panel_%s_%s.rds', st$strategy, o))
      )
    }
  }
  data.table::rbindlist(chk)
}


# =============================================================================
# 9. Empirical (null-distribution) calibration with negative-control outcomes
# =============================================================================

# ---- empirical (null-distribution) calibration --------------------------------------------------------------------------
# Model (Schuemie et al. 2014 null model): observed logRR_i ~ N(mu, se_i^2 + tau^2) for NCOs whose true RR is 1.
# Calibrated estimate for an outcome of interest: logRR - mu, with variance se^2 + tau^2.
# Written out (not the EmpiricalCalibration package) so every step is auditable; cross-check with
# EmpiricalCalibration::fitNull() / calibrateConfidenceInterval() if you want (VERIFY its API in your version).
# ASSUMPTION that cannot be tested here: the outcome's systematic error is exchangeable with the NCOs' (see the empirical calibration chapter).
# Maximum likelihood. For a given tau, the best mu is a weighted mean, so only tau is searched: first on a grid, then
# refined around the best grid point. tau cannot exceed the range of the estimates. (Until 2026-12-23 a joint search with
# optim() could stop early and still report convergence.)
# se_mu treats tau as known. `converged` is always TRUE; it is kept so that the output format does not change.
f_ec_fit <- function(logrr, se) {
  ok <- is.finite(logrr) & is.finite(se) & se > 0
  logrr <- logrr[ok]
  se <- se[ok]
  if (length(logrr) < 2L) {
    stop('f_ec_fit() needs at least two negative controls with a finite estimate and se > 0', call. = FALSE)
  }
  mu_at <- function(tau) stats::weighted.mean(logrr, 1 / (se^2 + tau^2))
  nll <- function(tau) {
    v <- se^2 + tau^2
    0.5 * sum(log(2 * pi * v) + (logrr - mu_at(tau))^2 / v)
  }
  grid <- seq(0, diff(range(logrr)), length.out = 201L)
  val <- vapply(grid, nll, numeric(1))
  i <- which.min(val)
  tau <- grid[i]
  if (max(grid) > 0) {
    o <- stats::optimize(nll, grid[c(max(1L, i - 1L), min(length(grid), i + 1L))], tol = 1e-8)
    if (o$objective < val[i]) {
      tau <- o$minimum
    }
  }
  list(mu = mu_at(tau), tau = tau, se_mu = sqrt(1 / sum(1 / (se^2 + tau^2))), n = length(logrr), converged = TRUE)
}
f_ec_apply <- function(logrr, se, fit, level = 0.95) {
  se_c <- sqrt(se^2 + fit$tau^2)
  est <- logrr - fit$mu
  z <- stats::qnorm(1 - (1 - level) / 2)
  tibble::tibble(
    rr_cal = exp(est),
    lo_cal = exp(est - z * se_c),
    hi_cal = exp(est + z * se_c),
    se_cal = se_c
  )
}

# Count (or flag) point events (visits, treatments, diagnoses) dated in [index - window, index - 1].
# ev: id, dt.  A record on the index date itself is excluded (it may be the index event).
f_event_window <- function(idx, ev, window_days) {
  i <- data.table::as.data.table(data.table::copy(idx))
  i[, win_start := index_dt - window_days]
  e <- unique(data.table::as.data.table(ev)[, .(id, dt)])
  i[,
    n := e[
      i,
      on = .(id, dt >= win_start, dt < index_dt),
      .N,
      by = .EACHI
    ]$N
  ]
  i[, any := as.integer(n > 0L)]
  i[, win_start := NULL]
  i[]
}


# =============================================================================
# 10. Bias analysis
# =============================================================================

# E-value (VanderWeele and Ding 2017, doi:10.7326/M16-2607, Table 1): the smallest risk ratio that an unmeasured
# confounder would need with both treatment and outcome, given the measured covariates, to explain away an
# observed risk ratio. E = RR + sqrt(RR * (RR - 1)) for RR >= 1; a ratio below 1 is inverted first.
#   rr     : risk ratio(s), here the ratio of the two cumulative incidences at the horizon
#   lo, hi : interval limits. evalue_ci uses the limit closest to 1 and is 1 if the interval includes 1;
#            NA if no limits are given.
f_evalue <- function(rr, lo = NA_real_, hi = NA_real_) {
  if (any(c(rr, lo, hi) <= 0, na.rm = TRUE) || any(lo > hi, na.rm = TRUE)) {
    stop('risk ratios must be positive, with lo <= hi', call. = FALSE)
  }
  e <- function(r) {
    r <- pmax(r, 1 / r)
    r + sqrt(r * (r - 1))
  }
  near <- data.table::fcase(
    lo <= 1 & hi >= 1, 1,
    lo > 1, as.numeric(lo),
    hi < 1, as.numeric(hi),
    default = NA_real_
  )
  data.table::data.table(evalue_est = e(rr), evalue_ci = e(near))
}
