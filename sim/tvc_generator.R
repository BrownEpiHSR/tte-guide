# Simulated data with a time-varying confounder and a known truth. Sourced by sim/mc_tvc.R.
#
# Baseline covariates L1 (0/1) and age as in f_sim_gen(), plus S, an illness episode (0/1) that changes over follow-up.
# S is constant within 30-day blocks. Its value for a block is drawn at the start of the block from its previous value,
# L1, age and (optionally) earlier treatment, so it never depends on anything that happens later.
# Given S, the hazards of initiation, outcome and death are constant within a block, so event times are exact draws.

# aS, dS, mS: log hazard ratios of S for initiation, outcome and death
# psi_d     : log hazard ratio of treatment for the outcome (treatment never affects death directly)
# bA        : effect of earlier treatment on becoming ill (log odds); non-zero = treatment-confounder feedback
f_tvc_par <- function(aS, a0, psi_d = 0, bA = 0, dS = log(5), mS = log(3)) {
  list(
    a0 = a0, aL = -0.4, aA = -0.2, aS = aS, # initiation
    d0 = log(1.3e-4), dL = 0.5, dA = 0.6, dS = dS, # outcome
    m0 = log(4.2e-4), mL = 0.6, mA = 0.5, mS = mS, # death
    s0 = -3.7, sL = 0.5, sA = 0.3, stay = 0.9, bA = bA, # P(become ill) on the logit scale; P(stay ill) per block
    psi_d = psi_d, psi_m = 0
  )
}

# People and all their random numbers, drawn once so that every strategy is applied to the same draws
f_tvc_draw <- function(n, H = 1080, D = 30) {
  K <- H / D
  list(
    n = n, K = K, D = D,
    L1 = rbinom(n, 1, 0.4), age = rnorm(n),
    Ev = rexp(n), Ed = rexp(n), Em = rexp(n),
    u = matrix(runif(n * K), n, K)
  )
}

# Follow everyone to the horizon under a strategy. `assign(Tn)` turns the natural initiation time (Inf until it is
# known) into the initiation time under the strategy.
f_tvc_run <- function(p, x, assign) {
  n <- x$n
  S <- matrix(0L, n, x$K)
  bv <- exp(p$a0 + p$aL * x$L1 + p$aA * x$age)
  bd <- exp(p$d0 + p$dL * x$L1 + p$dA * x$age)
  bm <- exp(p$m0 + p$mL * x$L1 + p$mA * x$age)
  p_on <- function(trt) plogis(p$s0 + p$sL * x$L1 + p$sA * x$age + p$bA * trt)
  # one event type over one block: a = start day, un = untreated days, r = hazard, m = multiplier after initiation
  step <- function(cum, E, r, m, t_ev, a, un) {
    tot <- r * (un + m * (x$D - un))
    hit <- is.infinite(t_ev) & cum + tot >= E
    left <- E - cum
    t_ev[hit] <- (a + ifelse(left <= r * un, left / r, un + (left - r * un) / (r * m)))[hit]
    list(cum = cum + tot, t = t_ev)
  }
  cv <- numeric(n)
  o <- m <- list(cum = numeric(n), t = rep(Inf, n))
  Tn <- rep(Inf, n)
  s <- integer(n)
  for (k in seq_len(x$K)) {
    a <- (k - 1) * x$D
    pr <- if (k == 1) {
      q <- p_on(0)
      q / (q + 1 - p$stay) # long-run prevalence without treatment
    } else {
      ifelse(s == 1L, p$stay, p_on(assign(Tn) <= a))
    }
    s <- as.integer(x$u[, k] < pr)
    S[, k] <- s
    rv <- bv * exp(p$aS * s)
    hit <- is.infinite(Tn) & cv + rv * x$D >= x$Ev
    Tn[hit] <- (a + (x$Ev - cv) / rv)[hit]
    cv <- cv + rv * x$D
    un <- pmin(pmax(assign(Tn) - a, 0), x$D)
    o <- step(o$cum, x$Ed, bd * exp(p$dS * s), exp(p$psi_d), o$t, a, un)
    m <- step(m$cum, x$Em, bm * exp(p$mS * s), exp(p$psi_m), m$t, a, un)
  }
  list(t_trt = assign(Tn), t_outcome = ceiling(o$t), t_death = ceiling(m$t), S = S)
}

# True risks in these people if everyone followed each strategy (outcome CIF, death competing)
f_tvc_truth <- function(p, x, H = 1080, grace = 360) {
  risk <- function(assign) {
    z <- f_tvc_run(p, x, assign)
    mean(z$t_outcome <= z$t_death & z$t_outcome <= H)
  }
  c(never = risk(function(Tn) rep(Inf, length(Tn))), deadline = risk(function(Tn) pmin(Tn, grace)))
}

# What an analyst would see: cohort `d` for f_clone() and covariate panel `tv` for f_panel()
f_tvc_gen <- function(p, x) {
  z <- f_tvc_run(p, x, identity)
  id <- sprintf('S%07d', seq_len(x$n))
  d0 <- as.Date('2019-01-01')
  Tv <- ceiling(z$t_trt)
  d <- data.table::data.table(
    id = id, dt_index = d0, L1 = x$L1, age = x$age, S0 = z$S[, 1],
    t_outcome = ifelse(z$t_outcome <= z$t_death, z$t_outcome, Inf),
    t_death = z$t_death,
    t_trt = ifelse(Tv < z$t_death, Tv, Inf),
    t_end = 1500
  )
  srt <- (seq_len(x$K) - 1) * x$D + 1
  tv <- data.table::data.table(id = rep(id, x$K), t_int_srt = rep(srt, each = x$n), S = as.vector(z$S))
  tv[, t_int_srt_dt := d0 + t_int_srt]
  list(d = d, tv = tv)
}
