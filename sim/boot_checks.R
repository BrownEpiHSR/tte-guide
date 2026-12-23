# Three checks behind chapter 13: weights against copied records, the seed rule, and when to stop adding replicates.
# Simulated data only (scenario S2). Timings depend on the machine; the other results do not.
#
# Usage:  Rscript sim/boot_checks.R [quick]      (quick: small sizes, results to tempdir(), numbers mean nothing)
# Writes to sim/results/bench/: boot_weights.csv, boot_seeds.csv, boot_rule.csv, boot_rule_counts.csv

source(here::here('R', 'ccw_functions.R'))
scenario <- 'S2_protective'
source(here::here('chapters', '_example-dgp.R')) # defines p
quick <- 'quick' %in% commandArgs(trailingOnly = TRUE)
out_dir <- if (quick) tempdir() else here::here('sim', 'results', 'bench')
data.table::setDTthreads(1L) # as in a bootstrap worker

# ---- 1. Attach a weight, or copy the records of the people drawn ------------------------------------------------
N <- if (quick) 5000L else 100000L
strategies <- tibble::tribble(
  ~strategy, ~type, ~grace, ~final_window,
  'deadline', 'deadline', 360, 120
)
covs <- c('L1', 'age')
set.seed(1000)
d <- f_sim_gen(p, N)
panel_dir <- file.path(tempdir(), 'boot_checks')
f_prepare_panels(d, strategies, 't_outcome', panel_dir, keep = covs)
pnl <- data.table::as.data.table(readRDS(list.files(panel_dir, full.names = TRUE)[1]))[is_baseline == FALSE]
data.table::setkey(pnl, id)
ids <- unique(pnl$id)
n <- length(ids)
secs <- function(expr) system.time(expr)[['elapsed']]
fit <- function(X, dta, w) f_fit_glm(X, dta$int_event, stats::poisson(), w, log(dta$ptime))

one_rep <- function(k) {
  set.seed(k)
  drawn <- data.table::data.table(id = sample(ids, n, replace = TRUE))
  t_copy <- secs(copied <- pnl[drawn, on = 'id', allow.cartesian = TRUE])
  t_weight <- secs({
    bb <- f_bb_tab(ids, k, 0L)
    w <- bb$bb[match(pnl$id, bb$id)]
  })
  X <- f_make_X(pnl, i_spline$tk, i_spline$bk, covs)
  t_fit <- secs(fit(X, pnl, w))
  # the number of times each person was drawn, used as a weight, must give the same estimates as the copies
  counts <- tabulate(match(drawn$id, ids), n)[match(pnl$id, ids)]
  gap <- max(abs(
    fit(X, pnl, counts)$coefficients -
      fit(f_make_X(copied, i_spline$tk, i_spline$bk, covs), copied, rep(1, nrow(copied)))$coefficients
  ))
  data.table::data.table(
    rep = k, n_people = N, rows = nrow(pnl), weight_secs = t_weight, copy_secs = t_copy, fit_secs = t_fit,
    weight_mb = as.numeric(utils::object.size(w)) / 1024^2,
    copy_mb = as.numeric(utils::object.size(copied)) / 1024^2,
    max_coef_diff = gap
  )
}
invisible(one_rep(0L)) # warm-up, not kept
res_w <- data.table::rbindlist(lapply(1:5, one_rep))
stopifnot(res_w$max_coef_diff < 1e-8)
data.table::fwrite(res_w, file.path(out_dir, 'boot_weights.csv'))
print(res_w)

# ---- 2. Replicate seeds seed + b: do the weights of different replicates look unrelated? ------------------------
# For independent weights, the correlation between two replicates has SD 1 / sqrt(n), and the variance of a weighted
# mean over replicates has a known value. Several seed bases, because one base is one draw.
n_id <- if (quick) 500L else 5000L
B <- 1000L
bases <- i_study$seed + 1e5L * (0:9)
res_s <- data.table::rbindlist(lapply(bases, function(s) {
  W <- vapply(seq_len(B), function(b) f_bb_tab(seq_len(n_id), b, s)$bb, numeric(n_id))
  r <- stats::cor(W)
  r <- r[upper.tri(r)]
  y <- as.numeric(scale(seq_len(n_id))) * sqrt(n_id / (n_id - 1))
  data.table::data.table(
    seed = s, replicates = B, n_people = n_id,
    duplicates = sum(duplicated(W[1, ])),
    cor_sd_ratio = stats::sd(r) * sqrt(n_id - 1),
    cor_max = max(abs(r)),
    var_ratio = stats::var(colMeans(W * y)) * (n_id + 1)
  )
}))
data.table::fwrite(res_s, file.path(out_dir, 'boot_seeds.csv'))
print(res_s)

# ---- 3. When to stop: how often is the conclusion about the null value different from that of endless replicates?
# tail = the share of an endless bootstrap distribution beyond the null value. The 95% percentile interval excludes the
# null value when tail < 0.025. Only the number of draws beyond it matters, so the results are exact binomial
# probabilities, carried from one look to the next. No random numbers are used.
q <- 0.025
cut_off <- 1 / 10000
looks <- c(500, 1000, 2000, 4000, 8000)
settles_low <- function(B) stats::pbinom(0:B, B, q) < cut_off # so few beyond: the interval excludes the null value
settles_high <- function(B) stats::pbinom(0:B - 1, B, q, lower.tail = FALSE) < cut_off # so many: it includes it

res_n <- data.table::data.table(
  replicates = looks,
  max_exclude = vapply(looks, function(B) sum(settles_low(B)) - 1, 0),
  min_include = vapply(looks, function(B) which(settles_high(B))[1] - 1, 0)
)
data.table::fwrite(res_n, file.path(out_dir, 'boot_rule_counts.csv'))
print(res_n)

# Check at each number in `at`; leave when low(B) or high(B) is TRUE for the count so far.
sequential <- function(tail, at, low, high) {
  open <- 1 # probabilities of each count, among runs still going
  B0 <- 0
  out <- c(excludes = 0, includes = 0, open = 0, mean_B = 0)
  for (B in at) {
    open <- pmax(stats::convolve(open, rev(stats::dbinom(0:(B - B0), B - B0, tail)), type = 'open'), 0)
    lo <- low(B)
    hi <- high(B)
    out['excludes'] <- out['excludes'] + sum(open[lo])
    out['includes'] <- out['includes'] + sum(open[hi])
    out['mean_B'] <- out['mean_B'] + B * sum(open[lo | hi])
    open[lo | hi] <- 0
    B0 <- B
  }
  out['open'] <- sum(open)
  out['mean_B'] <- out['mean_B'] + B0 * sum(open)
  out
}
never <- function(B) rep(FALSE, B + 1)
below <- function(B) 0:B < q * B
fixed_wrong <- function(tail, B) {
  excludes <- sum(stats::dbinom(0:B, B, tail)[below(B)])
  if (tail < q) 1 - excludes else excludes
}
rule <- function(tail) {
  s <- sequential(tail, looks, settles_low, settles_high)
  peek <- sequential(tail, seq(500, 8000, by = 100), below, never) # stop as soon as the null value is excluded
  data.table::data.table(
    tail = tail,
    mean_replicates = s[['mean_B']],
    wrong = if (tail < q) s[['includes']] else s[['excludes']],
    borderline = s[['open']],
    wrong_fixed_500 = fixed_wrong(tail, 500),
    wrong_fixed_2000 = fixed_wrong(tail, 2000),
    peeking_excludes = peek[['excludes']]
  )
}
res_r <- data.table::rbindlist(lapply(c(0.005, 0.01, 0.015, 0.02, 0.03, 0.04, 0.05), rule))
data.table::fwrite(res_r, file.path(out_dir, 'boot_rule.csv'))
print(res_r)

# The largest possible error is at the boundary itself
worst <- vapply(c(q - 1e-9, q + 1e-9), function(p) {
  s <- sequential(p, looks, settles_low, settles_high)
  if (p < q) s[['includes']] else s[['excludes']]
}, 0)
f_log('chance of settling on the wrong conclusion, at worst: ', signif(max(worst), 2))
stopifnot(worst < 1 / 1000)
