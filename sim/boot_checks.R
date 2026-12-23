# Three checks behind chapter 13: weights against copied records, the seed rule, and when to stop adding replicates.
# Simulated data only (scenario S2). Timings depend on the machine; the other results do not.
#
# Usage:  Rscript sim/boot_checks.R [quick]      (quick: small sizes, results to tempdir(), numbers mean nothing)
# Writes to sim/results/bench/: boot_weights.csv, boot_seeds.csv, boot_rule.csv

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
# null value when tail < 0.025. Only the number of draws beyond it matters, so binomial draws are enough.
R <- if (quick) 2000L else 200000L
q <- 0.025
z_stop <- stats::qnorm(1 - 0.001 / 2)
row_cumsum <- function(x) {
  for (j in seq_len(ncol(x))[-1]) {
    x[, j] <- x[, j] + x[, j - 1]
  }
  x
}
draws_beyond <- function(tail, looks) {
  x <- vapply(diff(c(0, looks)), function(m) stats::rbinom(R, m, tail), integer(R))
  row_cumsum(x)
}
rule <- function(tail) {
  looks <- c(500, 1000, 2000, 4000, 8000)
  share <- sweep(draws_beyond(tail, looks), 2, looks, '/')
  z <- sweep(share - q, 2, sqrt(q * (1 - q) / looks), '/')
  clear <- abs(z) >= z_stop
  stop_at <- max.col(cbind(clear, TRUE), ties.method = 'first') # 6 = never clear
  open <- stop_at > length(looks)
  side <- z[cbind(seq_len(R), pmin(stop_at, length(looks)))] < 0
  # the tempting rule: from 500, every 100, stop as soon as the interval excludes the null value
  peeks <- seq(500, 8000, by = 100)
  peek <- draws_beyond(tail, peeks)
  data.table::data.table(
    tail = tail,
    mean_replicates = mean(ifelse(open, max(looks), looks[pmin(stop_at, length(looks))])),
    wrong = mean(!open & side != (tail < q)),
    borderline = mean(open),
    wrong_fixed_500 = mean((share[, 1] < q) != (tail < q)),
    wrong_fixed_2000 = mean((share[, 3] < q) != (tail < q)),
    peeking_excludes = mean(rowSums(sweep(peek, 2, peeks * q, '<')) > 0)
  )
}
set.seed(5)
res_r <- data.table::rbindlist(lapply(c(0.005, 0.01, 0.015, 0.02, 0.03, 0.04, 0.05), rule))
data.table::fwrite(res_r, file.path(out_dir, 'boot_rule.csv'))
print(res_r)
