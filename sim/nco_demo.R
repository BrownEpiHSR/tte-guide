# Negative-control outcomes (NCOs) and empirical calibration, one simulated dataset per cell. Ten NCOs that treatment
# never affects are analysed exactly like the main outcome; their estimates give the distribution of systematic error
# (f_ec_fit), which is then used to calibrate the main outcome (f_ec_apply).
#
# Cells (scenario x how the unmeasured variable U acts on the NCOs):
#   S2_shared    U affects the NCOs but not treatment, so it does not confound: calibration should change little
#   S3_shared    U confounds the outcome and, about equally, the NCOs
#   S3_unshared  U confounds the outcome, but has on average no effect on the NCOs
# One dataset per cell: the results illustrate the method and do not measure its bias or coverage.
#
# Usage:  Rscript sim/nco_demo.R [workers] [B] [max_mins]
#   workers   parallel workers (default 4; results do not depend on it)
#   B         bootstrap replicates (default 100; with any other value the results go to tempdir())
#   max_mins  stop after timing if the projected total is longer (default 120)
# Writes: sim/results/nco_demo/{nco_par,estimates,ec_fit,ec_outcome,ec_loo,nco_scale}.csv
# Checkpoints: _sim_cache/nco_demo_<key>/<cell>/ (gitignored); an interrupted run resumes.

fun_file <- here::here('R', 'ccw_functions.R')
source(fun_file)
args <- as.numeric(commandArgs(trailingOnly = TRUE))
workers <- if (length(args) >= 1) as.integer(args[1]) else 4L
B <- if (length(args) >= 2) as.integer(args[2]) else 100L
max_mins <- if (length(args) >= 3) args[3] else 120
t_start <- Sys.time()

# ---- Design -----------------------------------------------------------------------------------------------
scenario <- 'S2_protective'
dgp_file <- here::here('chapters', '_example-dgp.R')
source(dgp_file) # base_par, scen
N <- 20000L
seed_data <- 1000L # seed_data of the worked example, so the S2 main outcome is the worked example's
H <- i_study$horizon
grace <- 360
final_window <- 120
covs <- c('L1', 'age')
strategies <- tibble::tribble(
  ~strategy, ~type, ~grace, ~final_window,
  'never', 'never', NA, NA,
  'deadline', 'deadline', grace, final_window
)

# One draw of the NCO parameters. The two designs use the same draws and differ only in the mean effect of U (0.4, the
# outcome's dU in S3, or 0), so differences between them are not due to different base rates.
K <- 10L
set.seed(17)
nco_base <- data.frame(
  name = sprintf('nco%02d', seq_len(K)),
  n0 = base_par$d0 + log(runif(K, 0.5, 2)),
  nL = runif(K, 0, 0.6),
  nA = runif(K, 0, 0.6)
)
dev_U <- rnorm(K, 0, 0.15)
nco_par <- list(
  shared = cbind(nco_base, nU = 0.4 + dev_U),
  unshared = cbind(nco_base, nU = dev_U)
)
cells <- data.frame(
  cell = c('S2_shared', 'S3_shared', 'S3_unshared'),
  scenario = c('S2_protective', 'S3_null_U_confound', 'S3_null_U_confound'),
  nco = c('shared', 'shared', 'unshared')
)
nco_outcomes <- paste0('t_', nco_base$name)
outcomes <- c('t_outcome', 't_death', nco_outcomes)
runs <- tibble::tibble(
  run_id = 'primary',
  strategies = list(strategies$strategy),
  outcomes = list(outcomes),
  ipcw = TRUE,
  lag_wt = FALSE,
  trunc = 1,
  adj = TRUE,
  n_boot = B
)
contrasts <- tibble::tribble(
  ~contrast_id, ~ref_run, ~ref_strategy, ~trt_run, ~trt_strategy,
  'primary', 'primary', 'never', 'primary', 'deadline'
)

# Checkpoints are never checked against the data or settings, so their folder is keyed on both. The design goes into
# the key as text because the script itself also holds the calibration, which does not affect the checkpoints.
design_file <- tempfile()
writeLines(
  deparse(list(nco_par, cells, N, seed_data, grace, final_window, covs, i_study, i_spline, as.list(runs[, -8]))),
  design_file
)
cache_root <- here::here('_sim_cache', paste0('nco_demo_', f_cache_key(c(fun_file, dgp_file, design_file))))
f_log('checkpoints: ', cache_root, ' | workers: ', workers, ' | B: ', B)

# ---- Truth ------------------------------------------------------------------------------------------------
# Main outcome and death by simulation; the NCOs have RR = 1 because treatment changes neither them nor death.
truth <- data.table::rbindlist(lapply(unique(cells$scenario), function(s) {
  set.seed(11) # seed_truth of the worked example
  tr <- data.table::as.data.table(f_sim_truth(scen[[s]], H = H, grace = grace, final_window = final_window))
  w <- data.table::dcast(tr[strategy %in% c('never', 'deadline_end')], outcome ~ strategy, value.var = 'truth')
  w[, .(scenario = s, outcome = paste0('t_', outcome), truth_rr = deadline_end / never, truth_rd = deadline_end - never)]
}))
truth <- rbind(
  truth,
  data.table::CJ(scenario = unique(cells$scenario), outcome = nco_outcomes)[, `:=`(truth_rr = 1, truth_rd = 0)][]
)

# ---- Point estimate and bootstrap, per cell ---------------------------------------------------------------
draws <- list()
for (i in seq_len(nrow(cells))) {
  cc <- cells[i, ]
  cell_dir <- file.path(cache_root, cc$cell)
  est <- f_cache(
    paste0('est_B', B),
    {
      t0 <- Sys.time()
      set.seed(seed_data)
      d <- f_sim_gen(scen[[cc$scenario]], N, nco = nco_par[[cc$nco]])
      panel_dir <- file.path(tempdir(), paste0('panels_', cc$cell))
      f_prepare_panels(d, strategies, outcomes, panel_dir, keep = covs)
      ctx <- f_make_ctx(d[, .(id, L1, age)], runs, strategies, panel_dir, om_vars = covs, ipw_vars = covs)
      t1 <- Sys.time()
      pe <- f_run_all(NULL, ctx)$risk[, rep := 'pe']
      if (i == 1L) {
        mins <- function(a, b) as.numeric(difftime(b, a, units = 'mins'))
        # half the ideal speedup: the measured efficiency of 8 workers (sim/results/bench/bench_workers.csv)
        proj <- nrow(cells) * (mins(t0, Sys.time()) + mins(t1, Sys.time()) * B / max(1, workers / 2))
        f_log('one replicate: ', round(60 * mins(t1, Sys.time()), 1), ' s | projected total: ', round(proj), ' min')
        if (proj > max_mins) {
          stop('projected total exceeds ', max_mins, ' min: stopped, nothing saved', call. = FALSE)
        }
      }
      ckpt_dir <- file.path(cell_dir, 'ckpt')
      f_run_bootstrap(ctx, B, ckpt_dir, fun_file, workers = workers)
      unlink(panel_dir, recursive = TRUE)
      bb <- f_read_ckpt(ckpt_dir, 'primary')
      rbind(pe, bb[rep %in% sprintf('bb_%04d', seq_len(B))], fill = TRUE)
    },
    dir = cell_dir
  )
  stopifnot(nrow(f_rep_counts(est)) == 2L * length(outcomes), f_rep_counts(est)$n_rep == B)
  dr <- f_effect_draws(est, contrasts, measures = c('risk_cif', 'risk_net'))[t_int_end == H]
  draws[[cc$cell]] <- dr[, cell := cc$cell]
  f_log(cc$cell, ' done')
}
draws <- data.table::rbindlist(draws)

# Mean log RR of the NCOs with death competing (cif) and with death censored (net, a different estimand). Treatment does
# not affect them, so a mean that is away from 0 for cif only points to bias in death, not in the NCOs' own rates.
nco_scale <- draws[outcome %in% nco_outcomes, .(mean_logrr = mean(log(rr))), by = .(cell, measure, rep)]
nco_scale <- nco_scale[, .(mean_logrr = mean_logrr[rep == 'pe'], se = sd(mean_logrr[rep != 'pe'])), by = .(cell, measure)]
draws <- draws[measure == 'cif'] # everything below is on the primary scale

# ---- Estimates --------------------------------------------------------------------------------------------
estimates <- data.table::rbindlist(lapply(cells$cell, function(k) {
  f_effect_summary(draws[cell == k])[, cell := k]
}))
se <- draws[rep != 'pe', .(se_logrr = sd(log(rr))), by = .(cell, outcome)]
estimates <- merge(estimates, se, by = c('cell', 'outcome'))
estimates[, scenario := cells$scenario[match(cell, cells$cell)]]
estimates <- merge(estimates, truth, by = c('scenario', 'outcome'))
estimates <- estimates[, .(
  cell, scenario, outcome, n_people = N, n_rep, risk_never = ref, risk_deadline = trt, rr, rr_lo, rr_hi, rd, rd_lo, rd_hi,
  se_logrr, truth_rr, truth_rd
)]
estimates <- estimates[order(match(cell, cells$cell), match(outcome, outcomes))]

# ---- Calibration ------------------------------------------------------------------------------------------
# On the log RR, with normal-approximation intervals throughout (se = SD of the bootstrap log RRs). f_ec_fit() treats the
# NCO estimates as independent, but they come from the same people: ec_fit reports how correlated they are.
z <- stats::qnorm(0.975)
ec_fit <- list()
ec_outcome <- list()
ec_loo <- list()
for (k in cells$cell) {
  e <- estimates[cell == k]
  nc <- e[outcome %in% nco_outcomes]
  fit <- f_ec_fit(log(nc$rr), nc$se_logrr)
  m <- as.matrix(data.table::dcast(draws[cell == k & rep != 'pe' & outcome %in% nco_outcomes], rep ~ outcome, value.var = 'rr')[, -1])
  r <- stats::cor(log(m))
  r <- r[upper.tri(r)]
  ec_fit[[k]] <- data.table::data.table(
    cell = k, mu = fit$mu, tau = fit$tau, se_mu = fit$se_mu, n = fit$n, converged = fit$converged,
    mean_logrr = mean(log(nc$rr)), mean_se = mean(nc$se_logrr), cor_median = median(r), cor_min = min(r), cor_max = max(r)
  )
  main <- e[outcome %in% c('t_outcome', 't_death')]
  ec_outcome[[k]] <- cbind(
    main[, .(cell, outcome, truth_rr, rr, lo = exp(log(rr) - z * se_logrr), hi = exp(log(rr) + z * se_logrr), se_logrr)],
    f_ec_apply(log(main$rr), main$se_logrr, fit)
  )
  ec_loo[[k]] <- data.table::rbindlist(lapply(seq_len(nrow(nc)), function(j) {
    f <- f_ec_fit(log(nc$rr[-j]), nc$se_logrr[-j])
    cbind(
      nc[j, .(cell, outcome, rr, lo = exp(log(rr) - z * se_logrr), hi = exp(log(rr) + z * se_logrr))],
      mu = f$mu, tau = f$tau, converged = f$converged, f_ec_apply(log(nc$rr[j]), nc$se_logrr[j], f)
    )
  }))
}
ec_fit <- data.table::rbindlist(ec_fit)
ec_outcome <- data.table::rbindlist(ec_outcome)
ec_loo <- data.table::rbindlist(ec_loo)
ec_loo[, `:=`(covers = lo <= 1 & hi >= 1, covers_cal = lo_cal <= 1 & hi_cal >= 1)]

# ---- Save -------------------------------------------------------------------------------------------------
out_dir <- if (B == 100L) here::here('sim', 'results', 'nco_demo') else file.path(tempdir(), 'nco_demo')
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
nco_out <- data.table::rbindlist(nco_par, idcol = 'design')
for (x in c('estimates', 'ec_fit', 'ec_outcome', 'ec_loo', 'nco_scale')) {
  data.table::fwrite(get(x), file.path(out_dir, paste0(x, '.csv')))
}
data.table::fwrite(nco_out, file.path(out_dir, 'nco_par.csv'))
print(nco_out, digits = 3)
print(estimates[, .(cell, outcome, risk_never, rr, rr_lo, rr_hi, rd, se_logrr, truth_rr)], digits = 3)
print(ec_fit, digits = 3)
print(ec_outcome, digits = 3)
print(nco_scale, digits = 3)
print(ec_loo[, .(n = .N, covers = sum(covers), covers_cal = sum(covers_cal)), by = cell])
f_log('total: ', round(as.numeric(difftime(Sys.time(), t_start, units = 'mins')), 1), ' min')
