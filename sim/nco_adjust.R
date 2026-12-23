# How the negative-control outcomes (NCOs) and the main outcome respond to adjustment for the measured confounders.
# Same datasets, NCOs and default analysis as sim/nco_demo.R; point estimates only, one dataset per cell.
#   crude    no covariates and no censoring weights
#   full     the default analysis (must equal sim/results/nco_demo/estimates.csv)
#   no_L1    L1 left out of the outcome and censoring models, as if it had not been measured
#   no_age   age left out in the same way
#
# Usage:  Rscript sim/nco_adjust.R [workers]      (default 3, one per cell; results do not depend on it)
# Writes: sim/results/nco_demo/nco_adjust.csv, log risk ratios (deadline vs never) at the horizon

fun_file <- here::here('R', 'ccw_functions.R')
source(fun_file)
args <- as.integer(commandArgs(trailingOnly = TRUE))
workers <- if (length(args)) args[1] else 3L

scenario <- 'S2_protective'
source(here::here('chapters', '_example-dgp.R')) # scen
out_dir <- here::here('sim', 'results', 'nco_demo')
nco_par <- data.table::fread(file.path(out_dir, 'nco_par.csv'))
N <- 20000L
seed_data <- 1000L # as in sim/nco_demo.R
strategies <- tibble::tribble(
  ~strategy, ~type, ~grace, ~final_window,
  'never', 'never', NA, NA,
  'deadline', 'deadline', 360, 120
)
cells <- data.frame(
  cell = c('S2_shared', 'S3_shared', 'S3_unshared'),
  scenario = c('S2_protective', 'S3_null_U_confound', 'S3_null_U_confound'),
  nco = c('shared', 'shared', 'unshared')
)
outcomes <- c('t_outcome', paste0('t_', nco_par[design == 'shared', name]))
covs <- c('L1', 'age')
analyses <- list(
  crude = list(ipcw = FALSE, adj = FALSE, covs = covs),
  full = list(ipcw = TRUE, adj = TRUE, covs = covs),
  no_L1 = list(ipcw = TRUE, adj = TRUE, covs = 'age'),
  no_age = list(ipcw = TRUE, adj = TRUE, covs = 'L1')
)

one_cell <- function(i) {
  cc <- cells[i, ]
  set.seed(seed_data)
  d <- f_sim_gen(scen[[cc$scenario]], N, nco = as.data.frame(nco_par[design == cc$nco, .(name, n0, nL, nA, nU)]))
  panel_dir <- file.path(tempdir(), paste0('panels_', cc$cell))
  on.exit(unlink(panel_dir, recursive = TRUE), add = TRUE)
  f_prepare_panels(d, strategies, outcomes, panel_dir, keep = covs)
  data.table::rbindlist(lapply(names(analyses), function(a) {
    s <- analyses[[a]]
    runs <- tibble::tibble(
      run_id = a, strategies = list(strategies$strategy), outcomes = list(outcomes),
      ipcw = s$ipcw, lag_wt = FALSE, trunc = 1, adj = s$adj, n_boot = 0L
    )
    ctx <- f_make_ctx(d[, .(id, L1, age)], runs, strategies, panel_dir, om_vars = s$covs, ipw_vars = s$covs)
    f_run_all(NULL, ctx)$risk[t_int_end == i_study$horizon][, cell := cc$cell]
  }))
}

cl <- parallel::makeCluster(workers)
parallel::clusterExport(
  cl,
  c('fun_file', 'cells', 'scen', 'nco_par', 'N', 'seed_data', 'strategies', 'outcomes', 'covs', 'analyses')
)
invisible(parallel::clusterEvalQ(cl, {
  source(fun_file)
  data.table::setDTthreads(1L)
}))
res <- data.table::rbindlist(parallel::parLapplyLB(cl, seq_len(nrow(cells)), one_cell))
parallel::stopCluster(cl)

w <- data.table::dcast(res, cell + outcome + run_id ~ strategy, value.var = 'risk_cif')
w[, log_rr := log(deadline / never)]
w <- data.table::dcast(w, cell + outcome ~ run_id, value.var = 'log_rr')
data.table::setcolorder(w, c('cell', 'outcome', names(analyses)))
# the full analysis must reproduce the saved estimates
ref <- data.table::fread(file.path(out_dir, 'estimates.csv'))[, .(cell, outcome, ref = log(rr))]
gap <- merge(w, ref, by = c('cell', 'outcome'))[, max(abs(full - ref))]
f_log('largest difference from estimates.csv: ', signif(gap, 2))
stopifnot(nrow(w) == nrow(cells) * length(outcomes), gap < 1e-8)
data.table::fwrite(w, file.path(out_dir, 'nco_adjust.csv'))
print(w, digits = 2)
