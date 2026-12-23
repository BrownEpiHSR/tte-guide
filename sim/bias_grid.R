# How the bias of the default analysis grows with the strength of an unmeasured confounder U. Treatment has no effect,
# so the true risk difference is 0 in every cell and the mean estimate is the bias. Point estimates only.
#
# Grid: aU (log rate ratio of U for initiation) x dU (log hazard ratio of U for the outcome), with mU = 1.25 * dU for
# death, the ratio in scenario S3. Every cell has its own seeds, so errors are independent between cells.
#
# Usage:  Rscript sim/bias_grid.R [R] [workers] [max_mins]
#   R         repetitions per cell (default 50)
#   workers   parallel workers (default 4)
#   max_mins  stop after the first batch if the projected total is longer (default 60)
# Writes: sim/results/bias_grid.csv, one row per cell x outcome (only with the default R, else to tempdir())

fun_file <- here::here('R', 'ccw_functions.R')
source(fun_file)
args <- as.numeric(commandArgs(trailingOnly = TRUE))
R_rep <- if (length(args) >= 1) as.integer(args[1]) else 50L
workers <- if (length(args) >= 2) as.integer(args[2]) else 4L
max_mins <- if (length(args) >= 3) args[3] else 60

scenario <- 'S1_null'
source(here::here('chapters', '_example-dgp.R')) # base_par: no effect, no unmeasured confounding
N <- 20000L
covs <- c('L1', 'age')
outcomes <- c('t_outcome', 't_death')
strategies <- tibble::tribble(
  ~strategy, ~type, ~grace, ~final_window,
  'never', 'never', NA, NA,
  'deadline', 'deadline', 360, 120
)
runs <- tibble::tibble(
  run_id = 'notrunc',
  strategies = list(strategies$strategy),
  outcomes = list(outcomes),
  ipcw = TRUE,
  lag_wt = FALSE,
  trunc = 1,
  adj = TRUE,
  n_boot = 0L
)
cells <- data.table::CJ(aU = c(0, -0.25, -0.5, -1), dU = c(0, 0.2, 0.4, 0.8), sorted = FALSE)
cells[, `:=`(cell = .I, mU = 1.25 * dU)]

one_rep <- function(task) {
  tryCatch(
    {
      cc <- cells[task$cell]
      pdir <- file.path(tempdir(), sprintf('grid_%02d_%03d', task$cell, task$r))
      on.exit(unlink(pdir, recursive = TRUE), add = TRUE)
      set.seed(40000L + 1000L * task$cell + task$r)
      d <- f_sim_gen(modifyList(base_par, list(aU = cc$aU, dU = cc$dU, mU = cc$mU)), N)
      f_prepare_panels(d, strategies, outcomes, pdir, keep = covs)
      ctx <- f_make_ctx(d[, .(id, L1, age)], runs, strategies, pdir, om_vars = covs, ipw_vars = covs)
      x <- f_run_all(NULL, ctx)$risk[t_int_end == i_study$horizon]
      w <- data.table::dcast(x, outcome ~ strategy, value.var = 'risk_cif')
      w[, .(cell = task$cell, r = task$r, outcome, rd = deadline - never, rr = deadline / never)]
    },
    error = function(e) conditionMessage(e)
  )
}

# repetition by repetition over all cells, so the first batch is a fair sample of the run times
tasks <- unlist(
  lapply(seq_len(R_rep), function(r) lapply(cells$cell, function(k) list(cell = k, r = r))),
  recursive = FALSE
)
cl <- parallel::makeCluster(workers)
parallel::clusterExport(cl, c('fun_file', 'cells', 'base_par', 'N', 'covs', 'outcomes', 'strategies', 'runs'))
invisible(parallel::clusterEvalQ(cl, {
  source(fun_file)
  data.table::setDTthreads(1L)
}))
first <- seq_len(min(5L * workers, length(tasks))) # 5 runs per worker
t0 <- Sys.time()
res <- parallel::parLapplyLB(cl, tasks[first], one_rep)
proj <- as.numeric(difftime(Sys.time(), t0, units = 'mins')) / length(first) * length(tasks)
f_log('projected total: ', round(proj, 1), ' min for ', length(tasks), ' runs with ', workers, ' workers')
if (proj > max_mins) {
  parallel::stopCluster(cl)
  f_log('longer than ', max_mins, ' min: stopped, nothing saved')
  quit(save = 'no', status = 0)
}
res <- c(res, parallel::parLapplyLB(cl, tasks[-first], one_rep))
parallel::stopCluster(cl)
f_log('finished in ', round(as.numeric(difftime(Sys.time(), t0, units = 'mins')), 1), ' min')

failed <- vapply(res, is.character, logical(1))
if (any(failed)) {
  print(table(unlist(res[failed])))
}
f_log('failed runs: ', sum(failed))
out <- data.table::rbindlist(res[!failed])[,
  .(n_rep = .N, mean_rd = mean(rd), mcse_rd = sd(rd) / sqrt(.N), mean_rr = mean(rr), rr_geo = exp(mean(log(rr)))),
  by = .(cell, outcome)
]
out[, evalue_rr_geo := f_evalue(rr_geo)$evalue_est]
out <- merge(cells, out, by = 'cell')
data.table::setorder(out, cell, -outcome)
dest <- if (R_rep == 50L) here::here('sim', 'results', 'bias_grid.csv') else file.path(tempdir(), 'bias_grid.csv')
data.table::fwrite(out, dest)
print(out, digits = 3)
