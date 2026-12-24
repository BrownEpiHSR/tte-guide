# Never arm only: through-interval vs lagged weights when every model is fitted separately by S at time zero. sim/mc_tvc.R ran
# lagged weights with the constant-effect outcome model only. Same seeds as sim/mc_tvc.R, so the through-interval estimates
# must equal its never / updated / by_S0 results.
# Usage: Rscript sim/tvc_lag.R [datasets] [workers] [output csv]
a <- commandArgs(TRUE)
R <- if (length(a) >= 1) as.integer(a[1]) else 20L
workers <- if (length(a) >= 2) as.integer(a[2]) else 2L
out <- if (length(a) >= 3) a[3] else here::here('sim', 'results', 'tvc_lag.csv')
root <- here::here()
one <- function(k) {
  set.seed(k$seed + k$r)
  x <- f_tvc_draw(50000L)
  truth <- f_tvc_truth(k$p, x)[['never']]
  g <- f_tvc_gen(k$p, x)
  st <- list(strategy = 'never', type = 'never', grace = NA_real_, final_window = NA_real_, outcome = 't_outcome')
  cl <- f_clone(g$d, 't_outcome', 'never', NA_real_)
  pnl <- f_panel(cl, f_grid('never', NA_real_, NA_real_), keep = c('L1', 'age', 'S0'), tv = g$tv, tv_vars = 'S')
  f_panel_checks(pnl, cl)
  f <- tempfile(fileext = '.rds')
  on.exit(unlink(f))
  est <- c(through = 0, lagged = 0)
  for (v in 0:1) {
    saveRDS(pnl[S0 == v], f, compress = FALSE)
    for (w in names(est)) {
      e <- f_estimate(f, st, om_vars = c('L1', 'age'), ipw_vars = c('L1', 'age', 'S'), std_pop = g$d[S0 == v, .(id, L1, age)],
        lag_wt = w == 'lagged', check = FALSE)
      est[w] <- est[w] + mean(g$d$S0 == v) * e$risk[t_int_end == 1080, risk_cif]
    }
  }
  data.table::data.table(scenario = k$s, rep = k$r, truth = truth, through = est[['through']], lagged = est[['lagged']])
}
source(file.path(root, 'sim', 'tvc_generator.R'))
sc <- list(
  noconf_null = list(p = f_tvc_par(0, log(1.6e-3)), seed = 1100000L),
  more_null = list(p = f_tvc_par(log(4), log(1e-3)), seed = 1200000L),
  less_null = list(p = f_tvc_par(log(0.2), log(3e-3)), seed = 1300000L)
)
tasks <- unlist(lapply(seq_len(R), function(r) lapply(names(sc), function(s) c(sc[[s]], list(s = s, r = r)))), recursive = FALSE)
cl <- parallel::makeCluster(workers)
parallel::clusterExport(cl, 'root')
invisible(parallel::clusterEvalQ(cl, {
  library(data.table)
  source(file.path(root, 'R', 'ccw_functions.R'))
  source(file.path(root, 'sim', 'tvc_generator.R'))
  setDTthreads(1L)
}))
z <- data.table::rbindlist(parallel::parLapplyLB(cl, tasks, one, chunk.size = 1))
parallel::stopCluster(cl)
data.table::fwrite(z, out)
library(data.table)
m <- function(v) sprintf('%+.2f (%.2f)', 1000 * mean(v), 1000 * sd(v) / sqrt(length(v)))
print(z[, .(n = .N, through = m(through - truth), lagged = m(lagged - truth), lagged_minus_through = m(lagged - through)), by = scenario])
