# Timing and memory of the pipeline at increasing N and worker counts, on simulated data (scenario S2, the
# strategies, outcomes, covariates and analytic defaults of the worked example).
#
# Writes four small CSVs to sim/results/bench/: machine, bench_scaling, bench_workers, bench_glm. Each table is
# rewritten after every step, so an interrupted run leaves the completed measurements. Panels and
# checkpoints go to tempdir(). Run it with nothing else running on the machine.
#
# Usage:  Rscript sim/bench_scaling.R [quick] [workers]
#   quick     tiny sizes, results to tempdir(): tests the script, the timings mean nothing
#   workers   rerun only the section on the number of workers; rewrites only bench_workers.csv

t_start <- Sys.time()
fun_file <- here::here('R', 'ccw_functions.R')
source(fun_file)
scenario <- 'S2_protective'
source(here::here('chapters', '_example-dgp.R')) # defines p

args <- commandArgs(trailingOnly = TRUE)
stopifnot(all(args %in% c('quick', 'workers')))
quick <- 'quick' %in% args
only_workers <- 'workers' %in% args
N_all <- if (quick) c(6000L, 3000L, 2000L) else c(200000L, 100000L, 20000L) # largest first: it decides the budget
N_small <- min(N_all)
N_glm <- N_all[2]
B_workers <- if (quick) 6L else 48L
n_repeat <- 3L # repeats of the point estimate at the smallest N
max_point_secs <- 600 # above this, skip the bootstrap replicate at that N
budget_mins <- 60

out_dir <- if (quick) file.path(tempdir(), 'bench') else here::here('sim', 'results', 'bench')
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
work_dir <- file.path(tempdir(), 'bench_work')
n_phys <- parallel::detectCores(logical = FALSE)
dt_threads <- data.table::getDTthreads()

strategies <- tibble::tribble(
  ~strategy, ~type, ~grace, ~final_window,
  'never', 'never', NA, NA,
  'deadline', 'deadline', 360, 120
)
outcomes <- c('t_outcome', 't_death')
covs <- c('L1', 'age')
runs <- tibble::tibble(
  run_id = 'primary',
  strategies = list(c('never', 'deadline')),
  outcomes = list(outcomes),
  ipcw = TRUE,
  lag_wt = FALSE,
  trunc = 1,
  adj = TRUE,
  n_boot = B_workers
)

secs <- function(expr) unname(system.time(expr, gcFirst = TRUE)['elapsed'])
over_budget <- function() as.numeric(difftime(Sys.time(), t_start, units = 'mins')) > budget_mins
stop_if_over <- function() {
  if (over_budget()) {
    f_log('BUDGET of ', budget_mins, ' min reached; the CSVs hold the completed steps')
    quit(save = 'no', status = 0)
  }
}

ctx_all <- list()
if (!only_workers) {
  # ---- Machine ----------------------------------------------------------------------------------------------
  cim <- function(cls, prop) {
    trimws(paste(
      system2('powershell', c('-NoProfile', '-Command', shQuote(sprintf('(Get-CimInstance %s).%s', cls, prop))),
              stdout = TRUE),
      collapse = ' '
    ))
  }
  data.table::fwrite(
    data.table::data.table(
      item = c('os', 'r_version', 'r_platform', 'cpu', 'cores_physical', 'cores_logical', 'ram_gb',
               'data.table_threads_main', 'data.table', 'fastglm', 'date'),
      value = c(
        utils::osVersion, as.character(getRversion()), R.version$platform, cim('Win32_Processor', 'Name'), n_phys,
        parallel::detectCores(), round(as.numeric(cim('Win32_ComputerSystem', 'TotalPhysicalMemory')) / 2^30, 1),
        dt_threads, as.character(packageVersion('data.table')), as.character(packageVersion('fastglm')),
        as.character(Sys.Date())
      )
    ),
    file.path(out_dir, 'machine.csv')
  )

  # ---- Scaling with N ---------------------------------------------------------------------------------------
  scaling <- list()
  add <- function(N, metric, value, unit, strategy = '', outcome = '', rep = 1L) {
    scaling[[length(scaling) + 1L]] <<- data.table::data.table(
      n_people = N, metric = metric, strategy = strategy, outcome = outcome, rep = rep,
      value = signif(value, 5), unit = unit
    )
    data.table::fwrite(data.table::rbindlist(scaling), file.path(out_dir, 'bench_scaling.csv'))
    f_log('N = ', N, ' | ', metric, ' ', strategy, ' ', outcome, ' ', signif(value, 4), ' ', unit)
  }
  for (N in N_all) {
    stop_if_over()
    pdir <- file.path(work_dir, sprintf('panels_%d', N))
    set.seed(1000)
    add(N, 'sim_gen', secs(d <- f_sim_gen(p, N)), 's')
    add(N, 'prepare_panels', secs(f_prepare_panels(d, strategies, outcomes, pdir, keep = covs)), 's')
    for (s in strategies$strategy) {
      for (o in outcomes) {
        f <- file.path(pdir, sprintf('panel_%s_%s.rds', s, o))
        add(N, 'panel_rows', readRDS(f)[, sum(!is_baseline)], 'rows', s, o)
        add(N, 'panel_file', file.size(f) / 2^20, 'MB', s, o)
      }
    }
    ctx <- f_make_ctx(d[, .(id, L1, age)], runs, strategies, pdir, om_vars = covs, ipw_vars = covs)
    ctx_all[[as.character(N)]] <- ctx
    rm(d)

    for (k in seq_len(if (N == N_small) n_repeat else 1L)) {
      base_mb <- sum(gc(reset = TRUE)[, 2])
      t_pt <- secs(f_run_all(NULL, ctx))
      g <- gc()
      add(N, 'point_estimate', t_pt, 's', rep = k)
      add(N, 'peak_memory', sum(g[, ncol(g)]), 'MB', rep = k) # last column of gc(): MB of "max used"
      add(N, 'memory_before', base_mb, 'MB', rep = k)
    }
    if (t_pt > max_point_secs) {
      f_log('N = ', N, ': point estimate above ', max_point_secs, ' s, bootstrap replicate skipped')
    } else {
      add(N, 'bootstrap_replicate', secs(f_run_all(1L, ctx)), 's')
    }
  }

  # ---- fastglm against glm.fit ------------------------------------------------------------------------------
  # The outcome model of the deadline panel, rebuilt as f_estimate() builds it.
  stop_if_over()
  ctx <- ctx_all[[as.character(N_glm)]]
  file_dl <- file.path(ctx$panel_dir, 'panel_deadline_t_outcome.rds')
  spec <- c(as.list(strategies[strategies$strategy == 'deadline', ]), outcome = 't_outcome')
  e <- f_estimate(file_dl, spec, covs, covs, ctx$std_pop, trunc = 1, keep_weights = TRUE)
  dta <- readRDS(file_dl)[is_baseline == FALSE]
  data.table::setkey(dta, id, t_int_srt)
  stopifnot(identical(dta$id, e$weights$panel$id), identical(dta$t_int_srt, e$weights$panel$t_int_srt))
  X <- f_make_X(dta, ctx$tk, ctx$bk, covs)
  y <- as.numeric(dta$int_event)
  w <- e$weights$panel$w_ipw
  off <- log(dta$ptime)
  fam <- stats::poisson(link = 'log')
  glm_tab <- list()
  for (k in seq_len(n_repeat)) {
    t_fast <- secs(m_fast <- f_fit_glm(X, y, fam, w, off))
    t_glm <- secs(m_glm <- suppressWarnings(stats::glm.fit(X, y, weights = w, offset = off, family = fam)))
    glm_tab[[k]] <- data.table::data.table(
      n_people = N_glm, rows = nrow(X), columns = ncol(X), rep = k, fastglm_secs = t_fast, glm_fit_secs = t_glm,
      ratio = signif(t_glm / t_fast, 4), max_abs_coef_diff = signif(max(abs(m_fast$coefficients - m_glm$coefficients)), 4)
    )
    data.table::fwrite(data.table::rbindlist(glm_tab), file.path(out_dir, 'bench_glm.csv'))
  }
  print(data.table::rbindlist(glm_tab))
  f_log('rebuilt model equals the f_estimate() fit: max coefficient difference ',
        signif(max(abs(m_fast$coefficients - e$coefs$outcome$estimate)), 3))
  rm(e, dta, X, y, w, off, m_fast, m_glm)
  invisible(gc())
} else {
  # the same dataset and panels as in the full script, untimed
  pdir <- file.path(work_dir, sprintf('panels_%d', N_small))
  set.seed(1000)
  d <- f_sim_gen(p, N_small)
  f_prepare_panels(d, strategies, outcomes, pdir, keep = covs)
  ctx_all[[as.character(N_small)]] <- f_make_ctx(
    d[, .(id, L1, age)], runs, strategies, pdir, om_vars = covs, ipw_vars = covs
  )
  rm(d)
}

# ---- Scaling with workers ---------------------------------------------------------------------------------
# One data.table thread in the serial run too, as in each worker, so the speedup compares like with like.
ctx <- ctx_all[[as.character(N_small)]]
data.table::setDTthreads(1L)
ckpt <- function(k) file.path(work_dir, sprintf('ckpt_%d', k))
workers_tab <- list()
for (k in sort(unique(c(1L, 2L, 4L, 6L, 8L, max(1L, n_phys - 1L))))) {
  stop_if_over()
  wall <- secs(f_run_bootstrap(ctx, B_workers, ckpt(k), fun_file, workers = k))
  n_files <- length(list.files(ckpt(k), '\\.rds$'))
  stopifnot(n_files == B_workers)
  t1 <- if (length(workers_tab)) workers_tab[[1]]$wall_secs else wall
  workers_tab[[length(workers_tab) + 1L]] <- data.table::data.table(
    n_people = N_small, replicates = B_workers, workers = k, wall_secs = wall,
    speedup = signif(t1 / wall, 4), efficiency = signif(t1 / wall / k, 4)
  )
  data.table::fwrite(data.table::rbindlist(workers_tab), file.path(out_dir, 'bench_workers.csv'))
  f_log('workers ', k, ': ', round(wall, 1), ' s')
}
print(data.table::rbindlist(workers_tab))

# ---- Checks -----------------------------------------------------------------------------------------------
before <- file.info(list.files(ckpt(4L), full.names = TRUE))[, c('size', 'mtime')]
t_resume <- secs(f_run_bootstrap(ctx, B_workers, ckpt(4L), fun_file, workers = 4L))
after <- file.info(list.files(ckpt(4L), full.names = TRUE))[, c('size', 'mtime')]
f_log('resume check: ', nrow(after) - nrow(before), ' new files, existing files untouched: ',
      identical(before, after), ', ', round(t_resume, 1), ' s')
r5 <- lapply(c(1L, 4L), function(k) readRDS(f_ckpt_path(ckpt(k), 'primary', 5L)))
f_log('seed check, replicate 5 identical with 1 and 4 workers: ', identical(r5[[1]], r5[[2]]))

unlink(work_dir, recursive = TRUE)
f_log('finished in ', round(as.numeric(difftime(Sys.time(), t_start, units = 'mins')), 1), ' min')
