# Monte Carlo pilot: bias of the point estimator of the day-1080 CIF risk difference (deadline minus never)
# in scenarios S1 (null) and S2 (protective), against the three deadline truths.
#
# Point estimates only (no bootstrap). Each repetition is saved to sim/results/pilot/<scenario>_<r>.rds and
# skipped if already present, so an interrupted run resumes by running the script again.
#
# Usage:  Rscript sim/mc_pilot.R [R] [workers]
#   R        repetitions per scenario (default 100)
#   workers  parallel workers (default: physical cores - 1)

fun_file <- here::here('R', 'ccw_functions.R')
source(fun_file)

args <- commandArgs(trailingOnly = TRUE)
R_rep <- if (length(args) >= 1) as.integer(args[1]) else 100L
workers <- if (length(args) >= 2) {
  as.integer(args[2])
} else {
  max(1L, parallel::detectCores(logical = FALSE) - 1L)
}

out_dir <- here::here('sim', 'results', 'pilot')
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Design (parameters exactly as in chapters/10-worked-example.qmd) -----------------------------------
N <- 20000L
H <- 1080L
grace <- 360
final_window <- 120

base_par <- list(
  a0 = log(1.4e-3), aL = -0.4, aA = -0.2, aU = 0, # treatment initiation rate
  d0 = log(1.7e-4), dL = 0.5, dA = 0.6, dU = 0, # outcome hazard
  m0 = log(5.5e-4), mL = 0.6, mA = 0.5, mU = 0, # death hazard
  psi_d = 0, psi_m = 0 # effect of treatment (log HR)
)
scen <- list(
  S1_null = base_par,
  S2_protective = modifyList(base_par, list(psi_d = log(0.7)))
)

strategies <- tibble::tribble(
  ~strategy, ~type, ~grace, ~final_window,
  'never', 'never', NA, NA,
  'deadline', 'deadline', grace, final_window
)
outcomes <- c('t_outcome', 't_death')

# Three estimator variants evaluated on the same dataset in each repetition
runs <- tibble::tibble(
  run_id = c('primary', 'lagged', 'notrunc'),
  strategies = list(c('never', 'deadline')),
  outcomes = list(outcomes),
  ipcw = TRUE,
  lag_wt = c(FALSE, TRUE, FALSE),
  trunc = c(0.999, 0.999, 1),
  adj = TRUE,
  n_boot = 0L
)

# ---- Truth (once per scenario) ----------------------------------------------------------------------------
truth <- data.table::rbindlist(lapply(names(scen), function(s) {
  f <- file.path(out_dir, sprintf('truth_%s.rds', s))
  if (file.exists(f)) {
    return(readRDS(f))
  }
  set.seed(11)
  tr <- data.table::as.data.table(
    f_sim_truth(scen[[s]], n = 4e5, H = H, grace = grace, final_window = final_window)
  )
  never <- tr[strategy == 'never', .(outcome, never = truth)]
  rd <- merge(tr[strategy != 'never'], never, by = 'outcome')
  rd[, `:=`(scenario = s, truth_rd = truth - never, target = sub('^deadline_', '', strategy))]
  rd <- rd[, .(scenario, outcome, target, truth_rd)]
  saveRDS(rd, f)
  rd
}))
f_log('truth RD:')
print(data.table::dcast(truth, scenario + outcome ~ target, value.var = 'truth_rd'), digits = 4)

# ---- One repetition ---------------------------------------------------------------------------------------
# Returns 'done', 'skipped' or the error message. Errors are logged and nothing is saved, so a rerun retries.
f_pilot_rep <- function(task) {
  s <- task$scenario
  r <- task$r
  out <- file.path(out_dir, sprintf('%s_%03d.rds', s, r))
  if (file.exists(out)) {
    return('skipped')
  }
  pdir <- file.path(tempdir(), sprintf('pilot_%s_%03d', s, r))
  on.exit(unlink(pdir, recursive = TRUE), add = TRUE)
  t0 <- Sys.time()
  res <- tryCatch(
    {
      set.seed(5000 + r)
      d <- f_sim_gen(scen[[s]], N)
      f_prepare_panels(d, strategies, outcomes, pdir, keep = c('L1', 'age'))
      ctx <- f_make_ctx(
        std_pop = d[, .(id, L1, age)],
        runs = runs,
        strategies = strategies,
        panel_dir = pdir,
        om_vars = c('L1', 'age'),
        ipw_vars = c('L1', 'age')
      )
      x <- f_run_all(NULL, ctx)$risk[t_int_end == H]
      w <- data.table::dcast(x, run_id + outcome ~ strategy, value.var = 'risk_cif')
      w[, `:=`(
        scenario = s,
        rep = r,
        risk_never = never,
        risk_deadline = deadline,
        rd = deadline - never,
        secs = as.numeric(difftime(Sys.time(), t0, units = 'secs'))
      )]
      w[, .(scenario, rep, run_id, outcome, risk_never, risk_deadline, rd, secs)]
    },
    error = function(e) conditionMessage(e)
  )
  if (is.character(res)) {
    cat(
      sprintf('%s | %s rep %d | %s\n', format(Sys.time()), s, r, res),
      file = file.path(out_dir, 'errors.log'),
      append = TRUE
    )
    return(res)
  }
  f_save_atomic(res, out)
  'done'
}

# ---- Run --------------------------------------------------------------------------------------------------
tasks <- unlist(
  lapply(names(scen), function(s) lapply(seq_len(R_rep), function(r) list(scenario = s, r = r))),
  recursive = FALSE
)
f_log('reps per scenario: ', R_rep, ' | tasks: ', length(tasks), ' | workers: ', workers)
t0 <- Sys.time()
if (workers <= 1L) {
  status <- lapply(tasks, f_pilot_rep)
} else {
  cl <- parallel::makeCluster(workers)
  parallel::clusterExport(
    cl,
    c('fun_file', 'out_dir', 'N', 'H', 'scen', 'strategies', 'outcomes', 'runs'),
    envir = environment()
  )
  parallel::clusterEvalQ(cl, {
    source(fun_file)
    data.table::setDTthreads(1L)
    NULL
  })
  status <- parallel::parLapplyLB(cl, tasks, f_pilot_rep)
  parallel::stopCluster(cl)
}
status <- unlist(status)
f_log(
  'finished in ', round(as.numeric(difftime(Sys.time(), t0, units = 'mins')), 1), ' min | ',
  'done ', sum(status == 'done'), ', skipped ', sum(status == 'skipped'),
  ', failed ', sum(!status %in% c('done', 'skipped'))
)
