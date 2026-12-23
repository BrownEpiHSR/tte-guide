# Monte Carlo pilot: bias of the point estimator of the day-1080 CIF risk difference (deadline minus never)
# in scenarios S1 (null) and S2 (protective), against the three deadline truths. Design 's3' runs scenario S3
# (no effect, unmeasured confounding) instead: there the bias is the result, not an error of the pipeline.
#
# Point estimates only (no bootstrap). Each repetition is saved to sim/results/<design>/<scenario>_<r>.rds and
# skipped if already present, so an interrupted run resumes by running the script again.
#
# Usage:  Rscript sim/mc_pilot.R [R] [workers] [design]
#   R        repetitions per scenario (default 100)
#   workers  parallel workers (default: physical cores - 1)
#   design   'pilot' (default; R = 100 pilot), 'pilot500', 's3', ... (see `designs` below); also the output folder name

fun_file <- here::here('R', 'ccw_functions.R')
source(fun_file)

args <- commandArgs(trailingOnly = TRUE)
R_rep <- if (length(args) >= 1) as.integer(args[1]) else 100L
workers <- if (length(args) >= 2) {
  as.integer(args[2])
} else {
  max(1L, parallel::detectCores(logical = FALSE) - 1L)
}

design <- if (length(args) >= 3) args[3] else 'pilot'

# Designs: seed base per scenario (repetition r uses set.seed(seed_base + r)) and the estimator runs.
# 'pilot' reused one seed base in both scenarios, so their errors were correlated; 'pilot500' separates them.
designs <- list(
  pilot = list(
    seed_base = c(S1_null = 5000L, S2_protective = 5000L),
    run_ids = c('primary', 'lagged', 'notrunc')
  ),
  pilot500 = list(
    seed_base = c(S1_null = 5000L, S2_protective = 15000L),
    run_ids = c('primary', 'noipcw')
  ),
  # Same seed bases as pilot500, so repetition r simulates the same dataset: the untruncated run (the library
  # default since task 024) is paired with pilot500's primary (trunc = 0.999) within repetition.
  pilot500_notrunc = list(
    seed_base = c(S1_null = 5000L, S2_protective = 15000L),
    run_ids = 'notrunc'
  ),
  # Same seed bases and run as pilot500_notrunc, but run after the never-arm censoring model became a Poisson
  # rate model (pilot500_notrunc used the binomial cloglog model). The model family is the library default at
  # run time, not a run setting; repetition r is paired with pilot500_notrunc in sim/mc_pilot_poisson_paired.R.
  pilot500_poisson = list(
    seed_base = c(S1_null = 5000L, S2_protective = 15000L),
    run_ids = 'notrunc'
  ),
  # Unmeasured confounding: the default analysis (notrunc) and the same analysis without censoring weights,
  # to show that weights built from measured covariates cannot remove it.
  s3 = list(
    seed_base = c(S3_null_U_confound = 25000L),
    run_ids = c('notrunc', 'noipcw')
  )
)
if (!design %in% names(designs)) {
  stop('unknown design: ', design, call. = FALSE)
}
seed_base <- designs[[design]]$seed_base

out_dir <- here::here('sim', 'results', design)
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Design (parameters exactly as in chapters/_example-dgp.R; keep the two in sync) ---------------------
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
  S2_protective = modifyList(base_par, list(psi_d = log(0.7))),
  S3_null_U_confound = modifyList(base_par, list(aU = -0.5, dU = 0.4, mU = 0.5))
)
scen <- scen[names(seed_base)] # only the scenarios of this design

strategies <- tibble::tribble(
  ~strategy, ~type, ~grace, ~final_window,
  'never', 'never', NA, NA,
  'deadline', 'deadline', grace, final_window
)
outcomes <- c('t_outcome', 't_death')

# Estimator variants, all evaluated on the same dataset in each repetition; the design picks a subset.
# noipcw: no censoring weights. In S1/S2 all confounding is baseline and the outcome model adjusts for it,
# so this run is also consistent and isolates the contribution of the weights.
runs_all <- tibble::tibble(
  run_id = c('primary', 'lagged', 'notrunc', 'noipcw'),
  strategies = list(c('never', 'deadline')),
  outcomes = list(outcomes),
  ipcw = c(TRUE, TRUE, TRUE, FALSE),
  lag_wt = c(FALSE, TRUE, FALSE, FALSE),
  trunc = c(0.999, 0.999, 1, 0.999),
  adj = TRUE,
  n_boot = 0L
)
runs <- runs_all[match(designs[[design]]$run_ids, runs_all$run_id), ]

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
      set.seed(seed_base[[s]] + r)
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
f_log('design: ', design, ' | reps per scenario: ', R_rep, ' | tasks: ', length(tasks), ' | workers: ', workers)
t0 <- Sys.time()
if (workers <= 1L) {
  status <- lapply(tasks, f_pilot_rep)
} else {
  cl <- parallel::makeCluster(workers)
  parallel::clusterExport(
    cl,
    c('fun_file', 'out_dir', 'N', 'H', 'scen', 'strategies', 'outcomes', 'runs', 'seed_base'),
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
