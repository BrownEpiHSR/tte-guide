# Monte Carlo check with a time-varying confounder S: error of the day-1080 risks and risk difference (deadline minus
# never) under different censoring weights and final-window widths. Point estimates only (no bootstrap).
#
# Each dataset is saved to sim/results/<out>/<scenario>_<r>.rds and skipped if present, so an interrupted run resumes
# by running the script again. Use a new <out> after any change to the code or settings.
#
# Usage:  Rscript sim/mc_tvc.R [R] [workers] [out] [scenarios]
#   R          datasets per scenario (default 200)
#   workers    parallel workers (default: physical cores - 1). Works on Windows, macOS and Linux
#   out        folder under sim/results (default 'tvc')
#   scenarios  comma-separated subset of the names in `scen` (default: all)

fun_file <- here::here('R', 'ccw_functions.R')
gen_file <- here::here('sim', 'tvc_generator.R')
source(fun_file)
source(gen_file)

args <- commandArgs(trailingOnly = TRUE)
R_rep <- if (length(args) >= 1) as.integer(args[1]) else 200L
workers <- if (length(args) >= 2) as.integer(args[2]) else max(1L, parallel::detectCores(logical = FALSE) - 1L)
out_dir <- here::here('sim', 'results', if (length(args) >= 3) args[3] else 'tvc')
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Design -----------------------------------------------------------------------------------------------
N <- 50000L
H <- 1080L
grace <- 360
windows <- c(120, 60, 30)

more <- log(4) # ill people start treatment 4 times as often
less <- log(0.2) # ill people start treatment one fifth as often
scen <- list(
  noconf_null = f_tvc_par(aS = 0, a0 = log(1.6e-3)), # S affects the outcome but not initiation: no confounding by S
  more_null = f_tvc_par(aS = more, a0 = log(1e-3)),
  less_null = f_tvc_par(aS = less, a0 = log(3e-3)),
  more_prot = f_tvc_par(aS = more, a0 = log(1e-3), psi_d = log(0.7)),
  # treatment has no direct effect on the outcome but halves the odds of becoming ill (treatment-confounder feedback)
  more_feedback = f_tvc_par(aS = more, a0 = log(1e-3), bA = log(0.5))
)
# dataset r of a scenario uses set.seed(seed_base + r), so results do not depend on the number of workers
seed_base <- c(noconf_null = 1100000L, more_null = 1200000L, less_null = 1300000L, more_prot = 1400000L, more_feedback = 1500000L)
if (length(args) >= 4) {
  pick <- strsplit(args[4], ',')[[1]]
  if (!all(pick %in% names(scen))) stop('unknown scenario in: ', args[4], call. = FALSE)
  scen <- scen[pick]
}

# ---- One dataset ------------------------------------------------------------------------------------------
# weights : none | baseline (L1, age, S at time zero) | updated (L1, age, S updated each interval) | updated_lagged
# model   : constant = baseline covariates have constant effects over follow-up (library default)
#           by_S0    = every model fitted separately by S at time zero, then averaged over the cohort
f_tvc_rep <- function(task) {
  s <- task$scenario
  r <- task$r
  out <- file.path(out_dir, sprintf('%s_%04d.rds', s, r))
  if (file.exists(out)) {
    return('skipped')
  }
  f <- tempfile(fileext = '.rds')
  on.exit(unlink(f), add = TRUE)
  t0 <- Sys.time()
  res <- tryCatch(
    {
      set.seed(seed_base[[s]] + r)
      x <- f_tvc_draw(N)
      truth <- f_tvc_truth(scen[[s]], x, H, grace)
      g <- f_tvc_gen(scen[[s]], x)
      rm(x)
      base <- c('L1', 'age', 'S0')
      rows <- list()
      fit <- function(dta_file, st, weights, base) {
        f_estimate(
          dta_file,
          c(st, outcome = 't_outcome'),
          om_vars = base,
          ipw_vars = if (weights == 'baseline') base else c(setdiff(base, 'S0'), 'S'),
          std_pop = pop[, c('id', base), with = FALSE],
          ipcw = weights != 'none',
          lag_wt = weights == 'updated_lagged',
          check = FALSE # om_vars are constant within person by construction
        )
      }
      ok <- function(e) {
        fl <- c(as.list(e$flags), as.list(e$flags_censoring))
        fl <- unlist(fl[names(fl) != 'aliased'])
        all(fl[!is.na(fl)] == 1)
      }
      add <- function(st, weights, model = 'constant') {
        if (model == 'constant') {
          pop <<- g$d
          e <- list(fit(f, st, weights, base))
          share <- 1
        } else {
          full <- readRDS(f)
          e <- lapply(0:1, function(v) {
            fv <- tempfile(fileext = '.rds')
            on.exit(unlink(fv))
            saveRDS(full[S0 == v], fv, compress = FALSE)
            pop <<- g$d[S0 == v]
            fit(fv, st, weights, c('L1', 'age'))
          })
          share <- c(mean(g$d$S0 == 0), mean(g$d$S0 == 1))
        }
        rows[[length(rows) + 1L]] <<- data.table::data.table(
          scenario = s, rep = r, arm = st$strategy, window = st$final_window, weights = weights, model = model,
          est = sum(share * vapply(e, function(z) z$risk[t_int_end == H, risk_cif], 0)),
          truth = truth[[st$strategy]],
          max_w = max(vapply(e, function(z) z$weights$ipcw$max, 0)),
          fits_ok = all(vapply(e, ok, TRUE))
        )
      }
      make_panel <- function(st) {
        cl <- f_clone(g$d, 't_outcome', st$type, st$grace)
        pnl <- f_panel(cl, f_grid(st$type, st$grace, st$final_window), keep = base, tv = g$tv, tv_vars = 'S')
        f_panel_checks(pnl, cl)
        saveRDS(pnl, f, compress = FALSE)
      }
      pop <- NULL

      st <- list(strategy = 'never', type = 'never', grace = NA_real_, final_window = NA_real_)
      make_panel(st)
      for (w in c('none', 'baseline', 'updated', 'updated_lagged')) add(st, w)
      for (w in c('none', 'baseline', 'updated')) add(st, w, 'by_S0')
      for (win in windows) {
        st <- list(strategy = 'deadline', type = 'deadline', grace = grace, final_window = win)
        make_panel(st)
        ws <- if (win == windows[1]) c('none', 'baseline', 'updated') else 'updated'
        for (w in ws) for (m in c('constant', 'by_S0')) add(st, w, m)
      }
      z <- data.table::rbindlist(rows)
      z[, secs := as.numeric(difftime(Sys.time(), t0, units = 'secs'))]
      z[]
    },
    error = function(e) conditionMessage(e)
  )
  if (is.character(res)) {
    cat(sprintf('%s | %s %d | %s\n', format(Sys.time()), s, r, res), file = file.path(out_dir, 'errors.log'), append = TRUE)
    return('failed')
  }
  f_save_atomic(res, out)
  'done'
}

# Same fit as the library's f_fit_glm(), without the null model that fastglm() also fits and the library does not use
# tol is set because fastglmPure() defaults to 1e-7, but fastglm() to 1e-8
f_fit_glm_lean <- function(X, y, family, weights, offset = NULL) {
  if (is.null(offset)) {
    offset <- rep(0, length(y))
  }
  fit <- fastglm::fastglmPure(x = X, y = as.numeric(y), family = family, weights = weights, offset = offset, method = 3, tol = 1e-8)
  fit$cols <- colnames(X)
  fit$conv_ok <- isTRUE(fit$converged)
  fit$rank_ok <- fit$rank == ncol(X)
  fit$aliased <- colnames(X)[is.na(fit$coefficients)]
  fit
}
f_fit_glm <- f_fit_glm_lean

# ---- Run --------------------------------------------------------------------------------------------------
# Ordered by dataset, then scenario, so a run stopped early has about the same number of datasets in every scenario
tasks <- unlist(lapply(seq_len(R_rep), function(r) lapply(names(scen), function(s) list(scenario = s, r = r))), recursive = FALSE)
f_log('datasets per scenario: ', R_rep, ' | tasks: ', length(tasks), ' | workers: ', workers, ' | ', out_dir)
t0 <- Sys.time()
if (workers <= 1L) {
  data.table::setDTthreads(1L)
  status <- lapply(tasks, f_tvc_rep)
} else {
  cl <- parallel::makeCluster(workers)
  parallel::clusterExport(cl, c('fun_file', 'gen_file'))
  parallel::clusterEvalQ(cl, {
    source(fun_file)
    source(gen_file)
    data.table::setDTthreads(1L)
    NULL
  })
  # after sourcing, so that the lean fit replaces the library's in every worker
  parallel::clusterExport(cl, c('out_dir', 'N', 'H', 'grace', 'windows', 'scen', 'seed_base', 'f_fit_glm'))
  status <- parallel::clusterApplyLB(cl, tasks, f_tvc_rep)
  parallel::stopCluster(cl)
}
status <- unlist(status)
f_log(
  'finished in ', round(as.numeric(difftime(Sys.time(), t0, units = 'mins')), 1), ' min | done ', sum(status == 'done'),
  ', skipped ', sum(status == 'skipped'), ', failed ', sum(status == 'failed')
)
