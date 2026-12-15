# Steps of the worked example whose results are shared between chapters 9-12. Each section is
# displayed and run in the chapter that explains it (knitr::read_chunk); a chapter that only
# uses a result runs the section in a hidden chunk. f_cache() returns the saved result from
# cache_dir, or runs the code and saves it, so the expensive steps (truth, data, panels,
# bootstrap) run once per cache key. Requires _example-settings.R.

## ---- truth ----
# deadline and final window come from the strategy table
dl <- strategies[strategies$strategy == 'deadline', ]
tr <- f_cache('truth', {
  set.seed(seed_truth)
  f_sim_truth(p, H = i_study$horizon, grace = dl$grace, final_window = dl$final_window)
})
tr_out <- tr[tr$outcome == 'outcome', ]
risk <- setNames(tr_out$truth, tr_out$strategy)   # true day-1080 outcome risk by strategy
truth_rd <- c(end    = risk[['deadline_end']]    - risk[['never']],
              window = risk[['deadline_window']] - risk[['never']],
              any    = risk[['deadline_any']]    - risk[['never']])

## ---- data ----
d <- f_cache('data', {
  set.seed(seed_data)
  f_sim_gen(p, N)
})

## ---- clone ----
dl <- strategies[strategies$strategy == 'deadline', ]
cl <- f_clone(d, outcome = 't_outcome', type = 'deadline', grace = dl$grace)

## ---- panels-all ----
panel_dir <- file.path(cache_dir, 'panels')
chk <- f_cache(
  'panel_checks',
  f_prepare_panels(d, strategies, outcomes, panel_dir, keep = c('L1', 'age'))
)

## ---- estimate-one ----
# note the authors favor a non-standard R package `fastglm` to speed computation
# the f_estimate() can be easily modified to other models, or glm()
std_pop <- d[, .(id, L1, age)]
dl <- strategies[strategies$strategy == 'deadline', ]
spec_dl <- list(
  strategy = 'deadline', type = 'deadline', grace = dl$grace, final_window = dl$final_window,
  outcome = 't_outcome'
)
e <- f_cache('fit_deadline_t_outcome',
             f_estimate(file.path(panel_dir, 'panel_deadline_t_outcome.rds'), spec_dl,
                        om_vars = c('L1', 'age'), ipw_vars = c('L1', 'age'), std_pop = std_pop,
                        ipcw = TRUE, trunc = i_study$trunc, keep_weights = TRUE, check = TRUE))

## ---- estimate-never ----
pf_nv <- file.path(panel_dir, 'panel_never_t_outcome.rds')
spec_nv <- list(strategy = 'never', type = 'never', grace = NA, outcome = 't_outcome')
e_nv <- f_cache('fit_never_t_outcome',
                f_estimate(pf_nv, spec_nv,
                           om_vars = c('L1', 'age'), ipw_vars = c('L1', 'age'), std_pop = std_pop,
                           ipcw = TRUE, trunc = i_study$trunc, keep_weights = TRUE))

## ---- bootstrap ----
runs <- tibble::tibble(
  run_id = 'primary', strategies = list(c('never', 'deadline')), outcomes = list(outcomes),
  ipcw = TRUE, lag_wt = FALSE, trunc = i_study$trunc, adj = TRUE, n_boot = B)

ctx <- f_make_ctx(std_pop = std_pop, runs = runs, strategies = strategies, panel_dir = panel_dir,
                  om_vars = c('L1', 'age'), ipw_vars = c('L1', 'age'))

ckpt_dir <- file.path(cache_dir, 'ckpt')   # one checkpoint file per run x replicate
est <- f_cache('est', {
  # point estimate (b = NULL: all bootstrap weights = 1)
  pe <- f_run_all(NULL, ctx, keep_diag = FALSE)$risk
  pe[, rep := 'pe']

  # replicates, checkpointed under ckpt_dir
  t0 <- Sys.time()
  f_run_bootstrap(ctx, B, ckpt_dir, fun_file, workers = n_workers)
  message('bootstrap: ', round(difftime(Sys.time(), t0, units = 'mins'), 1), ' min')

  rbind(pe[, run_id := 'primary'], f_read_ckpt(ckpt_dir, 'primary'), fill = TRUE)
})

## ---- contrasts ----
contrasts <- tibble::tribble(
  ~contrast_id, ~ref_run,   ~ref_strategy, ~trt_run,   ~trt_strategy,
  'primary',    'primary',  'never',       'primary',  'deadline')
res <- f_cache('res', {
  draws <- f_effect_draws(est, contrasts, measures = c('risk_cif', 'risk_net'))
  f_effect_summary(draws)
})

## ---- trunc-sens ----
# Point estimates of both arms under three truncation rules: none (the primary rule, as in
# i_study$trunc) and two percentile caps.
pf_dl <- file.path(panel_dir, 'panel_deadline_t_outcome.rds')
spec_nv <- list(strategy = 'never', type = 'never', grace = NA, outcome = 't_outcome')
trunc_sens <- f_cache('trunc_sensitivity', {
  rules <- c(1, 0.999, 0.99)
  labels <- c('none (primary)', '99.9th percentile', '99th percentile')
  out <- vector('list', length(rules))
  for (k in seq_along(rules)) {
    r_dl <- f_estimate(pf_dl, spec_dl, om_vars = c('L1', 'age'), ipw_vars = c('L1', 'age'),
                       std_pop = std_pop, trunc = rules[k])$risk
    r_nv <- f_estimate(pf_nv, spec_nv, om_vars = c('L1', 'age'), ipw_vars = c('L1', 'age'),
                       std_pop = std_pop, trunc = rules[k])$risk
    out[[k]] <- data.table::data.table(
      truncation = labels[k],
      never = r_nv[t_int_end == i_study$horizon, risk_cif],
      deadline = r_dl[t_int_end == i_study$horizon, risk_cif])
  }
  data.table::rbindlist(out)[, rd := deadline - never][]
})
