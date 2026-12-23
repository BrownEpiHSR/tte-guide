# One dataset with unmeasured confounding (scenario S3: treatment has no effect on the outcome or on death), analysed
# as in the worked example: N = 20,000, B = 100, untruncated weights. The true risk differences are 0, so whatever the
# estimate shows is bias. One dataset only: the average bias is in sim/results/s3_summary.csv (sim/mc_pilot.R, design s3).
#
# Usage:  Rscript sim/s3_demo.R [workers]      (default 4; the result does not depend on it)
# Writes: sim/results/s3_demo/estimates.csv, one row per outcome. Panels and checkpoints go to tempdir().

fun_file <- here::here('R', 'ccw_functions.R')
source(fun_file)
args <- commandArgs(trailingOnly = TRUE)
workers <- if (length(args)) as.integer(args[1]) else 4L

scenario <- 'S3_null_U_confound'
source(here::here('chapters', '_example-dgp.R')) # defines p
N <- 20000L
B <- 100L
covs <- c('L1', 'age')
outcomes <- c('t_outcome', 't_death')
strategies <- tibble::tribble(
  ~strategy, ~type, ~grace, ~final_window,
  'never', 'never', NA, NA,
  'deadline', 'deadline', 360, 120
)

set.seed(11) # seed_truth of the worked example
truth <- data.table::as.data.table(f_sim_truth(p, H = i_study$horizon, grace = 360, final_window = 120))
truth[, rd := truth - truth[strategy == 'never'], by = outcome]
f_log('truth (all risk differences should be 0):')
print(truth)

set.seed(1000) # seed_data of the worked example
d <- f_sim_gen(p, N)
panel_dir <- file.path(tempdir(), 's3_panels')
f_prepare_panels(d, strategies, outcomes, panel_dir, keep = covs)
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
ctx <- f_make_ctx(d[, .(id, L1, age)], runs, strategies, panel_dir, om_vars = covs, ipw_vars = covs)
pe <- f_run_all(NULL, ctx)$risk[, rep := 'pe']
ckpt_dir <- file.path(tempdir(), 's3_ckpt')
f_run_bootstrap(ctx, B, ckpt_dir, fun_file, workers = workers)
est <- rbind(pe, f_read_ckpt(ckpt_dir, 'primary'), fill = TRUE)
stopifnot(all(f_rep_counts(est)$n_rep == B))

contrasts <- tibble::tribble(
  ~contrast_id, ~ref_run, ~ref_strategy, ~trt_run, ~trt_strategy,
  'primary', 'primary', 'never', 'primary', 'deadline'
)
res <- f_effect_summary(f_effect_draws(est, contrasts, measures = 'risk_cif'))[t_int_end == i_study$horizon]
out <- res[, .(
  outcome, n_people = N, n_rep, risk_never = ref, risk_deadline = trt, rd, rd_lo, rd_hi, rr, rr_lo, rr_hi
)]
out <- cbind(out, f_evalue(out$rr, out$rr_lo, out$rr_hi))
out[, truth_rd := truth[strategy == 'deadline_end', rd][match(outcome, paste0('t_', truth[strategy == 'deadline_end', outcome]))]]
data.table::setorder(out, -outcome)

out_dir <- here::here('sim', 'results', 's3_demo')
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
data.table::fwrite(out, file.path(out_dir, 'estimates.csv'))
print(out)
