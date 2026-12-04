# Summarize the Monte Carlo pilot (sim/mc_pilot.R): bias of the day-1080 CIF risk difference against each
# deadline truth, with Monte Carlo standard errors (Morris et al. 2019).
#
# Usage:  Rscript sim/mc_pilot_summary.R
# Writes: sim/results/pilot_summary.csv (one row per scenario x run x outcome)

library(data.table)

res_dir <- here::here('sim', 'results', 'pilot')

reps <- rbindlist(lapply(
  list.files(res_dir, pattern = '^S[0-9]_.*_[0-9]+\\.rds$', full.names = TRUE),
  readRDS
))
truth <- rbindlist(lapply(
  list.files(res_dir, pattern = '^truth_.*\\.rds$', full.names = TRUE),
  readRDS
))
truth[, outcome := paste0('t_', outcome)] # truth labels 'outcome'/'death'; estimates use panel names
truth_w <- dcast(truth, scenario + outcome ~ target, value.var = 'truth_rd')
setnames(truth_w, c('end', 'window', 'any'), paste0('truth_', c('end', 'window', 'any')))

smry <- reps[,
  .(n_rep = .N, mean_rd = mean(rd), emp_se = sd(rd)),
  by = .(scenario, run_id, outcome)
]
smry <- merge(smry, truth_w, by = c('scenario', 'outcome'))
# MCSE of bias equals MCSE of the mean estimate; the truth is treated as fixed. It is not exact: in S2 its
# own Monte Carlo SD is about 0.00025 (20 truth seeds, n = 4e5), roughly half the MCSE here, so |z| is
# somewhat overstated. In S1 the truth RD is exactly 0 (no effect -> identical event times under every strategy).
smry[, mcse_bias := emp_se / sqrt(n_rep)]
for (tg in c('end', 'window', 'any')) {
  b <- smry$mean_rd - smry[[paste0('truth_', tg)]]
  smry[, (paste0('bias_', tg)) := b]
  smry[, (paste0('z_', tg)) := b / mcse_bias]
}
setcolorder(smry, c(
  'scenario', 'run_id', 'outcome', 'n_rep', 'mean_rd', 'emp_se', 'mcse_bias',
  'truth_end', 'bias_end', 'z_end',
  'truth_window', 'bias_window', 'z_window',
  'truth_any', 'bias_any', 'z_any'
))
setorder(smry, scenario, outcome, run_id)

fwrite(smry, here::here('sim', 'results', 'pilot_summary.csv'))
print(smry[, .(
  scenario, run_id, outcome, n_rep,
  mean_rd = round(mean_rd, 4), emp_se = round(emp_se, 4), mcse = round(mcse_bias, 4),
  bias_end = round(bias_end, 4), z_end = round(z_end, 1),
  bias_win = round(bias_window, 4), z_win = round(z_window, 1),
  bias_any = round(bias_any, 4), z_any = round(z_any, 1)
)])
