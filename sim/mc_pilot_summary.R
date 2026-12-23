# Summarize the Monte Carlo pilot (sim/mc_pilot.R): bias of the day-1080 CIF risk difference against each
# deadline truth, with Monte Carlo standard errors (Morris et al. 2019).
#
# Usage:  Rscript sim/mc_pilot_summary.R [design]
#   design  results folder under sim/results/ (default 'pilot')
# Writes: sim/results/<design>_summary.csv (one row per scenario x run x outcome) and, if a 'noipcw' run is
#         present, sim/results/<design>_paired.csv (primary minus noipcw, paired within repetition).
#         Design 's3' also gets mean_rr, rr_geo = exp(mean log RR) and the E-value of rr_geo.

library(data.table)

args <- commandArgs(trailingOnly = TRUE)
design <- if (length(args) >= 1) args[1] else 'pilot'
res_dir <- here::here('sim', 'results', design)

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
# z_adj adds the truth's own Monte Carlo SD: 0.00025 for the S2 outcome RD (measured in the R = 100 pilot);
# 0 where the truth RD is exactly 0 (all S1 and S3 rows; S2 death, as treatment has no effect on death).
smry[, mcse_bias := emp_se / sqrt(n_rep)]
smry[, truth_sd := fifelse(scenario == 'S2_protective' & outcome == 't_outcome', 0.00025, 0)]
for (tg in c('end', 'window', 'any')) {
  b <- smry$mean_rd - smry[[paste0('truth_', tg)]]
  smry[, (paste0('bias_', tg)) := b]
  smry[, (paste0('z_', tg)) := b / mcse_bias]
  smry[, (paste0('zadj_', tg)) := b / sqrt(mcse_bias^2 + truth_sd^2)]
}
setcolorder(smry, c(
  'scenario', 'run_id', 'outcome', 'n_rep', 'mean_rd', 'emp_se', 'mcse_bias', 'truth_sd',
  'truth_end', 'bias_end', 'z_end', 'zadj_end',
  'truth_window', 'bias_window', 'z_window', 'zadj_window',
  'truth_any', 'bias_any', 'z_any', 'zadj_any'
))
setorder(smry, scenario, outcome, run_id)

if (design == 's3') {
  source(here::here('R', 'ccw_functions.R')) # f_evalue()
  rr <- reps[,
    .(mean_rr = mean(risk_deadline / risk_never), rr_geo = exp(mean(log(risk_deadline / risk_never)))),
    by = .(scenario, run_id, outcome)
  ]
  rr[, evalue_rr_geo := f_evalue(rr_geo)$evalue_est]
  smry <- merge(smry, rr, by = c('scenario', 'run_id', 'outcome'))
  setorder(smry, scenario, outcome, run_id)
  print(smry[, .(run_id, outcome, mean_rr, rr_geo, evalue_rr_geo)], digits = 4)
}

fwrite(smry, here::here('sim', 'results', paste0(design, '_summary.csv')))
print(smry[, .(
  scenario, run_id, outcome, n_rep,
  mean_rd = round(mean_rd, 4), emp_se = round(emp_se, 4), mcse = round(mcse_bias, 5),
  bias_end = round(bias_end, 4), zadj_end = round(zadj_end, 1),
  bias_win = round(bias_window, 4), zadj_win = round(zadj_window, 1),
  bias_any = round(bias_any, 4), zadj_any = round(zadj_any, 1)
)])

# Paired difference primary - noipcw: both runs use the same simulated dataset in a repetition, so the
# difference is computed within repetition and its MCSE uses the SD of the differences.
if (all(c('primary', 'noipcw') %in% reps$run_id)) {
  pw <- dcast(reps[run_id %in% c('primary', 'noipcw')], scenario + rep + outcome ~ run_id, value.var = 'rd')
  pw <- pw[!is.na(primary) & !is.na(noipcw)]
  paired <- pw[,
    .(
      n_rep = .N,
      mean_diff = mean(primary - noipcw),
      sd_diff = sd(primary - noipcw),
      mcse_diff = sd(primary - noipcw) / sqrt(.N),
      cor_rd = cor(primary, noipcw)
    ),
    by = .(scenario, outcome)
  ]
  paired[, z_diff := mean_diff / mcse_diff]
  setorder(paired, scenario, outcome)
  fwrite(paired, here::here('sim', 'results', paste0(design, '_paired.csv')))
  cat('
Paired primary - noipcw (within repetition):
')
  print(paired, digits = 3)
}
