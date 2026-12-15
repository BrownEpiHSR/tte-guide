# Paired comparison of the untruncated run (design pilot500_notrunc, trunc = 1) with the capped primary run
# of pilot500 (trunc = 0.999). Both designs use the same seed bases, so repetition r of a scenario is the same
# simulated dataset in both; the difference is therefore computed within repetition.
#
# Usage:  Rscript sim/mc_pilot_notrunc_paired.R
# Needs:  sim/results/pilot500/ and sim/results/pilot500_notrunc/ (run sim/mc_pilot.R for both)
# Writes: sim/results/pilot500_notrunc_paired.csv, one row per scenario x outcome:
#   mean_diff   mean of (notrunc - primary) over repetitions; sd_diff, mcse_diff (= sd_diff / sqrt(n_rep)), z_diff
#   mean_abs_diff, max_abs_diff   size of the per-repetition difference
#   emp_se_primary, emp_se_notrunc, se_ratio   empirical SD of each run's estimates and their ratio
# The per-run bias against the truth is in pilot500_notrunc_summary.csv (sim/mc_pilot_summary.R pilot500_notrunc).

library(data.table)

dir_cap <- here::here('sim', 'results', 'pilot500')
dir_nt <- here::here('sim', 'results', 'pilot500_notrunc')

# Same datasets only if the truths (which use their own fixed seed) and the repetition sets agree.
for (s in c('S1_null', 'S2_protective')) {
  stopifnot(identical(
    readRDS(file.path(dir_cap, sprintf('truth_%s.rds', s))),
    readRDS(file.path(dir_nt, sprintf('truth_%s.rds', s)))
  ))
}

reps_cap <- rbindlist(lapply(
  list.files(dir_cap, pattern = '^S[0-9]_.*_[0-9]+\\.rds$', full.names = TRUE),
  readRDS
))
reps_nt <- rbindlist(lapply(
  list.files(dir_nt, pattern = '^S[0-9]_.*_[0-9]+\\.rds$', full.names = TRUE),
  readRDS
))
stopifnot(setequal(unique(reps_nt$run_id), 'notrunc'), 'primary' %in% reps_cap$run_id)

pw <- merge(
  reps_cap[run_id == 'primary', .(scenario, rep, outcome, primary = rd)],
  reps_nt[, .(scenario, rep, outcome, notrunc = rd)],
  by = c('scenario', 'rep', 'outcome')
)
# Every repetition of the smaller design must have a partner: a silent inner join would pair different sets.
stopifnot(nrow(pw) == nrow(reps_nt), nrow(pw) == nrow(reps_cap[run_id == 'primary']))

paired <- pw[,
  .(
    n_rep = .N,
    mean_diff = mean(notrunc - primary),
    sd_diff = sd(notrunc - primary),
    mcse_diff = sd(notrunc - primary) / sqrt(.N),
    mean_abs_diff = mean(abs(notrunc - primary)),
    max_abs_diff = max(abs(notrunc - primary)),
    emp_se_primary = sd(primary),
    emp_se_notrunc = sd(notrunc),
    cor_rd = cor(primary, notrunc)
  ),
  by = .(scenario, outcome)
]
paired[, `:=`(z_diff = mean_diff / mcse_diff, se_ratio = emp_se_notrunc / emp_se_primary)]
setcolorder(paired, c(
  'scenario', 'outcome', 'n_rep', 'mean_diff', 'sd_diff', 'mcse_diff', 'z_diff',
  'mean_abs_diff', 'max_abs_diff', 'emp_se_primary', 'emp_se_notrunc', 'se_ratio', 'cor_rd'
))
setorder(paired, scenario, outcome)
fwrite(paired, here::here('sim', 'results', 'pilot500_notrunc_paired.csv'))

cat('Paired notrunc - primary (within repetition):\n')
print(paired, digits = 3)
