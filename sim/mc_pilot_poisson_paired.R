# Paired comparison of the never-arm censoring model: Poisson rate model (design pilot500_poisson, the library
# default since the change) against the binomial cloglog model (design pilot500_notrunc, run before it). Both
# designs use the same seed bases and the same run (trunc = 1, lag_wt = FALSE), so repetition r of a scenario is
# the same simulated dataset in both; the difference is therefore computed within repetition.
#
# Usage:  Rscript sim/mc_pilot_poisson_paired.R
# Needs:  sim/results/pilot500_notrunc/ and sim/results/pilot500_poisson/ (run sim/mc_pilot.R for both)
# Writes: sim/results/pilot500_poisson_paired.csv, one row per scenario x outcome:
#   mean_diff   mean of (poisson - cloglog) over repetitions; sd_diff, mcse_diff (= sd_diff / sqrt(n_rep)), z_diff
#   mean_abs_diff, max_abs_diff   size of the per-repetition difference
#   emp_se_cloglog, emp_se_poisson, se_ratio   empirical SD of each run's estimates and their ratio
# The per-run bias against the truth is in pilot500_poisson_summary.csv (sim/mc_pilot_summary.R pilot500_poisson).

library(data.table)

dir_cl <- here::here('sim', 'results', 'pilot500_notrunc')
dir_po <- here::here('sim', 'results', 'pilot500_poisson')

# Same datasets only if the truths (which use their own fixed seed) and the repetition sets agree.
for (s in c('S1_null', 'S2_protective')) {
  stopifnot(identical(
    readRDS(file.path(dir_cl, sprintf('truth_%s.rds', s))),
    readRDS(file.path(dir_po, sprintf('truth_%s.rds', s)))
  ))
}

f_read_reps <- function(dir) {
  rbindlist(lapply(
    list.files(dir, pattern = '^S[0-9]_.*_[0-9]+\\.rds$', full.names = TRUE),
    readRDS
  ))
}
reps_cl <- f_read_reps(dir_cl)
reps_po <- f_read_reps(dir_po)
stopifnot(setequal(unique(reps_cl$run_id), 'notrunc'), setequal(unique(reps_po$run_id), 'notrunc'))

pw <- merge(
  reps_cl[, .(scenario, rep, outcome, cloglog = rd)],
  reps_po[, .(scenario, rep, outcome, poisson = rd)],
  by = c('scenario', 'rep', 'outcome')
)
# Every repetition must have a partner: a silent inner join would pair different sets.
stopifnot(nrow(pw) == nrow(reps_cl), nrow(pw) == nrow(reps_po))

paired <- pw[,
  .(
    n_rep = .N,
    mean_diff = mean(poisson - cloglog),
    sd_diff = sd(poisson - cloglog),
    mcse_diff = sd(poisson - cloglog) / sqrt(.N),
    mean_abs_diff = mean(abs(poisson - cloglog)),
    max_abs_diff = max(abs(poisson - cloglog)),
    emp_se_cloglog = sd(cloglog),
    emp_se_poisson = sd(poisson),
    cor_rd = cor(cloglog, poisson)
  ),
  by = .(scenario, outcome)
]
paired[, `:=`(z_diff = mean_diff / mcse_diff, se_ratio = emp_se_poisson / emp_se_cloglog)]
setcolorder(paired, c(
  'scenario', 'outcome', 'n_rep', 'mean_diff', 'sd_diff', 'mcse_diff', 'z_diff',
  'mean_abs_diff', 'max_abs_diff', 'emp_se_cloglog', 'emp_se_poisson', 'se_ratio', 'cor_rd'
))
setorder(paired, scenario, outcome)
fwrite(paired, here::here('sim', 'results', 'pilot500_poisson_paired.csv'))

cat('Paired poisson - cloglog (within repetition):\n')
print(paired, digits = 3)
