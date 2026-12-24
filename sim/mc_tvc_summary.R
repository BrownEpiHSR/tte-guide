# Summarise sim/mc_tvc.R.  Usage: Rscript sim/mc_tvc_summary.R [out]
# Writes <out>_risk.csv (each arm) and <out>_rd.csv (risk difference) to sim/results.
#   estimate = mean estimate; error = mean(estimate - truth), with the truth taken in the same simulated people
#   mcse     = Monte Carlo standard error of the error; z = error / mcse; rmse = root mean squared error
library(data.table)
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args) >= 1) args[1] else 'tvc'
files <- list.files(here::here('sim', 'results', out), '_[0-9]{4}[.]rds$', full.names = TRUE)
if (!length(files)) stop('no results in ', out, call. = FALSE)
x <- rbindlist(lapply(files, readRDS))
cat(length(files), 'datasets;', x[fits_ok == FALSE, .N], 'estimates with a model that did not converge or was rank deficient;',
  x[!is.finite(est), .N], 'non-finite estimates\n')
print(x[, .(datasets = uniqueN(rep)), by = scenario])

f_perf <- function(est, truth) {
  e <- est - truth
  mcse <- sd(e) / sqrt(length(e))
  list(n = length(e), truth = mean(truth), estimate = mean(est), error = mean(e), mcse = mcse, z = mean(e) / mcse, rmse = sqrt(mean(e^2)))
}
risk <- x[, f_perf(est, truth), by = .(scenario, arm, window, weights, model)]
nv <- x[arm == 'never', .(scenario, rep, weights, model, est_n = est, truth_n = truth)]
rd <- merge(x[arm == 'deadline'], nv, by = c('scenario', 'rep', 'weights', 'model'))
rd <- rd[, f_perf(est - est_n, truth - truth_n), by = .(scenario, window, weights, model)]
setorder(rd, scenario, model, -window, weights)
setorder(risk, scenario, -arm, model, -window, weights)
fwrite(risk, here::here('sim', 'results', paste0(out, '_risk.csv')))
fwrite(rd, here::here('sim', 'results', paste0(out, '_rd.csv')))
options(width = 150)
print(risk, digits = 3, nrows = 200)
print(rd, digits = 3, nrows = 200)
