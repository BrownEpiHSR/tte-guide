# Settings for the worked example (chapters 9-12). Every chapter of the example sources this file.
# Results are cached under _example_cache/<key>/, where the key is a hash of this file,
# _example-dgp.R, _example-build.R and R/ccw_functions.R: changing any of them starts a new
# cache, so stale results are never reused. Chapters are frozen (freeze: auto) and re-execute
# only when their own .qmd changes; after editing any of those four files, re-render chapters
# 9-12 explicitly (e.g. `quarto render chapters/09-sim-data.qmd`).

# Path to the function library. Bootstrap workers re-source this file, so the path must be
# absolute.
fun_file <- here::here('R', 'ccw_functions.R')

# --- Simulation size ----------------------------------------------------------------------------
# Defaults are a quick demonstration. Increase N and B for stable estimates (see the simulation
# chapters).
N         <- 20000L   # people in the observational dataset
B         <- 100L     # Bayesian-bootstrap replicates (use >= 1,000 for reporting)
n_workers <- 4L       # parallel workers for the bootstrap (1 = serial)
scenario  <- 'S2_protective'   # 'S1_null' | 'S2_protective' | 'S3_null_U_confound'

# --- Analysis settings (defaults) ---------------------------------------------------------------
# Defined BEFORE sourcing the library so they override the library defaults. In the real project
# these live in one parameter file; every analytic choice changes an estimate and should be
# logged there.
i_study <- list(
  horizon     = 1080L,          # days of follow-up
  interval    = 30L,            # discrete-time interval width (days)
  min_cell    = 11L,            # small-cell suppression threshold (optional; data-use agreements)
  tie_rule    = 'event_first',  # same-day ties: outcome > death > artificial censor > admin end
  allow_time0 = FALSE,          # stop if any clone has zero follow-up
  trunc       = 1,              # no cap by default; percentile caps are a sensitivity analysis
  seed        = 20260803L       # bootstrap replicate b uses set.seed(seed + b)
)
# natural cubic spline on the interval midpoint
i_spline <- list(tk = c(180, 360, 720), bk = c(0, 1080))

source(fun_file)

# --- Strategies and outcomes --------------------------------------------------------------------
strategies <- tibble::tribble(
  ~strategy,  ~type,      ~grace, ~final_window,
  'never',    'never',    NA,     NA,
  'deadline', 'deadline', 360,    120
)
# primary outcome and all-cause death (the death panel has one rate model)
outcomes <- c('t_outcome', 't_death')

# --- Data-generating process (scenario parameters; described in the simulated-data chapter) -----
# defines base_par, scen and p = scen[[scenario]]
source(here::here('chapters', '_example-dgp.R'))

# --- Seeds --------------------------------------------------------------------------------------
seed_truth <- 11L     # f_sim_truth()
seed_data  <- 1000L   # f_sim_gen()
set.seed(2026)

# --- Cache --------------------------------------------------------------------------------------
cache_key <- f_cache_key(c(
  here::here('chapters', c('_example-settings.R', '_example-dgp.R', '_example-build.R')),
  fun_file
))
# data, truth, panels, fits, bootstrap checkpoints
cache_dir <- here::here('_example_cache', cache_key)
