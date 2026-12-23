# Descriptions for the function reference (Appendix B). One fn_doc() per function in R/ccw_functions.R.
# The code, its comments, the line numbers and the links between functions are read from that file when the book is
# built; only the descriptions are written here. The build stops if a function has no description, or the reverse.
#   what    : what the function does
#   args    : arguments worth explaining (omitted for small helpers)
#   returns : what comes back
fn_doc <- function(name, what, args = character(0), returns = '') {
  list(name = name, what = what, args = args, returns = returns)
}

fn_docs <- list(
  # ---- 1. Utilities
  fn_doc('f_log', 'Prints a message with the time. Never pass it person-level data.'),
  fn_doc('f_check_cols', 'Stops with a clear message if a table lacks a required column.'),
  fn_doc(
    'f_save_atomic',
    'Saves an object under a temporary name and then renames it, so that an interrupted job never leaves a half-written file.'
  ),
  fn_doc(
    'f_cache_key',
    'Makes a short code from the contents of a set of files. The worked example uses it to name its results folder, so that a change to the settings or code starts a new, empty folder.',
    returns = 'a 12-character string'
  ),
  fn_doc(
    'f_cache',
    'Returns a saved result if there is one. Otherwise it runs the code, saves the result and returns it.',
    c(name = 'name of the saved file', expr = 'the code to run if the file is missing', dir = 'folder for saved results'),
    'the result of `expr`'
  ),
  fn_doc('f_is_supp', 'Says which counts are small enough to hide: above zero but below `i_study$min_cell`.', returns = '`TRUE` or `FALSE` for each count'),
  fn_doc('f_fmt_n', 'Formats a count, and shows a small one as, for example, "<11".'),
  fn_doc('f_fmt_npct', 'Formats a count with its percentage of `N`. Small counts are hidden, together with their percentage.'),
  fn_doc('f_fmt_msd', 'Formats a mean and standard deviation.'),
  fn_doc('f_fmt_pct_ci', 'Formats a proportion and its interval as percentages.'),
  fn_doc('f_fmt_num_ci', 'Formats a number and its interval.'),
  fn_doc(
    'f_auc',
    'Calculates the area under the ROC curve, a measure of how well predicted probabilities separate people with and without an event.',
    returns = 'one number, or `NA` if everyone or no one had the event'
  ),

  # ---- 2. Clone
  fn_doc(
    'f_clone',
    'Makes one clone of every person for one strategy, and works out when and why that clone\'s follow-up ends. It stops if an event time is missing or, by default, if a clone has no follow-up.',
    c(
      x = 'cohort with one row per person: `id`, `dt_index` (the date of time zero), and `t_trt`, `t_death`, `t_end` and the outcome, in days from time zero (`Inf` = never happened). `f_clone()` does not check for `dt_index`, but `f_panel()` stops without it',
      outcome = 'name of the outcome column',
      type = '`never`, `deadline` or `natural` (no artificial censoring)',
      grace = 'the deadline, in days, for deadline strategies',
      horizon = 'last day of follow-up',
      tie_rule = 'what counts first when two things happen on the same day'
    ),
    'the cohort with follow-up `time` and four flags, exactly one of which is 1: `event`, `cens_death`, `cens_art`, `cens_end`. The number of ties is attached as the attribute `tie_diag`'
  ),

  # ---- 3. Panel
  fn_doc(
    'f_grid',
    'Lays out the time intervals for one strategy. A deadline strategy gets one wider decision interval that ends at the deadline.',
    c(
      type = 'type of strategy, as in `f_clone()`', grace = 'the deadline, in days',
      final_window = 'width of the decision interval, in days', interval = 'width of the other intervals', horizon = 'last day'
    ),
    'one row per interval with its first and last day. The first row (0, 0) is for bookkeeping only'
  ),
  fn_doc(
    'f_panel',
    'Splits each clone\'s follow-up into one record per interval, with the days at risk and what happened in it.',
    c(
      clones = 'output of `f_clone()`', grid = 'output of `f_grid()`', keep = 'covariates to carry along',
      tv = 'optional table of time-varying covariates, one row per person and interval', tv_vars = 'columns to take from `tv`',
      row_filter = 'optional function that drops records before `tv` is joined'
    ),
    'a panel with one row per clone and interval'
  ),
  fn_doc(
    'f_panel_checks',
    'Checks that the panel accounts for all of each clone\'s follow-up and for every event, and stops if it does not.',
    c(pnl = 'output of `f_panel()`', clones = 'the clones it was made from'),
    'a one-row summary of the numbers of clones and records'
  ),

  # ---- 4. Estimator
  fn_doc(
    'f_make_X',
    'Builds the table of predictors for a model: an intercept, a spline in time and the covariates.',
    c(d = 'panel records', tk = 'spline knots', bk = 'boundary knots', vars = 'covariate names', use_time = '`FALSE` leaves the spline out'),
    'a numeric matrix'
  ),
  fn_doc(
    'f_fit_glm',
    'Fits a weighted regression model with `fastglm`, and records whether it converged and whether any term could not be estimated.',
    c(X = 'output of `f_make_X()`', y = 'outcome of the model', family = 'for example `poisson()`', weights = 'one weight per record', offset = 'usually the log of the days at risk'),
    'the fitted model, with `conv_ok`, `rank_ok` and `aliased` added'
  ),
  fn_doc(
    'f_tidy',
    'Turns a fitted model into a table of coefficients. Its standard errors ignore the clones and the estimated weights, so do not report them.'
  ),
  fn_doc('f_wt_summary', 'Summarizes a set of weights: percentiles, mean, maximum and effective sample size.', returns = 'a one-row table'),
  fn_doc(
    'f_decision_rows',
    'Picks the records of the decision interval that belong to the decision set, which is the group the deadline model is fitted to. It can also pick everyone still under observation at the deadline, which is the target for one of the balance checks.',
    c(dta = 'model records of a deadline panel', g = 'the deadline', require_untreated = '`TRUE` for the decision set, `FALSE` for everyone still under observation'),
    '`TRUE` or `FALSE` for each record'
  ),
  fn_doc(
    'f_ipcw_deadline',
    'Estimates the censoring weights for a deadline strategy. It models who starts treatment in the decision interval, and gives extra weight after the deadline to those who did.',
    c(dta = 'model records (the function adds the weights to this table)', g = 'the deadline', ipw_vars = 'covariates of the censoring model'),
    'the fitted model, the numbers of people used, and the predictions. The weights are added to `dta` as `w_raw_start` and `w_raw_end`'
  ),
  fn_doc(
    'f_ipcw_pooled',
    'Estimates the censoring weights for the "never" strategy, from one model for starting treatment across all intervals. The weights are stabilized by a second model without covariates.',
    c(dta = 'model records (the function adds the weights to this table)', ipw_vars = 'covariates of the censoring model', family = '`poisson` (default), or `cloglog` for comparison'),
    'both fitted models and the predictions. The weights are added to `dta` as `w_raw_start` and `w_raw_end`'
  ),
  fn_doc(
    'f_cif_std',
    'Turns the fitted rates into risks. It predicts every person\'s risk under the strategy, interval by interval, and averages over the whole baseline cohort.',
    c(
      fit_d = 'rate model for the outcome', fit_m = 'rate model for death before the outcome (`NULL` when death is the outcome)',
      pop = 'baseline covariates, one row per person', bb_pop = 'bootstrap weight of each person (all 1 for the point estimate)', grid = 'the intervals'
    ),
    'at the end of each interval: cumulative incidence, net risk, risk of death before the outcome, and the probability of neither'
  ),
  fn_doc(
    'f_estimate',
    'Runs the whole analysis for one strategy and one outcome: reads the panel, estimates the censoring weights, fits the rate models and calculates the risks. This is the main function of the library.',
    c(
      file = 'a saved panel', spec = 'the strategy: its `type`, `grace`, `final_window` and `outcome`',
      om_vars = 'covariates of the outcome models (baseline only)', ipw_vars = 'covariates of the censoring models',
      std_pop = 'baseline covariates of everyone eligible', bb_tab = 'bootstrap weights, or `NULL` for the point estimate',
      ipcw = '`FALSE` leaves out the censoring weights', lag_wt = '`TRUE` delays the never-arm weights by one interval',
      trunc = 'quantile at which weights are capped (1 = no cap)', keep_weights = '`TRUE` returns the weights for diagnostics',
      check = '`TRUE` stops if an outcome-model covariate changes over time'
    ),
    'a list with the risks over time (`risk`), coefficients, convergence flags, weight summaries and censoring-model results'
  ),

  # ---- 5. Bootstrap
  fn_doc(
    'f_bb_tab', 'Draws one random weight per person for a bootstrap replicate. The seed is `seed + b`, so a replicate always gets the same weights.',
    c(ids = 'everyone in the cohort', b = 'replicate number', seed = 'base seed'),
    'a table of `id` and weight (`bb`). The weights average 1'
  ),
  fn_doc(
    'f_run_all', 'Runs `f_estimate()` for every analysis, strategy and outcome, either for the point estimate or for one bootstrap replicate.',
    c(
      b = '`NULL` for the point estimate, or the replicate number', ctx = 'output of `f_make_ctx()`', keep_diag = '`TRUE` also returns the diagnostics',
      on_error = '`stop`, or `skip` to log a failure and go on'
    ),
    'a list with one long table of risks and, if asked for, the diagnostics'
  ),
  fn_doc('f_ckpt_path', 'Gives the name of the file that holds one replicate of one analysis.'),
  fn_doc(
    'f_run_rep', 'Runs one bootstrap replicate and saves it. Analyses that already have a file for that replicate are skipped.',
    c(b = 'replicate number', ctx = 'output of `f_make_ctx()`', ckpt_dir = 'folder for the files, which must exist'),
    '`TRUE` if anything was run'
  ),
  fn_doc(
    'f_make_ctx', 'Collects everything a bootstrap worker needs into one object.',
    c(
      std_pop = 'baseline covariates of everyone eligible', runs = 'table of analyses: strategies, outcomes, settings and number of replicates',
      strategies = 'table of strategies', panel_dir = 'folder with the panels', om_vars = 'covariates of the outcome models', ipw_vars = 'covariates of the censoring models'
    ),
    'a list'
  ),
  fn_doc(
    'f_run_bootstrap', 'Runs all the bootstrap replicates, in parallel if asked. It can be interrupted and called again: finished replicates are skipped.',
    c(
      ctx = 'output of `f_make_ctx()`', B = 'number of replicates', ckpt_dir = 'folder for the files (empty for a new analysis)',
      fun_file = 'path of the function library, which each worker reads', workers = 'number of parallel processes'
    ),
    'nothing useful: read the results with `f_read_ckpt()`'
  ),
  fn_doc('f_read_ckpt', 'Reads all the saved replicates of one analysis into one table.'),

  # ---- 6. Contrasts
  fn_doc(
    'f_effect_draws', 'Compares two strategies within each replicate, so that the comparison keeps the link between the arms.',
    c(est = 'table of risks from the point estimate and the replicates', contrasts = 'table that says which strategies to compare', measures = 'cumulative incidence, net risk or both'),
    'risk difference, risk ratio and relative risk reduction for each replicate and time'
  ),
  fn_doc(
    'f_effect_summary', 'Summarizes the comparisons: the point estimate and the 2.5th and 97.5th percentiles of the replicates. The number needed to treat is given only when the interval for the risk difference excludes zero.',
    c(draws = 'output of `f_effect_draws()`'),
    'one row per comparison, outcome, measure and time'
  ),
  fn_doc('f_rep_counts', 'Counts how many replicates returned a result for each analysis, strategy and outcome. Check it before reporting an interval.'),

  # ---- 7. Balance diagnostics
  fn_doc('f_wmean', 'Calculates a weighted mean, ignoring missing values.'),
  fn_doc('f_smd', 'Calculates the absolute standardized mean difference between two groups.'),
  fn_doc('f_smd_target', 'Calculates the absolute standardized difference between a weighted group and the group that it should represent.'),
  fn_doc(
    'f_balance_target', 'Compares a weighted group with its target, for several covariates.',
    c(pseudo = 'records of the weighted group', w = 'their weights', target = 'records of the group they should represent', vars = 'covariates to compare', w_tgt = 'optional weights for the target'),
    'one row per covariate, with the difference before and after weighting'
  ),
  fn_doc(
    'f_balance_never', 'Checks the never-arm weights. In each interval, the weighted clones that stay uncensored should resemble the weighted clones who were at risk.',
    c(dta = 'never-arm records with their weights', vars = 'covariates to compare', min_n = 'intervals with fewer records are left out'),
    'one row per covariate: the pooled difference, and the largest difference in any interval'
  ),
  fn_doc('f_balance_summary', 'Reduces a balance table to one line: the largest difference, and how many exceed a threshold.'),

  # ---- 8. Simulation
  fn_doc('f_inv_t', 'Turns a random draw into an event time, for a hazard that changes at the start of treatment.'),
  fn_doc('f_draw_cov', 'Draws the covariates of the simulated people, including the one that is never measured.'),
  fn_doc(
    'f_sim_truth', 'Calculates the true risk under each strategy, by simulating a very large population that follows it.',
    c(p = 'parameters of the scenario', n = 'number of people', H = 'last day', grace = 'the deadline', final_window = 'width of the decision interval'),
    'the true risk of the outcome and of death for `never` and three versions of the deadline strategy. The code estimates `deadline_end`'
  ),
  fn_doc(
    'f_sim_gen', 'Simulates one observational dataset with a known answer.',
    c(p = 'parameters of the scenario', n = 'number of people', nco = 'optional parameters of negative-control outcomes'),
    'one row per person, in the form that `f_clone()` expects'
  ),
  fn_doc(
    'f_prepare_panels', 'Clones the cohort, builds, checks and saves a panel for every strategy and outcome.',
    c(d = 'the cohort', strategies = 'table of strategies', outcomes = 'names of the outcome columns', panel_dir = 'folder for the panels', keep = 'covariates to carry along'),
    'the summaries from `f_panel_checks()`. The panels are saved to disk'
  ),

  # ---- 9. Empirical calibration
  fn_doc(
    'f_ec_fit', 'Estimates the typical error of an analysis, and how much it varies, from negative-control outcomes (NCOs). It assumes that the main outcome\'s error resembles theirs, which cannot be tested.',
    c(logrr = 'log risk ratio of each NCO', se = 'their standard errors'),
    'the mean (`mu`) and standard deviation (`tau`) of the error'
  ),
  fn_doc(
    'f_ec_apply', 'Adjusts an estimate and its interval for the error found by `f_ec_fit()`. It uses NCOs only, so it assumes the same error at every effect size.',
    c(logrr = 'log risk ratio of the main outcome', se = 'its standard error', fit = 'output of `f_ec_fit()`', level = 'confidence level'),
    'the calibrated risk ratio, interval and standard error'
  ),
  fn_doc('f_event_window', 'Counts the events that each person had in a window before the index date. The index date itself is not included. The book does not use this function.'),

  # ---- 10. Bias analysis
  fn_doc(
    'f_evalue', 'Calculates the E-value of a risk ratio and of its interval. It covers unmeasured confounding only.',
    c(rr = 'risk ratio', lo = 'lower limit', hi = 'upper limit'),
    'the E-value for the estimate and for the limit closest to 1'
  )
)
names(fn_docs) <- vapply(fn_docs, function(x) x$name, '')
