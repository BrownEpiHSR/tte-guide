
## Version 0.2 (in progress)
  - Dropped the KM/Cox/pooled-logistic chapters and scripts
  - New book structure (Concepts, Statistical background, Worked example, Extensions)
  - Function library `R/ccw_functions.R` (generic identifiers); worked example ported from the standalone tutorial
  - Execution results frozen (`_freeze/`)
  - Monte Carlo pilots in `sim/`: point-estimate bias in S1 (null) and S2 (protective), R = 100 and R = 500
    per scenario, the latter with independent seeds and a no-IPCW comparison
  - Simulation check of the untruncated default: the R = 500 pilot rerun without the weight cap on the same
    datasets (`pilot500_notrunc`), paired with the capped run; the text quoting the pilot now cites this run
  - Site published with GitHub Pages (built by a GitHub Action); function links in code chunks work online
  - Licence (code MIT, text and figures CC BY 4.0) and `CITATION.cff` added
  - Function library checks and output (no change to estimates or analytic defaults):
    - `f_panel_checks()` now stops when a baseline (0,0) row carries an end-of-follow-up flag (it was only
      counted before)
    - `f_estimate()` stops if the prediction grid taken from the panel differs from the strategy's
      `f_grid()`; deadline specs must now include `final_window`
    - `f_estimate()` returns convergence / rank / aliasing flags for the censoring-model fits
      (`flags_censoring`)
    - `f_effect_summary()`: the point NNT/NNH and its label are `NA` when the RD interval includes 0 (only the
      bounds were `NA` before)
  - Ch. 9 (simulated data) rewritten: the data-generating process, scenarios, the truth, and a naive comparison
    under S2 and S1
  - Presentation pass on chapters 1-12 (no change to estimates or analytic defaults): code that only
    formats output is hidden, tables and figures reworked for HTML and PDF, a workflow diagram in ch. 10,
    smaller code font in the PDF. The three example files were reformatted to 98 columns, which changes the
    cache key (new key `50b8067b7bb3`); the rebuilt cache is identical, object by object, to the previous one
  - The primary truncation rule is set in `i_study` (`trunc = 1`, value unchanged) and the example files use `<-`; estimates identical (cache key `14a2c70eddcb`)
  - Ch. 12 (reporting) rewritten: cohort and clone tables, risk curves, contrasts at the horizon, result
    sentence, small cells and a reporting checklist
  - `dplyr` no longer loaded by the function library (it was never used; estimates unchanged)
  - Notation: the clone's end of follow-up is now $\tilde T_i^{a}$ (was $X_i^{a}$) in ch. 2, ch. 4 and appendix A; no code change
  - **Default changed:** censoring weights are no longer truncated (`f_estimate(trunc = 1)`, was `0.999`); truncation is a
    sensitivity analysis. The worked example's primary horizon CIF risk difference moves from -0.0172 (-0.0260, -0.0099)
    to -0.0171 (-0.0260, -0.0099). The Monte Carlo pilots in `sim/` set `trunc` explicitly and are unchanged
  - Text: qualified claims on strategy ordering, the deadline approximation, stabilization, AUC, failed bootstrap
    replicates and large-sample error (no code or estimate changes)
  - Text: ch. 5 justifies one rate model per cause; ch. 5-6 now separate published results from unproved steps in the
    never-arm model and weights (no code or estimate changes)
  - Text: ch. 8 cites the theory for the person-level Bayesian bootstrap and states what it does not cover (no code or
    estimate changes)
  - **Default changed:** Never-arm censoring model: Poisson rate model with offset log(ptime) replaces the
    binomial cloglog model (analytic default change; exact likelihood for exposure cut short at initiation;
    S1/S2 check in `sim/results/pilot500_poisson`). `f_ipcw_pooled(family = 'cloglog')` keeps the old model for
    comparisons. The worked example's primary horizon CIF risk difference is unchanged at -0.0171
    (-0.0260, -0.0099) (cache key `e0ac85c23e7a`); the deadline-arm model is unchanged
  - New chapter: ch. 16 (common pitfalls), with a short checklist (no code or estimate changes)
  - New chapter: ch. 13 (computation at scale), with every number read from saved benchmarks (`sim/bench_scaling.R`,
    `sim/results/bench/`); the worker benchmark now covers 1 to 11 workers with 48 replicates each
  - Text: ch. 5 gives the measured speed of `fastglm`; ch. 16 adds reused checkpoints and replicates that are not retried
    (no code or estimate changes)
  - `f_estimate()` now checks by default that outcome-model covariates do not change over a person's records
    (`check = TRUE`, was `FALSE`); it only validates the input, so no estimate changes (worked example identical, cache key
    `b7d1bce0bc1d`). Ch. 16 updated to match
  - New function `f_evalue()` (E-value for a risk ratio and its interval)
  - Simulations with unmeasured confounding in `sim/`: scenario S3 on one dataset (`s3_demo.R`) and over 200 datasets
    (`mc_pilot.R`, design `s3`), and a grid of confounder strengths (`bias_grid.R`)
  - New chapter: ch. 15 (unmeasured confounding and bias analysis); ch. 16 adds treating the E-value as a test, and appendix B
    lists `f_evalue()` (no estimate changes)
  - `f_sim_gen()` can add negative-control outcomes (`nco =`); without them its output is unchanged (worked example identical,
    cache key `6a0222a839b9`). New `sim/nco_demo.R`: empirical calibration with ten simulated negative controls
  - Fixed `f_ec_fit()`: it could stop before the best fit and still report convergence, which can make calibrated intervals too narrow.
    No published result used the old version (worked example identical, cache key `124aae772925`)
  - New chapter: ch. 14 (negative-control outcomes and empirical calibration), with a check of controls against known confounders
    (`sim/nco_adjust.R`); ch. 15, ch. 16 and appendix B updated to match (no estimate changes)
  - Ch. 13 additions: why `fastglm` is faster, weights instead of resampled datasets, an outline of the bootstrap, seeds in
    parallel runs, and a rule for when to stop adding replicates (advice only; no function, default or estimate changes)
  - New `sim/boot_checks.R`: the checks behind these additions (weights against copied records, the seed rule, the stopping rule)
  - Ch. 14 says "NCO" throughout, and explains the check with a measured confounder with a worked example and a figure; ch. 8,
    ch. 15 and ch. 16 use the same term (no estimate changes)
  - Ch. 15: the figure on confounder strength is redrawn with a legend and scenario S3 marked, and explained in the text (same results)
  - Ch. 16 adds pitfalls on parallel seeds, stopping the bootstrap and negative-control outcomes; ch. 13 and ch. 15 wording aligned with
    the rest of the book (no estimate changes)
  - Appendix B is now a function reference: every library function is described, with its code online, and function names in the
    book link to it (no change to the library or to estimates)
  - Text: ch. 6 has a section on loss to follow-up; ch. 2, ch. 16 and appendix A agree with it (no code or estimate changes)
  - Simulation check with a time-varying confounder (`sim/tvc_generator.R`, `sim/mc_tvc.R`): 200 datasets in each of 5 scenarios,
    point estimates only; results in `sim/results/tvc_risk.csv` and `tvc_rd.csv` (no change to the library or to defaults)
  - Ch. 6 has a section on confounders that change during follow-up, with these results and a check of lagged weights
    (`sim/tvc_lag.R`); ch. 3, 5, 9 and 16 agree with it (no change to the library, defaults or existing estimates)

## Version 0.1 06/16/2026
  - Switch to BrownEpiHSR github
  - Reconfigured as Quarto book

## Prior versions refer to the ccwtutorial website

## Version 0.7 01/05/2026
  - Complete rework of website flow, 
  - Added sections to further explain survival analysis methods
  - Reworked data to include multiple examples
  
## Version 0.6 07/10/2025
  - Included Bayesian bootstrap
  - Added diagnostic section, and moved some of the old estimation steps to this section

## Version 0.5 05-22-2025
  - Tutorial appears to work as expected, some edits to text and code to be more concise

## Version 0.3 05-21-2025
  - Revamped synthetic data for time-varying confounding
  - Added cox models to estimator page
  - Switched to color-blind friendly color-scheme

## Version 0.2 05-13-2025
  - Added Parallel computation step to Advanced Topics page
  - Setup for the inference page (WIP)
  
## Version 0.1 05-12-2025  
  - Synthetic data set-up for observed effect by treatment due to confounding; no effect after appropriate adjustment
  - Estimator file complete; additional edits for clarity and alternative approaches
  - Inference file TBD
  - Advanced file discusses some bootstrap and computation approaches
  - Appendix TBD
  
## Version 0.0.1 02-19-2025  
  Project set-up


  

  

  