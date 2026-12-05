# Trial by Emulation

A guide to clone-censor-weight (CCW) target trial emulation: concepts, statistical background, a worked
example on simulated data with a known answer, diagnostics, and inference with the paired Bayesian bootstrap.

**Read it:** https://brownepihsr.github.io/tte-guide/

This repository replaces [kmcconeghy/ccwtutorial](https://github.com/kmcconeghy/ccwtutorial) and
[kmcconeghy/ccw_example](https://github.com/kmcconeghy/ccw_example).

## Layout

| Path | Contents |
|---|---|
| `_quarto.yml`, `index.qmd`, `chapters/` | the book (Quarto) |
| `R/ccw_functions.R` | all functions used by the book (sourced, not a package) |
| `sim/` | Monte Carlo validation studies |
| `manuscript/` | companion methods paper |
| `dev/` | roadmap and working notes |

## Reproducing

Requires R >= 4.1 and [Quarto](https://quarto.org/). Package versions are pinned with renv:

```r
renv::restore()
```

then `quarto render` from the project root. Executed results are cached in `_freeze/`.

## How to cite

Citation metadata is in [`CITATION.cff`](CITATION.cff); GitHub shows it under "Cite this repository".

## Licence

- Code (`R/`, `sim/`, and the code chunks in the book): MIT, see [`LICENSE`](LICENSE).
- Text and figures of the book: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). See [`LICENSE.md`](LICENSE.md).

## Author

Kevin W. McConeghy, PharmD, PhD, MS. Providence VA Medical Center; Brown University School of Public
Health, Dept. Health Services Research.
