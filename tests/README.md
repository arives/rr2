# Testing rr2

Run the suite from the package root. The filter matches file names, so
a model family or a feature can be checked on its own.

```r
testthat::test_local(reporter = "summary")
testthat::test_local(filter = "bootstrap")
testthat::test_local(filter = "pglmm|phylogeny")
```

To inspect untested lines with the optional development package covr, run

```r
coverage <- covr::package_coverage()
print(coverage)
covr::zero_coverage(coverage)
```

## Where to add a test

All files below are in `tests/testthat`. Each test file starts with `test_`.

| Files | What they check |
| --- | --- |
| `baselines`, `comparison` | Automatic versus supplied baselines, model compatibility, row identity, weights and trial counts |
| `likelihood`, `generalized`, `utils` | Likelihood corrections, links, residual scales, random effects and partial R2 |
| `glmmTMB`, `lme` | Mixed-model families, random coefficients, dispersion, zero inflation and residual correlation |
| `gls`, `phylogeny`, `binaryPGLMM` | Correlation blocks, tree transformations, prediction, tip order and convergence |
| `pglmm`, `pglmm_compare`, `pglmm_families`, `ordbeta` | Community, comparative and family-specific phyr fits |
| `pglmm_compat` | Older object layouts and optional backends, using small stored-field examples |
| `reml` | Restricted fits, automatic ML refits and preservation of fitting methods during bootstrap |
| `generics` | Every class in `fit_types` has the methods it needs |
| `compare`, `diagnostics` | Named comparison tables and reported availability of each measure |
| `bootstrap` | Paired draws, intervals, random seeds, warning and failure accounting |
| `bootstrap_regression`, `bootstrap_correlated`, `bootstrap_pglmm`, `bootstrap_glmmTMB` | Simulation and refitting for each group of model classes |

## Writing a regression test

- Reproduce the failure with a small example. Check the public result
  against an independent calculation, such as deleting each tip in turn
  or refitting both models to the same simulated response.
- Use a fixed seed for simulated data. The shared examples in
  `helper-phylogeny.R` and `helper-pglmm.R` create fresh data on each call.
  Fix transformation parameters when the optimizer is incidental to the test.
- Shuffle rows or change units when the result should be invariant.
  Use a tolerance appropriate to the numerical calculation.
- Check expected warnings and the returned values together. Keep fitting
  warnings visible so that changes in convergence are detected.
- Use a real fit for integration tests. If a backend is optional or a
  saved fit has an older layout, isolate that case and document the
  fields it needs. Prefer checking for a specific capability when possible.
  Different phyr builds can share a version number.
- Run the focused tests, the full suite and R CMD check before release.
