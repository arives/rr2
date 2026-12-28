# Changelog

## rr2 1.2.0

This list describes the changes since version 1.1.1 on CRAN.

### Highlights

- **Some estimates change.** Rerun analyses that used any of these with
  version 1.1.1.
  - Likelihood R2 of binomial and Poisson
    [`glm()`](https://rdrr.io/r/stats/glm.html) fits, and of binomial
    `phyr` fits.
  - Total R2 of [`glm()`](https://rdrr.io/r/stats/glm.html) and
    `glmer()` fits with offsets or prior weights.
  - Partial residual R2 of [`glm()`](https://rdrr.io/r/stats/glm.html)
    fits to grouped binomial data.
  - Residual R2 of OU models from `phylolm()`, of `phylolm()` fits with
    measurement error, of
    [`binaryPGLMM()`](https://arives.github.io/rr2/reference/binaryPGLMM.md)
    and `pglmm_compare()` fits, and of `gls()` fits whose rows are not
    in tree order.
  - Prediction R2 of Gaussian `phyr` fits made with phyr 1.1.3 from
    CRAN, and of `phyr` fits to grouped binomial data.
  - The adjusted value from
    [`partialR2adj()`](https://arives.github.io/rr2/reference/partialR2adj.md).
- **Likelihood R2 now requires maximum likelihood.** It is refused for
  REML fits from `gls()`, `phylolm()` and `phyr`, and for PQL fits from
  `phyr`. Refit with ML to obtain it. REML fits from `lmer()` are still
  refitted automatically.
- **Three new functions.**
  [`R2_compare()`](https://arives.github.io/rr2/reference/R2_compare.md)
  tabulates several reduced models,
  [`R2_boot()`](https://arives.github.io/rr2/reference/R2_boot.md) gives
  bootstrap intervals and
  [`R2_diagnostics()`](https://arives.github.io/rr2/reference/R2_diagnostics.md)
  shows which measures a comparison supports.
- **More models.**
  [`glmmTMB::glmmTMB()`](https://rdrr.io/pkg/glmmTMB/man/glmmTMB.html),
  [`nlme::lme()`](https://rdrr.io/pkg/nlme/man/lme.html),
  [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html),
  [`lme4::glmer.nb()`](https://rdrr.io/pkg/lme4/man/glmer.nb.html) and
  current `lmerTest` fits, Gamma GLMs and GLMMs, and residual R2 for
  [`phyr::pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.html).

### Changes to estimates

#### Generalized linear models and GLMMs

- Likelihood R2 of binomial and Poisson
  [`glm()`](https://rdrr.io/r/stats/glm.html) fits uses the same
  correction for discrete responses as `glmer()` fits. The values
  increase. Gamma `glmer()` fits no longer use this correction, which
  made the result depend on the units of the response. Gamma GLM
  comparisons estimate the shape by maximum likelihood.
- The automatic baseline keeps the link, offset and weights of the full
  model. It dropped them.
- Residual R2 of `glmer()` fits with random slopes uses the full
  random-effect variance, including the slopes. It counted the intercept
  variances only.
- Partial residual R2 of [`glm()`](https://rdrr.io/r/stats/glm.html)
  fits to grouped binomial data no longer multiplies the residuals of
  the reduced model by the numbers of trials.
- Residual R2 supports the complementary log-log link. It was treated as
  a probit link.
- A factor response with three or more levels is scored as in the fit
  itself, with every level after the first as success.
- Rows with zero weight and empty binomial groups are excluded from all
  three measures.
- `sigma2_d = "NS"` and `"rNS"` give an error for Poisson models. They
  were ignored.

#### Phylogenetic models

- Residual R2 of OU models from `phylolm()` uses the stationary
  variance. Values no longer depend on the time units of the tree, and
  can differ greatly from before. The transformation of early burst
  models is also corrected.
- Residual and prediction R2 of `phylolm()` fits include measurement
  error, and the fitted parameters are no longer rounded to four
  decimals.
- Residual R2 of phylogenetic `gls()` fits no longer depends on the
  order of the rows.
- Residual R2 of
  [`binaryPGLMM()`](https://arives.github.io/rr2/reference/binaryPGLMM.md)
  and non-Gaussian `pglmm_compare()` fits counts the random variation
  once. It was counted twice, which gave larger values.

#### Models fitted by phyr

- Likelihood R2 of binomial fits uses the correction for discrete
  responses, as for `glmer()` fits.
- Prediction R2 of Gaussian fits made with older versions of phyr,
  including 1.1.3 on CRAN, corrects the predictions for the default
  `gaussian.pred = "tip_rm"`.
- Residual R2 of Gaussian `pglmm_compare()` fits uses the scale of the
  fitted covariance rather than that of the original tree.
- Prediction R2 of fits to grouped binomial data compares proportions
  with fitted probabilities. It used the numbers of successes.

#### Linear models

- [`partialR2adj()`](https://arives.github.io/rr2/reference/partialR2adj.md)
  uses the residual degrees of freedom. It used the numbers of
  coefficients.
- [`partialR2()`](https://arives.github.io/rr2/reference/partialR2.md)
  and
  [`partialR2adj()`](https://arives.github.io/rr2/reference/partialR2adj.md)
  stop unless both models were fitted by
  [`lm()`](https://rdrr.io/r/stats/lm.html). They returned wrong or
  empty results for `lmer()` fits.

### Comparisons that now stop or are skipped

- Likelihood R2 is unavailable for REML fits from `gls()`, `phylolm()`
  and `phyr`, for PQL fits from `phyr`, and for quasi-likelihood GLMs.
  [`R2()`](https://arives.github.io/rr2/reference/R2.md) skips it with a
  message and
  [`R2_lik()`](https://arives.github.io/rr2/reference/R2_lik.md) stops.
  For non-Gaussian phyr fits use `method = "Laplace"`, available in the
  development version of phyr.
- The full and reduced models must use the same observations, response,
  weights and trial counts, and the same family and link. Rows are
  matched by name.
- `lmer()` fits with zero-weight rows are rejected, because lme4 counts
  these rows in the residual variance. Remove them before fitting.
- A warning is given when `phy` does not reproduce the likelihood of a
  `phylolm()` fit, for example because its tip labels are in the wrong
  places.

### New features

- [`R2_compare()`](https://arives.github.io/rr2/reference/R2_compare.md)
  compares one full model with a named list of reduced models.
- [`R2_boot()`](https://arives.github.io/rr2/reference/R2_boot.md)
  computes parametric bootstrap intervals for total and partial R2 by
  refitting both models to each simulated response. It accepts custom
  refits and records failures and warnings.
- [`R2_diagnostics()`](https://arives.github.io/rr2/reference/R2_diagnostics.md)
  reports the observations, fitting methods, baseline and available
  measures of a comparison.
- [`glmmTMB::glmmTMB()`](https://rdrr.io/pkg/glmmTMB/man/glmmTMB.html)
  fits are supported, including random slopes, dispersion models and
  zero-inflated counts.
- [`nlme::lme()`](https://rdrr.io/pkg/nlme/man/lme.html) fits are
  supported, with nested random effects, variance functions and residual
  correlation.
- [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) and
  [`lme4::glmer.nb()`](https://rdrr.io/pkg/lme4/man/glmer.nb.html) fits
  are supported. The automatic baseline estimates its own shape, as does
  each bootstrap refit. A shape fixed by the user is kept. rr2 warns if
  only the full model estimates its shape, as after
  [`update()`](https://rdrr.io/r/stats/update.html) of a `glmer.nb()`
  fit.
- Residual R2 is available for Gamma
  [`glm()`](https://rdrr.io/r/stats/glm.html) and `glmer()` fits, and
  for Gaussian, binomial, Poisson, negative binomial and Gamma
  [`phyr::pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.html)
  fits, including random slopes and nested terms.
- [`R2_resid()`](https://arives.github.io/rr2/reference/R2_resid.md)
  supports beta, beta-binomial and constant zero-inflated models from
  phyr, with `sigma2_d = "delta"` as an alternative to the working
  residuals.
- `gls()` fits without a correlation structure are supported by
  likelihood and prediction R2.

### Bug fixes

- [`R2()`](https://arives.github.io/rr2/reference/R2.md) and its three
  measures work for Poisson, negative binomial and Gamma fits from
  [`phyr::pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.html)
  and
  [`phyr::pglmm_compare()`](https://daijiang.github.io/phyr/reference/pglmm_compare.html).
  The default reduced model was a binomial
  [`glm()`](https://rdrr.io/r/stats/glm.html), which failed.
- [`R2()`](https://arives.github.io/rr2/reference/R2.md) works with
  development versions of phyr, which changed the class and components
  of `pglmm_compare()` fits.
- [`R2()`](https://arives.github.io/rr2/reference/R2.md) skips residual
  and prediction R2 with a message when `phy` is missing for a
  `phylolm()` fit, or when the family has no residual R2. It stopped
  with an error.
- Current `lmerTest` fits work as full and reduced models.
- [`binaryPGLMM()`](https://arives.github.io/rr2/reference/binaryPGLMM.md)
  checks the tip labels and handles extreme starting values without
  overflow.
- When `phyloglm()` falls back to an independent model, the reduced
  model keeps its own order of the tips.
- `partialR2adj(full, reduced)` works without naming `mod.r`.
- [`R2_pred()`](https://arives.github.io/rr2/reference/R2_pred.md) is
  faster for `phylolm()` and `gls()` fits.

### Documentation and internal changes

- The help pages are reorganized with short examples. The website has
  articles on choosing a baseline, phylogenetic models, community models
  and zero inflation.
- The code for each family of models is in one file,
  `R/methods-<family>.R`, and `R/generics.R` describes how to support a
  new class.
- rr2 requires R 3.6.0, imports MASS and suggests glmmTMB and lmerTest.
  It no longer suggests mvtnorm.

## rr2 1.1.0

CRAN release: 2022-11-18

- Fixed several bugs when working with different models.

## rr2 1.0.3

- Use `phyr`’s new function styles (underscore instead of dot in
  function names).
- Add methods for
  [`phyr::pglmm()`](https://daijiang.github.io/phyr/reference/pglmm.html)
  outputs.
- Use `alphaWarn` information returned by
  [`phylolm::phyloglm()`](https://rdrr.io/pkg/phylolm/man/phyloglm.html)
  to avoid calculate R²s on models with large alpha values.

## rr2 1.0.2

CRAN release: 2019-05-09

- Added a `NEWS.md` file to track changes to the package.
- Added support for
  [`nlme::gls()`](https://rdrr.io/pkg/nlme/man/gls.html).
