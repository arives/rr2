# Calculate R2_lik

Measure how much the full model improves the likelihood over a reduced
model, on a scale where zero means no improvement.

## Usage

``` r
R2_lik(mod = NULL, mod.r = NULL)
```

## Arguments

- mod:

  A model fitted with `glmmTMB`, `lm`, `glm`,
  [`MASS::glm.nb`](https://rdrr.io/pkg/MASS/man/glm.nb.html), `lmer`,
  `glmer`, `phylolm`, `phyloglm`, `gls`, `lme`, `pglmm` or
  `pglmm_compare`.

- mod.r:

  Optional reduced model fitted to the same response and observations.
  The default `NULL` uses the automatic baseline and gives total R2. Use
  the same family, link, prior weights and numbers of trials. The
  variance and correlation structures of `gls` and `lme` fits may
  differ. An `lme` full model can be compared with `lme`, `gls` or `lm`.
  Use a `gls` baseline to drop the random effects while retaining
  residual correlation.

## Value

A numeric likelihood-based R2.

## Details

The likelihood-based R2 compares the full and reduced log-likelihoods
for the same \\n\\ observations. \$\$R^2 = 1 - \exp\[-2(\ell_f -
\ell_r)/n\]\$\$ For discrete responses, including binomial and Poisson
GLMs, divide by \\1-\exp(2\ell_r/n)\\ following Nagelkerke (1991) and
Ives (2019). For a partial R2 the denominator uses the supplied reduced
model. Continuous densities can exceed one, so Gaussian, Gamma and beta
models use the unscaled expression. Except for models where it equals
the OLS R2, such as `lm`, do not read the value as a proportion of
variance.

For `lm`, `glm` and `glmer`, \\n\\ counts rows of positive weight,
including one row per nonempty binomial group. Remove zero-weight rows
before fitting `lmer` models.

Omit `mod.r` to compare against the intercept-only model when available.
See [`R2`](https://arives.github.io/rr2/reference/R2.md) for the
families requiring a reduced fit.

For nested models fitted by ML, a materially negative likelihood R2
warrants checking model nesting, convergence and comparability of the
likelihoods. Non-nested models can give negative values.

## Maximum likelihood fits

Use `method = "ML"` for `gls` and `lme`, and `REML = FALSE` for
`phylolm`, `glmmTMB`, `lmer` and phyr. Check both models. Changing the
fixed effects changes the restricted likelihood's reference, so a ratio
of restricted likelihoods can produce a misleading negative value. Even
with the same fixed effects this measure uses ML.

For `lmer` (including `lmerTest`), rr2 warns and calls
[`lme4::refitML`](https://rdrr.io/pkg/lme4/man/refitML.html) on each
restricted fit for this measure only. Residual and prediction R2 still
use the supplied fits. For other supported REML models, `R2_lik()` stops
and [`R2()`](https://arives.github.io/rr2/reference/R2.md) skips
likelihood R2 with a message. Fit both models by ML yourself to use the
same estimates for all three measures.

For non-Gaussian phyr models use `method = "Laplace"` in a version of
phyr that provides it. PQL uses the likelihood of a working model. PQL,
REML and Bayesian phyr fits, quasi-likelihood GLMs and
`phyloglm(method = "poisson_GEE")` have no likelihood R2.

## Negative binomial and Gamma models

The automatic baseline of a
[`MASS::glm.nb`](https://rdrr.io/pkg/MASS/man/glm.nb.html) or
[`lme4::glmer.nb`](https://rdrr.io/pkg/lme4/man/glmer.nb.html) fit is a
[`MASS::glm.nb`](https://rdrr.io/pkg/MASS/man/glm.nb.html) fit that
estimates its own shape. For `glmer.nb`, rr2 reports this with a
warning. Two such fits can be compared although their shapes differ. A
shape fixed by the user, as in
`glmer(family = MASS::negative.binomial(2))`, is kept in the automatic
baseline and must agree numerically in a supplied one.

Do not use [`update()`](https://rdrr.io/r/stats/update.html) on a
`glmer.nb` fit. lme4 then calls `glmer` with the previous shape fixed.
rr2 warns if only the full model of a pair estimates its shape, but
cannot recognize an updated full model. Call `glmer.nb` again for each
model. For negative binomial phyr fits, also use
[`MASS::glm.nb`](https://rdrr.io/pkg/MASS/man/glm.nb.html) for an
independent reduced model.

rr2 identifies `glmer.nb` by the positive `nevals` attribute left by
lme4's shape optimization. A saved fit without this marker is treated as
fixed. Check `R2_diagnostics(mod)$reduced_model` for `"glm.nb"`
(estimated) or `"glm"` (fixed).

For Gamma GLMs the common shape is estimated by maximum likelihood.

## Grouped binomial data

For two-column binomial counts with additional weights, use the same
groups and weights in both fits. Repeating a group and pooling its
trials can give identical fitted probabilities but different
likelihoods. Ordinary two-column counts and proportions weighted by the
trial counts are interchangeable when there are no additional weights.

## Other models

For logistic `phyloglm` fits at the upper alpha bound, rr2 uses an
independent binomial GLM for that fit and warns.

Use converged maximum likelihood `glmmTMB` fits without priors. The
discrete correction applies to Poisson, negative binomial, binomial and
beta-binomial fits, including zero-inflated versions. With a constant
mean and dispersion, the two dispersion parameters of `nbinom12`
identify only one negative binomial size. rr2 uses the equivalent
`nbinom2` parameterization for this automatic baseline.

## References

Ives A.R. and Li D. 2018. rr2: An R package to calculate R2s for
regression models. Journal of Open Source Software.
DOI:10.21105/joss.01028

Ives A.R. 2019. R2s for Correlated Data: Phylogenetic Models, LMMs, and
GLMMs. Systematic Biology, Volume 68, Issue 2, March 2019, Pages
234-251. DOI:10.1093/sysbio/syy060

Nagelkerke 1991. A note on a general definition of the coefficient of
determination. Biometrika 78:691-692.

## See also

[`R2`](https://arives.github.io/rr2/reference/R2.md),
[`R2_resid`](https://arives.github.io/rr2/reference/R2_resid.md),
[`R2_pred`](https://arives.github.io/rr2/reference/R2_pred.md)

## Author

Anthony R. Ives

## Examples

``` r
# Partial R2 of a predictor in a binomial GLMM
d <- lme4::cbpp
full <- lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd),
                    data = d, family = binomial())
reduced <- update(full, . ~ . - period)
R2_lik(full, reduced)
#> [1] 0.375918
R2_lik(full)
#> [1] 0.6325245

# Fit gls models by maximum likelihood
m <- nlme::gls(mpg ~ wt, data = mtcars, method = "ML")
R2_lik(m)
#> [1] 0.7528328
```
