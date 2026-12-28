# Calculate R2_pred

Measure how much the full model reduces the variance of the differences
between observed and predicted responses, relative to a reduced model.

## Usage

``` r
R2_pred(mod = NULL, mod.r = NULL, gaussian.pred = "tip_rm", phy = NULL)
```

## Arguments

- mod:

  A fitted regression model supported by
  [`R2`](https://arives.github.io/rr2/reference/R2.md), except
  `phyloglm`.

- mod.r:

  Optional reduced model fitted to the same response and observations.
  The default `NULL` uses the automatic baseline and gives total R2. Use
  the same family, link, prior weights and numbers of trials. The
  variance and correlation structures of `gls` and `lme` fits may
  differ. An `lme` full model can be compared with `lme`, `gls` or `lm`.
  Use a `gls` baseline to drop the random effects while retaining
  residual correlation.

- gaussian.pred:

  Prediction method for Gaussian phyr models. The default `"tip_rm"`
  predicts each residual from the remaining residuals. Use
  `"nearest_node"` for fitted values conditional on the estimated random
  effects, as for `lmer`.

- phy:

  Phylogeny of class `phylo` used to fit `phylolm` models. Without it
  [`R2()`](https://arives.github.io/rr2/reference/R2.md) skips their
  residual and prediction R2. A tree that does not reproduce the
  likelihood of a fit gives a warning. For `phylolm` fits with
  `model = "GC"` or `input_error` only likelihood R2 is available. rr2
  treats a stored `input_error` expression conservatively because its
  original value may be unavailable.

## Value

A numeric prediction R2. A negative value means the full model has
larger prediction error variance than the reduced model.

## Details

For full and reduced predictions on the response scale, \$\$R^2\_{pred}
= 1 - var(y - \hat y_f)/var(y - \hat y_r).\$\$ With a constant
intercept-only prediction the denominator is \\var(y)\\. The squared
correlation of observed and predicted values generally differs from this
measure.

All parameters are estimated from the full data, including the
observation being predicted. Use independent validation to assess
prediction for new sites, subjects or species.

For grouped binomial data, compare proportions with fitted
probabilities. For `lm`, `glm` and `glmer`, omit zero-weight rows.
Positive weights affect the fitted model and each retained row
contributes one error.

## Predictions by model

- `lmer`, `glmer`, `glmmTMB`:

  Fitted means including the estimated random effects.

- [`nlme::lme`](https://rdrr.io/pkg/nlme/man/lme.html):

  As above. With correlated errors, each remaining residual is also
  predicted from the others in its correlation block, accounting for the
  variance function.

- `phylolm`, `gls`:

  Each residual is predicted from the others using the fitted covariance
  matrix. For `phylolm` this includes the shared root edge, OU tip
  multipliers and independent measurement variance when present.

- Gaussian phyr models:

  By default as for `gls`, adding the fixed effects and any offset to
  the predicted residual. With `gaussian.pred = "nearest_node"`, as for
  `lmer`.

- Non-Gaussian phyr models:

  Fitted means.

For zero-inflated phyr and `glmmTMB` models the predicted mean includes
the probability of an extra zero.

[`phyr::pglmm_predicted_values()`](https://daijiang.github.io/phyr/reference/pglmm-predicted-values.html)
itself defaults to `"nearest_node"`. Specify the same method when
comparing results. For older phyr fits storing the precision matrix, rr2
computes the errors directly to avoid using residuals as response
predictions.

## References

Ives A.R. and Li D. 2018. rr2: An R package to calculate R2s for
regression models. Journal of Open Source Software.
DOI:10.21105/joss.01028

Ives A.R. 2019. R2s for Correlated Data: Phylogenetic Models, LMMs, and
GLMMs. Systematic Biology, Volume 68, Issue 2, March 2019, Pages
234-251. DOI:10.1093/sysbio/syy060

## See also

[`R2`](https://arives.github.io/rr2/reference/R2.md),
[`R2_lik`](https://arives.github.io/rr2/reference/R2_lik.md),
[`R2_resid`](https://arives.github.io/rr2/reference/R2_resid.md)

## Author

Anthony R. Ives

## Examples

``` r
# Partial R2 of temperature in a community model with species and sites
set.seed(42)
d <- expand.grid(sp = factor(1:12), site = factor(1:10))
d$temp <- rnorm(10)[d$site]
d$y <- 0.8 * d$temp + rnorm(12)[d$sp] + rnorm(10)[d$site] + rnorm(nrow(d))
full <- phyr::pglmm(y ~ temp + (1 | sp) + (1 | site), data = d, REML = FALSE)
reduced <- phyr::pglmm(y ~ 1 + (1 | sp) + (1 | site), data = d, REML = FALSE)
R2_pred(full, reduced)
#> [1] 0.001444254

# Use the fitted values conditional on the random effects, as for lmer
R2_pred(full, reduced, gaussian.pred = "nearest_node")
#> [1] -0.001495083
```
