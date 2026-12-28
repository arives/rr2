# Model support

## Which R² measures are available?

This table describes the development version of **rr2**. Check a
specific fit with `R2_diagnostics(full, reduced)`. Omit `reduced` to
check the automatic baseline.
[`R2()`](https://arives.github.io/rr2/reference/R2.md) reports which
measures it skips and returns the available estimates.

| Model and response | [`R2_lik()`](https://arives.github.io/rr2/reference/R2_lik.md) | [`R2_resid()`](https://arives.github.io/rr2/reference/R2_resid.md) | [`R2_pred()`](https://arives.github.io/rr2/reference/R2_pred.md) |
|----|----|----|----|
| [`stats::lm()`](https://rdrr.io/r/stats/lm.html) | Yes | Yes | Yes |
| [`stats::glm()`](https://rdrr.io/r/stats/glm.html) or [`lme4::glmer()`](https://rdrr.io/pkg/lme4/man/glmer.html), binomial, Poisson or Gamma | Yes | Yes | Yes |
| Other likelihood-based [`glm()`](https://rdrr.io/r/stats/glm.html) or `glmer()` fits, including `glmer.nb()` | Yes | No | Yes |
| Quasi-likelihood [`glm()`](https://rdrr.io/r/stats/glm.html) | No | No | Yes |
| [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) | Yes | Yes | Yes |
| [`lme4::lmer()`](https://rdrr.io/pkg/lme4/man/lmer.html) or [`lmerTest::lmer()`](https://rdrr.io/pkg/lmerTest/man/lmer.html) | ML refit | Yes | Yes |
| [`nlme::lme()`](https://rdrr.io/pkg/nlme/man/lme.html) | ML | Yes | Yes |
| [`nlme::gls()`](https://rdrr.io/pkg/nlme/man/gls.html), phylogenetic covariance | ML | Tree required | Yes |
| [`nlme::gls()`](https://rdrr.io/pkg/nlme/man/gls.html), other covariance | ML | No | Yes |
| [`phylolm::phylolm()`](https://rdrr.io/pkg/phylolm/man/phylolm.html) | ML | Supply `phy` | Supply `phy` |
| [`phylolm::phyloglm()`](https://rdrr.io/pkg/phylolm/man/phyloglm.html), logistic | Yes | No | No |
| [`phylolm::phyloglm()`](https://rdrr.io/pkg/phylolm/man/phyloglm.html), Poisson GEE | No | No | No |
| [`rr2::binaryPGLMM()`](https://arives.github.io/rr2/reference/binaryPGLMM.md) | No | Yes | Yes |
| `glmmTMB`, Gaussian | ML | Identity link | Yes |
| `glmmTMB`, binomial, Poisson, negative binomial, Gamma, beta or beta-binomial | ML | Yes | Yes |
| `glmmTMB`, zero-inflated discrete response | ML | Constant ZI | Yes |
| `glmmTMB`, zero-inflated continuous response | ML | No | Yes |
| `phyr`, Gaussian | ML | Yes | Yes |
| `phyr`, binomial, Poisson, negative binomial or Gamma | Laplace | Yes | Yes |
| `phyr`, beta or beta-binomial | Laplace + `mod.r` | Yes | Yes |
| `phyr`, zero-inflated binomial, Poisson or negative binomial | Laplace + `mod.r` | Constant ZI | Yes |
| `phyr`, known sampling variances (`samp_var`) | ML + `mod.r` | No | Yes |

- **ML** means maximum likelihood for both fits. Use `method = "ML"` for
  `gls()` and `lme()` and `REML = FALSE` for `phylolm()`, `glmmTMB()`
  and `phyr`. If either fit uses REML,
  [`R2_lik()`](https://arives.github.io/rr2/reference/R2_lik.md) stops
  and [`R2()`](https://arives.github.io/rr2/reference/R2.md) skips
  likelihood R². Use converged `glmmTMB` fits without priors.
- **ML refit** applies to `lmer()` from lme4 or lmerTest. rr2 warns and
  refits each REML model with
  [`lme4::refitML()`](https://rdrr.io/pkg/lme4/man/refitML.html) for
  likelihood R² only. Fit both models with `REML = FALSE` to use ML for
  all three measures.
- **Tree required** means the fitted GLS covariance must correspond to a
  tree. The tree is part of the `gls()` fit. Only `phylolm()` needs a
  separate `phy` argument. For `phylolm` with `model = "GC"` or a stored
  `input_error` expression, only likelihood R² is available. Automatic
  simulation requires a supported covariance and the original tree, even
  for a likelihood-only bootstrap.
- **Constant ZI** means the zero-inflation probability is constant
  within each model. Prediction R² uses the overall mean, including
  extra zeros.
- **phyr** covers `pglmm()` and `pglmm_compare()` where the family is
  supported. Non-Gaussian likelihood R² requires `method = "Laplace"`.
  Bayesian and PQL fits have no likelihood R².
- **`mod.r`** means you must supply a reduced fit for likelihood R². In
  those rows, a varying offset also requires a reduced fit for
  prediction and, where available, residual R².

## Check both models before comparing them

A restricted likelihood depends on the fixed-effects design. Even when
the full model uses ML, a reduced GLS fit made with the default REML
setting prevents a likelihood comparison. Comparing restricted
likelihoods across different fixed effects can even produce a negative
likelihood R² for nested models.

Check both fitting methods and the reason reported in `lik_status`. When
likelihood R² is unavailable,
[`R2_lik()`](https://arives.github.io/rr2/reference/R2_lik.md) stops,
[`R2()`](https://arives.github.io/rr2/reference/R2.md) skips it with a
message, and
[`R2_compare()`](https://arives.github.io/rr2/reference/R2_compare.md)
puts `NA` in that cell.
[`R2_boot()`](https://arives.github.io/rr2/reference/R2_boot.md) uses
the same checks for the original fits and each pair of refits.

``` r

library(rr2)
full <- nlme::gls(mpg ~ wt + hp, data = mtcars, method = "ML")
reduced <- nlme::gls(mpg ~ wt, data = mtcars)
status <- R2_diagnostics(full, reduced)
status[c("method", "reduced_method", "lik_status")]
```

    ##   method reduced_method                                      lik_status
    ## 1     ML           REML Refit gls models with method = 'ML' for R2_lik.

Refit the reduced model by ML to enable likelihood R². The residual
measure still requires a phylogenetic covariance for GLS.

``` r

reduced <- nlme::gls(mpg ~ wt, data = mtcars, method = "ML")
R2(full, reduced)
```

    ## Models of class gls that are not phylogenetic do not have a R2_resid method.

    ##    R2_lik   R2_pred 
    ## 0.2992009 0.2992009

## Let each negative binomial model estimate its shape

The function `glmer.nb()` estimates the shape of the negative binomial
distribution. Calling [`update()`](https://rdrr.io/r/stats/update.html)
on its result keeps that shape fixed, so the reduced model is not fitted
on equal terms. rr2 warns about such a pair. Call `glmer.nb()` again
instead. The data are counts of ticks on red grouse chicks, with a
random intercept for each brood.

``` r

ticks <- lme4::grouseticks
full <- lme4::glmer.nb(TICKS ~ YEAR + (1 | BROOD), data = ticks)
updated <- update(full, . ~ . - YEAR)
R2_lik(full, updated)
```

    ## Warning: mod estimates its negative binomial theta but mod.r keeps it fixed at
    ## the same value, as after update() of a glmer.nb fit. Fit mod.r with
    ## lme4::glmer.nb or MASS::glm.nb to estimate theta in both models.

    ## [1] 0.1064533

``` r

refitted <- lme4::glmer.nb(TICKS ~ 1 + (1 | BROOD), data = ticks)
R2_lik(full, refitted)
```

    ## [1] 0.1064505

The two values nearly agree here because the shape hardly changes. In
other data the difference can be larger.

## Know what the diagnostics cannot tell you

A measure marked available can still be undefined for particular data.
For example, prediction R² divides by the variance of the baseline
prediction errors. If those errors are constant, the denominator is
zero.
