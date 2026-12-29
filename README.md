<!-- README.md is generated from README.Rmd. Please edit that file -->

[![DOI](https://joss.theoj.org/papers/10.21105/joss.01028/status.svg/)](https://doi.org/10.21105/joss.01028)
[![CRAN
status](https://www.r-pkg.org/badges/version/rr2)](https://cran.r-project.org/package=rr2/)
[![CRAN RStudio mirror
downloads](https://cranlogs.r-pkg.org/badges/rr2)](https://www.r-pkg.org/pkg/rr2)
[![CRAN RStudio mirror
downloads](https://cranlogs.r-pkg.org/badges/grand-total/rr2?color=green)](https://www.r-pkg.org/pkg/rr2)

# Goal

The **rr2** package measures how much a regression model or one of its
components contributes to fit when observations are correlated. The
three measures in [Ives (2019)](https://doi.org/10.1093/sysbio/syy060)
answer different questions.

| Function     | Question                                                  |
|--------------|-----------------------------------------------------------|
| `R2_lik()`   | How much does the likelihood improve?                     |
| `R2_resid()` | How much does residual variation decrease?                |
| `R2_pred()`  | How much does the variance of prediction errors decrease? |

# Installation

Install the released package from CRAN or the development version from
GitHub.

``` r
install.packages("rr2")

# or install the latest version
# install.packages("devtools")
devtools::install_github("arives/rr2")
```

# What’s new in version 1.2.0

- **Some estimates differ from version 1.1.1**, including likelihood R²
  of binomial and Poisson `glm()` fits and residual R² of OU models from
  `phylolm()`. Likelihood R² now requires maximum likelihood fits.
- `R2_compare()` tabulates several reduced models, `R2_boot()` gives
  bootstrap intervals and `R2_diagnostics()` checks a comparison.
- Fits from `glmmTMB()`, `nlme::lme()`, `glm.nb()` and `glmer.nb()` are
  supported, as is residual R² for `phyr::pglmm()`.

See the [full list of changes](NEWS.md) before updating an analysis.

# Comparing models

Use `R2(full)` to compare a model with its intercept-only baseline. For
a partial R², remove a term or group of terms, refit on the same rows,
then call `R2(full, reduced)`. Each partial R² depends on what remains
in the reduced model. The values can be negative and need not add up to
the total.

For example, how much do days of sleep deprivation explain about
reaction time after accounting for differences between subjects?

``` r
library(rr2)
d <- lme4::sleepstudy
full <- lme4::lmer(Reaction ~ Days + (1 | Subject), data = d, REML = FALSE)
no_days <- lme4::lmer(Reaction ~ 1 + (1 | Subject), data = d, REML = FALSE)
R2_compare(full, list(total = NULL, days = no_days))
```

    ##   comparison    R2_lik  R2_resid   R2_pred
    ## 1      total 0.6045033 0.6974844 0.7256620
    ## 2       days 0.4763928 0.5127139 0.5165593

The `total` row equals `R2(full)` and the `days` row equals
`R2(full, no_days)`. The names are labels of your choice.

Use a single function such as `R2_pred(full, reduced)`, or select
measures with `R2(full, reduced, lik = FALSE)`. For `phylolm`, supply
the phylogeny as `phy` for residual and prediction R². Without it `R2()`
skips them.

For discrete responses, `R2_lik()` applies the Nagelkerke correction
using the reduced log-likelihood. Continuous responses use the ordinary
likelihood ratio transformation. See `?R2_lik`.

<!-- support-start -->

## Which R² measures are available?

This table describes the development version of **rr2**. Check a
specific fit with `R2_diagnostics(full, reduced)`. Omit `reduced` to
check the automatic baseline. `R2()` reports which measures it skips and
returns the available estimates.

| Model and response | `R2_lik()` | `R2_resid()` | `R2_pred()` |
|----|----|----|----|
| `stats::lm()` | Yes | Yes | Yes |
| `stats::glm()` or `lme4::glmer()`, binomial, Poisson or Gamma | Yes | Yes | Yes |
| Other likelihood-based `glm()` or `glmer()` fits, including `glmer.nb()` | Yes | No | Yes |
| Quasi-likelihood `glm()` | No | No | Yes |
| `MASS::glm.nb()` | Yes | Yes | Yes |
| `lme4::lmer()` or `lmerTest::lmer()` | ML refit | Yes | Yes |
| `nlme::lme()` | ML | Yes | Yes |
| `nlme::gls()`, phylogenetic covariance | ML | Tree required | Yes |
| `nlme::gls()`, other covariance | ML | No | Yes |
| `phylolm::phylolm()` | ML | Supply `phy` | Supply `phy` |
| `phylolm::phyloglm()`, logistic | Yes | No | No |
| `phylolm::phyloglm()`, Poisson GEE | No | No | No |
| `rr2::binaryPGLMM()` | No | Yes | Yes |
| `glmmTMB`, Gaussian | ML | Identity link | Yes |
| `glmmTMB`, binomial, Poisson, negative binomial, Gamma, beta or beta-binomial | ML | Yes | Yes |
| `glmmTMB`, zero-inflated discrete response | ML | Constant ZI | Yes |
| `glmmTMB`, zero-inflated continuous response | ML | No | Yes |
| `phyr`, Gaussian | ML | Yes | Yes |
| `phyr`, binomial, Poisson, negative binomial or Gamma | Laplace | Yes | Yes |
| `phyr`, beta, ordered beta or beta-binomial | Laplace + `mod.r` | Yes | Yes |
| `phyr`, zero-inflated binomial, Poisson or negative binomial | Laplace + `mod.r` | Constant ZI | Yes |
| `phyr`, known sampling variances (`samp_var`) | ML + `mod.r` | No | Yes |

- **ML** means maximum likelihood for both fits. Use `method = "ML"` for
  `gls()` and `lme()` and `REML = FALSE` for `phylolm()`, `glmmTMB()`
  and `phyr`. If either fit uses REML, `R2_lik()` stops and `R2()` skips
  likelihood R². Use converged `glmmTMB` fits without priors.
- **ML refit** applies to `lmer()` from lme4 or lmerTest. rr2 warns and
  refits each REML model with `lme4::refitML()` for likelihood R² only.
  Fit both models with `REML = FALSE` to use ML for all three measures.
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

### Weights and offsets

- For binomial proportions, weights count trials. A nonempty group
  contributes one observation. Extra weights on two-column counts repeat
  groups and must agree in both likelihoods.
- For weighted Gaussian `glmmTMB` fits, use a `glmmTMB` baseline for
  likelihood and residual R². For example, compare `mpg ~ wt` with
  `mpg ~ 1` using the same weights in both fits, or call `R2(full)`.
  Even a constant weight of 2 multiplies log densities in `glmmTMB`.
  Gaussian `lm` and `glm` interpret it as precision. Only prediction R²
  is available across those conventions.
- For Gamma GLMs, weights multiply log densities. Bootstrap draws use
  one common estimated shape across positive-weight rows.
- Use `rr2::binaryPGLMM()` to retain the response and tree. It rejects
  formula offsets.

<!-- support-end -->

## Mixed models and generalized regressions

For an `nlme::lme` model, residual R² uses the mean fitted within-group
variance. Prediction R² includes the fitted random effects. With
residual correlation, rr2 also predicts each remaining error from the
other errors in its correlation block. The following comparison retains
the subject intercepts and removes the fixed effect of age.

``` r
library(rr2)
d <- as.data.frame(nlme::Orthodont)
m <- nlme::lme(distance ~ age, random = ~ 1 | Subject, data = d, method = "ML")
r <- nlme::lme(distance ~ 1, random = ~ 1 | Subject, data = d, method = "ML")
R2(m, r)
```

    ##    R2_lik  R2_resid   R2_pred
    ## 0.4870657 0.5894030 0.6084833

For `MASS::glm.nb()` and `lme4::glmer.nb()`, the automatic baseline and
each bootstrap fit estimate their own negative binomial shape. For
`glmer()` with a user-specified shape, rr2 keeps that shape fixed. Check
`R2_diagnostics(fit)$reduced_model` for `"glm.nb"` (estimated) or
`"glm"` (fixed). A saved mixed model without lme4’s `nevals` marker is
treated as fixed. Do not use `update()` on a `glmer.nb()` fit, because
lme4 then keeps the previous shape fixed. Call `glmer.nb()` for each
model.

For `glmer()`, all three scores omit zero-weight observations and empty
binomial groups. Remove those rows before automatic bootstrapping, and
before fitting any `lmer()` model.

Gamma GLMs and GLMMs use working residuals on the fitted link scale.

The optional **glmmTMB** package supports Gaussian, binomial, Poisson,
negative binomial (`nbinom1`, `nbinom2`, `nbinom12`), Gamma, beta and
beta-binomial comparisons in rr2. A supplied baseline lets you keep
specific random effects, dispersion predictors or zero-inflation terms.
The automatic baseline retains the family, link, weights and offsets,
with intercepts for the mean, zero inflation and dispersion as
applicable.

``` r
d <- lme4::cbpp
m <- glmmTMB::glmmTMB(cbind(incidence, size - incidence) ~ period + (1 | herd),
                      family = binomial(), data = d)
R2(m)
R2_diagnostics(m)
```

- For likelihood R² use converged ML fits without priors.
- Gaussian residual R² requires the identity link and averages the
  fitted residual variances. Other families use working residuals by
  default. For discrete responses with constant zero inflation, these
  account for the probability of an extra zero. Varying zero inflation
  and zero-inflated continuous models have no residual R² in rr2.
- Predictions include fitted random effects and zero inflation. For
  bootstrap refits, keep the original data available and specify the
  predictors explicitly.

## Comparing several reduced models

Choose the observations before fitting either model. Dropping a
predictor with missing values can otherwise bring extra rows into the
reduced fit. Keep the same row names, response, link and trial counts
across fits.

``` r
library(rr2)
cars <- na.omit(mtcars[c("mpg", "wt", "hp")])
fit <- lm(mpg ~ wt + hp, data = cars)
reduced <- list(total = NULL,
                weight = update(fit, . ~ . - wt),
                horsepower = update(fit, . ~ . - hp))
R2_compare(fit, reduced)
```

    ##   comparison    R2_lik  R2_resid   R2_pred
    ## 1      total 0.8267855 0.8267855 0.8267855
    ## 2     weight 0.5643088 0.5643088 0.5643088
    ## 3 horsepower 0.2992009 0.2992009 0.2992009

The first row gives total R². The remaining rows name the predictors
removed. For ordinary unweighted least squares with an intercept, all
three columns agree. With correlated observations, the same comparison
can give different answers for fit, residual variation and prediction.

## Checking a comparison

`R2_diagnostics()` reports the sample size, fitting methods, baseline
and which measures are available. To include these columns in the
comparison table, set `diagnostics = TRUE`. The example below uses a
REML fit so that you can see why likelihood R² is unavailable.

``` r
restricted <- nlme::gls(mpg ~ wt + hp, data = cars, method = "REML")
R2_diagnostics(restricted)
```

    ##    n model method  baseline reduced_model reduced_method
    ## 1 32   gls   REML automatic            lm             ML
    ##                                        lik_status
    ## 1 Refit gls models with method = 'ML' for R2_lik.
    ##                                                                   resid_status
    ## 1 Models of class gls that are not phylogenetic do not have a R2_resid method.
    ##   pred_status
    ## 1   available

## Bootstrap confidence intervals

`R2_boot()` simulates one response from the full model per replicate and
refits both models to that response. It keeps the observed predictors,
grouping structure and tree fixed. For mixed models it draws fresh
random effects. Omit the reduced model for total R².

``` r
b <- R2_boot(fit, reduced$weight, nsim = 999, seed = 42)
b$intervals
```

    ##    measure  estimate     lower     upper used
    ## 1   R2_lik 0.5643088 0.3587854 0.7460988  999
    ## 2 R2_resid 0.5643088 0.3587854 0.7460988  999
    ## 3  R2_pred 0.5643088 0.3587854 0.7460988  999

The limits are percentile intervals. Check `used` against `nsim` and
inspect `b$failures` and `b$warnings` if fits are unstable. Near a
boundary, such as a variance close to zero, percentile intervals can
have poor coverage. See `?R2_boot` for model requirements and custom
refits.

## Community models with phyr

Here the partial R² measures the contribution of temperature while
retaining species and site intercepts. Dropping the site intercept
instead asks how much site differences contribute given temperature and
species.

``` r
library(rr2)
set.seed(42)
dat <- expand.grid(sp = factor(1:12), site = factor(1:10))
dat$temp <- rnorm(10)[dat$site]
dat$y <- 0.8 * dat$temp + rnorm(12)[dat$sp] + rnorm(10)[dat$site] + rnorm(nrow(dat))
full <- phyr::pglmm(y ~ temp + (1 | sp) + (1 | site), dat, REML = FALSE)
no.temp <- phyr::pglmm(y ~ (1 | sp) + (1 | site), dat, REML = FALSE)
no.site <- phyr::pglmm(y ~ temp + (1 | sp), dat, REML = FALSE)

R2_compare(full, list(total = NULL, temperature = no.temp, site = no.site))
```

    ##    comparison     R2_lik      R2_resid     R2_pred
    ## 1       total 0.69453245  8.258288e-01 0.790784817
    ## 2 temperature 0.02435898 -2.433591e-05 0.001444254
    ## 3        site 0.42793100  5.778202e-01 0.539744689

With a version of phyr that stores the fitting call and can simulate new
random effects, use the same two models for a partial R² interval.

``` r
R2_boot(full, no.temp, nsim = 999, seed = 42)$intervals
```

Temperature varies only among sites in this example. The site intercepts
can absorb much of that variation when temperature is removed. This
explains why the partial residual R² for temperature is close to zero.

- Use `REML = FALSE` and, for non-Gaussian likelihood comparisons, a
  phyr version that supports `method = "Laplace"`. `R2()` skips
  likelihood R² for REML, PQL and Bayesian fits. `R2_lik()` reports an
  error for these fits.
- Gaussian, binomial, Poisson, negative binomial and Gamma models
  support residual R². The default reduced model retains the offset,
  weights, binomial trial counts and link. Use the same observations in
  both fits.
- For beta, ordered beta, beta-binomial, zero-inflated and known
  sampling variance models, supply a reduced model for likelihood R² or
  when the offset varies.
- For fits with `samp_var`, use `phyr::pglmm_heterogeneity(mod)` to
  summarize heterogeneity. Residual R² is unavailable for these models.
- For Gaussian models, rr2 defaults to `gaussian.pred = "tip_rm"`. It
  adds each residual predicted from the others to the fixed effects and
  any offset. To match the default conditional fitted values from
  `phyr::pglmm_predicted_values()`, set `gaussian.pred = "nearest_node"`
  in rr2. Non-Gaussian models use fitted response means. Assess
  generalization to new sites or species with independent validation.

### Beta, ordered beta, beta-binomial and zero-inflated responses

The following extensions use the same partial R² comparison as the other
families. The default `sigma2_d = "s2w"` estimates residual variation
from the observed working residuals. Use `"delta"` to approximate it
from the fitted distribution, including its dispersion. Both methods use
proportions for grouped binomial data. See `?R2_resid` for the formulas.

``` r
dat$cover <- plogis(dat$y)
cover <- phyr::pglmm(cover ~ temp + (1 | sp) + (1 | site), dat,
                     family = "beta", REML = FALSE)
R2_resid(cover)
```

    ## [1] 0.832402

``` r
R2_resid(cover, sigma2_d = "delta")
```

    ## [1] 0.7824911

For continuous proportions that can be exactly zero or one, use a phyr
build supporting `family = "ordbeta"`. Prediction and residual R²
include the endpoint probabilities. Likelihood R² uses the unscaled
likelihood ratio and requires a reduced ordered beta fit. The same rules
apply to `pglmm_compare()`.

``` r
dat$cover <- round(plogis(dat$y), 1)
full <- phyr::pglmm(cover ~ temp + (1 | sp) + (1 | site), dat,
                    family = "ordbeta", REML = FALSE)
reduced <- phyr::pglmm(cover ~ 1 + (1 | sp) + (1 | site), dat,
                       family = "ordbeta", REML = FALSE)
R2(full, reduced)
R2_resid(full, reduced, sigma2_d = "delta")
R2_boot(full, reduced, nsim = 999, seed = 7)$intervals
```

For constant zero inflation, both methods include structural zeros in
the mean of the response. This applies to Poisson, negative binomial and
binomial models. When zero inflation varies with covariates, `R2()`
skips residual R². Use `R2_pred()` to evaluate the combined predictions.

For worked linear, mixed and phylogenetic examples, see [Comparing
regression models on simulated data](vignettes/articles/simulation.Rmd).

# Citation

Please cite these papers when using rr2.

> - [Anthony R. Ives. 2019. R2s for Correlated Data: Phylogenetic
>   Models, LMMs, and GLMMs. Systematic Biology, Volume 68, Issue 2,
>   March 2019, Pages 234-251.](https://doi.org/10.1093/sysbio/syy060)
> - [Anthony R. Ives and Daijiang Li (2018). rr2: An R package to
>   calculate R^2s for regression models. The Journal of Open Source
>   Software, 3(30), 1028.](https://doi.org/10.21105/joss.01028)

# Contributing

Contributions are welcome. You can either provide comments and feedback
by filing an issue on Github
[here](https://github.com/arives/rr2/issues) or making pull requests. It
may be easier if you first open an issue outlining what you will do in
the pull request.

The code for each family of models is in one file,
`R/methods-<family>.R`. The comments at the top of `R/generics.R`
explain how to support a new class, and `tests/README.md` how to test
it.

Questions about the package can also be posted as issues on Github.
