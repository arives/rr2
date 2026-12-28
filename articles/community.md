# Separating site and species effects

Suppose all species sampled at a site experience the same temperature.
If we remove temperature from a model, the site intercepts can absorb
some of the variation it explained. How much does temperature add when
those intercepts are retained?

## Simulate a crossed sampling design

Each of 12 species occurs at each of 10 sites. Temperature enters the
simulation with a coefficient of 0.8. There are 120 responses but only
10 distinct temperature values.

``` r

library(rr2)
set.seed(42)
dat <- expand.grid(sp = factor(1:12), site = factor(1:10))
dat$temp <- rnorm(10)[dat$site]
dat$y <- 0.8 * dat$temp + rnorm(12)[dat$sp] +
  rnorm(10)[dat$site] + rnorm(nrow(dat))
```

## Drop one term at a time

``` r

full <- phyr::pglmm(y ~ temp + (1 | sp) + (1 | site), dat, REML = FALSE)
no_temp <- phyr::pglmm(y ~ (1 | sp) + (1 | site), dat, REML = FALSE)
no_site <- phyr::pglmm(y ~ temp + (1 | sp), dat, REML = FALSE)

baselines <- list(total = NULL, temperature = no_temp, site = no_site)
scores <- R2_compare(full, baselines)
```

| comparison  | R2_lik | R2_resid | R2_pred |
|:------------|-------:|---------:|--------:|
| total       | 0.6945 |   0.8258 |  0.7908 |
| temperature | 0.0244 |   0.0000 |  0.0014 |
| site        | 0.4279 |   0.5778 |  0.5397 |

## How to read the table

[`R2_compare()`](https://arives.github.io/rr2/reference/R2_compare.md)
returns a data frame with one row per entry in `baselines`. Each row
compares the **same full model** with a different baseline. The names in
the first column come from the list you supplied.

| Row | Baseline | What does the full model add? |
|:---|:---|:---|
| total | Intercept alone (`NULL`) | Temperature and both random intercepts |
| temperature | Species and site intercepts (`no_temp`) | Temperature |
| site | Temperature and species intercepts (`no_site`) | Site intercepts |

The **temperature** row gives the three partial R² values from
`R2(full, no_temp)`. Each uses `no_temp` as its reference. The partial
rows need not add up to the total.

- **Likelihood** (`R2_lik`). Adding temperature improves the
  log-likelihood by 1.48. The score of 0.0244 expresses that gain on the
  likelihood R² scale. It cannot be read as a percentage of response
  variance.
- **Residual** (`R2_resid`). For these Gaussian community models the
  calculation is `1 - full$s2resid / no_temp$s2resid`. The value is
  -0.000024 before rounding to four decimal places. The negative sign
  means the fitted residual variance increased by about 0.0024%, a
  negligible change.
- **Prediction** (`R2_pred`). The calculation is one minus the ratio of
  full to baseline prediction-error variances. Adding temperature
  reduces this variance by about 0.14% under the default prediction
  method.

``` r

pred_total <- R2_pred(no_temp)
```

Why does subtracting total R² values give a different answer? Total
prediction R² rises from 0.7905 without temperature to 0.7908 with it.
The difference is 0.0003 relative to the intercept-only baseline.
Partial prediction R² expresses the gain relative to the **error
variance remaining in `no_temp`**.

``` r

# Use unrounded estimates for the calculation.
round((scores$R2_pred[1] - pred_total) / (1 - pred_total), 4)
```

    ## [1] 0.0014

## Does temperature explain little variation?

Temperature adds little to prediction **when the model already has site
intercepts**. Yet it can explain differences **among sites**. All 12
observations at a site share one temperature, so a site intercept can
absorb the temperature effect when the predictor is omitted.

In this simulation the fitted temperature slope is 0.8102, close to the
value of 0.8 used to generate the data. Adding temperature lowers the
estimated variance of the site intercepts from 1.5477 to 1.1189. The
residual R² above tracks the variance left after accounting for site and
species effects, so it can be close to zero even when the site variance
changes substantially.

## Change the prediction question

The rr2 default `"tip_rm"` predicts each residual from the others, then
adds it to the fixed-effects prediction (and any offset). The parameters
are estimated once using all observations. With `"nearest_node"` the
calculation uses fitted values conditional on estimated random effects.

The default in
[`phyr::pglmm_predicted_values()`](https://daijiang.github.io/phyr/reference/pglmm-predicted-values.html)
is `"nearest_node"`. When checking rr2 against a plot of observations
and predictions, specify the same method in both packages. A strong
correlation can coexist with large prediction errors if, for example,
predictions vary too little.

``` r

conditional <- R2_compare(full, baselines, lik = FALSE, resid = FALSE,
                          gaussian.pred = "nearest_node")
predictions <- data.frame(comparison = scores$comparison,
                          tip_rm = scores$R2_pred,
                          nearest_node = conditional$R2_pred)
```

| comparison  | tip_rm | nearest_node |
|:------------|-------:|-------------:|
| total       | 0.7908 |       0.8550 |
| temperature | 0.0014 |      -0.0015 |
| site        | 0.5397 |       0.6127 |

For temperature, the negative `nearest_node` value means that adding
temperature **increases** prediction-error variance by about 0.15% under
this method. Both changes are small. The sign describes the change in
prediction error and says nothing about the direction of the temperature
slope.

The conditional fit can use a site’s own data when estimating its
intercept. For a study concerned with new sites, hold out entire sites
during validation. A random split of observations may leave measurements
from every site in the training data.

For a non-Gaussian model, check `R2_diagnostics(full, no_temp)` on the
corresponding fits. Likelihood R² requires Laplace estimation for those
families. For the rules on beta, zero-inflated and known sampling
variance models, see [model
support](https://arives.github.io/rr2/articles/models.md).
