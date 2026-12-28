# Choosing a baseline and estimating uncertainty

A reaction time study records several measurements for each participant.
A model can predict well because it tracks the day of the study, because
it recognizes participants who start out slower, or both. The comparison
you choose determines which of these questions an R² value answers.

## Fit once, choose three baselines

Use the `sleepstudy` data from **lme4**. The response is reaction time
in milliseconds. The model gives everyone the same slope and each
participant a separate random intercept. Fit by maximum likelihood
because the fixed effects differ across the models.

``` r

library(rr2)
d <- lme4::sleepstudy
full <- lme4::lmer(Reaction ~ Days + (1 | Subject), d, REML = FALSE)
no_days <- lme4::lmer(Reaction ~ 1 + (1 | Subject), d, REML = FALSE)
no_subject <- lm(Reaction ~ Days, d)

baselines <- list(total = NULL, days = no_days, subject = no_subject)
est <- R2_compare(full, baselines)
```

| comparison | R2_lik | R2_resid | R2_pred |
|:-----------|-------:|---------:|--------:|
| total      | 0.6045 |   0.6975 |  0.7257 |
| days       | 0.4764 |   0.5127 |  0.5166 |
| subject    | 0.4457 |   0.5760 |  0.6155 |

[`R2_compare()`](https://arives.github.io/rr2/reference/R2_compare.md)
returns one row per named baseline, in list order. Read each row as a
separate call to [`R2()`](https://arives.github.io/rr2/reference/R2.md)
with the same full model. The **total** row compares the full fit with a
common intercept. The **days** row gives `R2(full, no_days)`, the
contribution of days given participant intercepts. The **subject** row
gives `R2(full, no_subject)`, the contribution of those intercepts given
the time trend.

The `NULL` entry asks for the automatic baseline, so the total row
contains the same values as
[`R2()`](https://arives.github.io/rr2/reference/R2.md) without a reduced
model.

``` r

R2(full)
```

    ##    R2_lik  R2_resid   R2_pred 
    ## 0.6045033 0.6974844 0.7256620

![Three groups of dots compare likelihood, residual and prediction
R-squared. For all measures, the total exceeds each partial
value.](rr2_files/figure-html/contrasts-1.png)

For days, residual R² is about 0.51. Adding days reduces the fitted
within-participant variance by about 51% relative to the model with
participant intercepts alone. You can verify that comparison directly.

``` r

1 - sigma(full)^2 / sigma(no_days)^2
```

    ## [1] 0.5127139

## Decide which measure answers your question

- **Likelihood** (`R2_lik`) uses the whole fitted distribution, so it
  registers changes in the mean, the variance and the correlation. It
  needs maximum likelihood fits. In general it is not a proportion of
  variance.
- **Residual** (`R2_resid`) tracks the variation left unexplained by the
  model. For this `lmer()` model that is the variance within
  participants. For binomial or count models it is defined on the scale
  of the linear predictor and depends on the choice of `sigma2_d`.
- **Prediction** (`R2_pred`) compares observed and predicted responses,
  here in milliseconds. It is the most direct choice when you care about
  the size of the errors.

Choose the measure before looking at the values and report its name, the
full model and the reduced model. “R² = 0.51” alone does not say what
was compared.

## Avoid adding or truncating partial values

Each partial measure uses its own denominator. Adding the days and
subject rows therefore does not recover the total. A negative prediction
R² means that the full model has greater prediction-error variance than
that row’s baseline. See the [community
example](https://arives.github.io/rr2/articles/community.md) for a case
where the prediction method changes the sign.

The prediction column uses estimates for the participants in the data.
To assess performance for new participants, hold out entire participants
when validating the model.

## Bootstrap the contribution of days

[`R2_boot()`](https://arives.github.io/rr2/reference/R2_boot.md)
simulates a new response from the full model, including fresh
participant effects. It fits both models to that same response on each
replicate. This pairing keeps the model comparison meaningful.

``` r

b <- R2_boot(full, no_days, nsim = 100, seed = 19)
b$intervals
```

    ##    measure  estimate    lower     upper used
    ## 1   R2_lik 0.4763928 0.390409 0.5527224  100
    ## 2 R2_resid 0.5127139 0.423028 0.5909726  100
    ## 3  R2_pred 0.5165593 0.427865 0.5965703  100

Compare `used` with `b$nsim` for each measure. If they differ, inspect
`b$failures`. Also inspect `b$warnings` because a fit with a warning can
still yield finite estimates. The 100 draws illustrate the workflow. For
reporting, increase the number of replicates and check whether the
percentile limits are stable across seeds. Near a variance boundary,
percentile intervals can have poor coverage even with many draws.

An interval can also miss its own estimate. The [phylogenetic
example](https://arives.github.io/rr2/articles/phylogeny.md) shows what
this says about a model.
