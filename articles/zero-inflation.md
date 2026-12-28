# Interpreting zero-inflated counts

The `Salamanders` data in **glmmTMB** contain counts by species and
sampling site. Mining status could be associated with the expected
count, the probability of an extra zero, or both. We can ask separate
questions by changing one component at a time.

## Hold species and site effects fixed across comparisons

Install the optional `glmmTMB` package to run these examples. Each model
includes species as a fixed effect and a random intercept for site. We
use a Poisson count component for illustration.

``` r

library(rr2)
d <- glmmTMB::Salamanders
fit <- function(count_formula, zero_formula) {
  glmmTMB::glmmTMB(count_formula, data = d, family = poisson(),
                   ziformula = zero_formula)
}
with_mining <- count ~ mined + spp + (1 | site)
without_mining <- count ~ spp + (1 | site)

full <- fit(with_mining, ~ mined)
no_count <- fit(without_mining, ~ mined)
no_zero <- fit(with_mining, ~ 1)
neither <- fit(without_mining, ~ 1)
```

The `~ 1` specification retains a constant probability of an extra zero.
Use `~ 0` if the question concerns removing zero inflation altogether.

## Compare the two components

``` r

R2_diagnostics(full, no_count)$resid_status
```

    ## [1] "R2_resid requires constant zero inflation in both models."

``` r

baselines <- list(count = no_count, zero = no_zero, both = neither)
scores <- R2_compare(full, baselines, resid = FALSE)
```

| comparison | R2_lik | R2_resid | R2_pred |
|:-----------|-------:|---------:|--------:|
| count      | 0.0427 |       NA | -0.0036 |
| zero       | 0.0323 |       NA | -0.0001 |
| both       | 0.0807 |       NA |  0.0009 |

Each row compares `full` with the named baseline. The `NA` entries in
`R2_resid` reflect the `resid = FALSE` setting.

The **count** row removes mining status only from the conditional mean,
the **zero** row removes it only from the zero-inflation model, and
**both** removes it from both. The three likelihood comparisons are
positive here. Changes in prediction R² are small and can be negative.
Improving the probability assigned to the observed counts need not
reduce the variance of the prediction errors.

## Verify the response scale

If the probability of an extra zero is `p` and the conditional mean is
`mu`, the overall expected count is `(1 - p) * mu`. Use that combined
prediction when comparing errors.

``` r

errors <- function(model) {
  p <- predict(model, type = "zprob")
  mu <- predict(model, type = "conditional")
  d$count - (1 - p) * mu
}
manual <- 1 - var(errors(full)) / var(errors(no_count))
stopifnot(isTRUE(all.equal(manual, R2_pred(full, no_count))))
manual
```

    ## [1] -0.0036449

## When is residual R² available?

The comparison below keeps zero inflation constant within each fit. This
lets rr2 put working residuals on the count predictor scale. With
varying zero inflation, two predictors can change the overall mean, so
rr2 leaves this particular measure unavailable.

``` r

R2(no_zero, neither)
```

    ##       R2_lik     R2_resid      R2_pred 
    ##  0.050047129 -0.114369336  0.001016106

Here adding mining status improves likelihood R² while the residual
fraction increases by about 11%. The negative partial residual R²
reports that increase. Avoid truncating it to zero or adding it to
another term’s partial R².
