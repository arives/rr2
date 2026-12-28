# Compare a full model with several reduced models

Compute a separate R2 comparison for each named baseline.

## Usage

``` r
R2_compare(mod, reduced, phy = NULL, ..., diagnostics = FALSE)
```

## Arguments

- mod:

  A fitted `glmmTMB`, `lm`, `glm`,
  [`MASS::glm.nb`](https://rdrr.io/pkg/MASS/man/glm.nb.html), `lmerMod`,
  `glmerMod`, `phylolm`, `phyloglm`, `gls`, `lme`, `binaryPGLMM`,
  `pglmm`, `pglmm_compare` or `communityPGLMM` model.

- reduced:

  A named list of reduced model fits. A `NULL` entry uses the automatic
  baseline, so `R2_compare(mod, list(total = NULL))` gives the same
  values as [`R2`](https://arives.github.io/rr2/reference/R2.md)`(mod)`.
  The names are only labels.

- phy:

  Phylogeny of class `phylo` used to fit `phylolm` models. Without it
  [`R2()`](https://arives.github.io/rr2/reference/R2.md) skips their
  residual and prediction R2. A tree that does not reproduce the
  likelihood of a fit gives a warning. For `phylolm` fits with
  `model = "GC"` or `input_error` only likelihood R2 is available. rr2
  treats a stored `input_error` expression conservatively because its
  original value may be unavailable.

- ...:

  Arguments passed to
  [`R2`](https://arives.github.io/rr2/reference/R2.md), including
  `sigma2_d`, `gaussian.pred`, `lik`, `resid` and `pred`.

- diagnostics:

  Append the columns from
  [`R2_diagnostics`](https://arives.github.io/rr2/reference/R2_diagnostics.md).

## Value

A data frame with one row per baseline in list order. The `comparison`
column contains the names supplied in `reduced`. The numeric columns
`R2_lik`, `R2_resid` and `R2_pred` contain the corresponding estimates
from
[`R2`](https://arives.github.io/rr2/reference/R2.md)`(mod, baseline)` or
`NA` for unavailable or unrequested measures.

## Details

Each row is a separate call to
[`R2`](https://arives.github.io/rr2/reference/R2.md). A `NULL` entry is
`R2(mod)`, the total R2, and a fitted model `r` is `R2(mod, r)`.
[`R2()`](https://arives.github.io/rr2/reference/R2.md) returns a vector
without the unavailable measures, whereas they are `NA` here. Include
`NULL` when creating the list, as in `list(total = NULL)`. Assigning
`reduced$total <- NULL` removes the entry instead.

Fit all models to the same observations. For example, with
`list(total = NULL, weight = no_weight)`, the first row gives total R2.
If `no_weight` omits only weight, the second row gives the partial R2
for adding weight to that model. Subtracting the two models' total R2
values generally gives a different number. Partial values can overlap
and need not sum to the total.

For example,
[`R2_pred`](https://arives.github.io/rr2/reference/R2_pred.md) is one
minus the ratio of full to baseline prediction-error variances. A value
of 0.10 means the full model has 10 percent less prediction-error
variance, while -0.10 means it has 10 percent more. See
[`R2_resid`](https://arives.github.io/rr2/reference/R2_resid.md) for the
model-specific residual quantity and
[`R2_lik`](https://arives.github.io/rr2/reference/R2_lik.md) for the
likelihood transformation. Invalid comparisons stop with the name of the
offending baseline.

## Examples

``` r
m <- lm(mpg ~ wt + hp, data = mtcars)
reduced <- list(total = NULL, weight = update(m, . ~ hp),
                horsepower = update(m, . ~ wt))
R2_compare(m, reduced)
#>   comparison    R2_lik  R2_resid   R2_pred
#> 1      total 0.8267855 0.8267855 0.8267855
#> 2     weight 0.5643088 0.5643088 0.5643088
#> 3 horsepower 0.2992009 0.2992009 0.2992009
R2(m) # the same values as the row "total"
#>    R2_lik  R2_resid   R2_pred 
#> 0.8267855 0.8267855 0.8267855 
```
