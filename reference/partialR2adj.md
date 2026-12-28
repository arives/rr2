# Adjusted partial R2 of a linear regression

Partial R2 from
[`partialR2`](https://arives.github.io/rr2/reference/partialR2.md) with
an adjustment for the residual degrees of freedom of both fits.

## Usage

``` r
partialR2adj(
  mod,
  df.f = stats::df.residual(mod),
  mod.r,
  df.r = stats::df.residual(mod.r)
)
```

## Arguments

- mod:

  A linear regression fitted by `lm`.

- df.f:

  Residual degrees of freedom of `mod`. For convenience the reduced
  model can be given here, as in `partialR2adj(mod, mod.r)`.

- mod.r:

  A reduced `lm` fit to the same observations.

- df.r:

  Residual degrees of freedom of `mod.r`.

## Value

A list with R2 and adjusted R2. The adjusted value can be negative.

## Examples

``` r
m <- lm(mpg ~ wt + hp, data = mtcars)
partialR2adj(m, update(m, . ~ wt))
#> $R2
#> [1] 0.2992009
#> 
#> $R2.adj
#> [1] 0.2750354
#> 
```
