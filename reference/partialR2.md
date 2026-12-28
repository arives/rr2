# Partial R2 of a linear regression

Compare the residual sums of squares of a linear regression and its
reduced model. Both must be fitted by `lm`. For other models see
[`R2`](https://arives.github.io/rr2/reference/R2.md).

## Usage

``` r
partialR2(mod, mod.r)
```

## Arguments

- mod:

  A linear regression fitted by `lm`.

- mod.r:

  A reduced `lm` fit to the same observations.

## Value

Partial R2. It can be negative if the reduced fit has a smaller residual
sum of squares.

## See also

[`partialR2adj`](https://arives.github.io/rr2/reference/partialR2adj.md),
[`R2_resid`](https://arives.github.io/rr2/reference/R2_resid.md)

## Examples

``` r
m <- lm(mpg ~ wt + hp, data = mtcars)
partialR2(m, update(m, . ~ wt))
#> [1] 0.2992009
```
