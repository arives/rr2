# Inverse logit function

Convert values on the logit scale to probabilities between 0 and 1.

## Usage

``` r
inv.logit(x)
```

## Arguments

- x:

  A numeric vector.

## Value

Probabilities, as from
[`plogis`](https://rdrr.io/r/stats/Logistic.html).

## Examples

``` r
inv.logit(c(-2, 0, 2))
#> [1] 0.1192029 0.5000000 0.8807971
```
