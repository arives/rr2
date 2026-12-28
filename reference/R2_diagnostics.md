# Inspect an R2 comparison

Check a full model and its baseline without refitting them.

## Usage

``` r
R2_diagnostics(mod, mod.r = NULL, phy = NULL)
```

## Arguments

- mod:

  A fitted `glmmTMB`, `lm`, `glm`,
  [`MASS::glm.nb`](https://rdrr.io/pkg/MASS/man/glm.nb.html), `lmerMod`,
  `glmerMod`, `phylolm`, `phyloglm`, `gls`, `lme`, `binaryPGLMM`,
  `pglmm`, `pglmm_compare` or `communityPGLMM` model.

- mod.r:

  Optional reduced model fitted to the same response and observations.
  The default `NULL` uses the automatic baseline and gives total R2. Use
  the same family, link, prior weights and numbers of trials. The
  variance and correlation structures of `gls` and `lme` fits may
  differ. An `lme` full model can be compared with `lme`, `gls` or `lm`.
  Use a `gls` baseline to drop the random effects while retaining
  residual correlation.

- phy:

  Phylogeny of class `phylo` used to fit `phylolm` models. Without it
  [`R2()`](https://arives.github.io/rr2/reference/R2.md) skips their
  residual and prediction R2. A tree that does not reproduce the
  likelihood of a fit gives a warning. For `phylolm` fits with
  `model = "GC"` or `input_error` only likelihood R2 is available. rr2
  treats a stored `input_error` expression conservatively because its
  original value may be unavailable.

## Value

A one-row data frame. The sample size `n` counts fitted rows, with one
row per binomial group. The columns `model`, `method`, `baseline`,
`reduced_model` and `reduced_method` describe the fits. The three status
columns give `"available"` or the reason a measure is unavailable.

## Details

Methods describe the original fits. For likelihood R2 only, restricted
lmer fits are refitted by ML. Availability concerns the model types and
supplied baseline. Numerical problems such as a zero denominator can
still arise when computing the measures.

## See also

[`R2`](https://arives.github.io/rr2/reference/R2.md),
[`R2_compare`](https://arives.github.io/rr2/reference/R2_compare.md)

## Examples

``` r
m <- lm(mpg ~ wt + hp, data = mtcars)
R2_diagnostics(m, update(m, . ~ wt))
#>    n model method baseline reduced_model reduced_method lik_status resid_status
#> 1 32    lm     ML supplied            lm             ML  available    available
#>   pred_status
#> 1   available
```
