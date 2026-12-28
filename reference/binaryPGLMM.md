# Phylogenetic generalized linear mixed model for binary data

Fit a logistic regression with a phylogenetic random effect. This is
[`ape::binaryPGLMM`](https://rdrr.io/pkg/ape/man/binaryPGLMM.html)
modified to return the components needed by
[`R2_resid`](https://arives.github.io/rr2/reference/R2_resid.md) and
[`R2_pred`](https://arives.github.io/rr2/reference/R2_pred.md).

## Usage

``` r
binaryPGLMM(
  formula,
  data = list(),
  phy,
  s2.init = 0.1,
  B.init = NULL,
  tol.pql = 10^-6,
  maxit.pql = 200,
  maxit.reml = 100
)
```

## Arguments

- formula:

  Regression formula with a response of 0 and 1.

- data:

  Data frame with one row per tip. Use tip labels as row names. With
  default sequential row names, tree order is assumed when these names
  do not match the labels.

- phy:

  Phylogenetic tree of class `phylo` with branch lengths.

- s2.init:

  Initial variance of the phylogenetic random effect.

- B.init:

  Initial fixed-effect coefficients. By default they are taken from
  `glm(family = "binomial")`.

- tol.pql:

  Convergence tolerance for the coefficients and variance.

- maxit.pql:

  Maximum number of PQL iterations.

- maxit.reml:

  Maximum number of iterations of `optim` for the variance in each PQL
  step.

## Value

A list of class `binaryPGLMM`. The main components are

- B, B.se, B.zscore, B.pvalue:

  Fixed-effect coefficients, their standard errors and approximate Wald
  tests.

- s2:

  Variance of the phylogenetic random effect, multiplying `VCV`.

- P.H0.s2:

  P value of an approximate likelihood ratio test of `s2 = 0`, using the
  likelihood of the working model.

- mu, b:

  Fitted probabilities and random effects in tree order.

- VCV:

  Phylogenetic covariance matrix, scaled to a determinant of one.

- convergeflag:

  `"converged"` or a message.

## Details

The model is fitted by penalized quasi-likelihood, with REML for the
variance. It has no likelihood that
[`R2_lik`](https://arives.github.io/rr2/reference/R2_lik.md) could use.
Rows of `data` are matched to the tree and the returned components
follow the postorder tree in `phy`. To compare with a model without the
phylogeny, use a binomial `glm` as the reduced model.

## References

Ives A. R., Garland T., Jr. 2014. Phylogenetic regression for binary
dependent variables. In: Garamszegi LZ editor. Modern Phylogenetic
Comparative Methods and Their Application in Evolutionary Biology.
Berlin Heidelberg, Springer-Verlag, p. 231-261.

## See also

[`R2`](https://arives.github.io/rr2/reference/R2.md),
[`phylolm::phyloglm`](https://rdrr.io/pkg/phylolm/man/phyloglm.html) for
a phylogenetic logistic regression that supports likelihood R2

## Examples

``` r
set.seed(1)
phy <- ape::compute.brlen(ape::rtree(60), method = "Grafen")
d <- data.frame(x = rnorm(60), row.names = phy$tip.label)
effect <- ape::rTraitCont(phy, sigma = 3)[phy$tip.label]
d$y <- rbinom(60, 1, inv.logit(d$x + effect))
m <- binaryPGLMM(y ~ x, d, phy)
m$convergeflag
#> [1] "converged"
cbind(estimate = m$B[, 1], se = m$B.se[, 1])
#>               estimate        se
#> (Intercept) -0.2556916 1.0182369
#> x            1.1593158 0.4022671

# Contributions of the predictor and of the phylogeny
R2(m, binaryPGLMM(y ~ 1, d, phy))
#> Models of class binaryPGLMM do not have a R2_lik method.
#>  R2_resid   R2_pred 
#> 0.4394994 0.3180923 
R2(m, glm(y ~ x, data = d, family = binomial()))
#> Models of class binaryPGLMM do not have a R2_lik method.
#>  R2_resid   R2_pred 
#> 0.5838785 0.4859099 
```
