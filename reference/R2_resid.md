# Calculate R2_resid

Measure how much the full model reduces the residual variation,
extending the R2 of ordinary least squares. For mixed models it is
related to the method of Nakagawa and Schielzeth (2013).

## Usage

``` r
R2_resid(
  mod = NULL,
  mod.r = NULL,
  sigma2_d = c("s2w", "NS", "rNS", "delta"),
  phy = NULL
)
```

## Arguments

- mod:

  A model fitted with `glmmTMB`, `lm`, `glm`, `lmer`, `glmer`, `lme`,
  `phylolm`, phylogenetic `gls`, `pglmm`, `pglmm_compare` or
  [`rr2::binaryPGLMM`](https://arives.github.io/rr2/reference/binaryPGLMM.md).
  GLMs and `glmer` models can use the binomial, Poisson or Gamma family.
  Negative binomial GLMs fitted with
  [`MASS::glm.nb`](https://rdrr.io/pkg/MASS/man/glm.nb.html) are
  supported.

- mod.r:

  Optional reduced model fitted to the same response and observations.
  The default `NULL` uses the automatic baseline and gives total R2. Use
  the same family, link, prior weights and numbers of trials. The
  variance and correlation structures of `gls` and `lme` fits may
  differ. An `lme` full model can be compared with `lme`, `gls` or `lm`.
  Use a `gls` baseline to drop the random effects while retaining
  residual correlation.

- sigma2_d:

  Distribution-specific variance used by `R2_resid`. The default `"s2w"`
  uses working residuals. For binomial logit models alternatives are
  `"NS"` and `"rNS"`, and for binomial probit models `"NS"`. Beta,
  beta-binomial and constant zero-inflation phyr models also support
  `"delta"`.

- phy:

  Phylogeny of class `phylo` used to fit `phylolm` models. Without it
  [`R2()`](https://arives.github.io/rr2/reference/R2.md) skips their
  residual and prediction R2. A tree that does not reproduce the
  likelihood of a fit gives a warning. For `phylolm` fits with
  `model = "GC"` or `input_error` only likelihood R2 is available. rr2
  treats a stored `input_error` expression conservatively because its
  original value may be unavailable.

## Value

A numeric residual R2.

## Details

For a measure of residual variation \\S\\, the partial R2 is
\$\$R^2\_{resid} = 1 - S_f / S_r,\$\$ where the subscripts denote the
full and reduced models. Omit `mod.r` to compare with an intercept-only
model. The definition of \\S\\ depends on the model, as described below.
For `lm` the result is the usual R2 or partial R2.

## Gaussian mixed models

For `lmer` and community `pglmm` models, \\S\\ is the residual variance.
For a reduced `lm` it is the residual sum of squares divided by the
sample size. For [`nlme::lme`](https://rdrr.io/pkg/nlme/man/lme.html),
use the mean of the fitted within-group variances across observations,
including the variance function. Apply the same convention to a reduced
`gls` in this comparison. For an independent weighted `lm` baseline,
multiply its ML scale estimate by the mean inverse weight. Use ML when
fixed effects differ.

## Phylogenetic regression

For `phylolm` and phylogenetic `gls`, scale the variance by the total
branch length of the transformed tree divided by its number of tips.
Gaussian `pglmm_compare` models add the scaled phylogenetic variance to
the independent residual variance. Only `phylolm` needs `phy`.

For `phylolm`, count any shared root edge once and add independent
measurement variance after scaling. For OU models the variance on the
transformed tree is the fitted diffusion variance divided by
\\2\alpha\\. On a non-ultrametric OU tree the total length refers to the
branch lengths returned by
[`phylolm::transf.branch.lengths`](https://rdrr.io/pkg/phylolm/man/transf.branch.lengths.html)
before its tip multipliers. This is a scaling convention. Prediction R2
uses the full covariance including the multipliers.

A phylogenetic `gls` covariance must correspond to a tree. For
non-ultrametric Brownian trees specify the tip variances using
[`nlme::varFixed`](https://rdrr.io/pkg/nlme/man/varFixed.html). An
independent reduced `gls` or `lm` uses the mean fitted marginal variance
across the observations.

## Generalized mixed models

For GLMs, GLMMs and non-Gaussian PGLMMs use the fraction \$\$S =
\sigma_d^2 / (\sigma_x^2 + \sigma_b^2 + \sigma_d^2).\$\$ Here
\\\sigma_x^2\\ is the variance of the fixed linear predictor, including
any offset, and \\\sigma_b^2\\ is the random-effect variance. For
`glmer` use the mean diagonal of \\ZGZ^T\\. Exclude zero-weight rows and
empty groups from all three variances. For community `pglmm` models,
each variance is multiplied by the mean diagonal of its standardized
covariance matrix and, for slopes, the mean squared covariate. Include
the cross term for correlated intercepts and slopes. This average-level
convention can differ from averaging over observations when diagonal
entries vary and groups are unbalanced. For non-Gaussian `pglmm_compare`
and `binaryPGLMM` models use the geometric mean of the phylogenetic
diagonal. Observation-level variance is added separately.

The default `"s2w"` uses the variance of working residuals,
\\g'(\mu)(y-\mu)\\, where \\g\\ is the link function. For grouped
binomial data, \\y\\ is a proportion. For a logit link, `"NS"` uses
\\\pi^2/3\\ and `"rNS"` uses \\0.8768809\pi^2/3\\. For probit, `"NS"`
uses one. Use `"s2w"` for complementary log-log links and for Poisson,
negative binomial and Gamma fits, which reject the other options.

## Models fitted by glmmTMB

For identity-link Gaussian fits, use the mean fitted residual variance,
including dispersion covariates. For other supported families use
working residuals and the mean diagonal of \\ZGZ^T\\. For constant zero
inflation in discrete models, multiply the conditional mean and its
derivative by the probability of belonging to the count component.
Varying zero inflation and zero-inflated continuous models have no
residual R2 here. Ordinary binomial fits also support the link-specific
alternatives above.

## Extensions for phyr models

Beta, beta-binomial and constant zero-inflation fits extend the
working-residual approach of Ives (2019). For each observation let \\m\\
be the response mean and \\D\\ its derivative with respect to the
conditional linear predictor. Use proportions for grouped responses. The
default `"s2w"` uses the sample variance of \\(y-m)/D\\. The optional
`"delta"` takes the geometric mean across observations of
\\Var(Y)/D^2\\, a first-order approximation using the fitted
distribution. Use the same method for the full and reduced models.
Neither choice assigns a separate share of explained variance to
dispersion or to extra zeros.

For beta and beta-binomial models with logit link, \\D=m(1-m)\\. The
conditional variance for beta data is \\D/(1+\phi)\\, where \\\phi\\ is
the fitted precision. For beta-binomial proportions, multiply this
variance by \\(n+\phi)/n\\ for \\n\\ trials.

For zero-inflated Poisson, negative binomial or binomial models, let
\\q\\ be one minus the constant probability of an extra zero, and \\u\\
and \\V\\ the mean and variance of the conditional distribution. Then
\\m=qu\\ and \\Var(Y)=qV+q(1-q)u^2\\. For counts with log link,
\\D=qu\\. For binomial proportions with logit link, \\D=qu(1-u)\\.
Models with a separate predictor for zero inflation have no common
single-predictor scale here. Use
[`R2_pred`](https://arives.github.io/rr2/reference/R2_pred.md) or, for
maximum likelihood fits,
[`R2_lik`](https://arives.github.io/rr2/reference/R2_lik.md) with an
explicit reduced model.

With a constant baseline the reduced residual fraction is one. These
families require an explicit reduced fit when the offset varies.
Residual R2 is unavailable for models with known sampling variances. Use
`phyr::pglmm_heterogeneity(mod)` to summarize heterogeneity.

## References

Ives A.R. and Li D. 2018. rr2: An R package to calculate R2s for
regression models. Journal of Open Source Software.
DOI:10.21105/joss.01028

Ives A.R. 2019. R2s for Correlated Data: Phylogenetic Models, LMMs, and
GLMMs. Systematic Biology, Volume 68, Issue 2, March 2019, Pages
234-251. DOI:10.1093/sysbio/syy060

Ives A. R., Garland T., Jr. 2014. Phylogenetic regression for binary
dependent variables. In: Garamszegi LZ editor. Modern Phylogenetic
Comparative Methods and Their Application in Evolutionary Biology.
Berlin Heidelberg, Springer-Verlag, p. 231-261.

Nakagawa S., Schielzeth H. 2013. A general and simple method for
obtaining R2 from generalized linear mixed-effects models. Methods in
Ecology and Evolution, 4:133-142.

Nakagawa S., Johnson P. C. D., Schielzeth H. 2017. The coefficient of
determination R2 and intra-class correlation coefficient from
generalized linear mixed-effects models revisited and expanded. Journal
of the Royal Society Interface, 14.

## See also

[`R2`](https://arives.github.io/rr2/reference/R2.md),
[`R2_lik`](https://arives.github.io/rr2/reference/R2_lik.md),
[`R2_pred`](https://arives.github.io/rr2/reference/R2_pred.md)

## Author

Anthony R. Ives

## Examples

``` r
# Partial R2 of a predictor in a binomial GLMM. The choice of sigma2_d
# affects the result.
d <- lme4::cbpp
full <- lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd),
                    data = d, family = binomial())
reduced <- update(full, . ~ . - period)
R2_resid(full, reduced)
#> [1] -0.08204932
R2_resid(full, reduced, sigma2_d = "NS")
#> [1] 0.02444334

# For gls on a non-ultrametric tree, specify the tip variances in
# addition to the correlation structure to recover the covariance.
set.seed(1)
phy <- ape::rtree(40)
d <- data.frame(x = rnorm(40), sp = phy$tip.label, row.names = phy$tip.label)
d$y <- d$x + ape::rTraitCont(phy)[d$sp]
d$tip_var <- diag(ape::vcv(phy))[d$sp]
m <- nlme::gls(y ~ x, data = d, correlation = ape::corBrownian(1, phy, form = ~sp),
               weights = nlme::varFixed(~tip_var), method = "ML")
R2_resid(m, lm(y ~ x, data = d, weights = 1 / tip_var))
#> [1] 0.8237227
```
