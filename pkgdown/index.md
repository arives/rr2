# R² for correlated data

How much does a predictor improve a model when observations share a site,
a subject or an evolutionary history? **rr2** compares a fitted model with
a baseline using three measures from [Ives (2019)](https://doi.org/10.1093/sysbio/syy060).

| Question | Measure |
| --- | --- |
| How much does the likelihood improve? | `R2_lik()` |
| How much does residual variation decrease? | `R2_resid()` |
| How much does the variance of prediction errors decrease? | `R2_pred()` |

[Check which measures your model supports](articles/models.html)

## Start with a comparison

How much do days of sleep deprivation explain about reaction time after
accounting for differences between people? Keep a random intercept for
each participant in both models.

```r
library(rr2)
d <- lme4::sleepstudy
full <- lme4::lmer(Reaction ~ Days + (1 | Subject), d, REML = FALSE)
reduced <- lme4::lmer(Reaction ~ 1 + (1 | Subject), d, REML = FALSE)

R2_compare(full, list(total = NULL, days = reduced))
```

The first row compares the full fit with an intercept alone. The second
isolates the contribution of days given the subject intercepts.
[Work through the results and bootstrap intervals](articles/rr2.html).

## Explore the examples

- [Simulated examples](articles/simulation.html) compare fixed effects, random effects and phylogeny.
- [Phylogenetic regression](articles/phylogeny.html) compares two models
  of flower size with identical fixed effects and different error structures.
- [Community models](articles/community.html) shows why a site-level
  predictor can have a small partial R² even when it affects every species.
- [Zero-inflated counts](articles/zero-inflation.html) separates the
  contribution of mining status to salamander counts from its role in
  predicting extra zeros.

## Installation

```r
install.packages("rr2")
```

This site documents version 1.2.0. It adds functions and supported models,
and **some estimates differ from version 1.1.1**. Read the
[changelog](news/index.html) before updating an analysis.
