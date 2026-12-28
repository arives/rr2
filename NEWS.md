# rr2 1.2.0

## Changes to existing results

* Scores of `glmer()` fits now exclude zero-weight rows and empty binomial groups from the sample size, predictor variances and prediction errors. `lmer()` fits with zero-weight rows give an error, because lme4 counts these rows in the residual variance and returns an infinite log-likelihood.
* Fixed-shape negative binomial models retain their numerical shape in automatic baselines. Bootstrap refits of `glmer.nb()` re-estimate the shape on each draw.
* A warning is given when the full negative binomial model estimates its shape and the reduced model keeps that shape fixed, as after `update()` of a `glmer.nb()` fit. Negative binomial phyr fits reject independent reduced models with a different fixed shape. Use `MASS::glm.nb()`.
* Unsupported subclasses of `lm` are rejected in the partial R2 helpers and as independent phyr baselines.
* Likelihood-only phylolm bootstraps now check the simulation tree. Models with `input_error` or `model = "GC"` support likelihood R2 only.
* `glm()` and `glmer()` fits with a factor response of three or more levels now treat every level after the first as success in residual and prediction R2, as in the fit itself. The levels were scored 0, 1, 2 and so on.
* `partialR2()` and `partialR2adj()` stop unless both models were fitted by `lm()`. They returned wrong values for `lmer()` fits and nothing for `glm()` fits.
* The automatic baseline of `lme4::glmer.nb()` fits is a `MASS::glm.nb()` fit that estimates its own shape, with a warning. It kept the shape of the full model, which gave larger values of likelihood R2.
* `sigma2_d = "NS"` and `"rNS"` give an error for Poisson models, as for the other families without these options. They were ignored.
* `R2()` skips residual and prediction R2 with a message when `phy` is missing for a `phylolm` fit. It stopped with an error.
* Binomial and Poisson GLMs now use the same discrete likelihood correction as GLMMs. Continuous GLMMs use the unscaled likelihood ratio. Gamma GLM comparisons estimate the shape by maximum likelihood.
* `R2_lik()` now rejects REML, PQL and Bayesian phyr comparisons. `R2()` reports which measures it skips. Likelihood R2 for Gamma and beta models is invariant to the units of the response.
* `R2_lik()` rejects REML fits from `gls` and `phylolm`, quasi-likelihood GLMs and Poisson GEE fits. `R2()` skips unavailable measures with a message. Logistic `phyloglm` fallback fits preserve the reduced model's tip order.
* Fixed double counting of random variation in non-Gaussian `pglmm_compare()` and `binaryPGLMM()` models. This can change existing residual R2 values.
* Gaussian `pglmm_compare()` residual R2 now uses the fitted covariance scale even when older versions of phyr stored the original tree. This can change results for saved fits.
* Corrected prediction R2 with legacy Gaussian phyr fits that store the precision matrix. The default `tip_rm` includes fixed effects, and `nearest_node` uses conditional fitted values for crossed random effects.
* Corrected early burst and OU transformations, measurement error and tip matching for `phylolm`. Changes of time units no longer alter OU residual R2. Phylogenetic GLS residual R2 now handles reordered tips and independent reduced fits.
* Fixed adjusted partial R2 degrees of freedom, binomial working residuals, random slope variances in GLMMs and checks on the class of reduced LMMs.

## New features

* Added support for `glmmTMB` fits, including random slopes, dispersion models and zero-inflated counts. Prediction R2 uses the overall response mean. Residual R2 for zero-inflated models requires a discrete family with constant zero inflation.
* Added `nlme::lme()` comparisons with nested random effects, variance functions and residual correlation. Use ML for likelihood R2.
* Added standalone `MASS::glm.nb()` comparisons and Gamma residual R2 for GLMs and `glmer()` fits. Negative binomial baselines and bootstrap refits estimate their own shape.
* The new model classes work with `R2_compare()`, `R2_diagnostics()` and `R2_boot()`.
* Added `R2_compare()` for named comparisons against multiple reduced fits and `R2_diagnostics()` to check the observations, fitting methods, baseline and available measures.
* Added `R2_boot()` for paired parametric bootstrap intervals for total and partial R2. It returns the replicate estimates, warnings and failures, and accepts custom refits.
* Extended `R2_resid()` to beta, beta-binomial and constant zero-inflated Poisson, negative binomial and binomial models in phyr. The default uses working residuals. These families also support `sigma2_d = "delta"`. Supply a reduced fit for varying offsets or likelihood R2.
* Added `R2_resid()` for Gaussian, binomial, Poisson, negative binomial and Gamma community models fitted by `phyr::pglmm()`. Random slopes, correlated intercepts and slopes, nested terms and observation-level variances are included for non-Gaussian models.

## Bug fixes and other improvements

* Fits from `lme4::glmer.nb()` can be compared although each has its own estimated shape. `MASS::glm.nb()` is accepted as their reduced model.
* A warning is given when `phy` does not reproduce the likelihood of a `phylolm` fit.
* `R2_boot()` no longer lists the expected ML refit of a REML `lmer()` fit as a warning for every replicate.
* `partialR2adj(full, reduced)` works without naming `mod.r`.
* Fixed likelihood comparisons when a fitted model stores REML as a numeric flag. Both models are checked. Non-Gaussian phyr diagnostics now identify restricted fits alongside their estimation method.
* Bootstrap refits preserve the original ML or REML setting even if the variable used in the fitting call changes.
* Two-column grouped binomial counts with additional weights require a custom bootstrap to preserve the grouping.
* The three measures now share comparison checks and fit their automatic baseline once per call to `R2()`.
* Likelihood R2 now flags comparisons that mix repeated binomial groups with pooled trials.
* Comparisons check the fitted observations, responses and trial counts. Zero-weight rows and empty binomial groups are excluded for `lm` and `glm`. Current `lmerTest` fits work as full and reduced models.
* `binaryPGLMM()` checks tip labels and handles extreme starting logits without overflow.
* The phyr methods check that full and reduced models use compatible observations, responses, weights, trials, links and families. Automatic reduced fits retain offsets, weights and links. Zero-inflated predictions include the probability of an extra zero.
* Sped up `R2_pred()` for `phylolm` and `gls` by factoring each covariance block once. Predictions now respect the row order of grouped GLS fits and reduced models.
* Fixed `R2()`, `R2_lik()`, `R2_resid()` and `R2_pred()` for models fitted by `phyr::pglmm()` and `phyr::pglmm_compare()` (also with phyr 1.4.0):
    + the default reduced model of poisson models (and of the negative binomial and Gamma families of phyr 1.4.0) was a binomial `glm()`, which failed ("Value out of range (0, 1)"); it is now a `glm()` of the family of the model (`MASS::glm.nb()` for negative binomial models).
    + `R2_resid()` of non-gaussian `pglmm_compare()` models used the covariance matrix `vcv.phy`, which phyr 1.4.0 no longer keeps (the phylogenetic variance was then silently ignored); it is now computed from the phylogeny and the `scale_factors` of the model. The variance of the observation-level term `1|obs` (added by `pglmm_compare()` for poisson and binomial data with more than one trial since phyr 1.4.0) is added to the variance of the random effects, as for `glmer()` models; it was multiplied with the covariance matrix.
    + `R2_resid()` of `pglmm_compare()` models supports the negative binomial and Gamma families (log link, with the variance of the working residuals).
    + `R2()` no longer leaves out `R2_resid` for `pglmm_compare()` models, which have class `communityPGLMM` too since phyr 1.4.0.
    + `R2_pred()` of binomial models with more than one trial compared the number of successes with the predicted probabilities; it now uses the proportion of successes.
    + `R2_lik()` of discrete `pglmm()` and `pglmm_compare()` models uses the same formula as for `glmer()` models (with `method = "Laplace"`, the default since phyr 1.4.0, the log-likelihoods are those of `glmer()`); the likelihood of the PQL working model cannot be used for this comparison.
* MASS is now imported.

## Internal changes

* The code for each family of models is now in one file, `R/methods-<family>.R`, and `R/generics.R` describes how to support a new class.
* The examples in the help pages are shorter. rr2 now requires R 3.6.0 and no longer suggests mvtnorm.

# rr2 1.1.0

* Fixed several bugs when working with different models.

# rr2 1.0.3

* Use `phyr`'s new function styles (underscore instead of dot in function names).
* Add methods for `phyr::pglmm()` outputs.
* Use `alphaWarn` information returned by `phylolm::phyloglm()` to avoid calculate R^2^s on models with large alpha values.

# rr2 1.0.2

* Added a `NEWS.md` file to track changes to the package.
* Added support for `nlme::gls()`.