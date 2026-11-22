# rr2 (development version)

* Fixed `R2()`, `R2_lik()`, `R2_resid()` and `R2_pred()` for models fitted by `phyr::pglmm()` and `phyr::pglmm_compare()` (also with phyr 1.4.0):
    + the default reduced model of poisson models (and of the negative binomial and Gamma families of phyr 1.4.0) was a binomial `glm()`, which failed ("Value out of range (0, 1)"); it is now a `glm()` of the family of the model (`MASS::glm.nb()` for negative binomial models).
    + `R2_resid()` of non-gaussian `pglmm_compare()` models used the covariance matrix `vcv.phy`, which phyr 1.4.0 no longer keeps (the phylogenetic variance was then silently ignored); it is now computed from the phylogeny and the `scale_factors` of the model. The variance of the observation-level term `1|obs` (added by `pglmm_compare()` for poisson and binomial data with more than one trial since phyr 1.4.0) is added to the variance of the random effects, as for `glmer()` models; it was multiplied with the covariance matrix.
    + `R2_resid()` of `pglmm_compare()` models supports the negative binomial and Gamma families (log link, with the variance of the working residuals).
    + `R2()` no longer leaves out `R2_resid` for `pglmm_compare()` models, which have class `communityPGLMM` too since phyr 1.4.0.
    + `R2_pred()` of binomial models with more than one trial compared the number of successes with the predicted probabilities; it now uses the proportion of successes.
    + `R2_lik()` of non-gaussian `pglmm()` and `pglmm_compare()` models uses the same formula as for `glmer()` models (with `method = "Laplace"`, the default since phyr 1.4.0, the log-likelihoods are those of `glmer()`); it warns for models fitted by PQL, whose log-likelihood is that of the working model, and for models fitted with `REML = TRUE` (the check never worked).
* MASS is now imported.

# rr2 1.1.0

* Fixed several bugs when working with different models.

# rr2 1.0.3

* Use `phyr`'s new function styles (underscore instead of dot in function names).
* Add methods for `phyr::pglmm()` outputs.
* Use `alphaWarn` information returned by `phylolm::phyloglm()` to avoid calculate R^2^s on models with large alpha values.

# rr2 1.0.2

* Added a `NEWS.md` file to track changes to the package.
* Added support for `nlme::gls()`.