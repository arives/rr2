#' Calculate R2_lik
#'
#' Measure how much the full model improves the likelihood over a reduced
#' model, on a scale where zero means no improvement.
#'
#' @param mod A model fitted with \code{glmmTMB}, \code{lm}, \code{glm}, \code{MASS::glm.nb}, \code{lmer},
#'   \code{glmer}, \code{phylolm}, \code{phyloglm}, \code{gls}, \code{lme},
#'   \code{pglmm} or \code{pglmm_compare}.
#' @inheritParams R2
#' @return A numeric likelihood-based R2.
#' @export
#'
#' @details The likelihood-based R2 compares the full and reduced log-likelihoods
#' for the same \eqn{n} observations.
#' \deqn{R^2 = 1 - \exp[-2(\ell_f - \ell_r)/n]}
#' For discrete responses, including binomial and Poisson GLMs, divide
#' by \eqn{1-\exp(2\ell_r/n)} following Nagelkerke (1991) and Ives (2019).
#' For a partial R2 the denominator uses the supplied reduced model.
#' Gaussian, Gamma, beta and ordered beta models use the unscaled expression
#' because continuous densities can exceed one. For \code{family = "ordbeta"}
#' this applies even when the data include zeros and ones. Supply a reduced
#' ordered beta fit for likelihood R2. Except for models where it equals the OLS
#' R2, such as \code{lm}, do not read the value as a proportion of variance.
#'
#' For \code{lm}, \code{glm} and \code{glmer}, \eqn{n} counts rows of
#' positive weight, including one row per nonempty binomial group.
#' Remove zero-weight rows before fitting \code{lmer} models.
#'
#' Omit \code{mod.r} to compare against the intercept-only model when
#' available. See \code{\link{R2}} for the families requiring a reduced fit.
#'
#' For nested models fitted by ML, a materially negative likelihood R2
#' warrants checking model nesting, convergence and comparability of the
#' likelihoods. Non-nested models can give negative values.
#'
#' @section Maximum likelihood fits:
#' Use \code{method = "ML"} for \code{gls} and \code{lme}, and \code{REML = FALSE}
#' for \code{phylolm}, \code{glmmTMB}, \code{lmer} and phyr. Check both
#' models. Changing the fixed effects changes the restricted likelihood's
#' reference, so a ratio of restricted likelihoods can produce a misleading
#' negative value. Even with the same fixed effects this measure uses ML.
#'
#' For \code{lmer} (including \code{lmerTest}), rr2 warns and calls
#' \code{lme4::refitML} on each restricted fit for this measure only.
#' Residual and prediction R2 still use the supplied fits. For other
#' supported REML models, \code{R2_lik()} stops and \code{\link{R2}()}
#' skips likelihood R2 with a message. Fit both models by ML yourself
#' to use the same estimates for all three measures.
#'
#' For non-Gaussian phyr models use \code{method = "Laplace"} in a version
#' of phyr that provides it. PQL uses the likelihood of a working model.
#' PQL, REML and Bayesian phyr fits, quasi-likelihood GLMs and
#' \code{phyloglm(method = "poisson_GEE")} have no likelihood R2.
#'
#' @section Negative binomial and Gamma models:
#' The automatic baseline of a \code{MASS::glm.nb} or \code{lme4::glmer.nb}
#' fit is a \code{MASS::glm.nb} fit that estimates its own shape. For
#' \code{glmer.nb}, rr2 reports this with a warning. Two such fits can be
#' compared although their shapes differ. A shape fixed by the user, as in
#' \code{glmer(family = MASS::negative.binomial(2))}, is kept in the
#' automatic baseline and must agree numerically in a supplied one.
#'
#' Do not use \code{update()} on a \code{glmer.nb} fit. lme4 then calls
#' \code{glmer} with the previous shape fixed. rr2 warns if only the full
#' model of a pair estimates its shape, but cannot recognize an updated
#' full model. Call \code{glmer.nb} again for each model. For negative
#' binomial phyr fits, also use \code{MASS::glm.nb} for an independent
#' reduced model.
#'
#' rr2 identifies \code{glmer.nb} by the positive \code{nevals} attribute
#' left by lme4's shape optimization. A saved fit without this marker is
#' treated as fixed. Check \code{R2_diagnostics(mod)$reduced_model} for
#' \code{"glm.nb"} (estimated) or \code{"glm"} (fixed).
#'
#' For Gamma GLMs the common shape is estimated by maximum likelihood.
#'
#' @section Grouped binomial data:
#' For two-column binomial counts with additional weights, use the same
#' groups and weights in both fits. Repeating a group and pooling its
#' trials can give identical fitted probabilities but different likelihoods.
#' Ordinary two-column counts and proportions weighted by the trial counts
#' are interchangeable when there are no additional weights.
#'
#' @section Other models:
#' For logistic \code{phyloglm} fits at the upper alpha bound, rr2 uses
#' an independent binomial GLM for that fit and warns.
#'
#' Use converged maximum likelihood \code{glmmTMB} fits without priors.
#' The discrete correction applies to Poisson, negative binomial, binomial
#' and beta-binomial fits, including zero-inflated versions. With a
#' constant mean and dispersion, the two dispersion parameters of
#' \code{nbinom12} identify only one negative binomial size. rr2 uses
#' the equivalent \code{nbinom2} parameterization for this automatic baseline.
#' @seealso \code{\link{R2}}, \code{\link{R2_resid}}, \code{\link{R2_pred}}
#' @author Anthony R. Ives
#' @references Ives A.R. and Li D. 2018. rr2: An R package to calculate R2s for regression models. Journal of Open Source Software. DOI:10.21105/joss.01028
#' 
#' Ives A.R. 2019. R2s for Correlated Data: Phylogenetic Models, LMMs, and GLMMs. Systematic Biology, Volume 68, Issue 2, March 2019, Pages 234-251. DOI:10.1093/sysbio/syy060
#' 
#' Nagelkerke 1991. A note on a general definition of the coefficient of determination. Biometrika 78:691-692.
#' 
#' @examples
#' # Partial R2 of a predictor in a binomial GLMM
#' d <- lme4::cbpp
#' full <- lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd),
#'                     data = d, family = binomial())
#' reduced <- update(full, . ~ . - period)
#' R2_lik(full, reduced)
#' R2_lik(full)
#'
#' # Fit gls models by maximum likelihood
#' m <- nlme::gls(mpg ~ wt, data = mtcars, method = "ML")
#' R2_lik(m)


R2_lik <- function(mod = NULL, mod.r = NULL) {
  calculate_r2(mod, mod.r, c(TRUE, FALSE, FALSE), strict = TRUE)[[1]]
}
