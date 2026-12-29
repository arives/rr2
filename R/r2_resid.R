#' Calculate R2_resid
#'
#' Measure how much the full model reduces the residual variation, extending
#' the R2 of ordinary least squares. For mixed models it is related to the
#' method of Nakagawa and Schielzeth (2013).
#'
#' @param mod A model fitted with \code{glmmTMB}, \code{lm}, \code{glm}, \code{lmer},
#'   \code{glmer}, \code{lme}, \code{phylolm}, phylogenetic \code{gls},
#'   \code{pglmm}, \code{pglmm_compare} or \code{rr2::binaryPGLMM}.
#'   GLMs and \code{glmer} models can use the binomial, Poisson or Gamma
#'   family. Negative binomial GLMs fitted with \code{MASS::glm.nb} are supported.
#' @inheritParams R2
#' @return A numeric residual R2.
#' @export
#'
#' @details For a measure of residual variation \eqn{S}, the partial R2 is
#' \deqn{R^2_{resid} = 1 - S_f / S_r,}
#' where the subscripts denote the full and reduced models. Omit
#' \code{mod.r} to compare with an intercept-only model. The definition of
#' \eqn{S} depends on the model, as described below. For \code{lm} the
#' result is the usual R2 or partial R2.
#'
#' @section Gaussian mixed models:
#' For \code{lmer} and community
#' \code{pglmm} models, \eqn{S} is the residual variance. For a reduced
#' \code{lm} it is the residual sum of squares divided by the sample size.
#' For \code{nlme::lme}, use the mean of the fitted within-group
#' variances across observations, including the variance function.
#' Apply the same convention to a reduced \code{gls} in this comparison.
#' For an independent weighted \code{lm} baseline, multiply its ML scale
#' estimate by the mean inverse weight. Use ML when fixed effects differ.
#'
#' @section Phylogenetic regression:
#' For \code{phylolm} and phylogenetic
#' \code{gls}, scale the variance by the total branch length of the
#' transformed tree divided by its number of tips. Gaussian
#' \code{pglmm_compare} models add the scaled phylogenetic variance to the
#' independent residual variance. Only \code{phylolm} needs \code{phy}.
#'
#' For \code{phylolm}, count any shared root edge once and add independent
#' measurement variance after scaling. For OU models the variance on the
#' transformed tree is the fitted diffusion variance divided by
#' \eqn{2\alpha}. On a non-ultrametric OU tree the total length refers
#' to the branch lengths returned by \code{phylolm::transf.branch.lengths}
#' before its tip multipliers. This is a scaling convention. Prediction R2
#' uses the full covariance including the multipliers.
#'
#' A phylogenetic \code{gls} covariance must correspond to a tree.
#' For non-ultrametric Brownian trees specify the tip variances using
#' \code{nlme::varFixed}. An independent reduced \code{gls} or \code{lm}
#' uses the mean fitted marginal variance across the observations.
#'
#' @section Generalized mixed models:
#' For GLMs, GLMMs and non-Gaussian
#' PGLMMs use the fraction
#' \deqn{S = \sigma_d^2 / (\sigma_x^2 + \sigma_b^2 + \sigma_d^2).}
#' Here \eqn{\sigma_x^2} is the variance of the fixed linear predictor,
#' including any offset, and \eqn{\sigma_b^2} is the random-effect variance.
#' For \code{glmer} use the mean diagonal of \eqn{ZGZ^T}. Exclude zero-weight
#' rows and empty groups from all three variances. For community
#' \code{pglmm} models, each variance is multiplied by the mean diagonal of
#' its standardized covariance matrix and, for slopes, the mean squared
#' covariate. Include the cross term for correlated intercepts and slopes.
#' This average-level convention can differ from averaging over observations
#' when diagonal entries vary and groups are unbalanced. For non-Gaussian
#' \code{pglmm_compare} and \code{binaryPGLMM} models use the geometric
#' mean of the phylogenetic diagonal. Observation-level variance is added
#' separately.
#'
#' The default \code{"s2w"} uses the variance of working residuals,
#' \eqn{g'(\mu)(y-\mu)}, where \eqn{g} is the link function. For grouped
#' binomial data, \eqn{y} is a proportion. For a logit link, \code{"NS"}
#' uses \eqn{\pi^2/3} and \code{"rNS"} uses \eqn{0.8768809\pi^2/3}.
#' For probit, \code{"NS"} uses one. Use \code{"s2w"} for complementary
#' log-log links and for Poisson, negative binomial and Gamma fits, which
#' reject the other options.
#'
#' @section Models fitted by glmmTMB:
#' For identity-link Gaussian fits, use the mean fitted
#' residual variance, including dispersion covariates. For other supported
#' families use working residuals and the mean diagonal of \eqn{ZGZ^T}.
#' For constant zero inflation in discrete models, multiply the conditional
#' mean and its derivative by the probability of belonging to the count
#' component. Varying zero inflation and zero-inflated continuous models
#' have no residual R2 here. Ordinary binomial fits also support the
#' link-specific alternatives above.
#'
#' @section Extensions for phyr models:
#' Beta, ordered beta, beta-binomial and constant
#' zero-inflation fits extend the working-residual approach of Ives (2019).
#' For each observation let \eqn{m} be the response mean and \eqn{D} its
#' derivative with respect to the conditional linear predictor. Use
#' proportions for grouped responses. The default \code{"s2w"} uses the
#' sample variance of \eqn{(y-m)/D}. The optional \code{"delta"} takes the
#' geometric mean across observations of \eqn{Var(Y)/D^2}, a first-order
#' approximation using the fitted distribution. Use the same method for
#' the full and reduced models. Neither choice assigns a separate share of
#' explained variance to dispersion or to extra zeros.
#'
#' For beta and beta-binomial models with logit link, \eqn{D=m(1-m)}.
#' The conditional variance for beta data is \eqn{D/(1+\phi)}, where
#' \eqn{\phi} is the fitted precision. For beta-binomial proportions,
#' multiply this variance by \eqn{(n+\phi)/n} for \eqn{n} trials.
#'
#' For ordered beta models (\code{family = "ordbeta"}), let \eqn{u} be
#' the mean of the interior beta distribution, \eqn{p} the probability of
#' an interior response and \eqn{q} the probability of one. The fitted
#' cutpoints determine both probabilities. Use \eqn{m = q + p u} and its
#' derivative with respect to the linear predictor, including changes in
#' both probabilities. For \code{"delta"} the variance is
#' \eqn{q + p [u^2 + u(1-u)/(1+\phi)] - m^2}. With neither endpoint
#' observed, the two methods reduce to the beta formulas.
#'
#' For zero-inflated Poisson, negative binomial or binomial models, let
#' \eqn{q} be one minus the constant probability of an extra zero, and
#' \eqn{u} and \eqn{V} the mean and variance of the conditional distribution.
#' Then \eqn{m=qu} and \eqn{Var(Y)=qV+q(1-q)u^2}. For counts with log link,
#' \eqn{D=qu}. For binomial proportions with logit link, \eqn{D=qu(1-u)}.
#' Models with a separate predictor for zero inflation have no common
#' single-predictor scale here. Use \code{\link{R2_pred}} or, for maximum
#' likelihood fits, \code{\link{R2_lik}} with an explicit reduced model.
#'
#' With a constant baseline the reduced residual fraction is one. These
#' families require an explicit reduced fit when the offset varies.
#' Residual R2 is unavailable for models with known sampling variances.
#' Use \code{phyr::pglmm_heterogeneity(mod)} to summarize heterogeneity.
#'
#' @examples
#' # Partial R2 of a predictor in a binomial GLMM. The choice of sigma2_d
#' # affects the result.
#' d <- lme4::cbpp
#' full <- lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd),
#'                     data = d, family = binomial())
#' reduced <- update(full, . ~ . - period)
#' R2_resid(full, reduced)
#' R2_resid(full, reduced, sigma2_d = "NS")
#'
#' # For gls on a non-ultrametric tree, specify the tip variances in
#' # addition to the correlation structure to recover the covariance.
#' set.seed(1)
#' phy <- ape::rtree(40)
#' d <- data.frame(x = rnorm(40), sp = phy$tip.label, row.names = phy$tip.label)
#' d$y <- d$x + ape::rTraitCont(phy)[d$sp]
#' d$tip_var <- diag(ape::vcv(phy))[d$sp]
#' m <- nlme::gls(y ~ x, data = d, correlation = ape::corBrownian(1, phy, form = ~sp),
#'                weights = nlme::varFixed(~tip_var), method = "ML")
#' R2_resid(m, lm(y ~ x, data = d, weights = 1 / tip_var))
#' @seealso \code{\link{R2}}, \code{\link{R2_lik}}, \code{\link{R2_pred}}
#' @author Anthony R. Ives
#' @references Ives A.R. and Li D. 2018. rr2: An R package to calculate R2s for regression models. Journal of Open Source Software. DOI:10.21105/joss.01028
#' 
#' Ives A.R. 2019. R2s for Correlated Data: Phylogenetic Models, LMMs, and GLMMs. Systematic Biology, Volume 68, Issue 2, March 2019, Pages 234-251. DOI:10.1093/sysbio/syy060
#' 
#' Ives A. R., Garland T., Jr. 2014. Phylogenetic regression for binary dependent variables. In: Garamszegi LZ editor. Modern Phylogenetic Comparative Methods and Their Application in Evolutionary Biology. Berlin Heidelberg, Springer-Verlag, p. 231-261.
#' 
#' Nakagawa S., Schielzeth H. 2013. A general and simple method for obtaining R2 from generalized linear mixed-effects models. Methods in Ecology and Evolution, 4:133-142.
#' 
#' Nakagawa S., Johnson P. C. D., Schielzeth H. 2017. The coefficient of determination R2 and intra-class correlation coefficient from generalized linear mixed-effects models revisited and expanded. Journal of the Royal Society Interface, 14.
#' 
R2_resid <- function(mod = NULL, mod.r = NULL, sigma2_d = c("s2w", "NS", "rNS", "delta"), phy = NULL) {
  calculate_r2(mod, mod.r, c(FALSE, TRUE, FALSE), phy, match.arg(sigma2_d), strict = TRUE)[[1]]
}
