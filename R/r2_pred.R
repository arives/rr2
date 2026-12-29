#' Calculate R2_pred
#'
#' Measure how much the full model reduces the variance of the differences
#' between observed and predicted responses, relative to a reduced model.
#'
#' @param mod A fitted regression model supported by \code{\link{R2}},
#'   except \code{phyloglm}.
#' @inheritParams R2
#' @param gaussian.pred Prediction method for Gaussian phyr models.
#'   The default \code{"tip_rm"} predicts each residual from the remaining
#'   residuals. Use \code{"nearest_node"} for fitted values conditional on
#'   the estimated random effects, as for \code{lmer}.
#' @return A numeric prediction R2. A negative value means the full model
#'   has larger prediction error variance than the reduced model.
#' @export
#'
#' @details For full and reduced predictions on the response scale,
#' \deqn{R^2_{pred} = 1 - var(y - \hat y_f)/var(y - \hat y_r).}
#' With a constant intercept-only prediction the denominator is \eqn{var(y)}.
#' The squared correlation of observed and predicted values generally
#' differs from this measure.
#'
#' All parameters are estimated from the full data, including the
#' observation being predicted. Use independent validation to assess
#' prediction for new sites, subjects or species.
#'
#' For grouped binomial data, compare proportions with fitted probabilities.
#' For \code{lm}, \code{glm} and \code{glmer}, omit zero-weight rows. Positive
#' weights affect the fitted model and each retained row contributes one error.
#'
#' @section Predictions by model:
#' \describe{
#'   \item{\code{lmer}, \code{glmer}, \code{glmmTMB}}{Fitted means
#'     including the estimated random effects.}
#'   \item{\code{nlme::lme}}{As above. With correlated errors, each
#'     remaining residual is also predicted from the others in its
#'     correlation block, accounting for the variance function.}
#'   \item{\code{phylolm}, \code{gls}}{Each residual is predicted from the
#'     others using the fitted covariance matrix. For \code{phylolm} this
#'     includes the shared root edge, OU tip multipliers and independent
#'     measurement variance when present.}
#'   \item{Gaussian phyr models}{By default as for \code{gls}, adding the
#'     fixed effects and any offset to the predicted residual. With
#'     \code{gaussian.pred = "nearest_node"}, as for \code{lmer}.}
#'   \item{Non-Gaussian phyr models}{Fitted means.}
#' }
#' For ordered beta phyr models, use the overall mean including the
#' probabilities of zero and one. The beta component mean alone describes
#' only values strictly between zero and one.
#' For zero-inflated phyr and \code{glmmTMB} models the predicted mean
#' includes the probability of an extra zero.
#'
#' \code{phyr::pglmm_predicted_values()} itself defaults to
#' \code{"nearest_node"}. Specify the same method when comparing results.
#' For older phyr fits storing the precision matrix, rr2 computes the
#' errors directly to avoid using residuals as response predictions.
#'
#' @seealso \code{\link{R2}}, \code{\link{R2_lik}}, \code{\link{R2_resid}}
#' @author Anthony R. Ives
#' @references Ives A.R. and Li D. 2018. rr2: An R package to calculate R2s for regression models. Journal of Open Source Software. DOI:10.21105/joss.01028
#' 
#' Ives A.R. 2019. R2s for Correlated Data: Phylogenetic Models, LMMs, and GLMMs. Systematic Biology, Volume 68, Issue 2, March 2019, Pages 234-251. DOI:10.1093/sysbio/syy060
#' @examples
#' # Partial R2 of temperature in a community model with species and sites
#' set.seed(42)
#' d <- expand.grid(sp = factor(1:12), site = factor(1:10))
#' d$temp <- rnorm(10)[d$site]
#' d$y <- 0.8 * d$temp + rnorm(12)[d$sp] + rnorm(10)[d$site] + rnorm(nrow(d))
#' full <- phyr::pglmm(y ~ temp + (1 | sp) + (1 | site), data = d, REML = FALSE)
#' reduced <- phyr::pglmm(y ~ 1 + (1 | sp) + (1 | site), data = d, REML = FALSE)
#' R2_pred(full, reduced)
#'
#' # Use the fitted values conditional on the random effects, as for lmer
#' R2_pred(full, reduced, gaussian.pred = "nearest_node")

R2_pred <- function(mod = NULL, mod.r = NULL, gaussian.pred = "tip_rm", phy = NULL) {
  calculate_r2(mod, mod.r, c(FALSE, FALSE, TRUE), phy, gaussian.pred = gaussian.pred, strict = TRUE)[[1]]
}
