#' Calculate R2_pred
#'
#' Calculate partial and total R2s for LMM, GLMM, PGLS, and PGLMM using R2_pred, an R2 based on the variance of the difference between the observed and predicted values of a fitted model.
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
#' For grouped binomial data, compare proportions with fitted probabilities.
#' For \code{lm}, \code{glm} and \code{glmer}, omit zero-weight rows. Positive weights
#' affect the fitted model and each retained row contributes one error.
#' For zero-inflated phyr and \code{glmmTMB} models the predicted mean includes the probability
#' of an extra zero. Non-Gaussian phyr models use fitted means.
#'
#' For \code{nlme::lme}, predictions include the fitted random effects.
#' With correlated errors, each remaining residual is predicted from the
#' others in its correlation block, accounting for the variance function.
#'
#' For \code{phylolm}, \code{gls} and Gaussian phyr models with
#' \code{gaussian.pred = "tip_rm"}, each residual is predicted conditionally
#' on the others using the fitted covariance matrix. The parameters are
#' estimated from the full data. For Gaussian community models the predicted
#' response includes the fixed effects and any offset as well as the predicted
#' residual. For older phyr fits storing the precision matrix, rr2 computes
#' the errors directly to avoid using residuals as response predictions.
#' \code{phyr::pglmm_predicted_values()} itself defaults to \code{"nearest_node"}.
#' Specify the same method when comparing results. Squared correlation of
#' observed and predicted values generally differs from prediction R2.
#'
#' For \code{phylolm} the covariance includes
#' the shared root edge, OU tip multipliers and independent measurement
#' variance when present. Use independent validation to assess
#' prediction for new sites or species.
#'
#' @author Anthony R. Ives
#' @references Ives A.R. and Li D. 2018. rr2: An R package to calculate R2s for regression models. Journal of Open Source Software. DOI:10.21105/joss.01028
#' 
#' Ives A.R. 2019. R2s for Correlated Data: Phylogenetic Models, LMMs, and GLMMs. Systematic Biology, Volume 68, Issue 2, March 2019, Pages 234-251. DOI:10.1093/sysbio/syy060
#' @seealso MuMIn, lme4, ape, phylolm, pez
#' 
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
