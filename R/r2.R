#' rr2: An R package to calculate R2s for regression models
#' 
# Copyright (C) 2019 Anthony Ives; Daijiang Li
# 
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
# 
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
# 
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.


#' Total and partial R2 for regression models with correlated errors
#'
#' Compare a fitted model with a reduced model using likelihood, residual
#' variation or prediction error. Supported fits include linear and
#' generalized linear models, mixed models, phylogenetic regressions and
#' community models.
#'
#' Start with \code{\link{R2}} for one comparison or \code{\link{R2_compare}}
#' for several. \code{\link{R2_diagnostics}} shows which measures a fit
#' supports and \code{\link{R2_boot}} gives bootstrap intervals.
#'
#' @name rr2
"_PACKAGE"

#' Calculate R2_lik, R2_resid, and R2_pred
#'
#' Calculate the available measures of fit for a full model and an optional
#' reduced model. See \code{\link{R2_lik}}, \code{\link{R2_resid}} and
#' \code{\link{R2_pred}} for the definitions.
#'
#' @details The three measures answer different questions and need not agree.
#' \itemize{
#'   \item \code{\link{R2_lik}}: how much does the likelihood improve?
#'   \item \code{\link{R2_resid}}: how much does residual variation decrease?
#'   \item \code{\link{R2_pred}}: how much does the variance of the
#'     prediction errors decrease?
#' }
#'
#' Omit \code{mod.r} for total R2. \code{R2(mod)} gives the same
#' values as \code{\link{R2_compare}(mod, list(total = NULL))}, which returns
#' them as a row of a data frame and can add partial R2s in further rows.
#'
#' To measure the partial contribution of a predictor or random effect,
#' refit the model without that term on the same observations. Each partial
#' R2 depends on its reduced model. The partial values need not add up to
#' the total and can be negative.
#'
#' Fit both models on a common set of complete cases and retain their row
#' names. Removing a predictor can otherwise restore observations that had
#' missing values. Use maximum likelihood when comparing fixed effects.
#' See \code{\link{R2_lik}} for restrictions on likelihood comparisons.
#' For worked examples see the README and the articles on the package website.
#'
#' \code{R2()} omits unavailable measures with a message.
#'
#' @section Automatic baselines:
#' For Gaussian, binomial, Poisson, negative binomial and Gamma phyr fits,
#' the automatic reduced model retains the offset, weights and link and
#' has an intercept and no random effects.
#'
#' For beta, ordered beta, beta-binomial, zero-inflated and known sampling variance models,
#' supply a reduced model for likelihood comparisons or when the offset varies.
#' Otherwise a constant baseline suffices for prediction R2 and, when available,
#' residual R2. Zero inflation must be constant in both fits for residual R2.
#' For models fitted with \code{samp_var}, use \code{phyr::pglmm_heterogeneity(mod)}
#' to summarize heterogeneity in each fit. Residual R2 is unavailable for these models.
#'
#' For Bayesian phyr fits, residual and prediction R2 use the fitted
#' posterior summaries. They do not give posterior intervals for R2.
#'
#' For \code{glmmTMB}, the automatic baseline has the same response
#' family, link, conditional offset and weights. It drops random effects
#' and predictors from all components, retaining offsets, an intercept for
#' zero inflation when present and constant dispersion unless offset.
#' Supply a reduced fit to retain specific predictors or random effects.
#' When Gaussian weights differ from one on retained rows, use a
#' \code{glmmTMB} baseline for likelihood and residual R2. Gaussian
#' \code{lm} and \code{glm} use precision weights, whereas \code{glmmTMB}
#' weights log densities. Prediction R2 remains available across these fits.
#' Supported families are Gaussian, binomial, Poisson, Gamma, beta,
#' beta-binomial and negative binomial (\code{nbinom1}, \code{nbinom2}
#' and \code{nbinom12}). See \code{\link{R2_resid}} for restrictions.
#'
#' @param mod A fitted \code{glmmTMB}, \code{lm}, \code{glm}, \code{MASS::glm.nb}, \code{lmerMod}, \code{glmerMod},
#'   \code{phylolm}, \code{phyloglm}, \code{gls}, \code{lme}, \code{binaryPGLMM},
#'   \code{pglmm}, \code{pglmm_compare} or \code{communityPGLMM} model.
#' @param mod.r Optional reduced model fitted to the same response and observations.
#'   The default \code{NULL} uses the automatic baseline and gives total R2.
#'   Use the same family, link, prior weights and numbers of trials. The
#'   variance and correlation structures of \code{gls} and \code{lme}
#'   fits may differ. An \code{lme} full model can be compared with
#'   \code{lme}, \code{gls} or \code{lm}. Use a \code{gls} baseline to
#'   drop the random effects while retaining residual correlation.
#' @param phy Phylogeny of class \code{phylo} used to fit \code{phylolm}
#'   models. Without it \code{R2()} skips their residual and prediction R2.
#'   A tree that does not reproduce the likelihood of a fit gives a warning.
#'   For \code{phylolm} fits with \code{model = "GC"} or \code{input_error}
#'   only likelihood R2 is available. rr2 treats a stored \code{input_error}
#'   expression conservatively because its original value may be unavailable.
#' @param sigma2_d Distribution-specific variance used by \code{\link{R2_resid}}.
#'   The default \code{"s2w"} uses working residuals. For binomial logit models
#'   alternatives are \code{"NS"} and \code{"rNS"}, and for binomial probit
#'   models \code{"NS"}. Beta, ordered beta, beta-binomial and constant zero-inflation phyr
#'   models also support \code{"delta"}.
#' @param lik Whether to calculate R2_lik; default is TRUE.
#' @param resid Whether to calculate R2_resid; default is TRUE.
#' @param pred Whether to calculate R2_pred; default is TRUE.
#' @param ... The argument \code{gaussian.pred} of \code{\link{R2_pred}},
#'   either \code{"tip_rm"} (default) or \code{"nearest_node"}.
#' @return A named numeric vector of the available R2s requested.
#' @seealso \code{\link{R2_compare}} for multiple baselines,
#'   \code{\link{R2_diagnostics}} for availability and
#'   \code{\link{R2_boot}} for confidence intervals.
#' @author Daijiang Li and Anthony R. Ives
#' @references Ives A.R. and Li D. 2018. rr2: An R package to calculate R2s for regression models. Journal of Open Source Software. DOI:10.21105/joss.01028
#' 
#' Ives A.R. 2019. R2s for Correlated Data: Phylogenetic Models, LMMs, and GLMMs. Systematic Biology, Volume 68, Issue 2, March 2019, Pages 234-251. DOI:10.1093/sysbio/syy060
#' @export
#' @examples
#' # Total R2, then the partial R2 of a predictor and of a random effect
#' d <- lme4::sleepstudy
#' full <- lme4::lmer(Reaction ~ Days + (1 | Subject), data = d, REML = FALSE)
#' no_days <- lme4::lmer(Reaction ~ 1 + (1 | Subject), data = d, REML = FALSE)
#' no_subject <- lm(Reaction ~ Days, data = d)
#' R2(full)
#' R2(full, no_days)
#' R2(full, no_subject)
#'
#' # Select measures
#' R2(full, no_days, lik = FALSE)
#'
#' # Models fitted by phylolm need the tree for R2_resid and R2_pred
#' data("flowerTree", package = "phylolm")
#' data("flowerSize", package = "phylolm")
#' m <- phylolm::phylolm(log_transformed_size ~ 1, data = flowerSize, phy = flowerTree)
#' R2(m, phy = flowerTree)

R2 <- function(mod = NULL, mod.r = NULL, phy = NULL, sigma2_d = c("s2w", "NS", "rNS", "delta"),
    lik = TRUE, resid = TRUE, pred = TRUE, ...) {
  flags <- list(lik, resid, pred)
  valid <- function(x) length(x) == 1L && is.logical(x) && !is.na(x)
  if (!all(vapply(flags, valid, logical(1)))) {
    stop("lik, resid and pred must each be TRUE or FALSE.")
  }
  requested <- unlist(flags, use.names = FALSE)
  if (!any(requested)) stop("Specify at least one of 'lik', 'resid', or 'pred' for R2")
  calculate_r2(mod, mod.r, requested, phy, match.arg(sigma2_d), ...)
}
