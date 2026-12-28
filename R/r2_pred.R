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
#' For \code{lm} and \code{glm}, omit zero-weight rows. Positive weights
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
#' library(ape)
#' library(phylolm)
#' library(lme4)
#' library(nlme)
#' library(phyr)
#' 
#' set.seed(12345)
#' p1 <- 10
#' nsample <- 10
#' n <- p1 * nsample
#' 
#' d <- data.frame(x1 = 0, x2 = 0, u1 = rep(1:p1, each = nsample),
#'                 u2 = rep(1:p1, times = nsample))
#' d$u1 <- as.factor(d$u1)
#' d$u2 <- as.factor(d$u2)
#' 
#' b1 <- 1
#' b2 <- -1
#' sd1 <- 1.5
#' 
#' d$x1 <- rnorm(n = n)
#' d$x2 <- rnorm(n = n)
#' d$y.lmm <- b1 * d$x1 + b2 * d$x2 + 
#'   rep(rnorm(n = p1, sd = sd1), each = nsample) +
#'   rep(rnorm(n = p1, sd = sd1), times = nsample) + 
#'   rnorm(n = n)
#' 
#' prob <- inv.logit(b1 * d$x1 + rep(rnorm(n = p1, sd = sd1), each = nsample))
#' d$y.glmm <- rbinom(n = n, size = 1, prob = prob)
#' 
#' # LMM with two fixed and two random effects ----
#' z.f <- lmer(y.lmm ~ x1 + x2 + (1 | u1) + (1 | u2), data = d, REML = FALSE)
#' z.x <- lmer(y.lmm ~ x1 + (1 | u1) + (1 | u2), data = d, REML = FALSE)
#' z.v <- lmer(y.lmm ~ 1 + (1 | u2), data = d, REML = FALSE)
#' z.0 <- lm(y.lmm ~ 1, data = d)
#' 
#' R2_pred(z.f, z.x)
#' R2_pred(z.f, z.v)
#' R2_pred(z.f)
#' 
#' # GLMM with one fixed and one random effect ----
#' z.f <- glmer(y.glmm ~ x1 + (1 | u1), data = d, family = 'binomial')
#' z.x <- glmer(y.glmm ~ 1 + (1 | u1), data = d, family = 'binomial')
#' z.v <- glm(y.glmm ~ x1, data = d, family = 'binomial')
#' 
#' R2_pred(z.f, z.x)
#' R2_pred(z.f, z.v)
#' R2_pred(z.f)
#' 
#' # PGLS with a single fixed effect ----
#' n <- 100
#' d <- data.frame(x = array(0, dim = n), y = 0)
#' 
#' b1 <- 1.5
#' signal <- 0.7
#' 
#' phy <- compute.brlen(rtree(n = n), method = 'Grafen', power = 1)
#' phy.x <- compute.brlen(phy, method = 'Grafen', power = .0001)
#' 
#' # Generate random data
#' x <- rTraitCont(phy.x, model = 'BM', sigma = 1)
#' e <- signal ^ 0.5 * rTraitCont(phy, model = 'BM', sigma = 1) +
#'   (1 - signal) ^ 0.5 * rnorm(n = n)
#' d$x <- x[match(names(e), names(x))]
#' d$y <- b1 * x + e
#' rownames(d) <- phy$tip.label
#' d$sp <- phy$tip.label
#' 
#' z.x <- gls(y ~ 1, data = d, correlation = corPagel(1, phy, form = ~sp), method = "ML")
#' z.f <- gls(y ~ x, data = d, correlation = corPagel(1, phy, form = ~sp), method = "ML")
#' z.v <- lm(y ~ x, data = d)
#' 
#' R2_pred(z.f, z.x)
#' R2_pred(z.f, z.v)
#' R2_pred(z.f)
#' 
#' # PGLMM with one fixed effect ----
#' n <- 100
#' b1 <- 1.5
#' signal <- 2
#' 
#' phy <- compute.brlen(rtree(n = n), method = 'Grafen', power = 1)
#' phy.x <- compute.brlen(phy, method = 'Grafen', power = .0001)
#' 
#' # Generate random data
#' x <- rnorm(n)
#' d <- data.frame(x = x, y = 0)
#' 
#' e <- signal * rTraitCont(phy, model = 'BM', sigma = 1)
#' e <- e[match(phy$tip.label, names(e))]
#' 
#' d$y <- rbinom(n = n, size = 1, prob = inv.logit(b1 * d$x + e))
#' rownames(d) <- phy$tip.label
#' 
#' z.f <- pglmm_compare(y ~ x, data = d, family = "binomial", phy = phy)
#' z.x <- pglmm_compare(y ~ 1, data = d, family = "binomial", phy = phy)
#' z.v <- glm(y ~ x, data = d, family = "binomial")
#' 
#' R2_pred(z.f, z.x)
#' R2_pred(z.f, z.v)
#' R2_pred(z.f)
#' 
#' #' #################
#' # A community example of pglmm {phyr} contrasting R2_pred when bayes = TRUE and bayes = F
#' 
#' library(mvtnorm)
#' nspp <- 6
#' nsite <- 4
#' 
#' # Simulate a phylogeny that has a lot of phylogenetic signal (power = 1.3)
#' phy <- compute.brlen(rtree(n = nspp), method = "Grafen", power = 1.3)
#' 
#' # Simulate species means
#' sd.sp <- 1
#' mean.sp <- rTraitCont(phy, model = "BM", sigma=sd.sp^2)
#' 
#' # Replicate values of mean.sp over sites
#' Y.sp <- rep(mean.sp, times=nsite)
#' 
#' # Simulate site means
#' sd.site <- 1
#' mean.site <- rnorm(nsite, sd=sd.site)
#' 
#' # Replicate values of mean.site over sp
#' Y.site <- rep(mean.site, each=nspp)
#' 
#' # Compute a covariance matrix for phylogenetic attraction
#' sd.attract <- 1
#' Vphy <- vcv(phy)
#' 
#' # Standardize the phylogenetic covariance matrix to have determinant = 1.
#' # (For an explanation of this standardization, see subsection 4.3.1 in Ives (2018))
#' Vphy <- Vphy/(det(Vphy)^(1/nspp))
#' 
#' # Construct the overall covariance matrix for phylogenetic attraction.
#' # (For an explanation of Kronecker products, see subsection 4.3.1 in the book)
#' V <- kronecker(diag(nrow = nsite, ncol = nsite), Vphy)
#' Y.attract <- array(t(rmvnorm(n = 1, sigma = sd.attract^2*V)))
#' 
#' # Simulate residual errors
#' sd.e <- 1
#' Y.e <- rnorm(nspp*nsite, sd = sd.e)
#' 
#' # Construct the dataset
#' d <- data.frame(sp = rep(phy$tip.label, times = nsite), site = rep(1:nsite, each = nspp))
#' 
#' # Simulate abundance data
#' d$Y <- Y.sp + Y.site + Y.attract + Y.e
#' 
#' # Full and reduced models
#' z.f <- pglmm(Y ~ 1 + (1|sp__) + (1|site) + (1|sp__@site),
#'         data = d, cov_ranef = list(sp = phy), REML = FALSE)
#' z.nested <- pglmm(Y ~ 1 + (1|sp__) + (1|site),
#'         data = d, cov_ranef = list(sp = phy), REML = FALSE)
#' z.sp <- pglmm(Y ~ 1 + (1|sp) + (1|site),
#'         data = d, cov_ranef = list(sp = phy), REML = FALSE)
#' 
#' R2_pred(z.f, z.nested)
#' R2_pred(z.nested, z.sp)
#' R2_pred(z.f)
#' 
#' # vector - matrix
#' # These are generally larger when gaussian.pred = "nearest_node"
#' R2_pred(z.f, z.nested, gaussian.pred = "nearest_node")
#' R2_pred(z.nested, z.sp, gaussian.pred = "nearest_node")
#' R2_pred(z.f, gaussian.pred = "nearest_node")
#' 
#' # # When bayes = TRUE, gaussian.pred does not work.
#' # # Commented out because INLA is not on CRAN
#' # z.f.bayes <- pglmm(Y ~ 1 + (1|sp__) + (1|site) + (1|sp__@site),
#' #                data = d, cov_ranef = list(sp = phy), bayes = TRUE)
#' # z.nested.bayes <- pglmm(Y ~ 1 + (1|sp__) + (1|site),
#' #                data = d, cov_ranef = list(sp = phy), bayes = TRUE)
#' # z.sp.bayes <- pglmm(Y ~ 1 + (1|sp) + (1|site),
#' #                data = d, cov_ranef = list(sp = phy), bayes = TRUE)
#' # 
#' # R2_pred(z.f.bayes, z.nested.bayes)
#' # R2_pred(z.nested.bayes, z.sp.bayes)
#' # R2_pred(z.f.bayes)

R2_pred <- function(mod = NULL, mod.r = NULL, gaussian.pred = "tip_rm", phy = NULL) {
  calculate_r2(mod, mod.r, c(FALSE, FALSE, TRUE), phy, gaussian.pred = gaussian.pred, strict = TRUE)[[1]]
}

response_error_var <- function(m) {
  if (inherits(m, "glm")) {
    errors <- glm_response(m) - m$fitted.values
    w <- m$prior.weights
  } else {
    errors <- m$residuals
    w <- m$weights
  }
  if (!is.null(w)) errors <- errors[w > 0]
  var(as.vector(errors))
}

R2_pred.lm <- function(mod, mod.r) {
  1 - response_error_var(mod) / response_error_var(mod.r)
}

R2_pred.lmerMod <- function(mod, mod.r) {
  1 - var(as.vector(na.omit(resid(mod)))) / var(as.vector(na.omit(resid(mod.r))))
}

R2_pred.glmerMod <- function(mod, mod.r) {
  1 - var(as.vector(na.omit(resid(mod, type = "response")))) /
    var(as.vector(na.omit(resid(mod.r, type = "response"))))
}

# The conditional prediction error of residual i given the other residuals
# is (P r)[i] / P[i,i], with P = solve(V). Factor V only once.
conditional_errors <- function(V, r) {
  P <- chol2inv(chol(V))
  as.vector(P %*% r) / diag(P)
}

phylolm_covariance <- function(m, phy) {
  tr <- phylolm_transform(m, phy)
  # ape::vcv omits the shared root edge. Apply the OU tip multipliers
  # before adding independent measurement error.
  V <- (ape::vcv(tr$tree) + tr$tree$root.edge) * tr$variance
  if (any(tr$diagWeight != 1)) V <- V * tcrossprod(tr$diagWeight)
  diag(V) <- diag(V) + tr$error
  V
}

R2_pred.phylolm <- function(mod, mod.r, phy) {
  error.var <- function(m) {
    if (inherits(m, "lm")) return(response_error_var(m))
    V <- phylolm_covariance(m, phy)
    r <- m$y - fitted(m)
    if (!is.null(names(r))) V <- V[names(r), names(r)]
    var(conditional_errors(V, r))
  }
  1 - error.var(mod) / error.var(mod.r)
}

gls_error_var <- function(m) {
  r <- as.vector(m$residuals)
  if (inherits(m, "lm")) return(response_error_var(m))
  if (is.null(m$modelStruct$corStruct)) return(var(r))
  V <- nlme::corMatrix(m$modelStruct$corStruct)
  w <- attr(m$modelStruct$varStruct, "weights")
  if (is.list(V)) {
    # nlme stores the correlations and weights by group, but returns
    # residuals in the original data order. Groups are independent.
    r <- r[order(m$groups)]
    if (!is.null(w)) r <- w * r
    groups <- rep(seq_along(V), vapply(V, nrow, integer(1)))
    errors <- unlist(Map(conditional_errors, V, split(r, groups)), use.names = FALSE)
  } else {
    if (!is.null(w)) r <- w * r
    errors <- conditional_errors(V, r)
  }
  if (!is.null(w)) errors <- errors / w
  var(errors)
}

R2_pred.gls <- function(mod, mod.r) {
  1 - gls_error_var(mod) / gls_error_var(mod.r)
}

R2_pred.binaryPGLMM <- function(mod = NULL, mod.r = NULL) {
    Yhat <- mod$mu
    y <- mod$y
    SSE.pred <- var(y - Yhat)
    
    if (class(mod.r)[1] == "binaryPGLMM") {
        Yhat.r <- mod.r$mu
        SSE.pred.r <- var(mod.r$y - Yhat.r)
    }
    
    if (class(mod.r)[1] == "glm") {
        Yhat.r <- mod.r$fitted.values
        SSE.pred.r <- var(glm_response(mod.r) - Yhat.r)
    }
    
    return(1 - SSE.pred/SSE.pred.r)
}

R2_pred.pglmm <- function(mod, mod.r, gaussian.pred) {
  error.var <- function(m) {
    if (inherits(m, "glm")) return(var(as.vector(stats::na.omit(resid(m, type = "response")))))
    if (inherits(m, "lm")) return(response_error_var(m))
    if (m$family == "gaussian") {
      method <- match.arg(gaussian.pred, c("tip_rm", "nearest_node"))
      # Legacy phyr stored the precision Q and H = y - Xb. Its tip_rm
      # returned only the predicted residual. Compute the response errors
      # directly for these fits, also avoiding the old nearest-node approximation.
      Q <- m[["iV"]]
      if (!is.null(Q) && !isTRUE(m$bayes) && is.null(m$prior.weights) &&
          is.null(m$samp_var) && !is.null(m$H) && length(m$s2resid) == 1L) {
        qh <- as.numeric(Q %*% m$H)
        if (method == "tip_rm") return(var(qh / diag(Q)))
        return(var(as.numeric(m$s2resid) * qh))
      }
      mu <- pglmm_predicted_values(m, gaussian.pred = method)[[1]]
    } else if (grepl("^zeroinflated", m$family)) {
      mu <- pglmm_predicted_values(m, type = "response")[[1]]
    } else {
      mu <- pglmm_mu(m)
    }
    var(pglmm_response(m) - mu)
  }

  # With a constant null prediction the variance of the errors is var(y).
  if (is.null(mod.r) && pglmm_constant_baseline(mod)) {
    reduced <- var(pglmm_response(mod))
  } else {
    reduced <- error.var(mod.r)
  }
  1 - error.var(mod) / reduced
}
