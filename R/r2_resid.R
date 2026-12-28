#' Calculate R2_resid
#'
#' Calculate partial and total R2s for LMM, GLMM, PGLS, and PGLMM using R2_resid, an extension of ordinary least-squares (OLS) R2s. For LMMs and GLMMs, R2_resid is related to the method proposed by Nakagawa and Schielzeth (2013).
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
#' \code{mod.r} to compare with an intercept-only model.
#'
#' \strong{Gaussian mixed models.} For \code{lmer} and community
#' \code{pglmm} models, \eqn{S} is the residual variance. For a reduced
#' \code{lm} it is the residual sum of squares divided by the sample size.
#' For \code{nlme::lme}, use the mean of the fitted within-group
#' variances across observations, including the variance function.
#' Apply the same convention to a reduced \code{gls} in this comparison.
#' For an independent weighted \code{lm} baseline, multiply its ML scale
#' estimate by the mean inverse weight. Use ML when fixed effects differ.
#'
#' \strong{Phylogenetic regression.} For \code{phylolm} and phylogenetic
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
#' \strong{Generalized mixed models.} For GLMs, GLMMs and non-Gaussian
#' PGLMMs use the fraction
#' \deqn{S = \sigma_d^2 / (\sigma_x^2 + \sigma_b^2 + \sigma_d^2).}
#' Here \eqn{\sigma_x^2} is the variance of the fixed linear predictor,
#' including any offset, and \eqn{\sigma_b^2} is the random-effect variance.
#' For \code{glmer} use the mean diagonal of \eqn{ZGZ^T}. For community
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
#' log-log links and for Poisson, negative binomial and Gamma fits.
#'
#' \strong{glmmTMB.} For identity-link Gaussian fits, use the mean fitted
#' residual variance, including dispersion covariates. For other supported
#' families use working residuals and the mean diagonal of \eqn{ZGZ^T}.
#' For constant zero inflation in discrete models, multiply the conditional
#' mean and its derivative by the probability of belonging to the count
#' component. Varying zero inflation and zero-inflated continuous models
#' have no residual R2 here. Ordinary binomial fits also support the
#' link-specific alternatives above.
#'
#' \strong{Extensions for phyr models.} Beta, beta-binomial and constant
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
#' R2_resid(z.f, z.x)
#' R2_resid(z.f, z.v)
#' R2_resid(z.f)
#' 
#' # GLMM with one fixed and one random effect ----
#' z.f <- glmer(y.glmm ~ x1 + (1 | u1), data = d, family = 'binomial')
#' z.x <- glmer(y.glmm ~ 1 + (1 | u1), data = d, family = 'binomial')
#' z.v <- glm(y.glmm ~ x1, data = d, family = 'binomial')
#' 
#' R2_resid(z.f, z.x)
#' R2_resid(z.f, z.v)
#' R2_resid(z.f)
#' 
#' # The partial contribution of x1 in a Gaussian community model
#' m <- pglmm(y.lmm ~ x1 + x2 + (1 | u1) + (1 | u2), data = d, REML = FALSE)
#' m.r <- pglmm(y.lmm ~ x2 + (1 | u1) + (1 | u2), data = d, REML = FALSE)
#' R2_resid(m, m.r)
#'
#' # Beta regression with a site intercept in versions of phyr with beta models
#' if (utils::packageVersion("phyr") >= "1.9.9") {
#'   d$b <- plogis(d$y.glmm + d$x1 + d$x2)
#'   m <- pglmm(b ~ x1 + (1 | u1), data = d, family = "beta", REML = FALSE)
#'   R2_resid(m)
#'   R2_resid(m, sigma2_d = "delta")
#' }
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
#' z.x <- pglmm_compare(y ~ 1, phy = phy, data = d, REML=FALSE)
#' z.f <- pglmm_compare(y ~ x, phy = phy, data = d, REML=FALSE)
#' z.v <- lm(y ~ x, data = d)
#' 
#' R2_resid(z.f, z.x)
#' R2_resid(z.f, z.v)
#' R2_resid(z.f)
#' 
#' z.x <- phylolm(y ~ 1, phy = phy, data = d, model = 'lambda')
#' z.f <- phylolm(y ~ x, phy = phy, data = d, model = 'lambda')
#' z.v <- lm(y ~ x, data = d)
#' 
#' R2_resid(z.f, z.x, phy = phy)
#' R2_resid(z.f, z.v, phy = phy)
#' R2_resid(z.f, phy = phy)
#' 
#' # This also works for models fit with gls() in {nlme}
#' z.f <- gls(y ~ x, data = d, correlation = corPagel(1, phy, form = ~sp), method = "ML")
#' z.x <- gls(y ~ 1, data = d, correlation = corPagel(1, phy, form = ~sp), method = "ML")
#' z.v <- lm(y ~ x, data = d)
#' 
#' R2_resid(z.f, z.x)
#' R2_resid(z.f, z.v)
#' R2_resid(z.f)
#' 
#' # Specify tip variances to recover the covariance on a non-ultrametric tree.
#' 
#' phy.nu <- rtree(n = n)
#' 
#' # Generate random data
#' e <- signal ^ 0.5 * rTraitCont(phy.nu, model = 'BM', sigma = 1) +
#'   (1 - signal) ^ 0.5 * rnorm(n = n)
#' d$x <- x[match(names(e), names(x))]
#' d$y <- b1 * d$x + e
#' rownames(d) <- phy.nu$tip.label
#' d$sp <- phy.nu$tip.label
#' 
#' d$tip_var <- diag(vcv.phylo(phy.nu))[d$sp]
#' z.x <- gls(y ~ 1,data = d,
#'          correlation = corPagel(1, phy.nu, form = ~sp),
#'          weights=varFixed(~tip_var), method = "ML")
#' z.f <- gls(y ~ x,data = d,
#'          correlation = corPagel(1, phy.nu, form = ~sp),
#'          weights=varFixed(~tip_var), method = "ML")
#' z.v <- lm(y ~ x, weights = 1 / tip_var, data = d)
#' 
#' R2_resid(z.f, z.x)
#' R2_resid(z.f, z.v)
#' R2_resid(z.f)
#' 
#' # PGLMM with one fixed effect ----
#' 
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
#' # Use the function pglmm_compare in {phyr}.
#' z.f <- pglmm_compare(y ~ x, data = d, family = "binomial", phy = phy)
#' z.x <- pglmm_compare(y ~ 1, data = d, family = "binomial", phy = phy)
#' z.v <- glm(y ~ x, data = d, family = 'binomial')
#' 
#' R2_resid(z.f, z.x)
#' R2_resid(z.f, z.v)
#' R2_resid(z.f)
#' 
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

R2_resid.lm <- function(mod = NULL, mod.r = NULL) {
    1 - (stats::deviance(mod) / stats::nobs(mod)) / (stats::deviance(mod.r) / stats::nobs(mod.r))
}

R2_resid.glm <- function(mod, mod.r, sigma2_d) {
  1 - glm_resid_fraction(mod, sigma2_d) / glm_resid_fraction(mod.r, sigma2_d)
}

R2_resid.lmerMod <- function(mod = NULL, mod.r = NULL) {
    sigma2.r <- if (inherits(mod.r, "lm")) {
      stats::deviance(mod.r) / stats::nobs(mod.r)
    } else {
      stats::sigma(mod.r)^2
    }
    1 - stats::sigma(mod)^2 / sigma2.r
}

R2_resid.phylolm <- function(mod = NULL, mod.r = NULL, phy = NULL) {
  scaled_var <- function(m) {
    if (inherits(m, "lm")) return(stats::deviance(m) / stats::nobs(m))
    tr <- phylolm_transform(m, phy)
    length.total <- sum(tr$tree$edge.length) + tr$tree$root.edge
    tr$variance * length.total / length(m$y) + tr$error
  }
  1 - scaled_var(mod) / scaled_var(mod.r)
}

# Each tip adds its root-to-tip distance minus the longest path shared
# with an earlier tip. This also counts a shared root edge exactly once.
# Unlike rebuilding a tree from contiguous clades, this works in any order.
tree_length <- function(V) {
  heights <- diag(V)
  total <- heights[1]
  tol <- max(heights) * 1e-7
  for (i in seq_along(heights)[-1]) {
    prev <- seq_len(i - 1)
    shared <- V[i, prev]
    j <- which.max(shared)
    # All earlier paths to i go through its attachment to path j.
    if (min(shared) < -tol || shared[j] > heights[i] + tol ||
        any(abs(shared - pmin(shared[j], V[j, prev])) > tol)) {
      stop("GLS covariance has no corresponding tree. Check tip variances and weights.")
    }
    total <- total + heights[i] - shared[j]
  }
  unname(total)
}

gls_scaled_var <- function(m) {
  if (inherits(m, "lm")) {
    w <- m$weights
    scale <- if (is.null(w)) 1 else mean(1 / w[w > 0])
    return(scale * stats::deviance(m) / stats::nobs(m))
  }
  w <- attr(m$modelStruct$varStruct, "weights")
  if (is.null(w)) w <- rep(1, m$dims$N)
  if (is.null(m$modelStruct$corStruct)) return(m$sigma^2 * mean(1 / w^2))
  V <- nlme::corMatrix(m$modelStruct$corStruct)
  if (!is.list(V)) V <- list(V)
  groups <- rep(seq_along(V), vapply(V, nrow, integer(1)))
  lengths <- Map(function(v, wi) tree_length(v / tcrossprod(wi)), V, split(w, groups))
  m$sigma^2 * sum(unlist(lengths)) / m$dims$N
}

R2_resid.gls.phylo <- function(mod, mod.r) {
  1 - gls_scaled_var(mod) / gls_scaled_var(mod.r)
}

R2_resid.pglmm <- function(mod, mod.r, sigma2_d) {
  if (is.null(mod.r)) return(1 - glm_resid_fraction(mod, sigma2_d))
  if (mod$family == "gaussian") {
    return(1 - pglmm_resid_var(mod) / pglmm_resid_var(mod.r))
  }
  R2_resid.glm(mod, mod.r, sigma2_d)
}

# As for lmer, use the residual variance. For pglmm_compare the phylogenetic
# term is part of the PGLS error, scaled by the total branch length per tip.
pglmm_resid_var <- function(mod) {
  if (inherits(mod, "lm")) return(stats::deviance(mod) / stats::nobs(mod))
  if (isTRUE(mod$REML)) warning("The model was fitted with REML.")
  s2 <- as.numeric(mod$s2resid)
  if (inherits(mod, "pglmm_compare")) {
    phy <- mod$phy
    total <- sum(phy$edge.length)
    # Some phyr versions store the input tree, others the standardized
    # tree. In both cases match the mean tip depth to the fitted covariance.
    scale <- if (length(mod$scale_factors)) mod$scale_factors[[1]]
    if (is.null(scale) && length(mod$vcv.phy) && !is.null(mod$vcv.phy[[1]])) {
      scale <- mean(diag(as.matrix(mod$vcv.phy[[1]])))
    }
    if (!is.null(scale)) {
      depth <- ape::node.depth.edgelength(phy)[seq_along(phy$tip.label)]
      total <- total * (scale / mean(depth))
    }
    s2 <- s2 + mod$s2n[1] * total / nrow(mod$X)
  }
  as.numeric(s2)
}

# As for glmer, the variance of the fixed part is var(X beta). Including
# the fitted random effects here would count their variation twice.
glm_resid_fraction <- function(mod, sigma2_d) {
  if (inherits(mod, "binaryPGLMM")) {
    y <- as.vector(mod$y)
    mu <- as.vector(mod$mu)
    eta <- as.vector(mod$X %*% mod$B)
    fam <- "binomial"
    link <- "logit"
    s2 <- as.numeric(mod$s2) * exp(mean(log(diag(mod$VCV))))
  } else if (inherits(mod, "glmerMod")) {
    y <- glm_response(mod)
    mu <- lme4::getME(mod, "mu")
    eta <- as.vector(model.matrix(mod) %*% lme4::fixef(mod))
    o <- stats::model.offset(model.frame(mod))
    if (!is.null(o)) eta <- eta + o
    fam <- family(mod)$family
    link <- family(mod)$link
    # mean(diag(Z G Z')) includes slopes and their covariances.
    LtZt <- lme4::getME(mod, "Lambdat") %*% lme4::getME(mod, "Zt")
    s2 <- sum(LtZt^2) / length(y)
  } else if (inherits(mod, "glm")) {
    y <- glm_response(mod)
    mu <- as.vector(mod$fitted.values)
    eta <- as.vector(mod$linear.predictors)
    keep <- mod$prior.weights > 0
    y <- y[keep]
    mu <- mu[keep]
    eta <- eta[keep]
    fam <- family(mod)$family
    link <- family(mod)$link
    s2 <- 0
  } else {
    y <- pglmm_response(mod)
    mu <- pglmm_mu(mod)
    eta <- as.vector(mod$X %*% mod$B)
    o <- pglmm_offset(mod)
    if (!is.null(o)) eta <- eta + o
    fam <- mod$family
    link <- pglmm_link(mod)
    s2 <- if (inherits(mod, "pglmm_compare")) pglmm_compare_ranef_var(mod) else pglmm_ranef_var(mod)
  }
  if (pglmm_extended_resid(mod)) {
    sig2e <- pglmm_sig2e(mod, y, mu, sigma2_d)
  } else {
    sig2e <- glm_sig2e(y, mu, fam, link, sigma2_d)
  }
  sig2e / (var(eta) + s2 + sig2e)
}


# Variance of the working residuals or the geometric mean of the
# observation-specific delta approximations on the same predictor scale.
pglmm_sig2e <- function(mod, y, mu, sigma2_d) {
  if (!sigma2_d %in% c("s2w", "delta")) {
    stop("Use sigma2_d = 's2w' or 'delta' for this family.")
  }
  # mu is the conditional mean (a probability for grouped binomial
  # data). With constant zero inflation the overall mean and its
  # derivative with respect to the linear predictor both scale by q.
  base <- pglmm_zi_family(mod)
  q <- if (is.null(base)) 1 else 1 - mod$zi
  derivative <- if (pglmm_link(mod) == "logit") mu * (1 - mu) else mu
  if (any(!is.finite(derivative) | derivative <= 0)) {
    stop("The fitted mean is on the boundary. Cannot compute R2_resid.")
  }
  if (sigma2_d == "s2w") return(var((y - q * mu) / (q * derivative)))

  if (is.null(base)) {
    phi <- mod$phi
    if (length(phi) != 1 || is.na(phi) || phi <= 0) stop("A positive precision phi is required.")
    # For beta-binomial proportions this form includes the binomial
    # limit phi = Inf.
    scale <- 1 / (1 + phi)
    if (mod$family == "betabinomial") {
      n <- pglmm_size(mod)
      scale <- (1 + (n - 1) * scale) / n
    }
    delta <- scale / derivative
  } else {
    # The variance of the mixture is q Var(Y | component) + q (1-q) mu^2.
    # Divide by (q * derivative)^2 before taking the geometric mean.
    delta <- switch(base,
      poisson = 1 / mu,
      nbinomial = {
        theta <- mod$theta
        if (length(theta) != 1 || is.na(theta) || theta <= 0) stop("A positive theta is required.")
        1 / mu + 1 / theta
      },
      binomial = 1 / (pglmm_size(mod) * derivative)
    )
    delta <- (delta + mod$zi * (mu / derivative)^2) / q
  }
  exp(mean(log(delta)))
}

# The distribution-specific variance sigma2_d of R2_resid() for a family and
# link (from the response y and the fitted means mu): the variance of the
# working residuals ("s2w"), or for binomial models with the logit link, the
# options "NS" and "rNS". Families with the log link (poisson, negative
# binomial, Gamma) have the working residuals (y - mu) / mu.
glm_sig2e <- function(y, mu, family, link, sigma2_d) {
  if (family == "binomial") {
    if (sigma2_d == "s2w") {
      g <- stats::make.link(link)
      return(stats::var((y - mu) / g$mu.eta(g$linkfun(mu))))
    }
    if (link == "probit" && sigma2_d == "NS") return(1)
    if (link != "logit") stop("Use sigma2_d = 's2w' for this link.")
    if (sigma2_d == "NS") return(pi^2 / 3)
    return(0.8768809 * pi^2 / 3)
  }
  if ((family == "Gamma" || grepl("^Negative Binomial", family)) && sigma2_d != "s2w") {
    stop("Use sigma2_d = 's2w' for this family.")
  }
  if (link == "log") return(stats::var((y - mu) / mu))
  if (family %in% c("poisson", "Gamma") || grepl("^Negative Binomial", family)) {
    g <- stats::make.link(link)
    return(stats::var((y - mu) / g$mu.eta(g$linkfun(mu))))
  }
  stop("There is no R2_resid method for this family and link.")
}
