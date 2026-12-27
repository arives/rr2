#' Calculate R2_lik
#'
#' Calculate partial and total R2s for LMM, GLMM, PGLS, and PGLMM using R2_lik, 
#' an R2 based on the likelihood of the fitted model.
#' 
#' @param mod A model fitted with \code{lm}, \code{glm}, \code{lmer},
#'   \code{glmer}, \code{phylolm}, \code{phyloglm}, \code{gls},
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
#' Continuous densities can exceed one, so Gaussian, Gamma and beta models
#' use the unscaled expression. For Gamma GLMs the common shape is estimated
#' by maximum likelihood. For \code{lm} and \code{glm}, \eqn{n} counts
#' rows of positive weight, including one row per nonempty binomial group.
#'
#' Use \code{method = "ML"} for \code{gls} and \code{REML = FALSE}
#' for \code{phylolm} and \code{lmer}. Restricted \code{lmer} fits are
#' refitted by maximum likelihood for this measure only. A quasi-likelihood
#' GLM or \code{phyloglm(method = "poisson_GEE")} has no likelihood R2.
#' For logistic \code{phyloglm} fits at the upper alpha bound, rr2 uses
#' an independent binomial GLM for that fit and warns.
#'
#' Fit both phyr models with \code{REML = FALSE}. For non-Gaussian models
#' use \code{method = "Laplace"} in a version of phyr that provides it.
#' PQL uses the likelihood of a working model. \code{R2_lik()} rejects
#' PQL, REML and Bayesian phyr fits. \code{\link{R2}} skips this measure
#' and computes the others when available.
#'
#' Omit \code{mod.r} to compare against the intercept-only model when
#' available. See \code{\link{R2}} for the families requiring a reduced fit.
#' @seealso MuMIn, lme4, ape, phylolm, phyr, pez
#' @author Anthony R. Ives
#' @references Ives A.R. and Li D. 2018. rr2: An R package to calculate R2s for regression models. Journal of Open Source Software. DOI:10.21105/joss.01028
#' 
#' Ives A.R. 2019. R2s for Correlated Data: Phylogenetic Models, LMMs, and GLMMs. Systematic Biology, Volume 68, Issue 2, March 2019, Pages 234-251. DOI:10.1093/sysbio/syy060
#' 
#' Nagelkerke 1991. A note on a general definition of the coefficient of determination. Biometrika 78:691–692.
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
#' R2_lik(z.f, z.x)
#' R2_lik(z.f, z.v)
#' R2_lik(z.f)
#' 
#' # GLMM with one fixed and one random effect ----
#' z.f <- glmer(y.glmm ~ x1 + (1 | u1), data = d, family = 'binomial')
#' z.x <- glmer(y.glmm ~ 1 + (1 | u1), data = d, family = 'binomial')
#' z.v <- glm(y.glmm ~ x1, data = d, family = 'binomial')
#' 
#' R2_lik(z.f, z.x)
#' R2_lik(z.f, z.v)
#' R2_lik(z.f)
#' 
#' # PGLS with a single fixed effect ----
#' n <- 100
#' d <- data.frame(x = array(0, dim = n), y = 0)
#' 
#' b1 <- 1.5
#' signal <- 0.5
#' 
#' phy <- compute.brlen(rtree(n = n), method = 'Grafen', power = 1)
#' phy.x <- compute.brlen(phy, method = 'Grafen', power = .0001)
#' 
#' # Generate random data
#' x <- rTraitCont(phy.x, model = 'BM', sigma = 1)
#' e <- signal^0.5 * rTraitCont(phy, model = 'BM', sigma = 1) + (1-signal)^0.5 * rnorm(n = n)
#' d$x <- x[match(names(e), names(x))]
#' d$y <- b1 * x + e
#' rownames(d) <- phy$tip.label
#' d$sp <- phy$tip.label
#' 
#' z.f <- pglmm_compare(y ~ x, data = d, phy = phy, REML=FALSE)
#' z.x <- pglmm_compare(y ~ 1, data = d, phy = phy, REML=FALSE)
#' z.v <- glm(y ~ x, data = d)
#' 
#' R2_lik(z.f, z.x)
#' R2_lik(z.f, z.v)
#' R2_lik(z.f)
#' 
#' # These data can also be fit with phylolm() in {phylolm}
#' z.f <- phylolm(y ~ x, phy = phy, data = d, model = 'lambda')
#' z.x <- phylolm(y ~ 1, phy = phy, data = d, model = 'lambda')
#' z.v <- lm(y ~ x, data = d)
#' 
#' R2_lik(z.f, z.x)
#' R2_lik(z.f, z.v)
#' R2_lik(z.f)
#' 
#' # This also works for models fit with gls() in {nlme}
#' z.f <- gls(y ~ x, data = d, correlation = corPagel(1, phy, form = ~sp), method = "ML")
#' z.x <- gls(y ~ 1, data = d, correlation = corPagel(1, phy, form = ~sp), method = "ML")
#' z.v <- lm(y ~ x, data = d)
#' 
#' R2_lik(z.f, z.x)
#' R2_lik(z.f, z.v)
#' R2_lik(z.f)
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
#' z.f <- phyloglm(y ~ x, data = d, start.alpha = 1, phy = phy)
#' z.x <- phyloglm(y ~ 1, data = d, phy = phy, start.alpha = min(20, z.f$alpha))
#' z.v <- glm(y ~ x, data = d, family = 'binomial')
#' 
#' R2_lik(z.f, z.x)
#' R2_lik(z.f, z.v)
#' R2_lik(z.f)
#' 
#' # These data can also be fit with pglmm_compare(), although note that 
#' # this is a different model from phyloglm()
#' 
#' z.f <- pglmm_compare(y ~ x, data = d, family = "binomial", phy = phy, REML=FALSE)
#' z.x <- pglmm_compare(y ~ 1, data = d, family = "binomial", phy = phy, REML=FALSE)
#' z.v <- glm(y ~ x, data = d, family = "binomial")
#' 
#' R2_lik(z.f, z.x)
#' R2_lik(z.f, z.v)
#' R2_lik(z.f)


R2_lik <- function(mod = NULL, mod.r = NULL) {
    problem <- likelihood_problem(mod)
    if (is.null(problem)) problem <- likelihood_problem(mod.r)
    if (!is.null(problem)) stop(problem)
    check_comparison(mod, mod.r)
    mod <- as_lmer(mod)
    mod.r <- as_lmer(mod.r)
    
    if (!is.element(class(mod)[1], c("lm", "glm", "lmerMod", "glmerMod", "phylolm", 
        "phyloglm", "gls", "pglmm", "pglmm_compare", "communityPGLMM"))) {
        stop("mod must be class one of classes lm, glm, lmerMod, glmerMod, phylolm, phyloglm, gls, pglmm, pglmm_compare, communityPGLMM.")
    }
    
    if (class(mod)[1] == "lm") {
        if (!is.object(mod.r)) {
            mod.r <- null_model(mod)
        }
        if (!is.element(class(mod.r)[1], c("lm"))) {
            stop("mod.r must be class lm.")
        }
        return(R2_lik.lm(mod, mod.r)[1])
    }
    
    if (class(mod)[1] == "glm") {
        if (!is.object(mod.r)) {
            mod.r <- null_model(mod)
        }
        if (!is.element(class(mod.r)[1], c("glm"))) {
            stop("mod.r must be class glm.")
        }
        if (family(mod)$family != family(mod.r)$family || family(mod)$link != family(mod.r)$link) {
            stop("Sorry, but mod and mod.r must be from the same family of distributions with the same link.")
        }
        return(R2_lik.glm(mod, mod.r)[1])
    }
    
    if (class(mod)[1] == "lmerMod") {
        if (!is.object(mod.r)) {
            mod.r <- null_model(mod)
        }
        if (!is.element(class(mod.r)[1], c("lmerMod", "lm"))) {
            stop("mod.r must be class lmerMod or lm.")
        }
        if (lme4::isREML(mod)) {
            mod <- lme4::refitML(mod)
            warning("mod updated with REML = F")
        }
        if (class(mod.r)[1] == "lmerMod" && lme4::isREML(mod.r)) {
            mod.r <- lme4::refitML(mod.r)
            warning("mod.r updated with REML = F")
        }
        return(R2_lik.lmerMod(mod, mod.r)[1])
    }
    
    if (class(mod)[1] == "glmerMod") {
        if (!is.object(mod.r)) {
            mod.r <- null_model(mod)
        }
        if (!is.element(class(mod.r)[1], c("glmerMod", "glm"))) {
            stop("mod.r must be class glmerMod or glm.")
        }
        if (family(mod)$family != family(mod.r)$family || family(mod)$link != family(mod.r)$link) {
            stop("Sorry, but mod and mod.r must be from the same family of distributions with the same link.")
        }
        return(R2_lik.glmerMod(mod, mod.r)[1])
    }
    
    if (class(mod)[1] == "phylolm") {
        if (!is.object(mod.r)) {
            y <- mod$y
            mod.r <- lm(y ~ 1)
        }
        if (!is.element(class(mod.r)[1], c("phylolm", "lm"))) {
            stop("mod.r must be class phylolm or lm.")
        }
        return(R2_lik.phylolm(mod, mod.r))
    }
    
    if (class(mod)[1] == "phyloglm") {
        if (!is.object(mod.r)) {
            y <- mod$y
            mod.r <- glm(y ~ 1, family = "binomial")
        }
        if (!is.element(class(mod.r)[1], c("phyloglm", "glm"))) {
            stop("mod.r must be class phyloglm or glm.")
        }
        return(R2_lik.phyloglm(mod, mod.r)[1])
    }
    
    if (class(mod)[1] == "gls") {
      if (!is.object(mod.r)) {
        y <- mod$fitted + mod$residuals
        mod.r <- lm(y ~ 1)
      }
      if (!is.element(class(mod.r)[1], c("gls", "lm"))) {
        stop("mod.r must be class gls or lm.")
      }
      return(R2_lik.gls(mod, mod.r))
    }

    if (is_pglmm(mod)) {
      return(R2_lik.pglmm(mod, pglmm_reduced(mod, mod.r)))
    }
}

likelihood_r2 <- function(ll, ll.r, n, discrete = FALSE) {
  if (length(ll) != 1 || length(ll.r) != 1 || !is.finite(ll) || !is.finite(ll.r)) {
    stop("Both models must have a finite log-likelihood.")
  }
  r2 <- -expm1(-2 * (ll - ll.r) / n)
  # Only probability masses are bounded by one. Applying the correction
  # to continuous densities would change R2 when the units of y change.
  if (!discrete) return(r2)
  if (ll.r == 0) stop("R2_lik is undefined for a reduced log-likelihood of zero.")
  r2 / -expm1(2 * ll.r / n)
}

model_loglik <- function(m) {
  if (inherits(m, "glm") && family(m)$family == "Gamma") {
    # logLik.glm uses an approximate dispersion for Gamma. Estimate the
    # common shape by ML, with prior weights multiplying the log densities.
    y <- as.vector(model.response(model.frame(m)))
    mu <- m$fitted.values
    w <- m$prior.weights
    d <- sum(w * (y / mu - 1 - log(y / mu))) / sum(w)
    if (d <= 0) stop("Gamma shape is undefined for a perfect fit.")
    shape <- stats::uniroot(function(a) log(a) - digamma(a) - d,
                            c(0.01 / d, 2 / d), tol = 1e-10)$root
    return(sum(w * stats::dgamma(y, shape = shape, rate = shape / mu, log = TRUE)))
  }
  if (is_pglmm(m)) return(as.numeric(m$logLik))
  as.numeric(logLik(m))
}

R2_lik.lm <- function(mod, mod.r) {
  likelihood_r2(model_loglik(mod), model_loglik(mod.r), stats::nobs(mod))
}

R2_lik.lmerMod <- R2_lik.lm
R2_lik.gls <- R2_lik.lm

R2_lik.glm <- function(mod, mod.r) {
  fam <- family(mod)$family
  discrete <- fam %in% c("binomial", "poisson") || grepl("^Negative Binomial", fam)
  likelihood_r2(model_loglik(mod), model_loglik(mod.r), stats::nobs(mod), discrete)
}

R2_lik.glmerMod <- R2_lik.glm

R2_lik.phylolm <- function(mod, mod.r) {
  likelihood_r2(model_loglik(mod), model_loglik(mod.r), nrow(mod$X))
}

R2_lik.phyloglm <- function(mod = NULL, mod.r = NULL) {
    
    y <- mod$y
    X <- mod$X
    n <- dim(X)[1]
    LL <- mod$logLik
    
    if (mod$alphaWarn == 2) {
      LL <- logLik(glm(y ~ 0 + X, family = "binomial"))
      warning("In mod, alphaWarn = 2, so model refit with glm()")
    }
    
    if (mod$convergence != "0") { # mod has not converged
      warning("Full model mod was not converged")
    }
    
    if (class(mod.r)[1] == "phyloglm") {
      LL.r <- mod.r$logLik
      if (mod.r$alphaWarn == 2) {
        X.r <- mod.r$X
        LL.r <- logLik(glm(mod.r$y ~ 0 + X.r, family = "binomial"))
        warning("In mod.r, alphaWarn = 2, so model refit with glm()")
      }
      if (mod.r$convergence != "0") { # mod has not converged
        warning("Reduced model mod.r was not converged")
      }
    } else {
        LL.r <- logLik(mod.r)
    }
    
    likelihood_r2(as.numeric(LL), as.numeric(LL.r), n, discrete = TRUE)
}

R2_lik.pglmm <- function(mod, mod.r) {
  discrete <- !mod$family %in% c("gaussian", "Gamma", "gamma", "beta")
  likelihood_r2(model_loglik(mod), model_loglik(mod.r), nrow(mod$X), discrete)
}
