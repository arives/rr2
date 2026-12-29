# stats::lm(), stats::glm() and MASS::glm.nb() ----

is_nb <- function(m) grepl("^Negative Binomial", family(m)$family)
is_quasi <- function(m) grepl("^quasi", family(m)$family)

#' @exportS3Method
fit_method.glm <- function(m) if (is_quasi(m)) "quasi" else "ML"

#' @exportS3Method
lik_problem.glm <- function(m) {
  if (is_quasi(m)) "R2_lik is unavailable for quasi-likelihood models."
}

#' @exportS3Method
resid_problem.glm <- function(mod, mod.r, phy = NULL) {
  if (!inherits(mod, "negbin") && !family(mod)$family %in% c("binomial", "poisson", "Gamma")) {
    "R2_resid for glm and glmer requires a binomial, Poisson, Gamma or MASS::glm.nb model."
  }
}

# Baselines ----

#' @exportS3Method
baseline_kind.glm <- function(mod) "glm"
#' @exportS3Method
baseline_kind.negbin <- function(mod) "glm.nb"

# Intercept-only fits on the observations actually used. Use the weights in
# the model frame: for cbind(successes, failures) glm itself multiplies
# these weights by the numbers of trials.
#' @exportS3Method
null_model.lm <- function(mod) {
  mf <- model.frame(mod)
  y <- model.response(mf)
  w <- stats::model.weights(mf)
  o <- stats::model.offset(mf)
  switch(baseline_kind(mod),
         lm = stats::lm(y ~ 1, weights = w, offset = o),
         glm = stats::glm(y ~ 1, weights = w, offset = o, family = family(mod)),
         glm.nb = fit_nb(y ~ 1, w, o, mod))
}

# glm.nb captures its link by substitution and takes offsets in the formula.
# Fit a new shape for each baseline and each bootstrap sample.
fit_nb <- function(f, w, o, mod) {
  if (!is.null(o)) {
    offset <- stats::offset
    f <- stats::update.formula(f, . ~ . + offset(o))
    env <- new.env(parent = environment(f))
    env$o <- o
    env$offset <- offset
    environment(f) <- env
  }
  args <- list(formula = f, link = family(mod)$link)
  if (inherits(mod, "negbin")) args$control <- mod$control
  if (!is.null(w)) args$weights <- w
  do.call(MASS::glm.nb, args)
}

# Measures ----

#' @exportS3Method
is_discrete.glm <- function(m) {
  fam <- family(m)$family
  fam %in% c("binomial", "poisson") || is_nb(m)
}

#' @exportS3Method
loglik.glm <- function(m, label = "mod") {
  fam <- family(m)$family
  if (fam == "gaussian" && any(m$prior.weights == 0)) {
    # logLik.glm includes log(0) even for rows excluded from the fit.
    w <- m$prior.weights[m$prior.weights > 0]
    n <- length(w)
    return((sum(log(w)) - n * (log(2 * pi * stats::deviance(m) / n) + 1)) / 2)
  }
  if (fam != "Gamma") return(as.numeric(logLik(m)))
  g <- gamma_parameters(m)
  sum(g$w * stats::dgamma(g$y, shape = g$shape, rate = g$shape / g$mu, log = TRUE))
}

# Weights multiply log densities. Simulation uses the same common ML shape.
gamma_parameters <- function(m) {
  keep <- m$prior.weights > 0
  y <- as.vector(model.response(model.frame(m)))[keep]
  mu <- m$fitted.values[keep]
  w <- m$prior.weights[keep]
  d <- sum(w * (y / mu - 1 - log(y / mu))) / sum(w)
  if (d <= 0) stop("Gamma shape is undefined for a perfect fit.")
  shape <- stats::uniroot(function(a) log(a) - digamma(a) - d,
                          c(0.01 / d, 2 / d), tol = 1e-10)$root
  list(y = y, mu = mu, w = w, shape = shape)
}

# ML estimate of the residual variance.
lm_resid_var <- function(m) stats::deviance(m) / stats::nobs(m)

#' @exportS3Method
resid_r2.lm <- function(mod, mod.r, phy = NULL, sigma2_d = "s2w") {
  1 - lm_resid_var(mod) / lm_resid_var(mod.r)
}

#' @exportS3Method
resid_r2.glm <- function(mod, mod.r, phy = NULL, sigma2_d = "s2w") glm_resid_r2(mod, mod.r, sigma2_d)

#' @exportS3Method
predictor_parts.glm <- function(m) {
  keep <- m$prior.weights > 0
  list(y = glm_response(m)[keep], mu = as.vector(m$fitted.values)[keep],
       eta = as.vector(m$linear.predictors)[keep], s2 = 0,
       family = family(m)$family, link = family(m)$link)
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

#' @exportS3Method
pred_r2.lm <- function(mod, mod.r, phy = NULL, gaussian.pred = "tip_rm") {
  1 - response_error_var(mod) / response_error_var(mod.r)
}

# Bootstrap ----

#' @exportS3Method
response_generator.lm <- function(m, phy = NULL) {
  m$na.action <- NULL
  w <- if (inherits(m, "glm")) m$prior.weights else m$weights
  keep <- if (is.null(w)) seq_along(m$fitted.values) else which(w > 0)
  mu <- m$fitted.values[keep]
  fam <- family(m)$family
  if (fam == "gaussian") {
    s <- sigma(m)
    if (!is.null(w)) s <- s / sqrt(w[keep])
    return(function() rnorm(length(mu), mu, s))
  }
  if (fam == "Gamma") {
    shape <- gamma_parameters(m)$shape
    return(function() stats::rgamma(length(mu), shape = shape, rate = shape / mu))
  }
  if (fam == "binomial") {
    size <- w[keep]
    if (any(size != round(size))) stop("Binomial trial counts must be integers.")
    return(function() stats::rbinom(length(mu), size, mu) / size)
  }
  if (is.null(family(m)$simulate)) stop("No response simulator for this family. Supply bootstrap.")
  return(function() stats::simulate(m)[[1]][keep])
}

# Preserve the exact columns of the fitted design, including contrast
# coding, splines and transformed predictors, without re-reading data.
#' @exportS3Method
response_refitter.lm <- function(m, phy = NULL) {
  mf <- model.frame(m)
  w <- if (inherits(m, "glm")) m$prior.weights else m$weights
  if (is.null(w)) w <- rep(1, nrow(mf))
  keep <- w > 0
  w <- w[keep]
  X <- model.matrix(m)[keep, , drop = FALSE]
  offset <- stats::model.offset(mf)[keep]
  function(y) {
    names(y) <- rownames(X)
    f <- if (ncol(X)) y ~ X - 1 else y ~ 0
    if (inherits(m, "negbin")) return(fit_nb(f, w, offset, m))
    if (inherits(m, "glm")) {
      return(glm(f, family = family(m), weights = w, offset = offset, control = m$control))
    }
    lm(f, weights = w, offset = offset)
  }
}

#' @exportS3Method
check_refit.glm <- function(m) {
  if (!isTRUE(m$converged)) stop("GLM did not converge.")
}

#' @exportS3Method
check_refit.negbin <- function(m) {
  if (!is.null(m$th.warn)) stop("Negative binomial shape did not converge.")
  check_refit.glm(m)
}
