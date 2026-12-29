# Checks and calculations shared by all model classes ----

# Return indices into source in the order requested by target.
row_index <- function(target, source, error) {
  idx <- match(target, source)
  if (length(target) != length(source) || anyNA(idx) || anyDuplicated(idx)) stop(error)
  idx
}

check_comparison <- function(mod, mod.r) {
  a <- comparison_data(mod)
  b <- comparison_data(mod.r)
  if (length(a$y) != length(b$y)) stop("mod and mod.r must use the same observations.")
  idx <- seq_along(a$y)
  if (!is.null(a$rows) && !is.null(b$rows)) {
    idx <- row_index(a$rows, b$rows, "mod and mod.r must use the same observations.")
  }
  if (!isTRUE(all.equal(a$y, b$y[idx], tolerance = 1e-12))) {
    stop("mod and mod.r must have the same response.")
  }
  # An lm baseline can express the independent part of a GLS covariance
  # through its precision weights (e.g. inverse tip heights).
  if (!inherits(mod, c("gls", "lme")) && !isTRUE(all.equal(a$w, b$w[idx], tolerance = 1e-12))) {
    stop("mod and mod.r must have the same weights or numbers of trials.")
  }
  invisible(idx)
}

# In a two-column binomial fit, weights multiply each group's log mass.
# Pooling those trials changes the combinatorial term in the likelihood.
# Record only the rows with extra weights, in a common order for both fits.
binomial_group_weights <- function(m) {
  if (!inherits(m, c("glm", "glmerMod", "glmmTMB")) || !family(m)$family %in% c("binomial", "betabinomial")) return(NULL)
  mf <- model.frame(m)
  w <- stats::model.weights(mf)
  if (is.null(w)) return(NULL)
  y <- model.response(mf)
  if (!is.matrix(y) || ncol(y) != 2) return(NULL)
  size <- rowSums(y)
  if (!any(size > 1)) return(NULL)
  idx <- which(size > 0 & w > 0 & w != 1)
  if (!length(idx)) return(NULL)
  idx <- idx[order(rownames(mf)[idx])]
  stats::setNames(as.numeric(w[idx]), rownames(mf)[idx])
}

# lmerTest has used both class names. Preserve the fitted lme4 slots
# without assigning a new class to an S4 object.
as_lmer <- function(m) {
  if (inherits(m, c("lmerModLmerTest", "merModLmerTest"))) {
    return(methods::as(m, "lmerMod"))
  }
  m
}

# A missing reason means the measure is available. Keep the same names
# and order as R2() so callers can select measures without positional tests.
measure_problems <- function(mod, mod.r, phy = NULL) {
  lik <- lik_problem(mod)
  if (is.null(lik)) lik <- lik_problem(mod.r)
  if (is.null(lik) && !is.null(mod.r) &&
      !identical(binomial_group_weights(mod), binomial_group_weights(mod.r))) {
    lik <- "R2_lik requires the same binomial grouping and group weights in both fits."
  }
  resid <- resid_problem(mod, mod.r, phy)
  weights <- tmb_weight_problem(mod, mod.r)
  if (is.null(lik)) lik <- weights
  if (is.null(resid)) resid <- weights
  pred <- pred_problem(mod, mod.r, phy)
  if (is.null(mod.r)) {
    kind <- baseline_kind(mod)
    if (is.null(lik) && kind %in% c("constant", "required")) {
      lik <- "Supply mod.r for R2_lik of this pglmm model."
    }
    if (is.null(pred) && kind == "required") {
      pred <- "Supply mod.r for R2_pred with a varying offset."
    }
  }
  reason <- function(x) if (is.null(x)) NA_character_ else x
  c(R2_lik = reason(lik), R2_resid = reason(resid), R2_pred = reason(pred))
}

# Construct the baseline once per comparison. NULL stands for a constant
# baseline whose value is known without fitting a model.
automatic_baseline <- function(mod, use) {
  if (baseline_kind(mod) %in% c("constant", "required") || baseline_implicit(mod, use)) return(NULL)
  r <- null_model(mod)
  if (use[1] || inherits(r, "glmmTMB")) {
    problem <- lik_problem(r)
    if (!is.null(problem)) stop(problem)
  }
  r
}

# R2() reports unavailable measures and returns the rest. A request for
# one measure through its own exported function fails explicitly instead.
calculate_r2 <- function(mod, mod.r, requested, phy = NULL, sigma2_d = "s2w",
                         gaussian.pred = "tip_rm", strict = FALSE) {
  mod <- as_lmer(mod)
  mod.r <- as_lmer(mod.r)
  validate_pair(mod, mod.r)
  problems <- measure_problems(mod, mod.r, phy)
  for (reason in unique(problems[requested & !is.na(problems)])) {
    if (strict) stop(reason)
    message(reason)
  }
  use <- is.na(problems) & requested
  if (any(use)) warn_conditional_shape(mod, mod.r)
  out <- stats::setNames(rep(NA_real_, 3), names(problems))
  if (!any(use)) return(out[use])
  if (use[2] && sigma2_d == "delta" && !pglmm_extended_resid(mod)) {
    stop("The delta approximation is unavailable for this model.")
  }
  if (any(use[2:3])) for (m in list(mod, mod.r)) check_fitted_tree(m, phy)
  if (is.null(mod.r)) {
    mod.r <- tryCatch(automatic_baseline(mod, use), error = identity)
    if (inherits(mod.r, "error")) {
      # Keep only scores that need no fitted baseline, even when another
      # requested score needs an estimated dispersion.
      implicit <- vapply(seq_along(use), function(i) {
        use[i] && baseline_implicit(mod, seq_along(use) == i)
      }, logical(1))
      if (strict || !any(implicit)) stop(mod.r)
      message("Skipping ", paste(names(use)[use & !implicit], collapse = ", "),
              ". Automatic baseline failed. ", conditionMessage(mod.r))
      use <- use & implicit
      mod.r <- NULL
    }
  }
  if (use[["R2_lik"]]) out["R2_lik"] <- lik_r2(mod, mod.r)
  if (use[["R2_resid"]]) out["R2_resid"] <- resid_r2(mod, mod.r, phy, sigma2_d)
  if (use[["R2_pred"]]) out["R2_pred"] <- pred_r2(mod, mod.r, phy, gaussian.pred)
  out[use]
}

# Likelihood R2 ----

lik_r2 <- function(mod, mod.r) {
  ll <- model_loglik(ml_fit(mod, "mod"), "mod")
  ll.r <- model_loglik(ml_fit(mod.r, "mod.r"), "mod.r")
  likelihood_r2(ll, ll.r, n_obs(mod), is_discrete(mod))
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

# Final check after any automatic baseline construction or lmer ML refit.
model_loglik <- function(m, label = "mod") {
  if (is_reml_fit(m)) stop("R2_lik cannot use a REML likelihood. Refit with ML.")
  loglik(m, label)
}

# Residual R2 on the scale of the linear predictor ----

# As for glmer, the variance of the fixed part is var(X beta). Including
# the fitted random effects here would count their variation twice.
# predictor_parts() returns the response y, the conditional mean mu, the
# fixed part eta (with any offset), the random-effect variance s2, and the
# family and link.
glm_resid_fraction <- function(mod, sigma2_d) {
  p <- predictor_parts(mod)
  sig2e <- if (pglmm_extended_resid(mod)) {
    pglmm_sig2e(mod, p$y, p$mu, sigma2_d)
  } else {
    glm_sig2e(p$y, p$mu, p$family, p$link, sigma2_d)
  }
  sig2e / (var(p$eta) + p$s2 + sig2e)
}

glm_resid_r2 <- function(mod, mod.r, sigma2_d) {
  1 - glm_resid_fraction(mod, sigma2_d) / glm_resid_fraction(mod.r, sigma2_d)
}

# The distribution-specific variance sigma2_d of R2_resid() for a family and
# link: the variance of the working residuals ("s2w"), or for binomial models
# the link-specific constants "NS" and "rNS".
glm_sig2e <- function(y, mu, family, link, sigma2_d) {
  if (sigma2_d != "s2w") {
    if (family != "binomial") stop("Use sigma2_d = 's2w' for this family.")
    if (link == "probit" && sigma2_d == "NS") return(1)
    if (link != "logit") stop("Use sigma2_d = 's2w' for this link.")
    return(if (sigma2_d == "NS") pi^2 / 3 else 0.8768809 * pi^2 / 3)
  }
  g <- stats::make.link(link)
  stats::var((y - mu) / g$mu.eta(g$linkfun(mu)))
}

# Prediction errors ----

# The conditional prediction error of residual i given the other residuals
# is (P r)[i] / P[i,i], with P = solve(V). Factor V only once.
conditional_errors <- function(V, r) {
  P <- chol2inv(chol(V))
  as.vector(P %*% r) / diag(P)
}
