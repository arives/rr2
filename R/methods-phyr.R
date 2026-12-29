# phyr::pglmm() and phyr::pglmm_compare() ----

is_pglmm <- function(mod) {
  inherits(mod, c("pglmm", "communityPGLMM", "pglmm_compare"))
}

pglmm_has_null <- function(mod) {
  is.null(mod$samp_var) &&
    mod$family %in% c("gaussian", "binomial", "poisson", "nbinomial", "Gamma", "gamma")
}

pglmm_link <- function(mod) {
  link <- attr(mod$family, "link")
  if (!is.null(link)) return(link)
  switch(mod$family, binomial = , beta = , ordbeta = , betabinomial = ,
         zeroinflated.binomial = , zeroinflatedbinomial1 = "logit",
         gaussian = "identity", "log")
}

pglmm_trials <- function(mod) {
  mod$family %in% c("binomial", "betabinomial", "zeroinflated.binomial", "zeroinflatedbinomial1")
}

pglmm_size <- function(mod) {
  size <- mod$size
  if (is.null(size) && isTRUE(mod$bayes)) size <- mod$inla.model$.args$Ntrials
  if (is.null(size)) 1 else as.vector(size)
}

# phyr stores successes in Y and trials in size. The fitted mean is a
# probability, including for proportions fitted with weights.
pglmm_response <- function(mod) {
  y <- as.vector(mod$Y)
  if (pglmm_trials(mod)) y <- y / pglmm_size(mod)
  y
}

# Sparse Bayesian fits keep fitted means in a one-column data frame and
# the offset in the fixed-effects formula.
pglmm_mu <- function(mod) {
  if (is.data.frame(mod$mu)) mod$mu[[1]] else as.vector(mod$mu)
}

pglmm_offset <- function(mod) {
  if (!is.null(mod$offset)) return(as.vector(mod$offset))
  if (isTRUE(mod$bayes) && !is.null(attr(stats::terms(mod$formula), "offset"))) {
    return(stats::model.offset(model.frame(mod$formula, data = mod$data)))
  }
  NULL
}

# The residual fraction of an intercept-only model is one, even when
# there is no lm/glm equivalent to fit for a likelihood comparison.
pglmm_constant_baseline <- function(mod) {
  o <- pglmm_offset(mod)
  is.null(o) || all(o == o[1])
}

# Older Bayesian fits use INLA family names.
pglmm_zi_family <- function(mod) {
  switch(mod$family,
         zeroinflated.poisson = , zeroinflatedpoisson1 = "poisson",
         zeroinflated.nbinomial = , zeroinflatednbinomial1 = "nbinomial",
         zeroinflated.binomial = , zeroinflatedbinomial1 = "binomial",
         NULL)
}

pglmm_extended_resid <- function(mod) {
  is_pglmm(mod) && (mod$family %in% c("beta", "ordbeta", "betabinomial") || !is.null(pglmm_zi_family(mod)))
}

#' @exportS3Method
comparison_data.pglmm <- function(m) {
  y <- pglmm_response(m)
  w <- if (pglmm_trials(m)) pglmm_size(m) else m$prior.weights
  list(y = y, rows = rownames(m$X), w = rep_len(if (is.null(w)) 1 else as.numeric(w), length(y)))
}

#' @exportS3Method
n_obs.pglmm <- function(m) nrow(m$X)
#' @exportS3Method
is_reml_fit.pglmm <- function(m) isTRUE(as.logical(m$REML))

#' @exportS3Method
fit_method.pglmm <- function(m) {
  if (isTRUE(m$bayes)) return("Bayesian")
  if (m$family == "gaussian") return(if (is_reml_fit(m)) "REML" else "ML")
  method <- if (is.null(m$method)) "PQL" else m$method
  if (is_reml_fit(m)) paste(method, "(REML)") else method
}

#' @exportS3Method
resid_problem.pglmm <- function(mod, mod.r, phy = NULL) {
  if (pglmm_has_null(mod)) return(NULL)
  if (!is.null(mod$samp_var)) {
    return("R2_resid is unavailable with known sampling variances. Use phyr::pglmm_heterogeneity(mod) to summarize heterogeneity.")
  }
  if (!pglmm_extended_resid(mod)) {
    return("There is no R2_resid method for this pglmm model.")
  }
  for (m in list(mod, mod.r)) {
    if (!is_pglmm(m) || is.null(pglmm_zi_family(m))) next
    # A fitted zero coefficient does not turn a varying model into a
    # constant one. Check the specification as well as the probabilities.
    zi <- m[["zi"]]
    if (!is.null(m$ziformula) || length(zi) > 1) {
      return("R2_resid requires constant zero inflation in both models.")
    }
    if (length(zi) != 1 || !is.finite(zi) || zi < 0 || zi >= 1) {
      return("R2_resid requires a zero-inflation probability in [0, 1).")
    }
  }
  if (is.null(mod.r) && !pglmm_constant_baseline(mod)) {
    return("Supply mod.r for R2_resid with a varying offset.")
  }
  NULL
}

# Neither a working likelihood nor a restricted likelihood is the ML
# likelihood of the response required by R2_lik().
#' @exportS3Method
lik_problem.pglmm <- function(m) {
  if (isTRUE(m$bayes)) return("R2_lik is not defined for pglmm(bayes = TRUE).")
  if (m$family != "gaussian" && !identical(m$method, "Laplace")) {
    return("R2_lik requires a likelihood. Refit PQL models with method = 'Laplace'.")
  }
  if (is_reml_fit(m)) return("Refit pglmm models with REML = FALSE for R2_lik.")
  NULL
}

#' @exportS3Method
baseline_kind.pglmm <- function(mod) {
  if (!pglmm_has_null(mod)) return(if (pglmm_constant_baseline(mod)) "constant" else "required")
  switch(mod$family, gaussian = "lm", nbinomial = "glm.nb", "glm")
}

# Prediction R2 only needs the variance of the response.
#' @exportS3Method
baseline_implicit.pglmm <- function(mod, use) !any(use[1:2]) && pglmm_constant_baseline(mod)

# Keep the link, offset and weights of the full model in the null model.
# Binomial trial counts already include the weights.
#' @exportS3Method
null_model.pglmm <- function(mod) {
  y <- as.vector(mod$Y)
  names(y) <- rownames(mod$X)
  fam <- mod$family
  w <- mod$prior.weights
  if (is.null(w) || pglmm_trials(mod)) w <- rep(1, length(y))
  o <- pglmm_offset(mod)
  if (is.null(o)) o <- rep(0, length(y))
  if (fam == "gaussian") return(stats::lm(y ~ 1, weights = w, offset = o))
  if (fam == "nbinomial") {
    offset <- stats::offset
    return(MASS::glm.nb(y ~ 1 + offset(o), weights = w))
  }
  if (fam == "binomial") {
    size <- pglmm_size(mod)
    if (any(size != 1)) y <- cbind(y, size - y)
    f <- stats::binomial(link = pglmm_link(mod))
  } else if (fam == "poisson") {
    f <- stats::poisson()
  } else {
    f <- stats::Gamma(link = "log")
  }
  stats::glm(y ~ 1, weights = w, offset = o, family = f)
}

# Reject comparisons on different data before R can recycle a shorter
# response. A pglmm_compare fit may have reordered the rows by tip label.
#' @exportS3Method
validate_pair.pglmm <- function(mod, mod.r) {
  if (is.null(mod.r)) return(invisible(NULL))
  if (is_pglmm(mod.r)) {
    fam <- mod.r$family
    link <- pglmm_link(mod.r)
  } else if (fit_type(mod.r) %in% c("lm", "glm", "negbin")) {
    fam <- family(mod.r)$family
    if (grepl("^Negative Binomial", fam)) fam <- "nbinomial"
    link <- family(mod.r)$link
  } else {
    stop("mod.r must be a pglmm, pglmm_compare, lm, glm or glm.nb model.")
  }
  if (tolower(fam) != tolower(mod$family) || link != pglmm_link(mod)) {
    stop("mod and mod.r must have the same family and link.")
  }
  if (mod$family == "nbinomial" && !same_shape(mod, mod.r)) nb_shape_error()
  idx <- check_comparison(mod, mod.r)
  sampling <- function(m) {
    if (is.null(m$samp_var)) numeric(length(idx)) else rep_len(as.numeric(m$samp_var), length(idx))
  }
  if (!isTRUE(all.equal(sampling(mod), sampling(mod.r)[idx], tolerance = 1e-12))) {
    stop("mod and mod.r must have the same sampling variances.")
  }
  invisible(NULL)
}

# Measures ----

#' @exportS3Method
is_discrete.pglmm <- function(m) !m$family %in% c("gaussian", "Gamma", "gamma", "beta", "ordbeta")
#' @exportS3Method
loglik.pglmm <- function(m, label = "mod") as.numeric(m$logLik)

#' @exportS3Method
resid_r2.pglmm <- function(mod, mod.r, phy = NULL, sigma2_d = "s2w") {
  if (is.null(mod.r)) return(1 - glm_resid_fraction(mod, sigma2_d))
  if (mod$family == "gaussian") return(1 - pglmm_resid_var(mod) / pglmm_resid_var(mod.r))
  glm_resid_r2(mod, mod.r, sigma2_d)
}

#' @exportS3Method
predictor_parts.pglmm <- function(m) {
  eta <- as.vector(m$X %*% m$B)
  o <- pglmm_offset(m)
  if (!is.null(o)) eta <- eta + o
  s2 <- if (inherits(m, "pglmm_compare")) pglmm_compare_ranef_var(m) else pglmm_ranef_var(m)
  list(y = pglmm_response(m), mu = pglmm_mu(m), eta = eta, s2 = s2,
       family = m$family, link = pglmm_link(m))
}

# As for lmer, use the residual variance. For pglmm_compare the phylogenetic
# term is part of the PGLS error, scaled by the total branch length per tip.
pglmm_resid_var <- function(mod) {
  if (inherits(mod, "lm")) return(lm_resid_var(mod))
  if (is_reml_fit(mod)) warning("The model was fitted with REML.")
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

# Ordered beta mixes point masses at zero and one with a beta response.
# Infinite cutpoints remove the corresponding endpoint. Work in fitted
# order and use the stored predictor when available to avoid rounding mu.
ordbeta_moments <- function(mod) {
  lo <- mod[["cutzero"]]
  hi <- mod[["cutone"]]
  if (length(lo) != 1 || length(hi) != 1 || !isTRUE(lo < hi)) {
    stop("Ordered beta requires cutzero < cutone.")
  }
  eta <- mod[["eta"]]
  if (is.null(eta)) eta <- stats::qlogis(pglmm_mu(mod))
  eta <- as.numeric(eta)
  mu <- stats::plogis(eta)
  complement <- stats::plogis(-eta)
  above <- stats::plogis(eta - lo)
  below <- stats::plogis(hi - eta)
  zero <- stats::plogis(lo - eta)
  one <- stats::plogis(eta - hi)
  # Stable form of P(Y > 0) - P(Y = 1) for nearly equal cutpoints.
  inside <- above * below * -expm1(lo - hi)
  mean <- one + inside * mu
  derivative <- one * below * complement + above * zero * mu + inside * mu * complement
  # Total variance, split into within-component and between-component terms.
  between <- zero * mean^2 + one * (zero + inside * complement)^2 + inside * (mu - mean)^2
  list(mean = mean, derivative = derivative, between = between, within = inside * mu * complement)
}

ordbeta_sig2e <- function(mod, y, sigma2_d) {
  p <- ordbeta_moments(mod)
  if (any(!is.finite(p$derivative) | p$derivative <= 0)) {
    stop("The fitted mean is on the boundary. Cannot compute R2_resid.")
  }
  if (sigma2_d == "s2w") return(var((y - p$mean) / p$derivative))
  phi <- mod$phi
  if (length(phi) != 1 || is.na(phi) || phi <= 0) stop("A positive precision phi is required.")
  variance <- p$between + p$within / (1 + phi)
  exp(mean(log(variance) - 2 * log(p$derivative)))
}

# Variance of the working residuals or the geometric mean of the
# observation-specific delta approximations on the same predictor scale.
pglmm_sig2e <- function(mod, y, mu, sigma2_d) {
  if (!sigma2_d %in% c("s2w", "delta")) {
    stop("Use sigma2_d = 's2w' or 'delta' for this family.")
  }
  if (mod$family == "ordbeta") return(ordbeta_sig2e(mod, y, sigma2_d))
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

# The variance of the random effects of a pglmm_compare fit of a non-gaussian
# family, on the scale of the linear predictor: the phylogenetic variance
# times the geometric mean of the diagonal of the covariance matrix of the
# species (as for binaryPGLMM), plus the variance of the observation-level
# term 1|obs, if any (as for glmer, where the variances of all the random
# terms are added). phyr >= 1.4.0 no longer keeps the covariance matrix
# (vcv.phy): its diagonal is then the root-to-tip distances, standardized as
# by phyr (mean equal to the scale factor of the phylogenetic term).
pglmm_compare_ranef_var <- function(mod) {
  s2 <- mod$s2n
  is.obs <- if (is.null(names(s2))) rep(FALSE, length(s2)) else names(s2) == "1|obs"
  s2.phy <- s2[!is.obs][1]
  s2.obs <- sum(s2[is.obs])
  phyV <- mod$vcv.phy[[1]]
  if (!is.null(phyV)) {
    d <- diag(as.matrix(phyV))
  } else {
    phy <- mod$phy
    d <- ape::node.depth.edgelength(phy)[seq_along(phy$tip.label)]
    sf <- mod$scale_factors
    sf <- if (!is.null(sf) && !is.null(names(sf)) && any(!names(sf) %in% "1|obs")) {
      sf[!names(sf) %in% "1|obs"][1]
    } else {
      1
    }
    d <- d / mean(d) * sf
  }
  as.numeric(exp(mean(log(s2.phy * d))) + s2.obs)
}

# Variance for an average level of each term, as in phyr. For slopes
# multiply by the mean square of the covariate. The order of s2r followed
# by s2n need not be that of random.effects or scale_factors.
pglmm_ranef_var <- function(mod) {
  s2 <- c(mod$s2r, mod$s2n)
  re <- mod$random.effects
  if (is.null(names(s2))) {
    nested <- lengths(re) != 3
    re <- c(re[!nested], re[nested])
  } else {
    re <- re[names(s2)]
  }
  if (length(re) != length(s2)) stop("Cannot match the random terms to their variances.")
  # Sparse INLA fits keep empty entries in random.effects. Recover
  # slope covariates from the parsed terms and the data used for the fit.
  if (!is.null(mod$bayes_sparse)) {
    x <- lapply(names(s2), function(nm) {
      lhs <- mod$re_terms[[nm]]$lhs
      if (nm == "1|obs" || identical(lhs, "1")) return(1)
      if (is.null(lhs) || is.null(mod$data[[lhs]])) stop("Missing covariate for random term ", nm)
      mod$data[[lhs]]
    })
    names(x) <- names(s2)
  } else {
    if (any(lengths(re) == 0)) stop("Cannot match the random terms to their variances.")
    x <- lapply(re, function(term) if (length(term) == 1) 1 else term[[1]])
  }
  sf <- mod$scale_factors
  if (is.null(sf)) {
    # Older phyr models store the covariance matrices themselves.
    sf <- vapply(re, function(term) {
      V <- term[[min(length(term), 3)]]
      if (is.list(V)) V <- V[[1]]
      if (is.null(V)) 1 else mean(diag(V))
    }, numeric(1))
  } else if (!is.null(names(s2))) {
    sf <- sf[names(s2)]
  }
  s2 <- s2 * sf
  mx2 <- vapply(x, function(z) mean(z^2), numeric(1))
  v <- sum(s2 * mx2)

  # A correlated intercept and slope contribute 2 cov(b0,b1) mean(x).
  rho <- mod$spatial$cor
  for (nm in names(rho)) {
    slope <- sub("^1[+]", "", nm)
    intercept <- sub("^[^|]*", "1", slope)
    covar <- rho[[nm]] * sqrt(s2[[intercept]] * s2[[slope]])
    v <- v + 2 * covar * mean(x[[slope]])
  }
  v
}

#' @exportS3Method
pred_r2.pglmm <- function(mod, mod.r, phy = NULL, gaussian.pred = "tip_rm") {
  error.var <- function(m) {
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
    } else if (m$family == "ordbeta") {
      mu <- ordbeta_moments(m)$mean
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

# Bootstrap ----

# simulate.pglmm_compare returns data order, whereas Y, X and the trial
# counts are in tip order. na.exclude can also restore omitted rows.
#' @exportS3Method
response_generator.pglmm <- function(m, phy = NULL) {
  if (isTRUE(m$bayes)) stop("Supply bootstrap for Bayesian fits.")
  if (!is.null(m$prior.weights) && !pglmm_trials(m) && m$family != "gaussian" &&
      any(m$prior.weights != 1)) stop("Supply bootstrap for non-Gaussian prior weights other than trials.")
  rows <- fit_rows(m)
  function() {
    sim <- stats::simulate(m, nsim = 1, re.form = NA)
    idx <- match(rows, rownames(sim))
    if (length(idx) != nrow(m$X) || anyNA(idx)) stop("Cannot align the rows of the phyr simulation.")
    y <- sim[idx, 1]
    if (pglmm_trials(m) && is.null(m$prior.weights)) y <- y / pglmm_size(m)
    as.numeric(y)
  }
}

#' @exportS3Method
response_refitter.pglmm <- function(m, phy = NULL) {
  cl <- m$call
  if (isTRUE(m$bayes) || is.null(cl) || !is.null(cl$random.effects)) {
    stop("Automatic phyr refits require a stored formula-based frequentist fit. Supply bootstrap.")
  }
  f <- stats::formula(m)
  rows <- fit_rows(m)
  idx <- match(rows, rownames(m$data))
  if (length(idx) != nrow(m$X) || anyNA(idx)) stop("Cannot identify the fitted rows in phyr data.")
  data <- m$data[idx, , drop = FALSE]
  if (any(c(".rr2_y", ".rr2_size") %in% names(data))) stop("Reserved bootstrap column name in data.")
  cl$data <- quote(.rr2_data)
  cl$REML <- is_reml_fit(m)
  cl$subset <- NULL
  # formula() includes the offset, including one supplied outside the formula.
  cl$offset <- NULL
  if (".pglmm_weights" %in% names(data)) cl$weights <- quote(.pglmm_weights)
  if (".pglmm_samp_var" %in% names(data)) cl$samp_var <- quote(.pglmm_samp_var)
  if (inherits(m, "pglmm_compare")) {
    cl[[1]] <- quote(phyr::pglmm_compare)
    cl$phy <- m$phy
    if (!is.null(m$sp_var)) data[[m$sp_var]] <- NULL
  } else {
    cl[[1]] <- quote(phyr::pglmm)
  }
  if (is.null(cl$ziformula)) {
    cl$family <- if (m$family == "binomial") binomial(link = pglmm_link(m)) else m$family
  }
  counts <- pglmm_trials(m) && is.null(m$prior.weights) && any(pglmm_size(m) != 1)
  if (counts) data$.rr2_size <- pglmm_size(m)
  f[[2]] <- if (counts) quote(cbind(.rr2_y, .rr2_size - .rr2_y)) else quote(.rr2_y)
  cl$formula <- f
  function(y) {
    data$.rr2_y <- if (counts) round(y * data$.rr2_size) else y
    fit <- eval(cl, list(.rr2_data = data), enclos = environment(f))
    if (!isTRUE(all.equal(as.numeric(m$X), as.numeric(fit$X))) ||
        !identical(fit_rows(fit), rows) || !isTRUE(all.equal(pglmm_offset(m), pglmm_offset(fit)))) {
      stop("The phyr design changed during refitting. Supply bootstrap.")
    }
    fit
  }
}

#' @exportS3Method
check_refit.pglmm <- function(m) {
  if (any(m$convcode != 0)) stop("pglmm did not converge.")
}
