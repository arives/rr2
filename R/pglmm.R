# Helpers for models fitted by phyr::pglmm() and phyr::pglmm_compare() ----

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
  switch(mod$family, binomial = , beta = , betabinomial = ,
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
  is_pglmm(mod) && (mod$family %in% c("beta", "betabinomial") || !is.null(pglmm_zi_family(mod)))
}

pglmm_resid_problem <- function(mod, mod.r) {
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

# Keep the link, offset and weights of the full model in the null model.
# Binomial trial counts already include the weights.
pglmm_null_model <- function(mod) {
  if (!pglmm_has_null(mod)) stop("Supply mod.r for this pglmm model.")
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
check_pglmm_pair <- function(mod, mod.r) {
  trials <- pglmm_trials(mod)
  if (is_pglmm(mod.r)) {
    fam <- mod.r$family
    link <- pglmm_link(mod.r)
    y <- pglmm_response(mod.r)
    w <- if (trials) pglmm_size(mod.r) else mod.r$prior.weights
    rows <- rownames(mod.r$X)
  } else if (inherits(mod.r, "lm")) {
    fam <- family(mod.r)$family
    if (grepl("^Negative Binomial", fam)) fam <- "nbinomial"
    link <- family(mod.r)$link
    y <- glm_response(mod.r)
    w <- if (inherits(mod.r, "glm")) mod.r$prior.weights else mod.r$weights
    rows <- rownames(model.frame(mod.r))
  } else {
    stop("mod.r must be a pglmm, pglmm_compare, lm or glm model.")
  }
  if (tolower(fam) != tolower(mod$family) || link != pglmm_link(mod)) {
    stop("mod and mod.r must have the same family and link.")
  }
  n <- nrow(mod$X)
  if (length(y) != n) stop("mod and mod.r must use the same observations.")
  idx <- seq_len(n)
  if (!is.null(rownames(mod$X)) && !is.null(rows)) {
    idx <- match(rownames(mod$X), rows)
    if (anyNA(idx) || anyDuplicated(idx)) stop("mod and mod.r must use the same observations.")
  }
  same <- function(x, z, default = 1) {
    value <- function(a) if (is.null(a)) rep(default, n) else rep_len(as.numeric(a), n)
    isTRUE(all.equal(value(x), value(z)[idx], tolerance = 1e-12))
  }
  if (!same(pglmm_response(mod), y)) stop("mod and mod.r must have the same response.")
  if (!same(if (trials) pglmm_size(mod) else mod$prior.weights, w)) {
    stop("mod and mod.r must have the same weights or numbers of trials.")
  }
  if (!same(mod$samp_var, mod.r$samp_var, 0)) stop("mod and mod.r must have the same sampling variances.")
  invisible(NULL)
}

# Neither a working likelihood nor a restricted likelihood is the ML
# likelihood of the response required by R2_lik().
pglmm_lik_problem <- function(mod) {
  if (!is_pglmm(mod)) return(NULL)
  if (isTRUE(mod$bayes)) return("R2_lik is not defined for pglmm(bayes = TRUE).")
  if (mod$family != "gaussian" && !identical(mod$method, "Laplace")) {
    return("R2_lik requires a likelihood. Refit PQL models with method = 'Laplace'.")
  }
  if (isTRUE(mod$REML)) return("Refit pglmm models with REML = FALSE for R2_lik.")
  NULL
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
