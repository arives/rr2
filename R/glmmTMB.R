# Keep glmmTMB optional, including when a saved fit is read in a new session.
tmb_family <- function(m) {
  if (inherits(m, "glmmTMB") && !requireNamespace("glmmTMB", quietly = TRUE)) {
    stop("Install glmmTMB to use a glmmTMB fit.")
  }
  if (inherits(m, "negbin")) return("nbinom2")
  family(m)$family
}

tmb_counts <- c("poisson", "nbinom1", "nbinom2", "nbinom12", "binomial", "betabinomial")

check_tmb_pair <- function(mod, mod.r) {
  fam <- tmb_family(mod)
  if (!fam %in% c("gaussian", "Gamma", "beta", tmb_counts)) {
    stop("Unsupported glmmTMB family: ", fam, ".")
  }
  if (is.null(mod.r)) return(invisible(NULL))
  if (!class(mod.r)[1] %in% c("glmmTMB", "lm", "glm", "negbin")) {
    stop("mod.r must be a glmmTMB, lm, glm or glm.nb fit.")
  }
  if (fam != tmb_family(mod.r) || family(mod)$link != family(mod.r)$link) {
    stop("mod and mod.r must have the same family and link.")
  }
  check_comparison(mod, mod.r)
}

# Inspect the specification even if a fitted slope happens to be zero.
tmb_zi <- function(m) {
  f <- stats::terms(stats::formula(m, component = "zi"))
  if (length(attr(f, "term.labels")) || length(attr(f, "offset"))) return("varying")
  if (attr(f, "intercept") == 1L) "constant" else "none"
}

tmb_lik_problem <- function(m) {
  if (isTRUE(m$modelInfo$REML)) return("Refit glmmTMB models with REML = FALSE for R2_lik.")
  if (length(m$modelInfo$priors)) return("R2_lik requires a glmmTMB fit without priors.")
  if (!isTRUE(m$fit$convergence == 0) || identical(m$sdr$pdHess, FALSE)) {
    return("R2_lik requires a converged glmmTMB fit with a positive definite Hessian.")
  }
  NULL
}

tmb_resid_problem <- function(m) {
  zi <- tmb_zi(m)
  if (zi == "varying") return("R2_resid requires constant zero inflation in both models.")
  if (zi == "constant" && !tmb_family(m) %in% tmb_counts) {
    return("R2_resid is unavailable for zero-inflated continuous glmmTMB fits.")
  }
  if (tmb_family(m) == "gaussian" && family(m)$link != "identity") {
    return("Gaussian glmmTMB residual R2 requires the identity link.")
  }
  NULL
}

# Keep the conditional offset separate from any offsets in other components.
tmb_offset <- function(m) m$obj$env$data$offset

tmb_null_model <- function(m) {
  mf <- model.frame(m)
  d <- data.frame(.rr2_offset = tmb_offset(m), row.names = rownames(mf))
  d$.rr2_y <- model.response(mf)
  d$.rr2_w <- stats::model.weights(mf)
  if (is.null(d$.rr2_w)) d$.rr2_w <- 1
  offset <- stats::offset
  zi <- if (tmb_zi(m) == "none") ~ 0 else ~ 1
  disp <- ~ 1
  if (any(m$obj$env$data$zioffset != 0)) {
    d$.rr2_zi <- m$obj$env$data$zioffset
    zi <- ~ 1 + offset(.rr2_zi)
  }
  if (any(m$obj$env$data$dispoffset != 0)) {
    d$.rr2_disp <- m$obj$env$data$dispoffset
    disp <- ~ 1 + offset(.rr2_disp)
  }
  fam <- family(m)
  # With constant mu and dispersion only phi + mu/psi is identifiable
  # in nbinom12. The same NB law has size mu / (phi + mu/psi).
  if (fam$family == "nbinom12" && all(d$.rr2_offset == d$.rr2_offset[1]) &&
      is.null(d$.rr2_disp)) fam <- glmmTMB::nbinom2(link = fam$link)
  glmmTMB::glmmTMB(.rr2_y ~ 1 + offset(.rr2_offset), data = d,
                    family = fam, weights = d$.rr2_w, ziformula = zi, dispformula = disp)
}

# Predictions must be in fitted order even with na.exclude.
tmb_predict <- function(m, type) {
  attr(m$frame, "na.action") <- NULL
  pred <- as.numeric(predict(m, type = type))
  if (length(pred) != nrow(m$frame)) stop("Cannot align glmmTMB predictions.")
  pred
}

tmb_keep <- function(m) {
  mf <- model.frame(m)
  w <- stats::model.weights(mf)
  keep <- if (is.null(w)) rep(TRUE, nrow(mf)) else w > 0
  y <- model.response(mf)
  if (is.matrix(y)) keep <- keep & rowSums(y) > 0
  keep
}

# A constant baseline has error variance var(y) and a generalized
# residual fraction of one. No optimizer is needed for those two ratios.
tmb_constant <- function(m) {
  o <- tmb_offset(m)
  all(o == o[1]) && !any(m$obj$env$data$zioffset != 0)
}

tmb_error_var <- function(m) {
  if (!inherits(m, "glmmTMB")) return(response_error_var(m))
  var(comparison_data(m)$y - tmb_predict(m, "response")[tmb_keep(m)])
}

# trace(Z G Z') / n, accumulating one conditional term at a time.
# Each group repeats the same covariance block, including slope covariances.
tmb_ranef_var <- function(m, Z) {
  if (!ncol(Z)) return(0)
  blocks <- glmmTMB::VarCorr(m)$cond
  pos <- glmmTMB::getME(m, "Gp")
  if (length(pos) != length(blocks) + 1L || tail(pos, 1) != ncol(Z)) {
    stop("Cannot align glmmTMB covariance blocks with the random effects.")
  }
  total <- 0
  for (j in seq_along(blocks)) {
    V <- blocks[[j]]
    z <- Z[, (pos[j] + 1):pos[j + 1], drop = FALSE]
    if (!is.matrix(V) || !ncol(V) || ncol(z) %% ncol(V) != 0) stop("Unsupported glmmTMB covariance block.")
    if (ncol(V) == 1L) {
      total <- total + sum(z^2) * V[1, 1]
    } else {
      G <- kronecker(Matrix::Diagonal(ncol(z) / ncol(V)), V)
      total <- total + sum((z %*% G) * z)
    }
  }
  total / nrow(Z)
}

tmb_resid_var <- function(m, sigma2_d) {
  if (!inherits(m, "glmmTMB")) {
    if (family(m)$family == "gaussian") return(stats::deviance(m) / stats::nobs(m))
    return(glm_resid_fraction(m, sigma2_d))
  }
  keep <- tmb_keep(m)
  fam <- family(m)
  if (fam$family == "gaussian") return(mean(tmb_predict(m, "disp")[keep]^2))
  y <- comparison_data(m)$y
  link <- tmb_predict(m, "link")[keep]
  Z <- glmmTMB::getME(m, "Z")[keep, , drop = FALSE]
  # Removing conditional modes leaves the fixed linear predictor and offset.
  eta <- link - as.vector(Z %*% glmmTMB::getME(m, "b"))
  v <- var(eta) + tmb_ranef_var(m, Z)
  mu <- fam$linkinv(link)
  if (sigma2_d == "s2w") {
    q <- if (tmb_zi(m) == "none") 1 else 1 - tmb_predict(m, "zprob")[keep]
    derivative <- q * fam$mu.eta(link)
    if (any(!is.finite(derivative) | derivative == 0)) stop("Fitted mean is on the boundary.")
    s <- var((y - q * mu) / derivative)
  } else if (fam$family == "binomial" && tmb_zi(m) == "none") {
    s <- glm_sig2e(y, mu, "binomial", fam$link, sigma2_d)
  } else {
    stop("Use sigma2_d = 's2w' for this glmmTMB model.")
  }
  s / (v + s)
}
