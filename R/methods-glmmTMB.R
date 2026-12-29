# glmmTMB::glmmTMB() ----

# Keep glmmTMB optional, including when a saved fit is read in a new session.
tmb_family <- function(m) {
  if (inherits(m, "glmmTMB") && !requireNamespace("glmmTMB", quietly = TRUE)) {
    stop("Install glmmTMB to use a glmmTMB fit.")
  }
  if (inherits(m, "negbin")) return("nbinom2")
  family(m)$family
}

tmb_counts <- c("poisson", "nbinom1", "nbinom2", "nbinom12", "binomial", "betabinomial")

#' @exportS3Method
validate_pair.glmmTMB <- function(mod, mod.r) {
  fam <- tmb_family(mod)
  if (!fam %in% c("gaussian", "Gamma", "beta", tmb_counts)) {
    stop("Unsupported glmmTMB family: ", fam, ".")
  }
  if (is.null(mod.r)) return(invisible(NULL))
  allowed <- fit_types$glmmTMB$reduced
  if (!fit_type(mod.r) %in% allowed) {
    stop("mod.r must be class ", paste(allowed, collapse = " or "), ".")
  }
  if (fam != tmb_family(mod.r) || family(mod)$link != family(mod.r)$link) {
    stop("mod and mod.r must have the same family and link.")
  }
  check_comparison(mod, mod.r)
}

#' @exportS3Method
is_reml_fit.glmmTMB <- function(m) isTRUE(as.logical(m$modelInfo$REML))

#' @exportS3Method
fit_method.glmmTMB <- function(m) {
  if (is_reml_fit(m)) return("REML")
  design <- m$obj$env$data
  has_random <- function(z) !is.null(z) && ncol(z) > 0
  if (any(vapply(design[c("Z", "Zzi", "Zdisp")], has_random, logical(1)))) "Laplace" else "ML"
}

# Gaussian lm/glm weights are precisions. glmmTMB weights multiply log densities.
tmb_weight_problem <- function(mod, mod.r) {
  if (inherits(mod, "glmmTMB") && inherits(mod.r, "lm") &&
      tmb_family(mod) == "gaussian" && any(comparison_data(mod)$w != 1)) {
    "For weighted Gaussian likelihood and residual R2 use a glmmTMB baseline. lm and glm use precision weights."
  }
}

# Inspect the specification even if a fitted slope happens to be zero.
tmb_zi <- function(m) {
  f <- stats::terms(stats::formula(m, component = "zi"))
  if (length(attr(f, "term.labels")) || length(attr(f, "offset"))) return("varying")
  if (attr(f, "intercept") == 1L) "constant" else "none"
}

tmb_converged <- function(m) isTRUE(m$fit$convergence == 0) && !identical(m$sdr$pdHess, FALSE)

#' @exportS3Method
lik_problem.glmmTMB <- function(m) {
  if (is_reml_fit(m)) return("Refit glmmTMB models with REML = FALSE for R2_lik.")
  if (length(m$modelInfo$priors)) return("R2_lik requires a glmmTMB fit without priors.")
  if (!tmb_converged(m)) {
    return("R2_lik requires a converged glmmTMB fit with a positive definite Hessian.")
  }
  NULL
}

#' @exportS3Method
resid_problem.glmmTMB <- function(mod, mod.r, phy = NULL) {
  problem <- tmb_resid_problem(mod)
  if (is.null(problem) && inherits(mod.r, "glmmTMB")) problem <- tmb_resid_problem(mod.r)
  problem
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

#' @exportS3Method
baseline_kind.glmmTMB <- function(mod) "glmmTMB"

#' @exportS3Method
null_model.glmmTMB <- function(mod) {
  mf <- model.frame(mod)
  d <- data.frame(.rr2_offset = tmb_offset(mod), row.names = rownames(mf))
  d$.rr2_y <- model.response(mf)
  d$.rr2_w <- stats::model.weights(mf)
  if (is.null(d$.rr2_w)) d$.rr2_w <- 1
  offset <- stats::offset
  zi <- if (tmb_zi(mod) == "none") ~ 0 else ~ 1
  disp <- ~ 1
  if (any(mod$obj$env$data$zioffset != 0)) {
    d$.rr2_zi <- mod$obj$env$data$zioffset
    zi <- ~ 1 + offset(.rr2_zi)
  }
  if (any(mod$obj$env$data$dispoffset != 0)) {
    d$.rr2_disp <- mod$obj$env$data$dispoffset
    disp <- ~ 1 + offset(.rr2_disp)
  }
  fam <- family(mod)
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

#' @exportS3Method
baseline_implicit.glmmTMB <- function(mod, use) {
  !use[1] && (!use[2] || tmb_family(mod) != "gaussian") && tmb_constant(mod)
}

#' @exportS3Method
is_discrete.glmmTMB <- function(m) tmb_family(m) %in% tmb_counts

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
    if (family(m)$family == "gaussian") return(lm_resid_var(m))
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

#' @exportS3Method
resid_r2.glmmTMB <- function(mod, mod.r, phy = NULL, sigma2_d = "s2w") {
  reduced <- if (is.null(mod.r)) 1 else tmb_resid_var(mod.r, sigma2_d)
  1 - tmb_resid_var(mod, sigma2_d) / reduced
}

#' @exportS3Method
pred_r2.glmmTMB <- function(mod, mod.r, phy = NULL, gaussian.pred = "tip_rm") {
  reduced <- if (is.null(mod.r)) var(comparison_data(mod)$y) else tmb_error_var(mod.r)
  1 - tmb_error_var(mod) / reduced
}

# Bootstrap ----

#' @exportS3Method
response_generator.glmmTMB <- function(m, phy = NULL) {
  keep <- tmb_keep(m)
  function() {
    y <- stats::simulate(m)[[1]]
    if (NROW(y) != length(keep)) stop("Cannot align simulated glmmTMB responses.")
    y <- response_fraction(y)$y
    y[keep]
  }
}

# Refitting the stored call preserves random effects, dispersion and
# zero inflation. Use a separate response column so transformed outcomes
# and cbind(successes, trials - successes) do not overwrite predictors.
#' @exportS3Method
response_refitter.glmmTMB <- function(m, phy = NULL) {
  cl <- m$call
  f <- stats::formula(m)
  env <- environment(f)
  mf <- model.frame(m)
  y0 <- model.response(mf)
  keep <- tmb_keep(m)
  rows <- rownames(mf)
  if (is.null(cl$data) || "." %in% all.names(f)) {
    stop("Supply bootstrap for glmmTMB fits without explicit data and predictors.")
  }
  data <- as.data.frame(eval(cl$data, envir = env))
  i <- match(rows, rownames(data))
  if (anyNA(i) || any(c(".rr2_y", ".rr2_w", ".rr2_o") %in% names(data))) {
    stop("Cannot identify the original glmmTMB data. Supply bootstrap.")
  }
  data <- data[i, , drop = FALSE]
  cl[[1]] <- quote(glmmTMB::glmmTMB)
  cl$REML <- is_reml_fit(m)
  cl$data <- quote(.rr2_data)
  cl$subset <- NULL
  f[[2]] <- quote(.rr2_y)
  cl$formula <- f
  cl$family <- quote(.rr2_family)
  cl$ziformula <- stats::formula(m, component = "zi")
  cl$dispformula <- stats::formula(m, component = "disp")
  if (!is.null(cl$weights)) {
    data$.rr2_w <- stats::model.weights(mf)
    cl$weights <- quote(.rr2_w)
  }
  if (!is.null(cl$offset)) {
    data$.rr2_o <- mf[["(offset)"]]
    cl$offset <- quote(.rr2_o)
  }
  if (is.factor(y0)) y0 <- response_fraction(y0)$y
  design <- c("X", "Xzi", "Xdisp", "XS", "XziS", "XdispS", "Z", "Zzi", "Zdisp",
              "offset", "zioffset", "dispoffset", "weights", "size")
  # A two-column response can add names to trial totals on refit.
  # Check the row identities separately from the numeric design.
  inputs <- function(fit) lapply(fit$obj$env$data[design], unname)
  original <- inputs(m)
  function(y) {
    response <- y0
    if (is.matrix(response)) {
      n <- rowSums(response)[keep]
      k <- round(y * n)
      response[keep, ] <- cbind(k, n - k)
    } else {
      response[keep] <- y
    }
    data$.rr2_y <- response
    fit <- eval(cl, list(.rr2_data = data, .rr2_family = family(m)), enclos = env)
    if (!identical(rownames(model.frame(fit)), rows) ||
        !isTRUE(all.equal(original, inputs(fit)))) {
      stop("The glmmTMB design changed during refitting. Supply bootstrap.")
    }
    fit
  }
}

#' @exportS3Method
check_refit.glmmTMB <- function(m) {
  if (!tmb_converged(m)) {
    stop("glmmTMB refit did not converge or had a non-positive-definite Hessian.")
  }
}
