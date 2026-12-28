# Extract the observed response and its replication weights. GLS variance
# functions describe the covariance model, so they may differ between fits.
comparison_data <- function(m) {
  w <- NULL
  if (inherits(m, "lme")) {
    y <- lme_response(m)
    rows <- rownames(m$fitted)
  } else if (inherits(m, "gls")) {
    y <- m$fitted + m$residuals
    rows <- names(y)
  } else if (inherits(m, c("phylolm", "phyloglm", "binaryPGLMM"))) {
    y <- m$y
    rows <- rownames(m$X)
    if (is.null(rows)) rows <- names(y)
  } else {
    mf <- model.frame(m)
    rows <- rownames(mf)
    y <- model.response(mf)
    w <- stats::model.weights(mf)
    if (is.matrix(y) && ncol(y) == 2 && inherits(m, c("glm", "glmerMod", "glmmTMB"))) {
      size <- rowSums(y)
      w <- if (is.null(w)) size else size * w
      y <- y[, 1] / size
    }
    if (is.factor(y)) y <- y != levels(y)[1]
  }
  if (is.null(w)) w <- rep(1, length(y))
  keep <- w > 0
  list(y = as.numeric(y)[keep], rows = rows[keep], w = as.numeric(w)[keep])
}

check_comparison <- function(mod, mod.r) {
  if (is.null(mod.r) || is_pglmm(mod)) return(invisible(NULL))
  supported <- c("glmmTMB", "lm", "merMod", "gls", "lme", "phylolm", "phyloglm", "binaryPGLMM")
  if (!inherits(mod, supported) || !inherits(mod.r, supported)) {
    stop("Invalid model class for mod or mod.r.")
  }
  if (inherits(mod, c("phyloglm", "binaryPGLMM")) && inherits(mod.r, "glm") &&
      (family(mod.r)$family != "binomial" || family(mod.r)$link != "logit")) {
    stop("mod.r must use the binomial family with a logit link.")
  }
  a <- comparison_data(mod)
  b <- comparison_data(mod.r)
  if (length(a$y) != length(b$y)) stop("mod and mod.r must use the same observations.")
  idx <- seq_along(a$y)
  if (!is.null(a$rows) && !is.null(b$rows)) {
    idx <- match(a$rows, b$rows)
    if (anyNA(idx) || anyDuplicated(idx)) stop("mod and mod.r must use the same observations.")
  }
  if (!isTRUE(all.equal(a$y, b$y[idx], tolerance = 1e-12))) {
    stop("mod and mod.r must have the same response.")
  }
  # An lm baseline can express the independent part of a GLS covariance
  # through its precision weights (e.g. inverse tip heights).
  if (!inherits(mod, c("gls", "lme")) && !isTRUE(all.equal(a$w, b$w[idx], tolerance = 1e-12))) {
    stop("mod and mod.r must have the same weights or numbers of trials.")
  }
  invisible(NULL)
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

# Use the fitted metadata, never re-evaluate the original call. Some
# fitters accept and retain a numeric REML flag (isTRUE(1) is FALSE).
is_reml_fit <- function(m) {
  if (inherits(m, "lmerMod")) return(lme4::isREML(m))
  if (inherits(m, c("gls", "lme"))) return(isTRUE(m$method == "REML"))
  if (inherits(m, "glmmTMB")) {
    flag <- m$modelInfo$REML
  } else if (is_pglmm(m) || inherits(m, "phylolm")) {
    flag <- m$REML
  } else {
    return(FALSE)
  }
  isTRUE(as.logical(flag))
}

likelihood_problem <- function(m) {
  if (inherits(m, "glmmTMB")) return(tmb_lik_problem(m))
  if (is_pglmm(m)) return(pglmm_lik_problem(m))
  if (inherits(m, "lme") && is_reml_fit(m)) {
    return("Refit lme models with method = 'ML' for R2_lik.")
  }
  if (inherits(m, "gls") && is_reml_fit(m)) {
    return("Refit gls models with method = 'ML' for R2_lik.")
  }
  if (inherits(m, "phylolm") && is_reml_fit(m)) {
    return("Refit phylolm models with REML = FALSE for R2_lik.")
  }
  if (inherits(m, "phyloglm") && identical(m$method, "poisson_GEE")) {
    return("R2_lik is unavailable for phyloglm with method = 'poisson_GEE'.")
  }
  if (inherits(m, "glm") && grepl("^quasi", family(m)$family)) {
    return("R2_lik is unavailable for quasi-likelihood models.")
  }
  NULL
}

# lmerTest has used both class names. Preserve the fitted lme4 slots
# without assigning a new class to an S4 object.
as_lmer <- function(m) {
  if (inherits(m, c("lmerModLmerTest", "merModLmerTest"))) {
    return(methods::as(m, "lmerMod"))
  }
  m
}

validate_pair <- function(mod, mod.r) {
  if (inherits(mod, "glmmTMB")) return(check_tmb_pair(mod, mod.r))
  if (is_pglmm(mod)) {
    if (!is.null(mod.r)) check_pglmm_pair(mod, mod.r)
    return(invisible(NULL))
  }
  mod <- as_lmer(mod)
  mod.r <- as_lmer(mod.r)
  allowed <- switch(class(mod)[1], lm = "lm", glm = "glm", negbin = "negbin",
                    lmerMod = c("lmerMod", "lm"), glmerMod = c("glmerMod", "glm"),
                    phylolm = c("phylolm", "lm"), gls = c("gls", "lm"), lme = c("lme", "gls", "lm"),
                    phyloglm = c("phyloglm", "glm"), binaryPGLMM = c("binaryPGLMM", "glm"))
  if (is.null(allowed)) stop("Unsupported model class for mod.")
  if (is.null(mod.r)) return(invisible(NULL))
  if (!class(mod.r)[1] %in% allowed) stop("mod.r must be class ", paste(allowed, collapse = " or "), ".")
  if (inherits(mod, c("glm", "glmerMod")) &&
      ((!inherits(mod, "negbin") && family(mod)$family != family(mod.r)$family) ||
       family(mod)$link != family(mod.r)$link)) {
    stop("mod and mod.r must have the same family and link.")
  }
  check_comparison(mod, mod.r)
}

# Construct the baseline once per comparison. A constant baseline for
# extended phyr families and prediction-only comparisons needs no fit.
automatic_baseline <- function(mod, use) {
  if (inherits(mod, "glmmTMB")) {
    if (!use[1] && (!use[2] || tmb_family(mod) != "gaussian") && tmb_constant(mod)) return(NULL)
    r <- tmb_null_model(mod)
    if (use[1] && !is.null(tmb_lik_problem(r))) stop("Automatic glmmTMB baseline failed. Supply mod.r.")
    return(r)
  }
  if (is_pglmm(mod)) {
    if (!pglmm_has_null(mod) || (!any(use[1:2]) && pglmm_constant_baseline(mod))) return(NULL)
    return(pglmm_null_model(mod))
  }
  if (inherits(mod, c("lm", "merMod"))) return(null_model(mod))
  if (inherits(mod, "lme")) return(lm(lme_response(mod) ~ 1))
  y <- if (inherits(mod, "gls")) mod$fitted + mod$residuals else mod$y
  if (inherits(mod, c("gls", "phylolm"))) return(lm(y ~ 1))
  if (any(y < 0 | y > 1)) y <- cbind(y, mod$size - y)
  glm(y ~ 1, family = binomial())
}

# R2() reports unavailable measures and returns the rest. A request for
# one measure through its own exported function fails explicitly instead.
calculate_r2 <- function(mod, mod.r, requested, phy = NULL, sigma2_d = "s2w",
                         gaussian.pred = "tip_rm", strict = FALSE) {
  mod <- as_lmer(mod)
  mod.r <- as_lmer(mod.r)
  problems <- measure_problems(mod, mod.r)
  for (reason in unique(problems[requested & !is.na(problems)])) {
    if (strict) stop(reason)
    message(reason)
  }
  validate_pair(mod, mod.r)
  use <- requested & is.na(problems)
  out <- stats::setNames(rep(NA_real_, 3), names(problems))
  if (!any(use)) return(out[use])
  if (use[2] && sigma2_d == "delta" && !pglmm_extended_resid(mod)) {
    stop("The delta approximation is unavailable for this model.")
  }
  if (is.null(mod.r)) mod.r <- automatic_baseline(mod, use)
  type <- if (is_pglmm(mod)) "pglmm" else if (inherits(mod, "negbin")) "glm" else class(mod)[1]
  if (use[1]) {
    out[1] <- switch(type,
      glmmTMB = likelihood_r2(model_loglik(mod), model_loglik(mod.r), length(comparison_data(mod)$y),
                               tmb_family(mod) %in% tmb_counts),
      lm = , lme = , gls = R2_lik.lm(mod, mod.r),
      glm = , glmerMod = R2_lik.glm(mod, mod.r),
      lmerMod = R2_lik.lmerMod(mod, mod.r),
      phylolm = R2_lik.phylolm(mod, mod.r),
      phyloglm = R2_lik.phyloglm(mod, mod.r),
      pglmm = R2_lik.pglmm(mod, mod.r))
  }
  if (use[2]) {
    out[2] <- switch(type,
      glmmTMB = {
        reduced <- if (is.null(mod.r)) 1 else tmb_resid_var(mod.r, sigma2_d)
        1 - tmb_resid_var(mod, sigma2_d) / reduced
      },
      lm = R2_resid.lm(mod, mod.r),
      glm = , glmerMod = , binaryPGLMM = R2_resid.glm(mod, mod.r, sigma2_d),
      lme = 1 - lme_resid_var(mod) / lme_resid_var(mod.r),
      lmerMod = R2_resid.lmerMod(mod, mod.r),
      phylolm = R2_resid.phylolm(mod, mod.r, phy),
      gls = R2_resid.gls.phylo(mod, mod.r),
      pglmm = R2_resid.pglmm(mod, mod.r, sigma2_d))
  }
  if (use[3]) {
    out[3] <- switch(type,
      glmmTMB = {
        reduced <- if (is.null(mod.r)) var(comparison_data(mod)$y) else tmb_error_var(mod.r)
        1 - tmb_error_var(mod) / reduced
      },
      lm = , glm = R2_pred.lm(mod, mod.r),
      glmerMod = R2_pred.glmerMod(mod, mod.r),
      lme = 1 - lme_error_var(mod) / lme_error_var(mod.r),
      lmerMod = R2_pred.lmerMod(mod, mod.r),
      phylolm = R2_pred.phylolm(mod, mod.r, phy),
      gls = R2_pred.gls(mod, mod.r),
      binaryPGLMM = R2_pred.binaryPGLMM(mod, mod.r),
      pglmm = R2_pred.pglmm(mod, mod.r, gaussian.pred))
  }
  out[use]
}

# Intercept-only fits on the observations actually used by lm, glm and
# lme4. Use the weights in the model frame: for cbind(successes, failures)
# glm itself multiplies these weights by the numbers of trials.
null_model <- function(mod) {
  mf <- model.frame(mod)
  y <- model.response(mf)
  w <- stats::model.weights(mf)
  o <- stats::model.offset(mf)
  if (inherits(mod, "negbin")) return(fit_nb(y ~ 1, w, o, mod))
  if (inherits(mod, c("glm", "glmerMod"))) {
    return(stats::glm(y ~ 1, weights = w, offset = o, family = family(mod)))
  }
  stats::lm(y ~ 1, weights = w, offset = o)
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
  args <- list(formula = f, link = family(mod)$link, control = mod$control)
  if (!is.null(w)) args$weights <- w
  do.call(MASS::glm.nb, args)
}

# Response on the scale of fitted probabilities.
glm_response <- function(mod) {
  y <- model.response(model.frame(mod))
  if (is.matrix(y) && ncol(y) == 2) y <- y[, 1] / rowSums(y)
  if (is.factor(y)) y <- as.numeric(y) - 1
  as.vector(y)
}
