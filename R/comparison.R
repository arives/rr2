# Extract the observed response and its replication weights. GLS variance
# functions describe the covariance model, so they may differ between fits.
comparison_data <- function(m) {
  w <- NULL
  if (inherits(m, "gls")) {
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
    if (is.matrix(y) && ncol(y) == 2 && inherits(m, c("glm", "glmerMod"))) {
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
  supported <- c("lm", "merMod", "gls", "phylolm", "phyloglm", "binaryPGLMM")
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
  if (!inherits(mod, "gls") && !isTRUE(all.equal(a$w, b$w[idx], tolerance = 1e-12))) {
    stop("mod and mod.r must have the same weights or numbers of trials.")
  }
  invisible(NULL)
}

likelihood_problem <- function(m) {
  if (is_pglmm(m)) return(pglmm_lik_problem(m))
  if (inherits(m, "gls") && identical(m$method, "REML")) {
    return("Refit gls models with method = 'ML' for R2_lik.")
  }
  if (inherits(m, "phylolm") && isTRUE(m$REML)) {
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
  if (is_pglmm(mod)) {
    if (!is.null(mod.r)) pglmm_reduced(mod, mod.r)
    return(invisible(NULL))
  }
  mod <- as_lmer(mod)
  mod.r <- as_lmer(mod.r)
  allowed <- switch(class(mod)[1], lm = "lm", glm = "glm",
                    lmerMod = c("lmerMod", "lm"), glmerMod = c("glmerMod", "glm"),
                    phylolm = c("phylolm", "lm"), gls = c("gls", "lm"),
                    phyloglm = c("phyloglm", "glm"), binaryPGLMM = c("binaryPGLMM", "glm"))
  if (is.null(allowed)) stop("Unsupported model class for mod.")
  if (is.null(mod.r)) return(invisible(NULL))
  if (!class(mod.r)[1] %in% allowed) stop("mod.r must be class ", paste(allowed, collapse = " or "), ".")
  if (inherits(mod, c("glm", "glmerMod")) &&
      (family(mod)$family != family(mod.r)$family || family(mod)$link != family(mod.r)$link)) {
    stop("mod and mod.r must have the same family and link.")
  }
  check_comparison(mod, mod.r)
}
