# The response passed between the simulator and both refitters is a vector
# in full-model row order. Binomial responses are always proportions here.
fit_rows <- function(m) {
  if (is_pglmm(m)) return(rownames(m$X))
  comparison_data(m)$rows
}

paired_refits <- function(mod, mod.r, phy) {
  generate <- response_generator(mod, phy)
  full <- response_refitter(mod, phy)
  if (is.null(mod.r)) return(function() list(full(generate()), NULL))
  reduced <- response_refitter(mod.r, phy)
  rows <- fit_rows(mod)
  target <- fit_rows(mod.r)
  if (is.null(rows) || is.null(target)) stop("Row names are required for paired refits.")
  order <- match(target, rows)
  if (anyNA(order)) stop("Cannot align observations for bootstrap refits.")
  function() {
    y <- generate()
    list(full(y), reduced(y[order]))
  }
}

response_generator <- function(m, phy) {
  if (is_pglmm(m)) return(pglmm_generator(m))
  if (inherits(m, "gls")) return(gls_generator(m))
  if (inherits(m, c("phylolm", "phyloglm", "binaryPGLMM"))) return(phylo_generator(m, phy))
  if (inherits(m, "lm")) {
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
    if (fam == "binomial") {
      size <- w[keep]
      if (any(size != round(size))) stop("Binomial trial counts must be integers.")
      return(function() stats::rbinom(length(mu), size, mu) / size)
    }
    if (is.null(family(m)$simulate)) stop("No response simulator for this family. Supply bootstrap.")
    return(function() stats::simulate(m)[[1]][keep])
  }
  if (inherits(m, "merMod")) {
    return(function() {
      y <- stats::simulate(m, re.form = NA, na.action = stats::na.omit)[[1]]
      if (is.matrix(y)) return(y[, 1] / rowSums(y))
      if (is.factor(y)) return(as.numeric(y) - 1)
      as.numeric(y)
    })
  }
  stop("Supply bootstrap for this model class.")
}

response_refitter <- function(m, phy) {
  if (is_pglmm(m)) return(pglmm_refitter(m))
  if (inherits(m, "gls")) return(gls_refitter(m))
  if (inherits(m, c("phylolm", "phyloglm", "binaryPGLMM"))) return(phylo_refitter(m, phy))
  if (inherits(m, "lm")) {
    # Preserve the exact columns of the fitted design, including contrast
    # coding, splines and transformed predictors, without re-reading data.
    mf <- model.frame(m)
    w <- if (inherits(m, "glm")) m$prior.weights else m$weights
    if (is.null(w)) w <- rep(1, nrow(mf))
    keep <- w > 0
    w <- w[keep]
    X <- model.matrix(m)[keep, , drop = FALSE]
    offset <- stats::model.offset(mf)[keep]
    return(function(y) {
      names(y) <- rownames(X)
      if (inherits(m, "glm")) {
        return(glm(y ~ X - 1, family = family(m), weights = w, offset = offset, control = m$control))
      }
      lm(y ~ X - 1, weights = w, offset = offset)
    })
  }
  if (inherits(m, "merMod")) {
    if (any(stats::weights(m) <= 0)) stop("Remove zero-weight rows before bootstrapping mixed models.")
    response <- model.response(model.frame(m))
    size <- if (is.matrix(response)) rowSums(response) else NULL
    return(function(y) {
      if (!is.null(size)) {
        k <- round(y * size)
        y <- cbind(k, size - k)
      }
      lme4::refit(as_lmer(m), newresp = y)
    })
  }
  stop("Supply bootstrap to refit this model class.")
}
