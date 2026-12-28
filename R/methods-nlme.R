# nlme::gls() and nlme::lme() ----

#' @exportS3Method
comparison_data.gls <- function(m) {
  y <- m$fitted + m$residuals
  fitted_rows(y, names(y))
}

#' @exportS3Method
is_reml_fit.gls <- function(m) isTRUE(m$method == "REML")
#' @exportS3Method
fit_method.gls <- function(m) m$method
#' @exportS3Method
lik_problem.gls <- function(m) {
  if (is_reml_fit(m)) "Refit gls models with method = 'ML' for R2_lik."
}

#' @exportS3Method
resid_problem.gls <- function(mod, mod.r, phy = NULL) {
  tree <- c("corBrownian", "corMartins", "corGrafen", "corPagel", "corBlomberg")
  if (!inherits(mod$modelStruct$corStruct, tree)) {
    "Models of class gls that are not phylogenetic do not have a R2_resid method."
  }
}

#' @exportS3Method
comparison_data.lme <- function(m) fitted_rows(lme_response(m), rownames(m$fitted))
#' @exportS3Method
is_reml_fit.lme <- function(m) isTRUE(m$method == "REML")
#' @exportS3Method
fit_method.lme <- function(m) m$method
#' @exportS3Method
lik_problem.lme <- function(m) {
  if (is_reml_fit(m)) "Refit lme models with method = 'ML' for R2_lik."
}

# Measures for gls ----

# Each tip adds its root-to-tip distance minus the longest path shared
# with an earlier tip. This also counts a shared root edge exactly once.
# Unlike rebuilding a tree from contiguous clades, this works in any order.
tree_length <- function(V) {
  heights <- diag(V)
  total <- heights[1]
  tol <- max(heights) * 1e-7
  for (i in seq_along(heights)[-1]) {
    prev <- seq_len(i - 1)
    shared <- V[i, prev]
    j <- which.max(shared)
    # All earlier paths to i go through its attachment to path j.
    if (min(shared) < -tol || shared[j] > heights[i] + tol ||
        any(abs(shared - pmin(shared[j], V[j, prev])) > tol)) {
      stop("GLS covariance has no corresponding tree. Check tip variances and weights.")
    }
    total <- total + heights[i] - shared[j]
  }
  unname(total)
}

gls_scaled_var <- function(m) {
  if (inherits(m, "lm")) {
    w <- m$weights
    scale <- if (is.null(w)) 1 else mean(1 / w[w > 0])
    return(scale * stats::deviance(m) / stats::nobs(m))
  }
  w <- attr(m$modelStruct$varStruct, "weights")
  if (is.null(w)) w <- rep(1, m$dims$N)
  if (is.null(m$modelStruct$corStruct)) return(m$sigma^2 * mean(1 / w^2))
  V <- nlme::corMatrix(m$modelStruct$corStruct)
  if (!is.list(V)) V <- list(V)
  groups <- rep(seq_along(V), vapply(V, nrow, integer(1)))
  lengths <- Map(function(v, wi) tree_length(v / tcrossprod(wi)), V, split(w, groups))
  m$sigma^2 * sum(unlist(lengths)) / m$dims$N
}

#' @exportS3Method
resid_r2.gls <- function(mod, mod.r, phy = NULL, sigma2_d = "s2w") {
  1 - gls_scaled_var(mod) / gls_scaled_var(mod.r)
}

gls_error_var <- function(m) {
  r <- as.vector(m$residuals)
  if (inherits(m, "lm")) return(response_error_var(m))
  if (is.null(m$modelStruct$corStruct)) return(var(r))
  V <- nlme::corMatrix(m$modelStruct$corStruct)
  w <- attr(m$modelStruct$varStruct, "weights")
  if (is.list(V)) {
    # nlme stores the correlations and weights by group, but returns
    # residuals in the original data order. Groups are independent.
    r <- r[order(m$groups)]
    if (!is.null(w)) r <- w * r
    groups <- rep(seq_along(V), vapply(V, nrow, integer(1)))
    errors <- unlist(Map(conditional_errors, V, split(r, groups)), use.names = FALSE)
  } else {
    if (!is.null(w)) r <- w * r
    errors <- conditional_errors(V, r)
  }
  if (!is.null(w)) errors <- errors / w
  var(errors)
}

#' @exportS3Method
pred_r2.gls <- function(mod, mod.r, phy = NULL, gaussian.pred = "tip_rm") {
  1 - gls_error_var(mod) / gls_error_var(mod.r)
}

# Measures for lme ----

# lme keeps fitted values and residuals in observation order, with one
# column per nesting level. The first column excludes all random effects.
lme_response <- function(m) m$fitted[, 1] + m$residuals[, 1]

# The "std" attribute already accounts for the fitted variance function.
lme_sd <- function(m) rep_len(attr(m$residuals, "std"), nrow(m$residuals))

# Match each correlation block by group label, preserving order within
# groups even when the observation rows are interleaved.
lme_blocks <- function(m) {
  cs <- m$modelStruct$corStruct
  if (is.null(cs)) return(list())
  V <- nlme::corMatrix(cs)
  if (!is.list(V)) V <- list(V)
  groups <- m$groups[[ncol(m$groups)]]
  if (length(V) == 1L) return(list(list(idx = seq_along(groups), V = V[[1]])))
  if (!all(names(V) %in% groups)) {
    # The residual grouping can be finer than the random-effect grouping.
    form <- nlme::getGroupsFormula(cs)
    groups <- nlme::getGroups(lme_data(m), form, level = length(nlme::getGroupsFormula(cs, asList = TRUE)))
  }
  idx <- split(seq_along(groups), as.character(groups))[names(V)]
  if (length(idx) != length(V) || any(lengths(idx) != vapply(V, nrow, integer(1))) ||
      sum(lengths(idx)) != nrow(m$groups)) stop("Cannot align lme correlation groups.")
  Map(function(i, v) list(idx = i, V = v), idx, V)
}

lme_error_var <- function(m) {
  if (inherits(m, c("lm", "gls"))) return(gls_error_var(m))
  r <- m$residuals[, ncol(m$residuals)]
  sd <- lme_sd(m)
  for (block in lme_blocks(m)) {
    i <- block$idx
    r[i] <- sd[i] * conditional_errors(block$V, r[i] / sd[i])
  }
  var(r)
}

lme_resid_var <- function(m) {
  if (inherits(m, "lm")) return(gls_scaled_var(m))
  if (inherits(m, "gls")) {
    w <- attr(m$modelStruct$varStruct, "weights")
    return(if (is.null(w)) m$sigma^2 else m$sigma^2 * mean(1 / w^2))
  }
  mean(lme_sd(m)^2)
}

#' @exportS3Method
resid_r2.lme <- function(mod, mod.r, phy = NULL, sigma2_d = "s2w") {
  1 - lme_resid_var(mod) / lme_resid_var(mod.r)
}

#' @exportS3Method
pred_r2.lme <- function(mod, mod.r, phy = NULL, gaussian.pred = "tip_rm") {
  1 - lme_error_var(mod) / lme_error_var(mod.r)
}

# Bootstrap for gls ----

#' @exportS3Method
response_generator.gls <- function(m, phy = NULL) {
  n <- m$dims$N
  w <- attr(m$modelStruct$varStruct, "weights")
  sd <- if (is.null(w)) m$sigma else m$sigma / w
  if (is.null(m$modelStruct$corStruct)) return(function() rnorm(n, m$fitted, sd))
  V <- nlme::corMatrix(m$modelStruct$corStruct)
  idx <- if (is.list(V)) order(m$groups) else seq_len(n)
  if (!is.list(V)) V <- list(V)
  U <- lapply(V, chol)
  function() {
    errors <- unlist(lapply(U, function(u) crossprod(u, rnorm(nrow(u)))), use.names = FALSE)
    y <- m$fitted
    y[idx] <- y[idx] + errors * sd
    as.numeric(y)
  }
}

#' @exportS3Method
response_refitter.gls <- function(m, phy = NULL) {
  cl <- m$call
  f <- stats::formula(m)
  env <- environment(f)
  data <- as.data.frame(eval(cl$data, envir = env))
  rows <- fit_rows(m)
  idx <- match(rows, rownames(data))
  if (length(idx) != m$dims$N || anyNA(idx) || ".rr2_y" %in% names(data)) {
    stop("Cannot identify the original GLS data. Supply bootstrap.")
  }
  data <- data[idx, , drop = FALSE]
  X <- model.matrix(stats::delete.response(m$terms), data, contrasts.arg = m$contrasts)
  if (!isTRUE(all.equal(as.numeric(X %*% stats::coef(m)), as.numeric(m$fitted)))) {
    stop("The original GLS predictors have changed. Supply bootstrap.")
  }
  cl[[1]] <- quote(nlme::gls)
  cl$method <- m$method
  # Expand a dot before appending a column for the replacement response.
  f <- stats::formula(m$terms)
  f[[2]] <- quote(.rr2_y)
  cl$model <- f
  cl$data <- quote(.rr2_data)
  cl$subset <- NULL
  function(y) {
    data$.rr2_y <- y
    eval(cl, list(.rr2_data = data), enclos = env)
  }
}

# Bootstrap for lme ----

lme_data <- function(m) {
  data <- m$data
  if (is.null(data)) data <- eval(m$call$data, envir = environment(m$terms))
  i <- match(rownames(m$fitted), rownames(data))
  if (anyNA(i) || ".rr2_y" %in% names(data)) stop("Cannot identify the original lme data. Supply bootstrap.")
  data[i, , drop = FALSE]
}

# Simulate new random coefficients independently at each nesting level.
# pdMatrix returns covariances relative to the residual variance.
#' @exportS3Method
response_generator.lme <- function(m, phy = NULL) {
  re <- m$modelStruct$reStruct
  Z <- model.matrix(re, lme_data(m), contrast = m$contrasts)
  term <- rep(names(re), attr(Z, "ncols"))
  effects <- lapply(names(re), function(g) {
    group <- factor(m$groups[[g]])
    U <- chol(nlme::pdMatrix(re[[g]])) * m$sigma
    design <- Z[, term == g, drop = FALSE]
    function() {
      b <- matrix(rnorm(nlevels(group) * ncol(U)), ncol = ncol(U)) %*% U
      rowSums(design * b[group, , drop = FALSE])
    }
  })
  blocks <- lapply(lme_blocks(m), function(b) list(idx = b$idx, U = chol(b$V)))
  mu <- m$fitted[, 1]
  sd <- lme_sd(m)
  function() {
    y <- mu
    for (effect in effects) y <- y + effect()
    e <- rnorm(length(y))
    for (b in blocks) e[b$idx] <- crossprod(b$U, e[b$idx])
    as.numeric(y + sd * e)
  }
}

#' @exportS3Method
response_refitter.lme <- function(m, phy = NULL) {
  data <- lme_data(m)
  cl <- m$call
  cl[[1]] <- quote(nlme::lme)
  cl$method <- m$method
  f <- stats::formula(m$terms)
  f[[2]] <- quote(.rr2_y)
  cl$fixed <- f
  cl$data <- quote(.rr2_data)
  cl$subset <- NULL
  function(y) {
    data$.rr2_y <- y
    eval(cl, list(.rr2_data = data), enclos = environment(f))
  }
}
