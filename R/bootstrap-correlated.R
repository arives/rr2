# Factor the covariance just once, outside the simulation loop.
phylo_generator <- function(m, phy) {
  if (inherits(m, "binaryPGLMM")) {
    U <- chol(m$VCV) * sqrt(as.numeric(m$s2))
    eta <- as.vector(m$X %*% m$B)
    return(function() {
      mu <- stats::plogis(eta + as.vector(crossprod(U, rnorm(length(eta)))))
      stats::rbinom(length(mu), 1, mu)
    })
  }
  phy <- fitted_tree(m, phy)
  rows <- fit_rows(m)
  if (is.null(rows)) stop("Row names are required to match bootstrap draws to tree tips.")
  if (inherits(m, "phyloglm")) {
    X <- m$X[phy$tip.label, , drop = FALSE]
    if (ncol(X) == 1) {
      if (any(X != 1)) stop("Supply bootstrap for single non-intercept phyloglm designs.")
      X <- NULL
    }
    return(function() {
      y <- phylolm::rbinTrait(phy = phy, beta = m$coefficients, alpha = m$alpha, X = X)
      unname(y[rows])
    })
  }
  U <- chol(phylolm_covariance(m, phy)[rows, rows])
  function() as.vector(fitted(m) + crossprod(U, rnorm(nrow(U))))
}

phylo_refitter <- function(m, phy) {
  X <- m$X
  if (inherits(m, "binaryPGLMM")) {
    return(function(y) binaryPGLMM(y ~ X - 1, data = data.frame(y, row.names = rownames(X)), phy = m$phy))
  }
  phy <- fitted_tree(m, phy)
  cl <- m$call
  cl$phy <- phy
  cl$boot <- 0
  if (inherits(m, "phylolm")) {
    cl[[1]] <- quote(phylolm::phylolm)
    cl$model <- m$model
    cl$REML <- m$REML
    if (m$model == "trend") X <- X[, -ncol(X), drop = FALSE]
  } else {
    cl[[1]] <- quote(phylolm::phyloglm)
    cl$method <- m$method
  }
  cl$formula <- y ~ X - 1
  cl$data <- quote(.rr2_data)
  function(y) {
    d <- data.frame(y, row.names = rownames(X))
    eval(cl, list(.rr2_data = d), enclos = environment(m$formula))
  }
}

gls_generator <- function(m) {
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

gls_refitter <- function(m) {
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
