# phylolm::phylolm() and phylolm::phyloglm() ----

#' Transform a phylogeny based on a phylolm model
#'
#' Rescale the branch lengths of a phylogeny according to the fitted
#' evolutionary model, such as Pagel's lambda or Ornstein-Uhlenbeck.
#'
#' @param phylolmMod A model fitted by \code{phylolm::phylolm}.
#' @param phy The phylogeny of class \code{phylo} used in the fit.
#' @return A transformed phylogeny restricted to the tips in the fit.
#'   For non-ultrametric OU models the tree alone excludes the tip
#'   multipliers used for prediction. Measurement error is also separate.
#' @details \code{\link{R2_resid}} and \code{\link{R2_pred}} apply this
#'   transformation themselves. Supply the original tree to them. Fits with
#'   \code{model = "GC"} or \code{input_error} are not supported.
#' @export
#' @examples
#' data("flowerTree", package = "phylolm")
#' data("flowerSize", package = "phylolm")
#' m <- phylolm::phylolm(log_transformed_size ~ 1, data = flowerSize,
#'                       phy = flowerTree, model = "OUrandomRoot")
#' m$optpar # estimate of alpha
#' ou_tree <- transf_phy(m, flowerTree)
#'
#' # Compare the relative branch lengths. The estimate of alpha is small,
#' # so the recent branches become only slightly longer.
#' old <- par(mfrow = c(1, 2))
#' ape::plot.phylo(flowerTree, show.tip.label = FALSE, main = "Original")
#' ape::plot.phylo(ou_tree, show.tip.label = FALSE, main = "OU")
#' par(old)
transf_phy <- function(phylolmMod, phy) {
  phylolm_transform(phylolmMod, phy)$tree
}

# Keep the tip multipliers as well as the branch lengths. phylolm reports
# OU diffusion variance, whereas the transformed tree has unit stationary
# variance. Measurement error is already on the response variance scale.
fitted_tree <- function(m, phy) {
  if (!inherits(phy, "phylo")) stop("Supply the fitted phylogeny as phy.")
  tips <- names(m$y)
  if (is.null(tips)) tips <- rownames(m$X)
  if (anyDuplicated(phy$tip.label) || !all(tips %in% phy$tip.label)) {
    stop("phy must have unique tip labels matching the fitted observations.")
  }
  if (!is.null(tips) && length(tips) < length(phy$tip.label)) {
    phy <- ape::drop.tip(phy, setdiff(phy$tip.label, tips))
  }
  if (length(phy$tip.label) != length(m$y)) stop("phy must match the fitted observations.")

  phy
}

# phylolm 2.7.0 records input_error in the call but does not store the
# evaluated variances. Do not re-evaluate an expression that may have changed.
phylolm_cov_problem <- function(m) {
  if (!inherits(m, "phylolm")) return(NULL)
  if (identical(m$model, "GC")) {
    return("Covariance calculations are unavailable for phylolm model = 'GC'.")
  }
  if (!is.null(m[["input_error"]]) || !is.null(m$call[["input_error"]])) {
    return("Covariance calculations are unavailable for phylolm fits with input_error.")
  }
  NULL
}

phylolm_transform <- function(m, phy) {
  problem <- phylolm_cov_problem(m)
  if (!is.null(problem)) stop(problem)
  phy <- fitted_tree(m, phy)
  params <- NULL
  ou <- m$model %in% c("OUrandomRoot", "OUfixedRoot")
  if (!m$model %in% c("BM", "trend")) {
    key <- switch(m$model, OUrandomRoot = , OUfixedRoot = "alpha", EB = "rate", m$model)
    params <- stats::setNames(list(m$optpar), key)
  }
  tr <- phylolm::transf.branch.lengths(phy, model = m$model, parameters = params)
  tr$variance <- if (ou) m$sigma2 / (2 * m$optpar) else m$sigma2
  tr$error <- if (is.null(m$sigma2_error)) 0 else m$sigma2_error
  tr
}

# A tree can have the right tip labels and still not be the fitted tree.
# Recompute the log-likelihood with the supplied tree, in linear time, and
# compare it with the value stored in the fit.
check_fitted_tree <- function(m, phy) {
  if (!inherits(m, "phylolm")) return(invisible(NULL))
  tr <- phylolm_transform(m, phy)
  tips <- tr$tree$tip.label
  # Measurement error is independent, so it lengthens the tip edges. The
  # tip multipliers of OU models apply to the tree but not to this error.
  tip.edge <- tr$tree$edge[, 2] <= length(tips)
  tip <- tr$tree$edge[tip.edge, 2]
  error <- tr$error / tr$variance / tr$diagWeight[tips[tip]]^2
  tr$tree$edge.length[tip.edge] <- tr$tree$edge.length[tip.edge] + error
  r <- as.vector(m$y - m$X %*% m$coefficients)
  X <- m$X
  # Without names phylolm assumed that the rows are in tree order.
  names(r) <- if (is.null(rownames(X))) tips else rownames(X)
  rownames(X) <- names(r)
  comp <- phylolm::three.point.compute(tr$tree, r, X, tr$diagWeight)
  df <- length(r)
  logdet <- comp$logd
  if (is_reml_fit(m)) {
    df <- df - ncol(X)
    logdet <- logdet + as.numeric(determinant(as.matrix(comp$QQ))$modulus)
  }
  ll <- -(df * log(2 * pi * tr$variance) + logdet + comp$PP / tr$variance) / 2
  if (!isTRUE(abs(ll - m$logLik) < 1e-3 + 1e-6 * abs(m$logLik))) {
    warning("phy does not reproduce the log-likelihood of the phylolm fit. ",
            "Supply the tree used to fit both models.")
  }
  invisible(NULL)
}

# Methods for phylolm ----

#' @exportS3Method
comparison_data.phylolm <- function(m) tip_data(m)

tip_data <- function(m) {
  rows <- rownames(m$X)
  if (is.null(rows)) rows <- names(m$y)
  fitted_rows(m$y, rows)
}

#' @exportS3Method
is_reml_fit.phylolm <- function(m) isTRUE(as.logical(m$REML))
#' @exportS3Method
lik_problem.phylolm <- function(m) {
  if (is_reml_fit(m)) "Refit phylolm models with REML = FALSE for R2_lik."
}

needs_phy <- function(mod, mod.r, phy) {
  for (m in list(mod, mod.r)) {
    problem <- phylolm_cov_problem(m)
    if (!is.null(problem)) return(problem)
  }
  if (is.null(phy)) "Supply the fitted phylogeny as phy for R2_resid and R2_pred of phylolm models."
}
#' @exportS3Method
resid_problem.phylolm <- function(mod, mod.r, phy = NULL) needs_phy(mod, mod.r, phy)
#' @exportS3Method
pred_problem.phylolm <- function(mod, mod.r, phy = NULL) needs_phy(mod, mod.r, phy)

#' @exportS3Method
resid_r2.phylolm <- function(mod, mod.r, phy = NULL, sigma2_d = "s2w") {
  scaled_var <- function(m) {
    if (inherits(m, "lm")) return(lm_resid_var(m))
    tr <- phylolm_transform(m, phy)
    length.total <- sum(tr$tree$edge.length) + tr$tree$root.edge
    tr$variance * length.total / length(m$y) + tr$error
  }
  1 - scaled_var(mod) / scaled_var(mod.r)
}

phylolm_covariance <- function(m, phy) {
  tr <- phylolm_transform(m, phy)
  # ape::vcv omits the shared root edge. Apply the OU tip multipliers
  # before adding independent measurement error.
  V <- (ape::vcv(tr$tree) + tr$tree$root.edge) * tr$variance
  if (any(tr$diagWeight != 1)) V <- V * tcrossprod(tr$diagWeight)
  diag(V) <- diag(V) + tr$error
  V
}

#' @exportS3Method
pred_r2.phylolm <- function(mod, mod.r, phy = NULL, gaussian.pred = "tip_rm") {
  error.var <- function(m) {
    if (inherits(m, "lm")) return(response_error_var(m))
    V <- phylolm_covariance(m, phy)
    r <- m$y - fitted(m)
    if (!is.null(names(r))) V <- V[names(r), names(r)]
    var(conditional_errors(V, r))
  }
  1 - error.var(mod) / error.var(mod.r)
}

# Factor the covariance just once, outside the simulation loop.
#' @exportS3Method
response_generator.phylolm <- function(m, phy = NULL) {
  phy <- fitted_tree(m, phy)
  rows <- tree_rows(m)
  U <- chol(phylolm_covariance(m, phy)[rows, rows])
  function() as.vector(fitted(m) + crossprod(U, rnorm(nrow(U))))
}

#' @exportS3Method
response_refitter.phylolm <- function(m, phy = NULL) {
  # phylolm adds the trend column itself.
  X <- if (m$model == "trend") m$X[, -ncol(m$X), drop = FALSE] else m$X
  cl <- m$call
  cl[[1]] <- quote(phylolm::phylolm)
  cl$model <- m$model
  cl$REML <- m$REML
  tree_refitter(m, cl, X, phy)
}

# Methods for phyloglm ----

#' @exportS3Method
comparison_data.phyloglm <- function(m) tip_data(m)
#' @exportS3Method
fit_method.phyloglm <- function(m) m$method
#' @exportS3Method
lik_problem.phyloglm <- function(m) {
  if (identical(m$method, "poisson_GEE")) {
    "R2_lik is unavailable for phyloglm with method = 'poisson_GEE'."
  }
}

#' @exportS3Method
resid_problem.phyloglm <- function(mod, mod.r, phy = NULL) {
  "Models of class phyloglm only have a R2_lik method."
}
#' @exportS3Method
pred_problem.phyloglm <- resid_problem.phyloglm

#' @exportS3Method
baseline_kind.phyloglm <- function(mod) "glm"
#' @exportS3Method
is_discrete.phyloglm <- function(m) TRUE

#' @exportS3Method
loglik.phyloglm <- function(m, label = "mod") {
  ll <- m$logLik
  if (m$alphaWarn == 2) {
    X <- m$X
    ll <- logLik(glm(m$y ~ 0 + X, family = "binomial"))
    warning("In ", label, ", alphaWarn = 2, so model refit with glm()")
  }
  if (m$convergence != 0) {
    warning(if (label == "mod") "Full" else "Reduced", " model ", label, " was not converged")
  }
  as.numeric(ll)
}

#' @exportS3Method
response_generator.phyloglm <- function(m, phy = NULL) {
  phy <- fitted_tree(m, phy)
  rows <- tree_rows(m)
  X <- m$X[phy$tip.label, , drop = FALSE]
  if (ncol(X) == 1) {
    if (any(X != 1)) stop("Supply bootstrap for single non-intercept phyloglm designs.")
    X <- NULL
  }
  function() {
    y <- phylolm::rbinTrait(phy = phy, beta = m$coefficients, alpha = m$alpha, X = X)
    unname(y[rows])
  }
}

#' @exportS3Method
response_refitter.phyloglm <- function(m, phy = NULL) {
  cl <- m$call
  cl[[1]] <- quote(phylolm::phyloglm)
  cl$method <- m$method
  tree_refitter(m, cl, m$X, phy)
}

#' @exportS3Method
check_refit.phyloglm <- function(m) {
  if (m$convergence != 0) stop("phyloglm did not converge.")
}

# Shared by both bootstraps ----

tree_rows <- function(m) {
  rows <- fit_rows(m)
  if (is.null(rows)) stop("Row names are required to match bootstrap draws to tree tips.")
  rows
}

# Refit the stored call to the fitted design matrix and a new response.
tree_refitter <- function(m, cl, X, phy) {
  cl$phy <- fitted_tree(m, phy)
  cl$boot <- 0
  cl$formula <- y ~ X - 1
  cl$data <- quote(.rr2_data)
  function(y) {
    d <- data.frame(y, row.names = rownames(X))
    eval(cl, list(.rr2_data = d), enclos = environment(m$formula))
  }
}
