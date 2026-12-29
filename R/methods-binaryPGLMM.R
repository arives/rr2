# rr2::binaryPGLMM() ----

# ape fits share this class but lack the observed response and tree.
#' @exportS3Method
validate_pair.binaryPGLMM <- function(mod, mod.r) {
  for (m in list(mod, mod.r)) {
    if (inherits(m, "binaryPGLMM") && (is.null(m$y) || is.null(m$phy))) {
      stop("Fit the model with rr2::binaryPGLMM() to retain the response and tree.")
    }
  }
  validate_pair.default(mod, mod.r)
}

#' @exportS3Method
comparison_data.binaryPGLMM <- function(m) tip_data(m)
#' @exportS3Method
fit_method.binaryPGLMM <- function(m) "PQL"
#' @exportS3Method
lik_problem.binaryPGLMM <- function(m) "Models of class binaryPGLMM do not have a R2_lik method."
#' @exportS3Method
baseline_kind.binaryPGLMM <- function(mod) "glm"

#' @exportS3Method
resid_r2.binaryPGLMM <- function(mod, mod.r, phy = NULL, sigma2_d = "s2w") {
  glm_resid_r2(mod, mod.r, sigma2_d)
}

# The random-effect variance uses the geometric mean of the diagonal.
#' @exportS3Method
predictor_parts.binaryPGLMM <- function(m) {
  list(y = as.vector(m$y), mu = as.vector(m$mu), eta = as.vector(m$X %*% m$B),
       s2 = as.numeric(m$s2) * exp(mean(log(diag(m$VCV)))),
       family = "binomial", link = "logit")
}

#' @exportS3Method
pred_r2.binaryPGLMM <- function(mod, mod.r, phy = NULL, gaussian.pred = "tip_rm") {
  v <- function(m) if (inherits(m, "glm")) response_error_var(m) else var(as.vector(m$y - m$mu))
  1 - v(mod) / v(mod.r)
}

#' @exportS3Method
response_generator.binaryPGLMM <- function(m, phy = NULL) {
  U <- chol(m$VCV) * sqrt(as.numeric(m$s2))
  eta <- as.vector(m$X %*% m$B)
  function() {
    mu <- stats::plogis(eta + as.vector(crossprod(U, rnorm(length(eta)))))
    stats::rbinom(length(mu), 1, mu)
  }
}

#' @exportS3Method
response_refitter.binaryPGLMM <- function(m, phy = NULL) {
  X <- m$X
  function(y) binaryPGLMM(y ~ X - 1, data = data.frame(y, row.names = rownames(X)), phy = m$phy)
}

#' @exportS3Method
check_refit.binaryPGLMM <- function(m) {
  if (m$convergeflag != "converged") stop("binaryPGLMM did not converge.")
}
