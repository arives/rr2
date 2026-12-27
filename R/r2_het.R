#' Explained heterogeneity in phylogenetic meta-regression
#'
#' Compare two Gaussian phyr models fitted with known sampling variances.
#' This measure describes the reduction in estimated heterogeneity when
#' adding moderators. It is separate from \code{\link{R2_resid}} and
#' is called directly. It is omitted from \code{\link{R2}}.
#'
#' @param mod Full model fitted by \code{phyr::pglmm()} or
#'   \code{phyr::pglmm_compare()} with \code{samp_var}.
#' @param mod.r Reduced model fitted to the same observations with the same
#'   sampling variances and estimation method. To assess all moderators,
#'   use an intercept as the only fixed effect. Retain the random structure.
#' @details The statistic is
#' \deqn{R^2_{het} = 1 - H_f/H_r,}
#' where \eqn{H} is the sum of the fitted random-effect variances and
#' the estimated independent residual variance, if present. Known sampling
#' variances affect estimation but are excluded from both sums. Each term
#' is scaled as for community models in \code{\link{R2_resid}}, using the
#' mean covariance diagonal and the mean squared covariate for slopes.
#' This extends the heterogeneity reduction used in univariate meta-regression
#' to multiple random terms. It differs from the proportion of variation
#' due to heterogeneity (I-squared).
#'
#' @return A number. Negative values indicate greater estimated heterogeneity
#' in the full fit. The ratio is undefined when the reduced model estimates
#' zero heterogeneity and can be unstable near zero.
#' @export
#' @examples
#' if ("samp_var" %in% names(formals(phyr::pglmm))) {
#'   set.seed(55)
#'   d <- data.frame(study = factor(rep(1:20, each = 5)), x = rnorm(100),
#'                   vi = runif(100, 0.04, 0.25))
#'   d$y <- 0.7 * d$x + rnorm(20)[d$study] + rnorm(100, sd = sqrt(0.4 + d$vi))
#'   full <- phyr::pglmm(y ~ x + (1 | study), data = d, samp_var = vi)
#'   reduced <- phyr::pglmm(y ~ 1 + (1 | study), data = d, samp_var = vi)
#'   R2_het(full, reduced)
#' }
R2_het <- function(mod, mod.r) {
  if (missing(mod.r) || is.null(mod.r)) stop("Supply a reduced model in mod.r.")
  for (m in list(mod, mod.r)) {
    if (!is_pglmm(m) || m$family != "gaussian" || is.null(m$samp_var)) {
      stop("R2_het requires two Gaussian phyr models fitted with samp_var.")
    }
  }
  pglmm_reduced(mod, mod.r)
  if (isTRUE(mod$REML) != isTRUE(mod.r$REML)) {
    stop("Use the same REML setting for both models.")
  }
  if (!setequal(names(mod$random.effects), names(mod.r$random.effects)) ||
      is.null(mod$s2resid) != is.null(mod.r$s2resid)) {
    warning("The random structures differ. The change in heterogeneity also reflects this difference.")
  }

  heterogeneity <- function(m) {
    # With add.obs.re = FALSE, s2resid is NULL.
    h <- sum(pglmm_ranef_var(m), m$s2resid)
    if (!is.finite(h) || h < 0) stop("Invalid estimated heterogeneity.")
    h
  }
  reduced <- heterogeneity(mod.r)
  if (reduced == 0) stop("R2_het is undefined when the reduced model has zero heterogeneity.")
  1 - heterogeneity(mod) / reduced
}
