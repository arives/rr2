#' @importFrom utils tail
#' @importFrom phyr pglmm_predicted_values
#' @importFrom stats anova binomial family glm lm logLik model.frame model.matrix model.response optim pchisq pnorm poisson quantile reorder rnorm sd sigma update var na.omit fitted predict dnorm qnorm resid 
#' @importMethodsFrom Matrix t %*% crossprod diag tcrossprod solve determinant update
NULL

#' Inverse logit function
#'
#' Convert values on the logit scale to probabilities between 0 and 1.
#'
#' @param x A numeric vector.
#' @return Probabilities, as from \code{\link[stats]{plogis}}.
#' @examples
#' inv.logit(c(-2, 0, 2))
#' @export
inv.logit <- function(x) {
  1 / (1 + exp(-x))
}

#' Partial R2 of a linear regression
#'
#' Compare the residual sums of squares of a linear regression and its
#' reduced model. Both must be fitted by \code{lm}. For other models see
#' \code{\link{R2}}.
#'
#' @param mod A linear regression fitted by \code{lm}.
#' @param mod.r A reduced \code{lm} fit to the same observations.
#' @return Partial R2. It can be negative if the reduced fit has a smaller residual sum of squares.
#' @seealso \code{\link{partialR2adj}}, \code{\link{R2_resid}}
#' @examples
#' m <- lm(mpg ~ wt + hp, data = mtcars)
#' partialR2(m, update(m, . ~ wt))
#' @export
partialR2 <- function(mod, mod.r) {
  check_lm_pair(mod, mod.r)
  1 - stats::deviance(mod) / stats::deviance(mod.r)
}

#' Adjusted partial R2 of a linear regression
#'
#' Partial R2 from \code{\link{partialR2}} with an adjustment for the
#' residual degrees of freedom of both fits.
#'
#' @inheritParams partialR2
#' @param df.f Residual degrees of freedom of \code{mod}. For convenience
#'   the reduced model can be given here, as in \code{partialR2adj(mod, mod.r)}.
#' @param df.r Residual degrees of freedom of \code{mod.r}.
#' @return A list with R2 and adjusted R2. The adjusted value can be negative.
#' @examples
#' m <- lm(mpg ~ wt + hp, data = mtcars)
#' partialR2adj(m, update(m, . ~ wt))
#' @export
partialR2adj <- function(mod, df.f = stats::df.residual(mod),
                         mod.r, df.r = stats::df.residual(mod.r)) {
  if (missing(mod.r) && inherits(df.f, "lm")) {
    mod.r <- df.f
    df.f <- stats::df.residual(mod)
  }
  R2 <- partialR2(mod, mod.r)
  list(R2 = R2, R2.adj = 1 - (1 - R2) * df.r / df.f)
}

# The residual sum of squares is only meaningful here for lm fits. A glm
# also inherits from lm, and mixed models have several variance components.
check_lm_pair <- function(mod, mod.r) {
  ok <- function(m) inherits(m, "lm") && !inherits(m, c("glm", "mlm"))
  if (!ok(mod) || !ok(mod.r)) {
    stop("mod and mod.r must be fitted by lm(). Use R2_resid() for other models.")
  }
  check_comparison(mod, mod.r)
}
