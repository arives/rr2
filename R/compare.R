#' Compare a full model with several reduced models
#'
#' Compute a separate R2 comparison for each named baseline.
#' @inheritParams R2
#' @param reduced A named list of reduced model fits. A \code{NULL} entry uses
#'   the automatic baseline, so \code{R2_compare(mod, list(total = NULL))}
#'   gives the same values as \code{\link{R2}(mod)}. The names are only
#'   labels.
#' @param diagnostics Append the columns from \code{\link{R2_diagnostics}}.
#' @param ... Arguments passed to \code{\link{R2}}, including \code{sigma2_d},
#'   \code{gaussian.pred}, \code{lik}, \code{resid} and \code{pred}.
#' @return A data frame with one row per baseline in list order. The
#'   \code{comparison} column contains the names supplied in \code{reduced}.
#'   The numeric columns \code{R2_lik}, \code{R2_resid} and \code{R2_pred}
#'   contain the corresponding estimates from \code{\link{R2}(mod, baseline)}
#'   or \code{NA} for unavailable or unrequested measures.
#' @details Each row is a separate call to \code{\link{R2}}. A \code{NULL}
#'   entry is \code{R2(mod)}, the total R2, and a fitted model \code{r} is
#'   \code{R2(mod, r)}. \code{R2()} returns a vector without the unavailable
#'   measures, whereas they are \code{NA} here. Include \code{NULL} when
#'   creating the list, as in \code{list(total = NULL)}. Assigning
#'   \code{reduced$total <- NULL} removes the entry instead.
#'
#'   Fit all models to the same observations. For example, with
#'   \code{list(total = NULL, weight = no_weight)}, the first row gives
#'   total R2. If \code{no_weight} omits only weight, the second row gives
#'   the partial R2 for adding weight to that model. Subtracting the two
#'   models' total R2 values generally gives a different number. Partial
#'   values can overlap and need not sum to the total.
#'
#'   For example, \code{\link{R2_pred}} is one minus the ratio of full
#'   to baseline prediction-error variances. A value of 0.10 means the
#'   full model has 10 percent less prediction-error variance, while
#'   -0.10 means it has 10 percent more. See \code{\link{R2_resid}} for
#'   the model-specific residual quantity and \code{\link{R2_lik}} for
#'   the likelihood transformation. Invalid comparisons stop with the
#'   name of the offending baseline.
#' @examples
#' m <- lm(mpg ~ wt + hp, data = mtcars)
#' reduced <- list(total = NULL, weight = update(m, . ~ hp),
#'                 horsepower = update(m, . ~ wt))
#' R2_compare(m, reduced)
#' R2(m) # the same values as the row "total"
#' @export
R2_compare <- function(mod, reduced, phy = NULL, ..., diagnostics = FALSE) {
  labels <- names(reduced)
  if (!is.list(reduced) || is.object(reduced) || !length(reduced) ||
      is.null(labels) || anyNA(labels) || any(!nzchar(labels)) || anyDuplicated(labels)) {
    stop("reduced must be a nonempty list with unique, nonempty names.")
  }
  rows <- lapply(seq_along(reduced), function(i) {
    r <- reduced[[i]]
    tryCatch({
      values <- c(R2_lik = NA_real_, R2_resid = NA_real_, R2_pred = NA_real_)
      ans <- R2(mod, r, phy = phy, ...)
      values[names(ans)] <- ans
      row <- data.frame(comparison = labels[i], as.list(values), stringsAsFactors = FALSE)
      if (diagnostics) row <- cbind(row, R2_diagnostics(mod, r, phy))
      row
    }, error = function(e) stop("Comparison '", labels[i], "' failed. ",
                               conditionMessage(e), call. = FALSE))
  })
  do.call(rbind, rows)
}
