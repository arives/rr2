#' Compare a full model with several reduced models
#'
#' Compute a separate R2 comparison for each named baseline.
#' @inheritParams R2
#' @param reduced A named list of reduced model fits. Use a \code{NULL}
#'   entry for the automatic baseline.
#' @param diagnostics Append the columns from \code{\link{R2_diagnostics}}.
#' @param ... Arguments passed to \code{\link{R2}}, including \code{sigma2_d},
#'   \code{gaussian.pred}, \code{lik}, \code{resid} and \code{pred}.
#' @return A data frame with one row per comparison in list order. Columns
#'   \code{R2_lik}, \code{R2_resid} and \code{R2_pred} contain the estimates
#'   or \code{NA} for unavailable or unrequested measures.
#' @details Fit all models to the same observations. Each partial R2 measures
#'   the change relative to its own baseline. These contributions can overlap
#'   and need not sum to the total. Invalid comparisons stop with the name
#'   of the offending baseline.
#' @examples
#' m <- lm(mpg ~ wt + hp, data = mtcars)
#' reduced <- list(total = NULL, weight = update(m, . ~ hp),
#'                 horsepower = update(m, . ~ wt))
#' R2_compare(m, reduced)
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
