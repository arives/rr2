#' Inspect an R2 comparison
#'
#' Check a full model and its baseline without refitting them.
#' @inheritParams R2
#' @return A one-row data frame. The sample size \code{n} counts fitted
#'   rows, with one row per binomial group. The columns \code{model},
#'   \code{method}, \code{baseline}, \code{reduced_model} and
#'   \code{reduced_method} describe the fits. The three status columns
#'   give \code{"available"} or the reason a measure is unavailable.
#' @details Methods describe the original fits. For likelihood R2 only,
#'   restricted lmer fits are refitted by ML. Availability concerns the
#'   model types and supplied baseline. Numerical problems such as a zero
#'   denominator can still arise when computing the measures.
#' @seealso \code{\link{R2}}, \code{\link{R2_compare}}
#' @examples
#' m <- lm(mpg ~ wt + hp, data = mtcars)
#' R2_diagnostics(m, update(m, . ~ wt))
#' @export
R2_diagnostics <- function(mod, mod.r = NULL, phy = NULL) {
  validate_pair(mod, mod.r)
  problems <- measure_problems(mod, mod.r, phy)
  problems[is.na(problems)] <- "available"
  if (is.null(mod.r)) {
    reduced <- baseline_kind(mod)
    method <- if (reduced %in% c("constant", "required")) NA_character_ else "ML"
    if (inherits(mod, "glm") && fit_method(mod) == "quasi") method <- "quasi"
  } else {
    reduced <- class(mod.r)[1]
    method <- fit_method(mod.r)
  }
  data.frame(n = length(comparison_data(mod)$y), model = class(mod)[1], method = fit_method(mod),
             baseline = if (is.null(mod.r)) "automatic" else "supplied",
             reduced_model = reduced, reduced_method = method,
             lik_status = problems[["R2_lik"]], resid_status = problems[["R2_resid"]],
             pred_status = problems[["R2_pred"]], stringsAsFactors = FALSE)
}
