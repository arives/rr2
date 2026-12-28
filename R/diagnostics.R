# A missing reason means the measure is available. Keep the same names
# and order as R2() so callers can select measures without positional tests.
measure_problems <- function(mod, mod.r) {
  problems <- c(R2_lik = NA_character_, R2_resid = NA_character_, R2_pred = NA_character_)
  if (inherits(mod, "glmmTMB")) {
    tmb_family(mod)
    problem <- tmb_resid_problem(mod)
    if (is.null(problem) && inherits(mod.r, "glmmTMB")) problem <- tmb_resid_problem(mod.r)
    if (!is.null(problem)) problems[2] <- problem
  }
  lik <- likelihood_problem(mod)
  if (is.null(lik)) lik <- likelihood_problem(mod.r)
  if (is.null(lik) && !is.null(mod.r) &&
      !identical(binomial_group_weights(mod), binomial_group_weights(mod.r))) {
    lik <- "R2_lik requires the same binomial grouping and group weights in both fits."
  }
  if (inherits(mod, "binaryPGLMM")) {
    lik <- "Models of class binaryPGLMM do not have a R2_lik method."
  }
  if (inherits(mod, "phyloglm")) {
    problems[2:3] <- "Models of class phyloglm only have a R2_lik method."
  }
  if (inherits(mod, c("glm", "glmerMod")) &&
      !inherits(mod, "negbin") && !family(mod)$family %in% c("binomial", "poisson", "Gamma")) {
    problems[2] <- "R2_resid for glm and glmer requires a binomial, Poisson, Gamma or MASS::glm.nb model."
  }
  if (inherits(mod, "gls") && !inherits(mod$modelStruct$corStruct,
      c("corBrownian", "corMartins", "corGrafen", "corPagel", "corBlomberg"))) {
    problems[2] <- "Models of class gls that are not phylogenetic do not have a R2_resid method."
  }
  if (is_pglmm(mod)) {
    if (is.null(lik) && is.null(mod.r) && !pglmm_has_null(mod)) {
      lik <- "Supply mod.r for R2_lik of this pglmm model."
    }
    problem <- pglmm_resid_problem(mod, mod.r)
    if (!is.null(problem)) problems[2] <- problem
    if (is.null(mod.r) && !pglmm_has_null(mod) && !pglmm_constant_baseline(mod)) {
      problems[3] <- "Supply mod.r for R2_pred with a varying offset."
    }
  }
  if (!is.null(lik)) problems[1] <- lik
  problems
}

fit_method <- function(m) {
  if (inherits(m, "glmmTMB")) {
    if (is_reml_fit(m)) return("REML")
    return(if (ncol(glmmTMB::getME(m, "Z"))) "Laplace" else "ML")
  }
  if (is_pglmm(m)) {
    if (isTRUE(m$bayes)) return("Bayesian")
    if (m$family != "gaussian") {
      method <- if (is.null(m$method)) "PQL" else m$method
      return(if (is_reml_fit(m)) paste(method, "(REML)") else method)
    }
  }
  if (inherits(m, "lmerMod")) return(if (is_reml_fit(m)) "REML" else "ML")
  if (inherits(m, "glmerMod")) {
    k <- lme4::getME(m, "devcomp")$dims[["nAGQ"]]
    return(if (k == 1) "Laplace" else paste0("nAGQ = ", k))
  }
  if (inherits(m, c("gls", "lme", "phyloglm"))) return(m$method)
  if (inherits(m, "binaryPGLMM")) return("PQL")
  if (inherits(m, "glm") && grepl("^quasi", family(m)$family)) return("quasi")
  if (is_reml_fit(m)) "REML" else "ML"
}

baseline_class <- function(mod) {
  if (inherits(mod, "glmmTMB")) return("glmmTMB")
  if (inherits(mod, "negbin")) return("glm.nb")
  if (is_pglmm(mod)) {
    if (!pglmm_has_null(mod)) return(if (pglmm_constant_baseline(mod)) "constant" else "required")
    if (mod$family == "nbinomial") return("glm.nb")
    if (mod$family != "gaussian") return("glm")
  }
  if (inherits(mod, c("glm", "glmerMod", "binaryPGLMM", "phyloglm"))) "glm" else "lm"
}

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
  problems <- measure_problems(mod, mod.r)
  if (inherits(mod, "phylolm") && is.null(phy)) problems[2:3] <- "Supply phy."
  problems[is.na(problems)] <- "available"
  n <- if (is_pglmm(mod)) nrow(mod$X) else length(comparison_data(mod)$y)
  if (is.null(mod.r)) {
    reduced <- baseline_class(mod)
    method <- if (reduced %in% c("constant", "required")) NA_character_ else "ML"
    if (inherits(mod, "glm") && fit_method(mod) == "quasi") method <- "quasi"
  } else {
    reduced <- class(mod.r)[1]
    method <- fit_method(mod.r)
  }
  data.frame(n = n, model = class(mod)[1], method = fit_method(mod),
             baseline = if (is.null(mod.r)) "automatic" else "supplied",
             reduced_model = reduced, reduced_method = method,
             lik_status = problems[[1]], resid_status = problems[[2]],
             pred_status = problems[[3]], stringsAsFactors = FALSE)
}
