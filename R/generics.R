# Internal interface between the R2 measures and the model classes ----
#
# Everything that depends on the class of a fitted model is a method of one
# of the generics below. The methods of a model family are kept together in
# one file, R/methods-<family>.R. To support a new class:
#
#   1. Add it to fit_types, with the classes allowed as a reduced model.
#   2. Write the methods whose default does not apply, in a methods file.
#   3. Add it to the table in README.Rmd and to the documentation of R2().
#
# The generics are internal, but each method needs the tag @exportS3Method.
# Without registration a call such as lapply(fits, n_obs) finds no method.
#
# Generic              Default                          Purpose
# comparison_data()    model frame                      response, row names, weights
# n_obs()              rows of comparison_data()        sample size of R2_lik
# is_reml_fit()        FALSE                            restricted likelihood?
# fit_method()         "ML" or "REML"                   label for R2_diagnostics()
# validate_pair()      class, family, link, data        stop for incompatible fits
# lik_problem()        NULL (available)                 why a fit has no R2_lik
# resid_problem()      NULL (available)                 why a pair has no R2_resid
# pred_problem()       NULL (available)                 why a pair has no R2_pred
# baseline_kind()      "lm"                             type of automatic baseline
# baseline_implicit()  FALSE                            is no baseline fit needed?
# null_model()         fit to the response alone        fit the automatic baseline
# ml_fit()             the model itself                 refit by ML for R2_lik
# loglik()             logLik()                         log-likelihood
# is_discrete()        FALSE                            use the Nagelkerke correction?
# resid_r2()           none                             R2_resid of a pair
# pred_r2()            none                             R2_pred of a pair
# predictor_parts()    none                             input of glm_resid_fraction()
# response_generator() stop, asking for bootstrap       function drawing a response
# response_refitter()  stop, asking for bootstrap       function refitting a response
# check_refit()        NULL                             stop if a refit is unusable

# class: the classes used for dispatch, from specific to general.
# reduced: the fits allowed as mod.r. phyr fits have their own checks.
fit_types <- list(
  lm = list(class = "lm", reduced = "lm"),
  glm = list(class = c("glm", "lm"), reduced = "glm"),
  negbin = list(class = c("negbin", "glm", "lm"), reduced = "negbin"),
  lmerMod = list(class = c("lmerMod", "merMod"), reduced = c("lmerMod", "lm")),
  glmerMod = list(class = c("glmerMod", "merMod"), reduced = c("glmerMod", "glm", "negbin")),
  gls = list(class = "gls", reduced = c("gls", "lm")),
  lme = list(class = "lme", reduced = c("lme", "gls", "lm")),
  phylolm = list(class = "phylolm", reduced = c("phylolm", "lm")),
  phyloglm = list(class = "phyloglm", reduced = c("phyloglm", "glm")),
  binaryPGLMM = list(class = "binaryPGLMM", reduced = c("binaryPGLMM", "glm")),
  glmmTMB = list(class = "glmmTMB", reduced = c("glmmTMB", "lm", "glm", "negbin")),
  pglmm = list(class = "pglmm"),
  pglmm_compare = list(class = c("pglmm_compare", "pglmm"))
)

# Match the first class exactly. An object that only inherits from a
# supported class (such as aov or gam) is unsupported unless listed here.
fit_type <- function(m) {
  if (is_pglmm(m)) return(if (inherits(m, "pglmm_compare")) "pglmm_compare" else "pglmm")
  type <- class(m)[1]
  # lmerTest has used both class names.
  if (type %in% c("lmerModLmerTest", "merModLmerTest")) type <- "lmerMod"
  if (type %in% names(fit_types)) type else "unsupported"
}

# UseMethod(generic, dispatch_as(m)) selects the method from fit_types and
# still passes the original object, whether it is an S3 or an S4 fit.
dispatch_as <- function(m) {
  type <- fit_type(m)
  structure(list(), class = if (type == "unsupported") type else fit_types[[type]]$class)
}

comparison_data <- function(m) UseMethod("comparison_data", dispatch_as(m))
n_obs <- function(m) UseMethod("n_obs", dispatch_as(m))
is_reml_fit <- function(m) UseMethod("is_reml_fit", dispatch_as(m))
fit_method <- function(m) UseMethod("fit_method", dispatch_as(m))
validate_pair <- function(mod, mod.r) UseMethod("validate_pair", dispatch_as(mod))
lik_problem <- function(m) UseMethod("lik_problem", dispatch_as(m))
resid_problem <- function(mod, mod.r, phy = NULL) UseMethod("resid_problem", dispatch_as(mod))
pred_problem <- function(mod, mod.r, phy = NULL) UseMethod("pred_problem", dispatch_as(mod))
baseline_kind <- function(mod) UseMethod("baseline_kind", dispatch_as(mod))
baseline_implicit <- function(mod, use) UseMethod("baseline_implicit", dispatch_as(mod))
null_model <- function(mod) UseMethod("null_model", dispatch_as(mod))
ml_fit <- function(m, label = "mod") UseMethod("ml_fit", dispatch_as(m))
loglik <- function(m, label = "mod") UseMethod("loglik", dispatch_as(m))
is_discrete <- function(m) UseMethod("is_discrete", dispatch_as(m))
resid_r2 <- function(mod, mod.r, phy = NULL, sigma2_d = "s2w") UseMethod("resid_r2", dispatch_as(mod))
pred_r2 <- function(mod, mod.r, phy = NULL, gaussian.pred = "tip_rm") UseMethod("pred_r2", dispatch_as(mod))
predictor_parts <- function(m) UseMethod("predictor_parts", dispatch_as(m))
response_generator <- function(m, phy = NULL) UseMethod("response_generator", dispatch_as(m))
response_refitter <- function(m, phy = NULL) UseMethod("response_refitter", dispatch_as(m))
check_refit <- function(m) UseMethod("check_refit", dispatch_as(m))

# Defaults ----

# The observed response and its replication weights on the rows used. GLS
# variance functions describe the covariance model, so they may differ
# between fits and are not included.
#' @exportS3Method
comparison_data.default <- function(m) {
  mf <- model.frame(m)
  r <- response_fraction(model.response(mf))
  w <- stats::model.weights(mf)
  if (!is.null(r$size)) w <- if (is.null(w)) r$size else r$size * w
  fitted_rows(r$y, rownames(mf), w)
}

#' @exportS3Method
n_obs.default <- function(m) length(comparison_data(m)$y)

#' @exportS3Method
is_reml_fit.default <- function(m) FALSE

#' @exportS3Method
fit_method.default <- function(m) if (is_reml_fit(m)) "REML" else "ML"

#' @exportS3Method
validate_pair.default <- function(mod, mod.r) {
  type <- fit_type(mod)
  if (type == "unsupported") stop("Unsupported model class for mod.")
  if (is.null(mod.r)) return(invisible(NULL))
  allowed <- fit_types[[type]]$reduced
  if (!fit_type(mod.r) %in% allowed) {
    stop("mod.r must be class ", paste(allowed, collapse = " or "), ".")
  }
  if (type %in% c("glm", "negbin", "glmerMod") && !same_family(mod, mod.r)) {
    if (is_nb(mod) && is_nb(mod.r) && family(mod)$link == family(mod.r)$link) {
      nb_shape_error()
    }
    stop("mod and mod.r must have the same family and link.")
  }
  if (type %in% c("phyloglm", "binaryPGLMM") && inherits(mod.r, "glm") &&
      (family(mod.r)$family != "binomial" || family(mod.r)$link != "logit")) {
    stop("mod.r must use the binomial family with a logit link.")
  }
  check_comparison(mod, mod.r)
}

#' @exportS3Method
lik_problem.default <- function(m) NULL
#' @exportS3Method
resid_problem.default <- function(mod, mod.r, phy = NULL) NULL
#' @exportS3Method
pred_problem.default <- function(mod, mod.r, phy = NULL) NULL

#' @exportS3Method
baseline_kind.default <- function(mod) "lm"
#' @exportS3Method
baseline_implicit.default <- function(mod, use) FALSE

#' @exportS3Method
null_model.default <- function(mod) {
  y <- comparison_data(mod)$y
  switch(baseline_kind(mod), lm = lm(y ~ 1), glm = glm(y ~ 1, family = binomial()))
}

#' @exportS3Method
ml_fit.default <- function(m, label = "mod") m
#' @exportS3Method
loglik.default <- function(m, label = "mod") as.numeric(logLik(m))
#' @exportS3Method
is_discrete.default <- function(m) FALSE

#' @exportS3Method
response_generator.default <- function(m, phy = NULL) stop("Supply bootstrap for this model class.")
#' @exportS3Method
response_refitter.default <- function(m, phy = NULL) stop("Supply bootstrap to refit this model class.")
#' @exportS3Method
check_refit.default <- function(m) invisible(NULL)

# Shared helpers for responses and families ----

# Proportions of successes and trial counts for a two-column response. As
# in glm(), the first level of a factor is failure and all others success.
response_fraction <- function(y) {
  if (is.matrix(y) && ncol(y) == 2) {
    size <- rowSums(y)
    return(list(y = as.vector(y[, 1] / size), size = size))
  }
  if (is.factor(y)) y <- y != levels(y)[1]
  list(y = as.numeric(y), size = NULL)
}

glm_response <- function(mod) response_fraction(model.response(model.frame(mod)))$y

# Drop zero-weight rows, which do not contribute to the fit.
fitted_rows <- function(y, rows, w = NULL) {
  if (is.null(w)) w <- rep(1, length(y))
  keep <- w > 0
  list(y = as.numeric(y)[keep], rows = rows[keep], w = as.numeric(w)[keep])
}

# MASS rounds the family label to four decimal places. Use the actual
# shape captured by the family or stored in the fitted object.
nb_theta <- function(m) {
  if (inherits(m, "negbin")) return(m$theta)
  if (is_pglmm(m)) return(m$theta)
  if (inherits(m, "glmerMod")) return(lme4::getME(m, "glmer.nb.theta"))
  environment(family(m)$variance)[[".Theta"]]
}

nb_estimated <- function(m) {
  if (is_pglmm(m)) return(m$family == "nbinomial")
  inherits(m, "negbin") || (inherits(m, "glmerMod") && estimated_glmer_nb(m))
}

# A reduced fit may hold the shape at the estimate of the full model, but
# cannot estimate a shape that the full model holds fixed.
same_shape <- function(mod, mod.r) {
  if (nb_estimated(mod) && nb_estimated(mod.r)) return(TRUE)
  if (nb_estimated(mod.r)) return(FALSE)
  isTRUE(nb_theta(mod) == nb_theta(mod.r))
}

nb_shape_error <- function() {
  stop("Use the same family and link with matching fixed theta or estimate theta in both fits.",
       call. = FALSE)
}

# update() of a glmer.nb() fit calls glmer() with the estimated shape fixed.
conditional_shape <- function(mod, mod.r) {
  !is.null(mod.r) && nb_estimated(mod) && !nb_estimated(mod.r)
}

warn_conditional_shape <- function(mod, mod.r) {
  if (!conditional_shape(mod, mod.r)) return(invisible(NULL))
  warning(warningCondition(paste(
    "mod estimates its negative binomial theta but mod.r keeps it fixed at the same value,",
    "as after update() of a glmer.nb fit. Fit mod.r with lme4::glmer.nb or MASS::glm.nb",
    "to estimate theta in both models."
  ), class = "rr2_nb_shape"))
}

same_family <- function(mod, mod.r) {
  a <- family(mod)
  b <- family(mod.r)
  if (a$link != b$link) return(FALSE)
  if (!is_nb(mod) || !is_nb(mod.r)) return(a$family == b$family)
  same_shape(mod, mod.r)
}
