# lme4::lmer(), lme4::glmer() and lmerTest::lmer() ----

#' @exportS3Method
is_reml_fit.lmerMod <- function(m) lme4::isREML(m)

#' @exportS3Method
fit_method.glmerMod <- function(m) {
  k <- lme4::getME(m, "devcomp")$dims[["nAGQ"]]
  if (k == 1) "Laplace" else paste0("nAGQ = ", k)
}

#' @exportS3Method
resid_problem.glmerMod <- function(mod, mod.r, phy = NULL) resid_problem.glm(mod, mod.r, phy)

# glmer.nb() rewrites the stored call as glmer() and records the number of
# shape optimization evaluations on the final fit. A plain glmer() fit or
# lme4::refit() with fixed shape does not have this attribute.
estimated_glmer_nb <- function(m) {
  is_nb(m) && isTRUE(attr(m, "nevals", exact = TRUE) > 0)
}

#' @exportS3Method
baseline_kind.glmerMod <- function(mod) if (estimated_glmer_nb(mod)) "glm.nb" else "glm"
#' @exportS3Method
null_model.merMod <- function(mod) null_model.lm(mod)

# Report the change from the former fixed-shape baseline once per bootstrap.
#' @exportS3Method
null_model.glmerMod <- function(mod) {
  if (estimated_glmer_nb(mod)) {
    warning(warningCondition(paste(
      "The automatic baseline of a negative binomial glmer fit is a MASS::glm.nb fit",
      "that estimates its own theta. Supply mod.r for a different baseline."
    ), class = "rr2_nb_baseline"))
  }
  null_model.lm(mod)
}

# Measures ----

# Prior weights already include binomial group sizes. Under na.exclude,
# weights() restores omitted rows, whereas getME() uses fitted order.
mer_keep <- function(m) as.vector(na.omit(stats::weights(m))) > 0

#' @exportS3Method
n_obs.merMod <- function(m) sum(mer_keep(m))
#' @exportS3Method
is_discrete.glmerMod <- function(m) is_discrete.glm(m)

# The class of the warning lets R2_boot() ignore this expected refit.
#' @exportS3Method
ml_fit.lmerMod <- function(m, label = "mod") {
  if (!is_reml_fit(m)) return(m)
  warning(warningCondition(paste(label, "updated with REML = F"), class = "rr2_ml_refit"))
  lme4::refitML(m)
}

#' @exportS3Method
resid_r2.lmerMod <- function(mod, mod.r, phy = NULL, sigma2_d = "s2w") {
  v <- function(m) if (inherits(m, "lm")) lm_resid_var(m) else sigma(m)^2
  1 - v(mod) / v(mod.r)
}

#' @exportS3Method
resid_r2.glmerMod <- function(mod, mod.r, phy = NULL, sigma2_d = "s2w") glm_resid_r2(mod, mod.r, sigma2_d)

#' @exportS3Method
predictor_parts.glmerMod <- function(m) {
  keep <- mer_keep(m)
  y <- glm_response(m)[keep]
  eta <- as.vector(model.matrix(m) %*% lme4::fixef(m))
  o <- stats::model.offset(model.frame(m))
  if (!is.null(o)) eta <- eta + o
  # mean(diag(Z G Z')) includes slopes and their covariances.
  LtZt <- lme4::getME(m, "Lambdat") %*% lme4::getME(m, "Zt")
  if (!all(keep)) LtZt <- LtZt[, keep, drop = FALSE]
  list(y = y, mu = lme4::getME(m, "mu")[keep], eta = eta[keep], s2 = sum(LtZt^2) / length(y),
       family = family(m)$family, link = family(m)$link)
}

#' @exportS3Method
pred_r2.merMod <- function(mod, mod.r, phy = NULL, gaussian.pred = "tip_rm") {
  v <- function(m) {
    if (inherits(m, "lm")) return(response_error_var(m))
    errors <- lme4::getME(m, "y") - lme4::getME(m, "mu")
    var(errors[mer_keep(m)])
  }
  1 - v(mod) / v(mod.r)
}

# Bootstrap ----

# lme4's default simulator gives every residual the same variance.
# Use the fitted random-effect factor and the row precision weights.
#' @exportS3Method
response_generator.lmerMod <- function(m, phy = NULL) {
  LtZt <- lme4::getME(m, "Lambdat") %*% lme4::getME(m, "Zt")
  eta <- as.vector(model.matrix(m) %*% lme4::fixef(m))
  o <- stats::model.offset(model.frame(m))
  if (!is.null(o)) eta <- eta + o
  s <- sigma(m)
  w <- as.numeric(na.omit(stats::weights(m)))
  return(function() {
    re <- as.vector(crossprod(LtZt, rnorm(nrow(LtZt))))
    eta + s * (re + rnorm(length(eta)) / sqrt(w))
  })
}

#' @exportS3Method
response_generator.glmerMod <- function(m, phy = NULL) {
  # na.exclude pads weights() before simulate() draws the response.
  # Only the fitted rows are used in both refits.
  attr(m@frame, "na.action") <- NULL
  y0 <- model.response(model.frame(m))
  # Compare a drawn factor with the first level of the observed response,
  # as in glm(). A draw need not contain every level.
  function() {
    y <- stats::simulate(m, re.form = NA, na.action = stats::na.omit)[[1]]
    if (is.factor(y)) return(as.numeric(y != levels(y0)[1]))
    response_fraction(y)$y
  }
}

#' @exportS3Method
response_refitter.merMod <- function(m, phy = NULL) {
  if (!all(mer_keep(m))) stop("Remove zero-weight rows before bootstrapping mixed models.")
  size <- response_fraction(model.response(model.frame(m)))$size
  function(y) {
    if (!is.null(size)) {
      k <- round(y * size)
      y <- cbind(k, size - k)
    }
    lme4::refit(as_lmer(m), newresp = y)
  }
}

#' @exportS3Method
check_refit.merMod <- function(m) {
  conv <- m@optinfo$conv
  if (any(c(conv$opt, conv$lme4$code) != 0)) stop("Mixed model did not converge.")
}
