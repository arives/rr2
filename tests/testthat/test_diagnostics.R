test_that("diagnostics describe the original fits and the baseline", {
  m <- lm(mpg ~ wt, mtcars, weights = as.numeric(cyl != 4))
  x <- R2_diagnostics(m)
  expect_equal(x$n, nobs(m))
  expect_equal(x$baseline, "automatic")
  expect_equal(x$reduced_model, "lm")
  expect_equal(x$lik_status, "available")
  expect_error(R2_diagnostics(m, lm(hp ~ 1, mtcars)), "same observations")
  g <- nlme::gls(mpg ~ wt, mtcars)
  z <- R2_diagnostics(g, lm(mpg ~ 1, mtcars))
  expect_equal(z$method, "REML")
  expect_equal(z$baseline, "supplied")
  expect_match(z$lik_status, "Refit")
  expect_match(z$resid_status, "phylogenetic")
  expect_equal(z$pred_status, "available")
})

test_that("diagnostics agree with R2 about available measures", {
  q <- glm(am ~ wt, data = mtcars, family = quasibinomial())
  d <- R2_diagnostics(q)
  expect_equal(d$method, "quasi")
  expect_match(d$lik_status, "quasi")
  expect_match(d$resid_status, "Poisson")
  expect_equal(names(suppressMessages(R2(q))), "R2_pred")
  expect_error(R2_diagnostics(q, glm(am ~ 1, data = mtcars, family = binomial())), "family")
})

test_that("diagnostics describe the estimation method before likelihood refits", {
  d <- lme4::sleepstudy
  m <- lme4::lmer(Reaction ~ Days + (1 | Subject), d)
  r <- update(m, . ~ . - Days, REML = FALSE)
  info <- R2_diagnostics(m, r)
  expect_equal(info$method, "REML")
  expect_equal(info$reduced_method, "ML")
  expect_equal(info$lik_status, "available")
  f <- lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd),
                   data = lme4::cbpp, family = binomial())
  info <- R2_diagnostics(f)
  expect_equal(info$n, nrow(lme4::cbpp))
  expect_equal(info$method, "Laplace")
  expect_equal(info$reduced_model, "glm")
  expect_equal(R2_diagnostics(update(f, nAGQ = 0))$method, "nAGQ = 0")
})

test_that("phylogenetic diagnostics identify missing trees and unavailable measures", {
  ex <- tree_example()
  d <- ex$data
  g <- phylolm::phylolm(y ~ x, d, ex$phy)
  info <- R2_diagnostics(g)
  expect_equal(info$lik_status, "available")
  expect_match(info$resid_status, "phy")
  expect_equal(R2_diagnostics(g, phy = ex$phy)$pred_status, "available")
  if ("REML" %in% names(formals(phylolm::phylolm))) {
    reml <- phylolm::phylolm(y ~ x, d, ex$phy, REML = TRUE)
    expect_equal(R2_diagnostics(reml)$method, "REML")
    expect_match(R2_diagnostics(reml)$lik_status, "REML = FALSE")
  }
  b <- binaryPGLMM(z ~ x, d, ex$phy)
  info <- R2_diagnostics(b)
  expect_equal(info$method, "PQL")
  expect_match(info$lik_status, "binaryPGLMM")
  expect_equal(info$reduced_model, "glm")
  f <- phylolm::phyloglm(z ~ x, d, ex$phy)
  info <- R2_diagnostics(f)
  expect_equal(info$method, f$method)
  expect_match(info$pred_status, "phyloglm")
  expect_match(info$resid_status, "phyloglm")
  expect_error(R2_pred(f), "phyloglm")
  expect_error(R2_resid(f), "phyloglm")
})

test_that("phyr diagnostics distinguish a constant baseline from a required fit", {
  # Diagnostics inspect the stored model metadata without requiring INLA.
  m <- structure(list(family = "beta", X = matrix(1, 4, 1), method = "Laplace"),
                 class = "communityPGLMM")
  info <- R2_diagnostics(m)
  expect_equal(info$reduced_model, "constant")
  expect_true(is.na(info$reduced_method))
  expect_match(info$lik_status, "Supply mod.r")
  expect_equal(info$resid_status, "available")
  m$offset <- 1:4
  info <- R2_diagnostics(m)
  expect_equal(info$reduced_model, "required")
  expect_match(info$resid_status, "varying offset")
  expect_match(info$pred_status, "varying offset")
  expect_error(R2_pred(m), "varying offset")
  m$family <- "poisson"
  m$method <- NULL
  expect_equal(R2_diagnostics(m)$method, "PQL")
  expect_equal(R2_diagnostics(m)$reduced_model, "glm")
  m$bayes <- TRUE
  expect_equal(R2_diagnostics(m)$method, "Bayesian")
  expect_match(R2_diagnostics(m)$lik_status, "bayes")
})
