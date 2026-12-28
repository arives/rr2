# Check the same restricted fit in both positions. The ML fit is also
# the positive control for a valid comparison with equal fixed effects.
check_restricted <- function(ml, reml, phy = NULL) {
  expect_equal(R2_lik(ml, ml), 0)
  expect_error(R2_lik(reml), "Refit")
  expect_error(R2_lik(reml, ml), "Refit")
  expect_error(R2_lik(ml, reml), "Refit")
  expect_match(R2_diagnostics(reml)$method, "REML")
  info <- R2_diagnostics(ml, reml, phy)
  expect_match(info$reduced_method, "REML")
  expect_match(info$lik_status, "Refit")
  expect_message(a <- R2(ml, reml, phy, resid = FALSE), "Refit")
  expect_equal(a, c(R2_pred = R2_pred(ml, reml, phy = phy)))
  expect_message(b <- R2_compare(ml, list(ml = ml, restricted = reml), phy,
                                 diagnostics = TRUE, resid = FALSE), "Refit")
  expect_equal(b$R2_lik, c(0, NA_real_))
  expect_equal(b$lik_status[2], info$lik_status)
}

test_that("numeric REML flags cannot produce a spurious negative likelihood R2", {
  ex <- tree_example()
  d <- ex$data
  # Rescaling a weak extra predictor changes a restricted likelihood.
  d$w <- 100 * seq_len(nrow(d))
  m <- phylolm::phylolm(y ~ x + w, d, ex$phy, REML = 1)
  r <- phylolm::phylolm(y ~ x, d, ex$phy, REML = 1)
  expect_lt(m$logLik, r$logLik)
  expect_error(R2_lik(m, r), "REML = FALSE")
  ml <- phylolm::phylolm(y ~ x + w, d, ex$phy, REML = 0)
  check_restricted(ml, m, ex$phy)
})

test_that("glmmTMB numeric and logical REML flags have the same meaning", {
  skip_if_not_installed("glmmTMB")
  d <- lme4::sleepstudy
  m <- glmmTMB::glmmTMB(Reaction ~ Days + (1 | Subject), data = d)
  r <- update(m, REML = 1)
  check_restricted(m, r)
})

test_that("restricted nlme baselines cannot enter a likelihood comparison", {
  d <- lme4::sleepstudy
  g <- nlme::gls(Reaction ~ Days, d)
  l <- nlme::lme(Reaction ~ Days, d, random = ~ 1 | Subject)
  check_restricted(update(g, method = "ML"), g)
  ml <- nlme::lme(Reaction ~ Days, d, random = ~ 1 | Subject, method = "ML")
  check_restricted(ml, l)
  expect_error(R2_lik(ml, g), "Refit")
})

test_that("restricted community and comparative fits are identified in either position", {
  ex <- community_example()
  d <- ex$data
  fit <- function(reml) phyr::pglmm(g ~ x + (1 | site), d, REML = reml)
  compare <- function(reml) phyr::pglmm_compare(g ~ x, data = d, phy = ex$phy, REML = reml)
  check_restricted(fit(FALSE), fit(TRUE))
  check_restricted(compare(FALSE), compare(TRUE))
  m <- fit(FALSE)
  m$REML <- 1L
  expect_error(R2_lik(m), "REML = FALSE")
  m$family <- "poisson"
  m$method <- "Laplace"
  expect_match(R2_diagnostics(m)$method, "REML")
  expect_error(R2_lik(m), "REML = FALSE")
})

test_that("lmer and lmerTest refit only restricted inputs before computing likelihood R2", {
  d <- lme4::sleepstudy
  m <- lme4::lmer(Reaction ~ Days + (1 | Subject), d)
  r <- lme4::lmer(Reaction ~ 1 + (1 | Subject), d)
  a <- update(m, REML = FALSE)
  b <- update(r, REML = FALSE)
  target <- 1 - exp(2 * (as.numeric(logLik(b)) - as.numeric(logLik(a))) / nrow(d))
  expect_warning(left <- R2_lik(m, b), "mod updated")
  expect_warning(right <- R2_lik(a, r), "mod.r updated")
  expect_equal(left, target)
  expect_equal(right, target)
  expect_error(model_loglik(r), "REML")
  if (requireNamespace("lmerTest", quietly = TRUE)) {
    rt <- lmerTest::lmer(Reaction ~ 1 + (1 | Subject), d)
    expect_warning(x <- R2_compare(a, list(days = rt), diagnostics = TRUE), "mod.r updated")
    expect_equal(x$R2_lik, target)
    expect_equal(x$reduced_method, "REML")
  }
})

test_that("bootstrap omits restricted likelihoods at the start and in individual draws", {
  m <- nlme::gls(mpg ~ wt, mtcars, method = "ML")
  r <- nlme::gls(mpg ~ 1, mtcars)
  expect_message(b <- R2_boot(m, r, nsim = 2, resid = FALSE, seed = 4), "Refit")
  expect_equal(colnames(b$draws), "R2_pred")
  draw <- function(mod, mod.r) list(mod, r)
  expect_warning(b <- R2_boot(m, update(r, method = "ML"), nsim = 2, resid = FALSE,
                               bootstrap = draw), "failed estimates")
  expect_true(all(is.na(b$draws[, "R2_lik"])))
  expect_true(all(is.finite(b$draws[, "R2_pred"])))
  expect_true(all(grepl("R2_lik", b$failures)))
})

test_that("bootstrap refits preserve the fitted method when the call used a variable", {
  d <- lme4::sleepstudy
  method <- "ML"
  g <- nlme::gls(Reaction ~ Days, d, method = method)
  l <- nlme::lme(Reaction ~ Days, d, random = ~ 1 | Subject, method = method)
  method <- "REML"
  expect_equal(response_refitter(g)(d$Reaction)$method, "ML")
  expect_equal(response_refitter(l)(d$Reaction)$method, "ML")
  expect_true(all(is.finite(R2_boot(g, nsim = 2, seed = 6, resid = FALSE)$draws)))
})

test_that("bootstrap preserves REML flags from phyr and glmmTMB fits", {
  d <- lme4::sleepstudy
  if (utils::packageVersion("phyr") >= "1.9.9") {
    restricted <- FALSE
    m <- phyr::pglmm(Reaction ~ Days + (1 | Subject), d, REML = restricted)
    restricted <- TRUE
    expect_false(is_reml_fit(response_refitter(m)(d$Reaction)))
  }
  if (requireNamespace("glmmTMB", quietly = TRUE)) {
    restricted <- TRUE
    m <- glmmTMB::glmmTMB(Reaction ~ Days + (1 | Subject), data = d, REML = restricted)
    restricted <- FALSE
    expect_true(is_reml_fit(response_refitter(m)(d$Reaction)))
  }
})
