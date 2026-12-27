test_that("discrete GLMs use the reduced model's attainable likelihood improvement", {
  for (m in list(glm(am ~ wt + mpg, data = mtcars, family = binomial()),
                 glm(cyl ~ wt + mpg, data = mtcars, family = poisson()))) {
    r <- update(m, . ~ wt)
    ll <- as.numeric(logLik(m))
    ll.r <- as.numeric(logLik(r))
    expect_equal(R2_lik(m, r), (1 - exp(2 * (ll.r - ll) / nobs(m))) /
                   (1 - exp(2 * ll.r / nobs(m))))
    expect_equal(R2_lik(m, m), 0)
  }
})

test_that("continuous GLMs use unscaled likelihood ratios", {
  m <- glm(mpg ~ wt, data = mtcars)
  expect_equal(R2_lik(m), summary(lm(mpg ~ wt, mtcars))$r.squared)
  g <- glm(mpg ~ wt, data = mtcars, family = Gamma("log"))
  expect_equal(R2_lik(g), R2_lik(update(g, I(1000 * mpg) ~ wt)))
  # Maximize the Gamma likelihood over the common shape independently.
  ll <- function(fit) {
    optimize(function(a) sum(dgamma(mtcars$mpg, a, rate = a / fitted(fit), log = TRUE)),
             interval = c(0.01, 1000), maximum = TRUE)$objective
  }
  expect_equal(R2_lik(g), 1 - exp(2 * (ll(update(g, . ~ 1)) - ll(g)) / nobs(g)))
})

test_that("Gamma GLMM likelihood R2 is invariant to the response units", {
  m <- lme4::glmer(Reaction ~ Days + (1 | Subject), data = lme4::sleepstudy,
                   family = Gamma("log"))
  expect_equal(R2_lik(m), R2_lik(update(m, I(Reaction / 1000) ~ .)), tolerance = 1e-5)
})

test_that("REML likelihoods are excluded from GLS and PGLS comparisons", {
  set.seed(13)
  phy <- ape::rtree(nrow(mtcars), tip.label = rownames(mtcars))
  for (m in list(nlme::gls(mpg ~ wt, mtcars),
                 phylolm::phylolm(mpg ~ wt, mtcars, phy, REML = TRUE))) {
    expect_error(R2_lik(m), "Refit")
    expect_message(r <- suppressWarnings(R2(m, phy = phy)), "Refit")
    expect_false("R2_lik" %in% names(r))
    expect_true("R2_pred" %in% names(r))
  }
  ml <- nlme::gls(mpg ~ wt, mtcars, method = "ML")
  expect_equal(R2_lik(ml), R2_lik(lm(mpg ~ wt, mtcars)))
  expect_error(R2_lik(ml, nlme::gls(mpg ~ 1, mtcars)), "Refit")
})

test_that("R2 reports available measures for Gaussian and quasi GLMs", {
  m <- glm(mpg ~ wt, data = mtcars)
  expect_message(r <- R2(m), "R2_resid")
  expect_equal(names(r), c("R2_lik", "R2_pred"))
  q <- glm(am ~ wt, data = mtcars, family = quasibinomial())
  expect_error(R2_lik(q), "quasi")
  expect_equal(suppressMessages(R2(q)), c(R2_pred = R2_pred(q)))
})

test_that("phyloglm fallback refits use each model's own tip order", {
  # Simulate both fits hitting the independence boundary.
  make_fit <- function(d, formula) {
    structure(list(X = model.matrix(formula, d), y = d$am, alphaWarn = 2,
                   convergence = 0, method = "logistic_MLE"), class = "phyloglm")
  }
  m <- make_fit(mtcars, ~ wt + mpg)
  r <- make_fit(mtcars[32:1, ], ~ wt)
  g <- glm(am ~ wt + mpg, data = mtcars, family = binomial())
  expected <- R2_lik(g, update(g, . ~ wt))
  warnings <- capture_warnings(value <- R2_lik(m, r))
  expect_equal(length(warnings), 2)
  expect_match(warnings[1], "In mod, alphaWarn = 2")
  expect_match(warnings[2], "In mod.r, alphaWarn = 2")
  expect_equal(value, expected)
  m$method <- "poisson_GEE"
  expect_error(R2_lik(m), "poisson_GEE")
})

test_that("REML refits apply only to the likelihood in both positions", {
  d <- lme4::sleepstudy
  m <- lme4::lmer(Reaction ~ Days + (1 | Subject), d)
  r <- lme4::lmer(Reaction ~ 1 + (1 | Subject), d)
  warnings <- capture_warnings(ans <- R2(m, r))
  expect_equal(warnings, c("mod updated with REML = F", "mod.r updated with REML = F"))
  expect_equal(ans[["R2_lik"]], R2_lik(update(m, REML = FALSE), update(r, REML = FALSE)))
  expect_equal(ans[["R2_resid"]], 1 - sigma(m)^2 / sigma(r)^2)
  expect_equal(ans[["R2_pred"]], 1 - var(resid(m)) / var(resid(r)))
  expect_true(lme4::isREML(m) && lme4::isREML(r))
})

test_that("likelihood ratios retain tiny improvements and reject undefined comparisons", {
  # Linearization is accurate here. Subtracting exp(x) from one loses all digits.
  tiny <- likelihood_r2(-1, -1 - 1e-12, 1e6)
  expect_gt(tiny, 0)
  expect_equal(tiny / (2 * ((1 + 1e-12) - 1) / 1e6), 1)
  for (bad in list(NA_real_, Inf, -Inf, numeric())) {
    expect_error(likelihood_r2(bad, -1, 10), "finite")
    expect_error(likelihood_r2(-1, bad, 10), "finite")
  }
  expect_error(likelihood_r2(-1, 0, 10, discrete = TRUE), "zero")
  expect_equal(likelihood_r2(-1, 0, 10), 1 - exp(0.2))
})

test_that("Gamma models need positive residual variation to estimate shape", {
  m <- glm(mpg ~ wt, data = mtcars, family = Gamma("log"))
  m$fitted.values <- mtcars$mpg
  expect_error(R2_lik(m), "perfect fit")
})

test_that("phyloglm signals either unconverged fit without an independence refit", {
  ex <- tree_example()
  m <- phylolm::phyloglm(z ~ x, data = ex$data, phy = ex$phy)
  m$convergence <- 1
  m$alphaWarn <- 0
  warnings <- capture_warnings(value <- R2_lik(m, m))
  expect_equal(value, 0)
  expect_equal(length(warnings), 2)
  expect_match(warnings[1], "Full model")
  expect_match(warnings[2], "Reduced model")
})

test_that("repeating binomial groups and pooling their trials have different likelihoods", {
  d <- transform(lme4::cbpp, w = 2 + as.numeric(period))
  m <- glm(cbind(incidence, size - incidence) ~ period, data = d, weights = w, family = binomial())
  repeated <- update(m, . ~ 1, data = d[nrow(d):1, ])
  pooled <- glm(incidence / size ~ 1, data = d, weights = w * size, family = binomial())
  expect_equal(unname(rev(fitted(repeated))), unname(fitted(pooled)))
  expect_false(isTRUE(all.equal(as.numeric(logLik(repeated)), as.numeric(logLik(pooled)))))
  expect_equal(R2(m, repeated), R2(m))
  expect_error(R2_lik(m, pooled), "grouping")
  expect_error(R2_lik(pooled, repeated), "grouping")
  expect_match(R2_diagnostics(m, pooled)$lik_status, "grouping")
  expect_message(ans <- R2(m, pooled), "grouping")
  expect_equal(ans, R2(m, repeated, lik = FALSE))
  expect_error(R2(m, update(pooled, weights = size), lik = FALSE), "trials")
  mixed <- lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd),
                       data = d, weights = w, family = binomial())
  expect_error(R2_lik(mixed, pooled), "grouping")
  expect_equal(R2_lik(mixed, repeated), R2_lik(mixed))
})
