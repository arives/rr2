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
