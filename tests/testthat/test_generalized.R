test_that("binomial working residuals use proportions in both models", {
  d <- lme4::cbpp
  m <- glm(cbind(incidence, size - incidence) ~ period, family = binomial("probit"), data = d)
  r <- glm(cbind(incidence, size - incidence) ~ I(period == 1), family = binomial("probit"), data = d)
  expect_equal(R2_resid(m, m), 0)
  expect_equal(R2_resid(m, r), 1 - (1 - R2_resid(m)) / (1 - R2_resid(r)))
  expect_equal(R2(m), R2(m, update(m, . ~ 1)))
  p <- glm(incidence / size ~ period, weights = size, family = binomial("probit"), data = d)
  expect_equal(R2(m), R2(p))
})

test_that("GLMM residual R2 accounts for the design of the random slopes", {
  d <- lme4::cbpp
  d$x <- as.numeric(d$period)
  m <- lme4::glmer(cbind(incidence, size - incidence) ~ x + (0 + x | herd),
                   family = binomial(), data = d)
  v <- var(as.vector(model.matrix(m) %*% lme4::fixef(m))) +
    mean(d$x^2) * lme4::VarCorr(m)[[1]][1, 1]
  expect_equal(R2_resid(m, sigma2_d = "NS"), v / (v + pi^2 / 3))
  expect_equal(R2_resid(m, m), 0)
})

test_that("binomial residual scales use the requested link and variance convention", {
  m <- glm(am ~ wt, data = mtcars, family = binomial())
  v <- var(predict(m))
  w <- var(resid(m, type = "working"))
  expect_equal(R2_resid(m), v / (v + w))
  expect_equal(R2_resid(m, sigma2_d = "NS"), v / (v + pi^2 / 3))
  expect_equal(R2_resid(m, sigma2_d = "rNS"), v / (v + 0.8768809 * pi^2 / 3))
  p <- update(m, family = binomial("probit"))
  expect_equal(R2_resid(p, sigma2_d = "NS"), var(predict(p)) / (1 + var(predict(p))))
  expect_error(R2_resid(p, sigma2_d = "rNS"), "s2w")
  expect_error(R2_resid(update(m, family = binomial("cloglog")), sigma2_d = "NS"), "s2w")
  expect_error(R2_resid(m, sigma2_d = "delta"), "unavailable")
})

test_that("a Poisson square-root link uses its own working derivative", {
  m <- glm(cyl ~ wt, data = mtcars, family = poisson("sqrt"))
  eta <- predict(m)
  errors <- (mtcars$cyl - eta^2) / (2 * eta)
  expect_equal(R2_resid(m), var(eta) / (var(eta) + var(errors)))
})

test_that("factors and numeric binomial outcomes compare in either position", {
  d <- transform(mtcars, response = factor(am, labels = c("auto", "manual")))
  m <- glm(response ~ wt, data = d, family = binomial())
  r <- glm(am ~ 1, data = d, family = binomial())
  expect_equal(R2(m, r), R2(update(m, am ~ wt)))
  expect_equal(R2(m), R2(m, r))
  expect_error(R2(m, update(r, I(1 - am) ~ 1)), "same response")
})

test_that("GLMM predictor variance includes the offset and fixed effects only", {
  d <- lme4::cbpp
  d$o <- log(d$size) / 3
  m <- lme4::glmer(cbind(incidence, size - incidence) ~ period + offset(o) + (1 | herd),
                   data = d, family = binomial())
  r <- glm(cbind(incidence, size - incidence) ~ 1 + offset(o), data = d, family = binomial())
  vf <- var(predict(m, re.form = NA)) + lme4::VarCorr(m)$herd[1, 1]
  vr <- var(predict(r))
  expect_equal(R2_resid(m, sigma2_d = "NS"), 1 - (vr + pi^2 / 3) / (vf + pi^2 / 3))
  expect_equal(R2(m), R2(m, r))
  expect_equal(R2_pred(m), 1 - var(d$incidence / d$size - fitted(m)) /
                 var(d$incidence / d$size - fitted(r)))
})
