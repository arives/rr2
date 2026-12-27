test_that("comparisons require the same responses, observations and weights", {
  m <- lm(mpg ~ wt, mtcars)
  r <- lm(mpg ~ 1, mtcars)
  expect_equal(R2(m, lm(mpg ~ 1, mtcars[32:1, ])), R2(m, r))
  for (fun in list(R2_lik, R2_resid, R2_pred, partialR2, partialR2adj)) {
    expect_error(fun(m, mod.r = lm(hp ~ 1, mtcars)), "same response")
    expect_error(fun(m, mod.r = lm(mpg ~ 1, mtcars[-1, ])), "same observations")
    expect_error(fun(m, mod.r = lm(mpg ~ 1, mtcars, weights = cyl)), "same weights")
  }
  d <- mtcars
  rownames(d) <- NULL
  expect_error(R2(m, lm(mpg ~ 1, d)), "same observations")
  expect_error(R2(m, NA), "mod.r")
})

test_that("binomial trials match across response encodings", {
  d <- lme4::cbpp
  m <- glm(cbind(incidence, size - incidence) ~ period, family = binomial(), data = d)
  r <- glm(incidence / size ~ 1, weights = size, family = binomial(), data = d)
  expect_equal(R2(m, r), R2(m))
  expect_error(R2(m, update(r, weights = 2 * size)), "trials")
})

test_that("GLS comparisons use the retained rows with na.exclude", {
  d <- mtcars
  d$wt[3] <- NA
  m <- nlme::gls(mpg ~ wt, d, na.action = na.exclude, method = "ML")
  expect_equal(R2_pred(m), R2_pred(m, lm(mpg ~ 1, d[-3, ])))
  expect_error(R2_pred(m, lm(mpg ~ 1, d)), "same observations")
})

test_that("zero weights and empty binomial groups are excluded from all measures", {
  d <- mtcars
  d$w <- c(0, rep(1, nrow(d) - 1))
  d$mpg[1] <- 999
  expect_equal(R2(lm(mpg ~ wt, d, weights = w)), R2(lm(mpg ~ wt, d[-1, ])))
  m <- glm(am ~ wt, data = d, weights = w, family = binomial())
  expect_equal(R2(m), R2(glm(am ~ wt, data = d[-1, ], family = binomial())))
  d <- lme4::cbpp
  d$size[1] <- d$incidence[1] <- 0
  m <- glm(cbind(incidence, size - incidence) ~ period, family = binomial(), data = d)
  expect_equal(R2(m), R2(update(m, data = d[-1, ])))
})

test_that("lmerTest fits retain lme4 results in either comparison position", {
  skip_if_not_installed("lmerTest")
  d <- lme4::sleepstudy
  m <- lmerTest::lmer(Reaction ~ Days + (1 | Subject), d, REML = FALSE)
  r <- lmerTest::lmer(Reaction ~ 1 + (1 | Subject), d, REML = FALSE)
  f <- lme4::lmer(Reaction ~ Days + (1 | Subject), d, REML = FALSE)
  g <- lme4::lmer(Reaction ~ 1 + (1 | Subject), d, REML = FALSE)
  expect_equal(R2(m), R2(f))
  expect_equal(R2(m, r), R2(f, g))
})

test_that("null models preserve offsets and weights on the rows used", {
  d <- mtcars
  d$disp[3] <- NA
  m <- lm(mpg ~ disp + offset(wt), data = d, weights = cyl, na.action = na.exclude)
  r <- lm(mpg ~ offset(wt), data = d[-3, ], weights = cyl)
  expect_equal(R2(m), R2(m, r))
  m <- glm(cyl ~ disp + offset(log(wt)), data = d, weights = gear,
           family = poisson(), na.action = na.exclude)
  r <- glm(cyl ~ offset(log(wt)), data = d[-3, ], weights = gear, family = poisson())
  expect_equal(R2(m), R2(m, r))
})

test_that("invalid reduced LMMs are rejected by each method", {
  m <- lme4::lmer(Reaction ~ Days + (1 | Subject), lme4::sleepstudy, REML = FALSE)
  for (fun in list(R2_lik, R2_pred, R2_resid)) {
    expect_error(fun(m, glm(mpg ~ wt, mtcars, family = gaussian())), "mod.r")
  }
})
