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
