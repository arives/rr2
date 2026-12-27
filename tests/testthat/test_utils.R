test_that("inverse logits agree with the logistic CDF, including at extremes", {
  x <- c(-Inf, -1000, -10, 0, 10, 1000, Inf, NA_real_)
  expect_equal(inv.logit(x), plogis(x))
  expect_equal(inv.logit(matrix(x, 2)), plogis(matrix(x, 2)))
})

test_that("partial R2 compares residual sums of squares and permits negative values", {
  m <- lm(mpg ~ wt + hp, data = mtcars)
  r <- lm(mpg ~ wt, data = mtcars)
  expected <- 1 - sum(resid(m)^2) / sum(resid(r)^2)
  expect_equal(partialR2(m, r), expected)
  expect_equal(partialR2(m, m), 0)
  expect_equal(partialR2(r, m), 1 - 1 / (1 - expected))
  expect_equal(partialR2adj(m, 20, r, 25)$R2.adj, 1 - (1 - expected) * 25 / 20)
})

test_that("adjusted partial R2 uses the residual degrees of freedom", {
  full <- lm(mpg ~ disp + wt, data = mtcars)
  reduced <- lm(mpg ~ disp, data = mtcars)
  r <- partialR2adj(full, mod.r = reduced)
  expect_equal(r$R2, partialR2(full, reduced))
  expect_equal(r$R2.adj, 1 - sigma(full)^2 / sigma(reduced)^2)
})
