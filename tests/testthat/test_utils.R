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

test_that("partial R2 rejects models without a single residual sum of squares", {
  d <- lme4::sleepstudy
  m <- lme4::lmer(Reaction ~ Days + (1 | Subject), d, REML = FALSE)
  g <- glm(am ~ wt, data = mtcars, family = binomial())
  for (fun in list(partialR2, partialR2adj)) {
    expect_error(fun(m, mod.r = lm(Reaction ~ 1, d)), "lm()", fixed = TRUE)
    expect_error(fun(lm(Reaction ~ Days, d), mod.r = m), "lm()", fixed = TRUE)
    expect_error(fun(g, mod.r = update(g, . ~ 1)), "lm()", fixed = TRUE)
  }
})

test_that("partial R2 uses weighted sums of squares and accepts the reduced model second", {
  m <- lm(mpg ~ wt + hp, data = mtcars, weights = cyl)
  r <- update(m, . ~ wt)
  expect_equal(partialR2(m, r), 1 - sum(mtcars$cyl * resid(m)^2) / sum(mtcars$cyl * resid(r)^2))
  expect_equal(partialR2adj(m, r), partialR2adj(m, mod.r = r))
})
