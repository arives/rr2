test_that("paired bootstrap agrees with manually refitting the same responses", {
  m <- lm(mpg ~ wt + hp, mtcars)
  r <- lm(mpg ~ hp, mtcars[32:1, ])
  set.seed(25)
  state <- .Random.seed
  b <- R2_boot(m, r, nsim = 12, level = 0.9, seed = 7)
  expect_identical(.Random.seed, state)
  expect_equal(b$intervals$estimate, unname(R2(m, r)))
  ys <- simulate(m, nsim = 12, seed = 7)
  manual <- vapply(ys, function(y) {
    R2(lm(y ~ wt + hp, mtcars), lm(y ~ hp, mtcars))
  }, numeric(3))
  expect_equal(unname(b$draws), unname(t(manual)))
  expect_equal(b$intervals$lower, unname(apply(manual, 1, quantile, 0.05)))
  expect_equal(b$intervals$upper, unname(apply(manual, 1, quantile, 0.95)))
  expect_equal(R2_boot(m, nsim = 4, seed = 7, lik = FALSE)$intervals$measure,
               c("R2_resid", "R2_pred"))
})

test_that("bootstrap preserves failed replicates and reports warnings", {
  m <- lm(mpg ~ wt, data = mtcars)
  k <- 0
  custom <- function(mod, mod.r) {
    k <<- k + 1
    if (k == 1) stop("failed fit")
    if (k == 2) warning("near boundary")
    list(mod, mod.r)
  }
  expect_warning(b <- R2_boot(m, nsim = 4, bootstrap = custom), "1 of 4")
  expect_true(all(is.na(b$draws[1, ])))
  expect_true(all(b$intervals$used == 3))
  expect_equal(b$failures[1], "failed fit")
  expect_equal(b$warnings[2], "near boundary")
  expect_error(R2_boot(m, nsim = 1), "nsim")
  expect_error(R2_boot(m, level = 1), "level")
  expect_error(R2_boot(m, nsim = 2, bootstrap = function(...) stop("failed")), "All bootstrap")
})
