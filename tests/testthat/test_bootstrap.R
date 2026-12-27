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

test_that("bootstrap preserves offsets, omitted rows and binomial group sizes", {
  d <- mtcars
  d$wt[5] <- NA
  m <- lm(mpg ~ wt + offset(hp), d, weights = cyl, na.action = na.exclude)
  b <- R2_boot(m, nsim = 3, seed = 7)
  y <- simulate(lm(mpg ~ wt + offset(hp), d, weights = cyl), seed = 7)[[1]]
  expect_equal(b$draws[1, ], R2(lm(y ~ wt + offset(hp), d[-5, ], weights = cyl)))
  d <- lme4::cbpp
  g <- glm(cbind(incidence, size - incidence) ~ period, data = d, family = binomial())
  p <- glm(incidence / size ~ 1, data = d, weights = size, family = binomial())
  expect_equal(R2_boot(g, p, nsim = 5, seed = 2)$draws, R2_boot(g, nsim = 5, seed = 2)$draws)
})

test_that("mixed model simulation draws new random effects for each paired refit", {
  d <- lme4::sleepstudy
  m <- lme4::lmer(Reaction ~ Days + (1 | Subject), d, REML = FALSE)
  r <- lm(Reaction ~ Days, d)
  b <- R2_boot(m, r, nsim = 3, seed = 1)
  y <- simulate(m, seed = 1, re.form = NA)[[1]]
  expect_equal(b$draws[1, ], R2(lme4::refit(m, y), lm(y ~ Days, d)))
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
