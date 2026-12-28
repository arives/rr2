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

test_that("bootstrap restores RNG state on errors and reproduces a single measure", {
  m <- lm(mpg ~ wt, mtcars)
  set.seed(10)
  state <- .Random.seed
  fail <- function(...) {
    runif(1)
    stop("refit failed")
  }
  expect_error(R2_boot(m, nsim = 2, seed = 22, bootstrap = fail), "refit failed")
  expect_identical(.Random.seed, state)
  one <- function() R2_boot(m, nsim = 5, seed = 22, lik = FALSE, resid = FALSE)
  b <- one()
  expect_identical(b, one())
  expect_identical(.Random.seed, state)
  expect_equal(dim(b$draws), c(5L, 1L))
  expect_equal(b$intervals$measure, "R2_pred")
  expect_equal(b$intervals$estimate, R2_pred(m))
  expect_equal(b$intervals$used, 5)
})

test_that("a seeded bootstrap leaves an initially absent random seed absent", {
  local({
    key <- ".Random.seed"
    saved <- get0(key, envir = .GlobalEnv, inherits = FALSE)
    if (!is.null(saved)) {
      on.exit(assign(key, saved, envir = .GlobalEnv))
      rm(list = key, envir = .GlobalEnv)
    }
    R2_boot(lm(mpg ~ wt, mtcars), nsim = 2, seed = 5)
    expect_false(exists(key, envir = .GlobalEnv, inherits = FALSE))
  })
})

test_that("bootstrap rejects invalid options, unavailable statistics and malformed refits", {
  m <- lm(mpg ~ wt, mtcars)
  r <- lm(mpg ~ 1, mtcars)
  for (bad in list(NA, Inf, -1, 2.5, c(3, 4))) {
    expect_error(R2_boot(m, nsim = bad), "nsim")
  }
  for (bad in list(NA, Inf, 0, 1, c(.5, .9))) {
    expect_error(R2_boot(m, level = bad), "level")
  }
  expect_error(R2_boot(m, nsim = 2, bootstrap = TRUE), "function")
  expect_error(R2_boot(lm(rep(0, 5) ~ 1), nsim = 2, lik = FALSE), "finite estimates")
  expect_error(R2_boot(m, r, nsim = 2, bootstrap = function(...) list(m, NULL)), "baseline")
  expect_error(R2_boot(m, nsim = 2, bootstrap = function(...) list(m, r)), "baseline")
  expect_error(R2_boot(m, r, nsim = 2, bootstrap = function(...) list(m, lm(hp ~ 1, mtcars))),
               "same response")
})

test_that("non-finite estimates are excluded and one draw gives no limits", {
  m <- lm(mpg ~ wt, mtcars)
  zero <- lm(rep(0, 32) ~ 1)
  k <- 0
  draw <- function(...) {
    k <<- k + 1
    if (k == 1) return(list(m, NULL))
    list(zero, NULL)
  }
  expect_warning(b <- R2_boot(m, nsim = 2, lik = FALSE, bootstrap = draw), "1 of 2")
  expect_equal(b$intervals$used, c(1, 1))
  expect_true(all(is.na(b$intervals$lower)) && all(is.na(b$intervals$upper)))
  expect_match(b$failures[2], "non-finite")
  expect_true(all(is.na(b$draws[2, ])))
})

test_that("an optimizer failure in either fit invalidates the replicate", {
  m <- glm(am ~ wt, data = mtcars, family = binomial())
  r <- update(m, . ~ 1)
  r$converged <- FALSE
  expect_error(R2_boot(m, update(m, . ~ 1), nsim = 2, bootstrap = function(...) list(m, r)),
               "GLM did not converge")
  lmm <- lme4::lmer(Reaction ~ Days + (1 | Subject), lme4::sleepstudy, REML = FALSE)
  lmm@optinfo$conv$opt <- 1L
  expect_error(check_refit(lmm), "Mixed model did not converge")
  expect_error(check_refit(structure(list(convcode = 1), class = "communityPGLMM")), "pglmm")
  expect_error(check_refit(structure(list(convergence = 1), class = "phyloglm")), "phyloglm")
  ex <- tree_example()
  fit <- binaryPGLMM(z ~ x, ex$data, ex$phy, maxit.pql = 1)
  expect_error(check_refit(fit), "binaryPGLMM")
})

test_that("a non-finite prediction estimate preserves other measures in that draw", {
  d <- data.frame(y = 1:8, x = rep(1:2, 4))
  m <- lm(y ~ x, d)
  r <- lm(y ~ 1, d)
  # Residuals are all one, so their sum of squares is positive but variance is zero.
  flat <- lm(y ~ 0 + offset(y - 1), d)
  k <- 0
  draw <- function(...) {
    k <<- k + 1
    list(m, if (k == 1) flat else r)
  }
  expect_warning(b <- R2_boot(m, r, nsim = 3, bootstrap = draw), "1 of 3")
  expect_equal(b$intervals$used, c(3, 3, 2))
  expect_equal(b$draws[1, 1:2], R2(m, flat, pred = FALSE))
  expect_true(is.na(b$draws[1, "R2_pred"]))
  expect_match(b$failures[1], "R2_pred")
})

test_that("the expected ML refit of a REML lmer fit is not recorded for each draw", {
  m <- lme4::lmer(Reaction ~ Days + (1 | Subject), lme4::sleepstudy)
  w <- testthat::capture_warnings(b <- R2_boot(m, nsim = 3, seed = 2))
  expect_length(w, 1)
  expect_match(w, "mod updated")
  expect_true(all(is.na(b$warnings)))
  expect_equal(b$intervals$used, rep(3, 3))
})
