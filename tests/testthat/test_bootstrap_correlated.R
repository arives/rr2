test_that("PGLS bootstrap draws use the fitted tree covariance and matched tips", {
  set.seed(42)
  phy <- ape::rtree(35)
  d <- data.frame(x = rnorm(35), y = rnorm(35), row.names = sample(phy$tip.label))
  m <- phylolm::phylolm(y ~ x, d, phy)
  r <- lm(y ~ x, d)
  set.seed(1)
  y <- fitted(m) + as.vector(crossprod(chol(m$sigma2 * ape::vcv(phy)), rnorm(35)))
  b <- R2_boot(m, r, phy = phy, nsim = 3, seed = 1)
  d$y <- y[rownames(d)]
  expect_equal(b$draws[1, ], R2(phylolm::phylolm(y ~ x, d, phy), lm(y ~ x, d), phy))
  expect_match(R2_diagnostics(m)$pred_status, "phy")
})

test_that("grouped GLS bootstrap keeps weights, correlation blocks and row order", {
  set.seed(93)
  d <- as.data.frame(nlme::Orthodont)
  d <- d[sample(nrow(d)), ]
  m <- nlme::gls(distance ~ age, d, method = "ML",
                 correlation = nlme::corAR1(form = ~ 1 | Subject),
                 weights = nlme::varFixed(~ age))
  blocks <- nlme::corMatrix(m$modelStruct$corStruct)
  y <- fitted(m)
  set.seed(12)
  for (g in names(blocks)) {
    idx <- which(d$Subject == g)
    y[idx] <- y[idx] + m$sigma * sqrt(d$age[idx]) *
      as.vector(crossprod(chol(blocks[[g]]), rnorm(length(idx))))
  }
  b <- R2_boot(m, nsim = 3, seed = 12, resid = FALSE)
  d$distance <- y
  expect_equal(b$draws[1, ], R2(update(m, data = d), resid = FALSE))
})

test_that("phylogenetic binary simulators retain the original tip labels", {
  ex <- tree_example()
  phy <- ex$phy
  d <- ex$data
  for (m in list(phylolm::phyloglm(z ~ x, d, phy), binaryPGLMM(z ~ x, d, phy))) {
    set.seed(10)
    pair <- paired_refits(m, glm(z ~ 1, data = d, family = binomial()), phy)()
    expect_equal(fit_rows(pair[[1]]), phy$tip.label)
    expect_silent(validate_pair(pair[[1]], pair[[2]]))
  }
})

test_that("GLS simulation covers independent and single-block residuals", {
  d <- mtcars
  m <- nlme::gls(mpg ~ wt, d, method = "ML")
  set.seed(81)
  y <- rnorm(nrow(d), fitted(m), sigma(m))
  b <- R2_boot(m, nsim = 2, seed = 81, resid = FALSE)
  expect_equal(b$draws[1, ], R2(lm(y ~ wt, d), resid = FALSE))
  rho <- 0.3
  g <- update(m, correlation = nlme::corAR1(rho, fixed = TRUE))
  V <- rho^abs(outer(seq_len(nrow(d)), seq_len(nrow(d)), "-"))
  set.seed(42)
  expected <- fitted(g) + sigma(g) * drop(crossprod(chol(V), rnorm(nrow(d))))
  set.seed(42)
  expect_equal(response_generator(g, NULL)(), as.numeric(expected))
})

test_that("GLS refits stop if the original rows or predictors have changed", {
  d <- mtcars
  m <- nlme::gls(mpg ~ wt, d, method = "ML")
  d$wt[3] <- 99
  expect_error(R2_boot(m, nsim = 2, resid = FALSE), "predictors have changed")
  d <- d[-1, ]
  expect_error(R2_boot(m, nsim = 2, resid = FALSE), "original GLS data")
})

test_that("intercept-only phyloglm simulations retain tip order", {
  ex <- tree_example()
  m <- phylolm::phyloglm(z ~ 1, ex$data, ex$phy)
  set.seed(7)
  y <- phylolm::rbinTrait(phy = ex$phy, beta = m$coefficients, alpha = m$alpha)
  set.seed(7)
  expect_equal(response_generator(m, ex$phy)(), as.numeric(y[rownames(m$X)]))
  m$X[, 1] <- ex$data[rownames(m$X), "x"]
  expect_error(response_generator(m, ex$phy), "non-intercept")
})

test_that("paired bootstrap requires identifiable matching observations", {
  ex <- tree_example()
  m <- phylolm::phylolm(y ~ x, ex$data, ex$phy)
  r <- lm(y ~ 1, ex$data)
  expect_error(paired_refits(m, lm(mpg ~ 1, mtcars), ex$phy), "Cannot align")
  rownames(m$X) <- NULL
  expect_equal(fit_rows(m), names(m$y))
  other <- m
  names(m$y) <- NULL
  expect_error(paired_refits(other, m, ex$phy), "Row names")
  expect_error(paired_refits(m, r, ex$phy), "Row names")
  expect_error(paired_refits(m, NULL, ex$phy), "Row names")
})

test_that("likelihood-only simulations check the fitted tree in both positions", {
  ex <- tree_example()
  wrong <- ex$phy
  wrong$tip.label <- rev(wrong$tip.label)
  m <- phylolm::phylolm(y ~ x, ex$data, ex$phy)
  r <- phylolm::phylolm(y ~ 1, ex$data, wrong)
  boot <- function(tree, reduced = NULL) {
    R2_boot(m, reduced, phy = tree, nsim = 2, seed = 7, resid = FALSE, pred = FALSE)
  }
  expect_no_warning(boot(ex$phy))
  for (warnings in list(capture_warnings(boot(wrong)), capture_warnings(boot(ex$phy, r)))) {
    expect_equal(length(warnings), 1L)
    expect_match(warnings[1], "does not reproduce")
  }
  expect_no_warning(R2_boot(m, nsim = 2, resid = FALSE, pred = FALSE,
                            bootstrap = function(...) list(m, NULL)))
})
