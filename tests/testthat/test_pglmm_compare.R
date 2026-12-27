test_that("R2s of pglmm_compare models of each family", {
  ex <- community_example()
  dc <- ex$data
  phy <- ex$phy
  for (f in c("g", "b", "cbind(k, nk)", "y")) {
    fam <- switch(f, g = "gaussian", y = "poisson", "binomial")
    m <- suppressMessages(phyr::pglmm_compare(as.formula(paste(f, "~ x")), family = fam, data = dc, phy = phy, REML = FALSE))
    r <- suppressMessages(R2(m))
    expected <- c("R2_resid", "R2_pred")
    if (fam == "gaussian" || identical(m$method, "Laplace")) expected <- c("R2_lik", expected)
    expect_equal(names(r), expected)
    expect_true(all(is.finite(r) & r < 1))
    # the default reduced model
    m0 <- suppressMessages(pglmm_null_model(m))
    expect_equal(r, suppressMessages(R2(m, m0)))
  }
})

test_that("the random effect variance of pglmm_compare models is that of the standardized covariance matrix", {
  ex <- community_example()
  dc <- ex$data
  phy <- ex$phy
  m <- suppressMessages(phyr::pglmm_compare(y ~ x, family = "poisson", data = dc, phy = phy, REML = FALSE))
  V <- ape::vcv(m$phy)[rownames(dc), rownames(dc)]
  Vs <- V / exp(as.numeric(determinant(V)$modulus) / nrow(V))
  s2 <- m$s2n
  expected <- exp(mean(log(s2[1] * diag(Vs)))) + sum(s2[names(s2) == "1|obs"])
  expect_equal(pglmm_compare_ranef_var(m), expected)
})

test_that("pglmm_compare uses only the fixed part for the predictor variance", {
  ex <- community_example()
  dc <- ex$data
  phy <- ex$phy
  m <- suppressMessages(phyr::pglmm_compare(b ~ x, data = dc, family = "binomial", phy = phy, REML = FALSE))
  v <- var(as.vector(m$X %*% m$B)) + pglmm_compare_ranef_var(m)
  expect_equal(R2_resid(m, sigma2_d = "NS"), v / (v + pi^2 / 3))
})

test_that("reduced models must use compatible responses, families and trials", {
  ex <- community_example()
  dc <- ex$data
  phy <- ex$phy
  n <- nrow(dc)
  m <- suppressMessages(phyr::pglmm_compare(cbind(k, nk) ~ x, data = dc, family = "binomial", phy = phy, REML = FALSE))
  r <- glm(cbind(k, nk) ~ 1, data = dc, family = binomial())
  expect_equal(suppressMessages(R2(m, r)), suppressMessages(R2(m)))
  other <- dc
  rownames(other)[1] <- "unknown"
  expect_error(R2_pred(m, glm(cbind(k, nk) ~ 1, data = other, family = binomial())),
               "same observations")
  expect_error(R2_resid(m, glm(y ~ 1, data = dc, family = poisson())), "family")
  expect_error(R2_pred(m, glm(cbind(k, nk) ~ 1, data = dc[-1, ], family = binomial())), "observations")
  expect_error(R2_pred(m, glm(cbind(nk, k) ~ 1, data = dc, family = binomial())), "response")
  expect_error(R2_resid(m, glm(cbind(2*k, 2*nk) ~ 1, data = dc, family = binomial())), "trials")
  expect_equal(R2_pred(m, glm(cbind(k, nk) ~ 1, data = dc[n:1, ], family = binomial())), R2_pred(m))
})

test_that("R2_lik rejects working and restricted likelihoods in either model", {
  ex <- community_example()
  dc <- ex$data
  phy <- ex$phy
  m <- suppressMessages(phyr::pglmm_compare(g ~ x, data = dc, phy = phy, REML = FALSE))
  r <- m
  r$REML <- TRUE
  expect_error(R2_lik(m, r), "REML = FALSE")
  expect_message(expect_warning(ans <- R2(r), "fitted with REML"), "REML = FALSE")
  expect_equal(names(ans), c("R2_resid", "R2_pred"))
  r$bayes <- TRUE
  expect_error(R2_lik(m, r), "bayes")
  m$family <- "poisson"
  m$method <- "PQL"
  expect_error(R2_lik(m), "PQL")
})

test_that("Gaussian comparative R2 uses the fitted covariance in tip order", {
  skip_if_not("standardize_cov" %in% names(formals(phyr::pglmm_compare)))
  ex <- tree_example()
  d <- ex$data
  d$y <- d$y + rnorm(nrow(d), sd = 0.12)
  m <- phyr::pglmm_compare(y ~ x, data = d, phy = ex$phy, REML = FALSE,
                            standardize_cov = "diag")
  tips <- rownames(m$X)
  y <- d[tips, "y"]
  r <- y - drop(m$X %*% m$B)
  # Build the standardized covariance from the original tree, independently
  # of how a particular phyr version stores the fitted tree.
  C <- ape::vcv(ex$phy)[tips, tips]
  scale <- 1 / mean(diag(C))
  V <- as.numeric(m$s2n[1]) * scale * C
  A <- V + diag(as.numeric(m$s2resid), nrow(V))
  expected <- 1 - var(tip_errors(A, r)) / var(y)
  conditional <- 1 - var(drop(r - V %*% solve(A, r))) / var(y)
  expect_equal(R2_pred(m), expected, tolerance = 1e-6)
  expect_equal(R2_pred(m, gaussian.pred = "nearest_node"), conditional, tolerance = 1e-6)
  expect_equal(R2_compare(m, list(total = NULL), gaussian.pred = "nearest_node")$R2_pred,
               conditional, tolerance = 1e-6)
  scaled <- m$s2resid + m$s2n[1] * scale * sum(ex$phy$edge.length) / length(y)
  expected <- unname(1 - scaled / mean((y - mean(y))^2))
  expect_equal(R2_resid(m), expected)
  legacy <- m
  legacy$phy <- ex$phy
  expect_equal(R2_resid(legacy), expected)
  expect_equal(R2_resid(m, legacy), 0)
})
