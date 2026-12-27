test_that("R2_lik of pglmm models is that of the same glmer model", {
  skip_if_not(utils::packageVersion("phyr") >= "1.4.0")
  set.seed(1)
  d <- expand.grid(sp = paste0("s", 1:20), site = paste0("site", 1:8), stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  e <- 0.5 * d$x + rnorm(20, sd = 0.6)[as.integer(factor(d$sp))] + rnorm(8, sd = 0.4)[as.integer(factor(d$site))]
  d$b <- rbinom(nrow(d), 1, plogis(e))
  m <- suppressMessages(phyr::pglmm(b ~ x + (1 | sp) + (1 | site), d, family = "binomial", REML = FALSE, add.obs.re = FALSE))
  g <- suppressMessages(lme4::glmer(b ~ x + (1 | sp) + (1 | site), d, family = "binomial"))
  expect_equal(R2_lik(m), R2_lik(g), tolerance = 1e-5)
})

test_that("Gaussian community models use the same residual variance as lmer", {
  d <- community_example()$data
  m <- suppressMessages(phyr::pglmm(g ~ x + (1 | site), d, REML = FALSE))
  m0 <- suppressMessages(phyr::pglmm(g ~ 1 + (1 | site), d, REML = FALSE))
  g <- suppressMessages(lme4::lmer(g ~ x + (1 | site), d, REML = FALSE))
  expect_equal(R2_resid(m), R2_resid(g), tolerance = 1e-4)
  expect_equal(R2_resid(m, m0), unname(1 - m$s2resid / m0$s2resid))
  expect_equal(R2_resid(m, m), 0)
  expect_equal(names(R2(m)), c("R2_lik", "R2_resid", "R2_pred"))
  expect_equal(R2(m, lik = FALSE, pred = FALSE), c(R2_resid = R2_resid(m)))
})

test_that("community residual R2 includes the fixed and random variances once", {
  d <- community_example()$data
  m <- suppressMessages(phyr::pglmm(y ~ x + (1 | site), d, family = "poisson", REML = FALSE))
  v <- var(as.vector(m$X %*% m$B)) + sum(m$s2r, m$s2n)
  w <- var((d$y - as.vector(m$mu)) / as.vector(m$mu))
  expect_equal(R2_resid(m), v / (v + w))
  expect_equal(R2_resid(m, m), 0)
  m0 <- glm(y ~ x, d, family = poisson())
  expect_equal(R2_resid(m, m0), 1 - (1 - R2_resid(m)) / (1 - R2_resid(m0)))
})

test_that("pglmm null models retain offsets, prior weights and binomial links", {
  skip_if_not("weights" %in% names(formals(phyr::pglmm)))
  d <- transform(community_example()$data, w = rep(1:3, 20), o = x / 3)
  m <- suppressMessages(phyr::pglmm(y ~ x + offset(o) + (1 | site), d, weights = w, family = "poisson", REML = FALSE))
  r <- glm(y ~ 1 + offset(o), data = d, weights = w, family = poisson())
  expect_equal(R2(m), R2(m, r))
  expect_equal(R2_pred(m), 1 - var(d$y - as.vector(m$mu)) / var(d$y - fitted(r)))
  expect_error(R2_lik(m, glm(y ~ 1, data = d, family = poisson())), "weights")
  d$trials <- 4
  d$p <- d$k / 4
  for (link in c("probit", "cloglog")) {
    m <- suppressMessages(phyr::pglmm(p ~ x + (1 | site), d, weights = trials,
                       family = binomial(link), REML = FALSE))
    r <- glm(cbind(k, nk) ~ 1, data = d, family = binomial(link))
    expect_equal(R2(m), R2(m, r))
    expect_equal(pglmm_response(m), d$p)
    expect_equal(family(pglmm_null_model(m))$link, link)
    expect_equal(glm_sig2e(d$p, fitted(r), "binomial", link, "s2w"),
                 var(resid(r, type = "working")))
  }
})

test_that("Gamma likelihood R2 is invariant to changes in the response units", {
  skip_if_not(utils::packageVersion("phyr") >= "1.4.0")
  d <- transform(community_example()$data, y = exp(g / 2))
  fit <- function(d) suppressMessages(phyr::pglmm(y ~ x + (1 | site), d, family = "Gamma", REML = FALSE))
  m <- fit(d)
  r <- glm(y ~ 1, data = d, family = Gamma(link = "log"))
  a <- MASS::gamma.shape(r)$alpha
  ll <- sum(dgamma(d$y, shape = a, rate = a / fitted(r), log = TRUE))
  expect_equal(R2_lik(m), as.numeric(1 - exp(2 * (ll - m$logLik) / nrow(d))), tolerance = 1e-6)
  d$y <- d$y / 100
  expect_equal(R2_lik(m), R2_lik(fit(d)), tolerance = 1e-5)
})

test_that("zero-inflated predictions use the response mean", {
  skip_if_not(utils::packageVersion("phyr") >= "1.9.9")
  d <- community_example()$data
  d$y[seq(1, nrow(d), 3)] <- 0
  m <- suppressMessages(phyr::pglmm(y ~ x + (1 | site), d, family = "zeroinflated.poisson",
                     add.obs.re = FALSE, REML = FALSE))
  expected <- 1 - var(d$y - (1 - m$zi) * as.vector(m$mu)) / var(d$y)
  expect_equal(R2_pred(m), expected)
  expect_equal(suppressMessages(R2(m)), c(R2_resid = R2_resid(m), R2_pred = expected))
  expect_equal(R2_lik(m, m), 0)
})

test_that("known sampling variances allow likelihood and prediction comparisons", {
  skip_if_not("samp_var" %in% names(formals(phyr::pglmm)))
  set.seed(55)
  d <- data.frame(study = factor(rep(1:20, each = 5)), x = rnorm(100), vi = runif(100, 0.04, 0.25))
  d$y <- 0.7 * d$x + rnorm(20)[d$study] + rnorm(100, sd = sqrt(0.4 + d$vi))
  for (res in c(TRUE, FALSE)) {
    m <- phyr::pglmm(y ~ x + (1 | study), data = d, samp_var = vi, add.obs.re = res, REML = FALSE)
    r <- phyr::pglmm(y ~ 1 + (1 | study), data = d, samp_var = vi, add.obs.re = res, REML = FALSE)
    expect_error(R2_resid(m, r), "phyr::pglmm_heterogeneity")
    expect_message(ans <- R2(m, r), "phyr::pglmm_heterogeneity")
    expect_equal(names(ans), c("R2_lik", "R2_pred"))
    r$samp_var[1] <- 2 * r$samp_var[1]
    expect_error(R2_lik(m, r), "sampling variances")
  }
})
