context("testing R2s of phyr::pglmm and phyr::pglmm_compare models")

q <- function(expr) suppressWarnings(suppressMessages(expr))

set.seed(4)
n <- 60
phy <- ape::rcoal(n, tip.label = paste0("t", 1:n))
C <- ape::vcv(phy)
x <- rnorm(n)
u <- as.vector(t(chol(C / max(C))) %*% rnorm(n, sd = 0.7))
dc <- data.frame(x = x, g = 0.5 * x + u + rnorm(n, sd = 0.5), b = rbinom(n, 1, plogis(0.5 * x + u)),
                 k = rbinom(n, 4, plogis(0.5 * x + u)), y = rpois(n, exp(0.5 + 0.5 * x + u)),
                 row.names = phy$tip.label)
dc$nk <- 4 - dc$k

test_that("R2s of pglmm_compare models of each family", {
  for (f in c("g", "b", "cbind(k, nk)", "y")) {
    fam <- switch(f, g = "gaussian", y = "poisson", "binomial")
    m <- q(phyr::pglmm_compare(as.formula(paste(f, "~ x")), family = fam, data = dc, phy = phy, REML = FALSE))
    r <- q(R2(m))
    expect_equal(names(r), c("R2_lik", "R2_resid", "R2_pred"))
    expect_true(all(is.finite(r) & r < 1))
    # the default reduced model
    m0 <- q(pglmm_null_model(m))
    expect_equal(r, q(R2(m, m0)))
  }
})

test_that("the random effect variance of pglmm_compare models is that of the standardized covariance matrix", {
  m <- q(phyr::pglmm_compare(y ~ x, family = "poisson", data = dc, phy = phy, REML = FALSE))
  V <- ape::vcv(m$phy)[rownames(dc), rownames(dc)]
  Vs <- V / exp(as.numeric(determinant(V)$modulus) / nrow(V))
  s2 <- m$s2n
  expected <- exp(mean(log(s2[1] * diag(Vs)))) + sum(s2[names(s2) == "1|obs"])
  expect_equal(pglmm_compare_ranef_var(m), expected)
})

test_that("R2_lik of pglmm models is that of the same glmer model", {
  skip_if_not(utils::packageVersion("phyr") >= "1.4.0")
  set.seed(1)
  d <- expand.grid(sp = paste0("s", 1:20), site = paste0("site", 1:8), stringsAsFactors = FALSE)
  d$x <- rnorm(nrow(d))
  e <- 0.5 * d$x + rnorm(20, sd = 0.6)[as.integer(factor(d$sp))] + rnorm(8, sd = 0.4)[as.integer(factor(d$site))]
  d$b <- rbinom(nrow(d), 1, plogis(e))
  m <- q(phyr::pglmm(b ~ x + (1 | sp) + (1 | site), d, family = "binomial", REML = FALSE, add.obs.re = FALSE))
  g <- q(lme4::glmer(b ~ x + (1 | sp) + (1 | site), d, family = "binomial"))
  expect_equal(R2_lik(m), R2_lik(g), tolerance = 1e-5)
})

test_that("Gaussian community models use the same residual variance as lmer", {
  d <- transform(dc, site = factor(rep(1:10, each = 6)))
  m <- q(phyr::pglmm(g ~ x + (1 | site), d, REML = FALSE))
  m0 <- q(phyr::pglmm(g ~ 1 + (1 | site), d, REML = FALSE))
  g <- q(lme4::lmer(g ~ x + (1 | site), d, REML = FALSE))
  expect_equal(R2_resid(m), R2_resid(g), tolerance = 1e-4)
  expect_equal(R2_resid(m, m0), unname(1 - m$s2resid / m0$s2resid))
  expect_equal(R2_resid(m, m), 0)
  expect_equal(names(R2(m)), c("R2_lik", "R2_resid", "R2_pred"))
  expect_equal(R2(m, lik = FALSE, pred = FALSE), c(R2_resid = R2_resid(m)))
})

test_that("community residual R2 includes the fixed and random variances once", {
  d <- transform(dc, site = factor(rep(1:10, each = 6)))
  m <- q(phyr::pglmm(y ~ x + (1 | site), d, family = "poisson", REML = FALSE))
  v <- var(as.vector(m$X %*% m$B)) + sum(m$s2r, m$s2n)
  w <- var((d$y - as.vector(m$mu)) / as.vector(m$mu))
  expect_equal(R2_resid(m), v / (v + w))
  expect_equal(R2_resid(m, m), 0)
  m0 <- glm(y ~ x, d, family = poisson())
  expect_equal(R2_resid(m, m0), 1 - (1 - R2_resid(m)) / (1 - R2_resid(m0)))
})

test_that("community variance matches slopes, nested terms and covariance scales by name", {
  x <- c(1, 2, 3)
  m <- list(s2r = c("1|a" = 4, "x|a" = 9), s2n = c("1|obs" = 2),
            random.effects = list("1|obs" = list(diag(3)), "x|a" = list(x, 1:3, NULL),
                                  "1|a" = list(1, 1:3, NULL)),
            scale_factors = c("1|obs" = 1, "x|a" = 2, "1|a" = 2),
            spatial = list(cor = c("1+x|a" = -0.5)))
  expect_equal(pglmm_ranef_var(m), 2 + 2 * mean(4 + 9 * x^2 - 6 * x))
  m$spatial <- m$scale_factors <- NULL
  m$random.effects[["x|a"]][[3]] <- diag(2, 3)
  expect_equal(pglmm_ranef_var(m), 2 + 4 + 18 * mean(x^2))
})

test_that("pglmm_compare uses only the fixed part for the predictor variance", {
  m <- q(phyr::pglmm_compare(b ~ x, data = dc, family = "binomial", phy = phy, REML = FALSE))
  v <- var(as.vector(m$X %*% m$B)) + pglmm_compare_ranef_var(m)
  expect_equal(R2_resid(m, sigma2_d = "NS"), v / (v + pi^2 / 3))
})
