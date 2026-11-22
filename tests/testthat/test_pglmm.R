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
