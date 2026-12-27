context("residual R2 for additional phyr families")

set.seed(107)
d <- data.frame(site = factor(rep(1:20, each = 8)), x = rnorm(160))
eta <- 0.6 * d$x + rnorm(20, sd = 0.7)[d$site]
p <- plogis(eta)
d$b <- rbeta(nrow(d), 8 * p, 8 * (1 - p))
d$n <- rep(3:10, 20)
d$k <- rbinom(nrow(d), d$n, d$b)

test_that("beta and beta-binomial residuals are on the logit scale", {
  skip_if_not(utils::packageVersion("phyr") >= "1.9.9")
  for (fam in c("beta", "betabinomial")) {
    beta <- fam == "beta"
    f <- if (beta) b ~ x + (1 | site) else cbind(k, n - k) ~ x + (1 | site)
    m <- phyr::pglmm(f, d, family = fam, REML = FALSE)
    r <- phyr::pglmm(update(f, . ~ . - x), d, family = fam, REML = FALSE)
    y <- if (beta) d$b else d$k / d$n
    mu <- as.vector(m$mu)
    v <- var(as.vector(m$X %*% m$B)) + sum(m$s2r)
    w <- var((y - mu) / (mu * (1 - mu)))
    expect_equal(R2_resid(m), v / (v + w))
    mult <- if (beta) 1 else (d$n + m$phi) / d$n
    delta <- exp(mean(log(mult / ((1 + m$phi) * mu * (1 - mu)))))
    expect_equal(R2_resid(m, sigma2_d = "delta"), v / (v + delta))
    expect_equal(names(suppressMessages(R2(m))), c("R2_resid", "R2_pred"))
    for (method in c("s2w", "delta")) {
      ans <- R2(m, r, sigma2_d = method)
      expect_equal(names(ans), c("R2_lik", "R2_resid", "R2_pred"))
      expect_equal(ans[["R2_resid"]], 1 - (1 - R2_resid(m, sigma2_d = method)) /
                     (1 - R2_resid(r, sigma2_d = method)))
      expect_equal(R2_resid(m, m, sigma2_d = method), 0)
    }
    expect_error(R2_resid(m, sigma2_d = "NS"), "s2w")
    expect_error(R2_lik(m), "Supply mod.r")
    if (!beta) {
      m$phi <- Inf
      delta <- exp(mean(log(1 / (d$n * mu * (1 - mu)))))
      expect_equal(R2_resid(m, sigma2_d = "delta"), v / (v + delta))
    }
  }
})

test_that("varying offsets require an explicit baseline for beta models", {
  skip_if_not(utils::packageVersion("phyr") >= "1.9.9")
  m <- phyr::pglmm(b ~ offset(x) + (1 | site), d, family = "beta", REML = FALSE)
  expect_error(R2_resid(m), "varying offset")
  expect_equal(R2_resid(m, m), 0)
  expect_error(R2_resid(lm(b ~ x, d), sigma2_d = "delta"), "unavailable")
})
