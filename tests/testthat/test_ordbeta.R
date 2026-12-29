# Both pre- and post-ordbeta development versions report phyr 1.9.9.
skip_without_ordbeta <- function() {
  skip_if_not(exists("pglmm_family_ordbeta", envir = asNamespace("phyr"), inherits = FALSE),
              "phyr lacks the ordered beta family")
}

test_that("ordered beta moments include either endpoint and reduce to beta without endpoints", {
  eta <- seq(-3, 3, length.out = 12)
  mu <- plogis(eta)
  y <- seq(0, 1, length.out = length(mu))
  for (lo in c(-Inf, -1)) for (hi in c(1.5, Inf)) {
    m <- list(family = "ordbeta", cutzero = lo, cutone = hi, phi = 6, mu = mu)
    response <- function(x) {
      one <- plogis(x - hi)
      one + (plogis(x - lo) - one) * plogis(x)
    }
    h <- 1e-5
    D <- (response(eta + h) - response(eta - h)) / (2 * h)
    one <- plogis(eta - hi)
    second <- one + (plogis(eta - lo) - one) * (mu^2 + mu * (1 - mu) / 7)
    delta <- exp(mean(log((second - response(eta)^2) / D^2)))
    expect_equal(pglmm_sig2e(m, y, mu, "delta"), delta, tolerance = 1e-7)
    expect_equal(pglmm_sig2e(m, y, mu, "s2w"), var((y - response(eta)) / D), tolerance = 1e-7)
  }
  m$cutone <- m$cutzero
  expect_error(ordbeta_moments(m), "cutzero")
})

test_that("pglmm ordered beta scores use response means and an unscaled likelihood", {
  skip_without_ordbeta()
  d <- family_example()
  d$y <- ifelse(d$b < .15, 0, ifelse(d$b > .8, 1, d$b))
  full <- function(d) phyr::pglmm(y ~ x + (1 | site), data = d, family = "ordbeta", REML = FALSE)
  reduced <- function(d) phyr::pglmm(y ~ 1 + (1 | site), data = d, family = "ordbeta", REML = FALSE)
  m <- full(d)
  r <- reduced(d)
  expect_error(R2_lik(m), "Supply mod.r")
  expect_message(total <- R2(m), "Supply mod.r")
  expect_equal(names(total), c("R2_resid", "R2_pred"))
  expect_equal(R2_pred(m), 1 - var(d$y - fitted(m)) / var(d$y))
  expect_equal(R2_pred(m, r), 1 - var(d$y - fitted(m)) / var(d$y - fitted(r)))
  expected <- 1 - exp(2 * (r$logLik - m$logLik) / nrow(d))
  expect_equal(R2_lik(m, r), as.numeric(expected))
  expect_error(R2_resid(m, sigma2_d = "NS"), "s2w")
  expect_equal(R2_diagnostics(m, r)$resid_status, "available")
  expect_equal(R2_compare(m, list(same = m))$R2_resid, 0)
  v <- var(drop(m$X %*% m$B)) + sum(m$s2r)
  eta <- as.numeric(m$eta)
  mean_at <- function(x) plogis(x - m$cutone) * plogis(-x) + plogis(x - m$cutzero) * plogis(x)
  D <- (mean_at(eta + 1e-5) - mean_at(eta - 1e-5)) / 2e-5
  w <- var((d$y - fitted(m)) / D)
  expect_equal(R2_resid(m), v / (v + w), tolerance = 1e-7)
  s <- exp(mean(log(family(m)$variance(plogis(eta)) / D^2)))
  expect_equal(R2_resid(m, sigma2_d = "delta"), v / (v + s), tolerance = 1e-7)
  shifted <- m
  shifted$offset <- d$x
  expect_error(R2_pred(shifted), "varying offset")
  expect_error(R2_resid(shifted), "varying offset")
  boot <- R2_boot(m, r, nsim = 2, seed = 7, sigma2_d = "delta")
  d$y <- simulate(m, seed = 7, re.form = NA)[[1]]
  expect_true(any(d$y == 0) && any(d$y == 1))
  expect_equal(boot$draws[1, ], R2(full(d), reduced(d), sigma2_d = "delta"), tolerance = 1e-6)
})

test_that("ordered beta comparative predictions and refits follow tip labels", {
  skip_without_ordbeta()
  d <- family_example()
  set.seed(33)
  phy <- ape::rtree(nrow(d))
  rownames(d) <- sample(phy$tip.label)
  eta <- .6 * d$x + ape::rTraitCont(phy, sigma = .4)[rownames(d)]
  mu <- plogis(eta)
  u <- runif(nrow(d))
  d$y <- ifelse(u < plogis(-2 - eta), 0, ifelse(u > plogis(2 - eta), 1,
                  rbeta(nrow(d), mu * 8, (1 - mu) * 8)))
  fit <- function(f, data) phyr::pglmm_compare(f, data = data, phy = phy,
                                              family = "ordbeta", REML = FALSE)
  m <- fit(y ~ x, d)
  r <- fit(y ~ 1, d)
  expect_equal(R2_pred(m), 1 - var(d$y - fitted(m)[rownames(d)]) / var(d$y))
  expect_true(all(is.finite(R2(m, r, sigma2_d = "delta"))))
  boot <- R2_boot(m, r, nsim = 2, seed = 4)
  sim <- simulate(m, seed = 4, re.form = NA)
  d$y <- sim[rownames(d), 1]
  expect_equal(boot$draws[1, ], R2(fit(y ~ x, d), fit(y ~ 1, d)), tolerance = 1e-6)
})
