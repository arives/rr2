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
    expected <- c("R2_resid", "R2_pred")
    if (fam == "gaussian" || identical(m$method, "Laplace")) expected <- c("R2_lik", expected)
    expect_equal(names(r), expected)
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

test_that("reduced models must use compatible responses, families and trials", {
  m <- q(phyr::pglmm_compare(cbind(k, nk) ~ x, data = dc, family = "binomial", phy = phy, REML = FALSE))
  r <- glm(cbind(k, nk) ~ 1, data = dc, family = binomial())
  expect_equal(q(R2(m, r)), q(R2(m)))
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
  m <- q(phyr::pglmm_compare(g ~ x, data = dc, phy = phy, REML = FALSE))
  r <- m
  r$REML <- TRUE
  expect_error(R2_lik(m, r), "REML = FALSE")
  expect_message(ans <- suppressWarnings(R2(r)), "REML = FALSE")
  expect_equal(names(ans), c("R2_resid", "R2_pred"))
  r$bayes <- TRUE
  expect_error(R2_lik(m, r), "bayes")
  m$family <- "poisson"
  m$method <- "PQL"
  expect_error(R2_lik(m), "PQL")
})

test_that("pglmm null models retain offsets, prior weights and binomial links", {
  skip_if_not("weights" %in% names(formals(phyr::pglmm)))
  d <- transform(dc, site = factor(rep(1:10, each = 6)), w = rep(1:3, 20), o = x / 3)
  m <- q(phyr::pglmm(y ~ x + offset(o) + (1 | site), d, weights = w, family = "poisson", REML = FALSE))
  r <- glm(y ~ 1 + offset(o), data = d, weights = w, family = poisson())
  expect_equal(R2(m), R2(m, r))
  expect_equal(R2_pred(m), 1 - var(d$y - as.vector(m$mu)) / var(d$y - fitted(r)))
  expect_error(R2_lik(m, glm(y ~ 1, data = d, family = poisson())), "weights")
  d$trials <- 4
  d$p <- d$k / 4
  for (link in c("probit", "cloglog")) {
    m <- q(phyr::pglmm(p ~ x + (1 | site), d, weights = trials,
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
  d <- transform(dc, site = factor(rep(1:10, each = 6)), y = exp(g / 2))
  fit <- function(d) q(phyr::pglmm(y ~ x + (1 | site), d, family = "Gamma", REML = FALSE))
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
  d <- transform(dc, site = factor(rep(1:10, each = 6)))
  d$y[seq(1, n, 3)] <- 0
  m <- q(phyr::pglmm(y ~ x + (1 | site), d, family = "zeroinflated.poisson",
                     add.obs.re = FALSE, REML = FALSE))
  expected <- 1 - var(d$y - (1 - m$zi) * as.vector(m$mu)) / var(d$y)
  expect_equal(R2_pred(m), expected)
  expect_equal(q(R2(m)), c(R2_resid = R2_resid(m), R2_pred = expected))
  expect_equal(R2_lik(m, m), 0)
})

test_that("sparse Bayesian summaries support slopes, fitted means and offsets", {
  # The relevant fields of an INLA fit, without requiring INLA.
  d <- data.frame(x = c(-1, 0, 2, 3), y = c(2, 1, 3, 8), o = log(1:4))
  m <- structure(list(bayes = TRUE, bayes_sparse = list(method = "precision"),
                      family = "poisson", formula = y ~ x + offset(o), data = d,
                      Y = d$y, X = model.matrix(~ x, d), B = c(0.1, 0.2),
                      mu = data.frame(mean = c(1, 1.5, 3.5, 7)),
                      random.effects = list("x|sp" = NULL, "1|obs" = NULL),
                      re_terms = list("x|sp" = list(lhs = "x")),
                      s2r = c("x|sp" = 0.5), s2n = c("1|obs" = 0.1),
                      scale_factors = c("x|sp" = 1, "1|obs" = 1)),
                 class = "communityPGLMM")
  r <- glm(y ~ 1 + offset(o), family = poisson(), data = d)
  expect_equal(pglmm_ranef_var(m), 0.5 * mean(d$x^2) + 0.1)
  expect_equal(R2_pred(m), 1 - var(d$y - m$mu$mean) / var(d$y - fitted(r)))
  expect_equal(q(R2(m)), q(R2(m, r)))
  expect_equal(q(R2(m, m)), c(R2_resid = 0, R2_pred = 0))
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
