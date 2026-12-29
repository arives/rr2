test_that("Gaussian glmmTMB matches lmer and accounts for dispersion covariates", {
  skip_if_not_installed("glmmTMB")
  d <- lme4::sleepstudy
  m <- glmmTMB::glmmTMB(Reaction ~ Days + (Days | Subject), data = d)
  l <- lme4::lmer(Reaction ~ Days + (Days | Subject), d, REML = FALSE)
  expect_equal(R2(m), R2(l), tolerance = 1e-4)
  expect_equal(R2(m, lm(Reaction ~ 1, d)), R2(l), tolerance = 1e-4)
  g <- glmmTMB::glmmTMB(Reaction ~ Days + (1 | Subject), data = d, dispformula = ~ Days)
  expect_equal(R2_resid(g), 1 - mean(predict(g, type = "disp")^2) / mean((d$Reaction - mean(d$Reaction))^2),
               tolerance = 1e-5)
  r <- glmmTMB::glmmTMB(Reaction ~ Days + (1 | Subject), data = d, REML = TRUE)
  expect_error(R2_lik(m, r), "REML")
  expect_equal(R2_diagnostics(r)$method, "REML")
  expect_message(b <- R2(r), "REML")
  expect_equal(names(b), c("R2_resid", "R2_pred"))
})

test_that("glmmTMB counts use discrete likelihoods and correlated slope variances", {
  skip_if_not_installed("glmmTMB")
  d <- family_example()
  m <- glmmTMB::glmmTMB(counts ~ x + (x | site), data = d, family = poisson())
  r <- glm(counts ~ 1, data = d, family = poisson())
  X <- model.matrix(~ x, d)
  G <- glmmTMB::VarCorr(m)$cond[[1]]
  v <- var(predict(m, type = "link", re.form = NA)) + mean(diag(X %*% G %*% t(X)))
  w <- var((d$counts - fitted(m)) / fitted(m))
  ll <- as.numeric(logLik(m))
  ll0 <- as.numeric(logLik(r))
  expect_equal(R2_resid(m), v / (v + w))
  expect_equal(R2_lik(m, r), (1 - exp(2 * (ll0 - ll) / nrow(d))) / (1 - exp(2 * ll0 / nrow(d))))
  expect_equal(R2(m), R2(m, r), tolerance = 1e-6)
  expect_equal(R2_compare(m, list(same = m), diagnostics = TRUE)$R2_pred, 0)
  expect_error(R2(m, glm(counts ~ 1, data = d, family = poisson("sqrt"))), "family and link")
  expect_error(R2(m, glm(nb ~ 1, data = d, family = poisson())), "same response")
})

test_that("glmmTMB zero inflation and offsets affect predictions and working residuals", {
  skip_if_not_installed("glmmTMB")
  d <- family_example(TRUE)
  d$o <- log(d$n)
  d$x[6] <- NA
  m <- glmmTMB::glmmTMB(counts ~ x + (1 | site), data = d, family = poisson(),
                         offset = o, ziformula = ~ 1, na.action = na.exclude)
  d <- d[-6, ]
  r <- glmmTMB::glmmTMB(counts ~ offset(o), data = d, family = poisson(), ziformula = ~ 1)
  mu <- na.omit(predict(m, type = "conditional")) * (1 - na.omit(predict(m, type = "zprob")))
  v <- var(na.omit(predict(m, type = "link", re.form = NA))) + glmmTMB::VarCorr(m)$cond[[1]][1, 1]
  w <- var(d$counts / mu)
  w0 <- var(d$counts / fitted(r))
  expect_equal(R2_pred(m, r), 1 - var(d$counts - mu) / var(d$counts - fitted(r)))
  expect_equal(R2_resid(m, r), 1 - (w / (v + w)) / (w0 / (var(d$o) + w0)))
  expect_equal(R2(m), R2(m, r), tolerance = 1e-5)
  f <- glmmTMB::glmmTMB(counts ~ x + offset(o) + (1 | site), data = d, family = poisson(),
                         ziformula = ~ x)
  expect_error(R2_resid(m, f), "constant zero inflation")
  expect_message(ans <- R2(f, r), "constant zero inflation")
  expect_equal(names(ans), c("R2_lik", "R2_pred"))
  expect_match(R2_diagnostics(f)$resid_status, "constant zero inflation")
})

test_that("glmmTMB grouped responses are proportions with matched trial counts", {
  skip_if_not_installed("glmmTMB")
  d <- family_example()
  for (fam in list(binomial(), glmmTMB::betabinomial())) {
    m <- glmmTMB::glmmTMB(cbind(k, n-k) ~ x + (1 | site), data = d, family = fam)
    r <- glmmTMB::glmmTMB(k/n ~ 1, data = d[nrow(d):1, ], weights = n, family = fam)
    expect_equal(R2(m), R2(m, r), tolerance = 1e-5)
    expect_equal(R2_pred(m), 1 - var(d$k / d$n - fitted(m)) / var(d$k / d$n))
    mu <- fitted(m)
    w <- var((d$k / d$n - mu) / (mu * (1 - mu)))
    v <- var(predict(m, type = "link", re.form = NA)) + glmmTMB::VarCorr(m)$cond[[1]][1, 1]
    expect_equal(R2_resid(m), v / (v + w))
    if (fam$family == "binomial") {
      expect_equal(R2_resid(m, sigma2_d = "NS"), v / (v + pi^2 / 3))
      expect_error(R2(m, glm(k/n ~ 1, weights = 2*n, family = binomial(), data = d)), "trials")
    }
  }
})

test_that("glmmTMB fits support both negative binomial parameterizations, beta and Gamma", {
  skip_if_not_installed("glmmTMB")
  d <- family_example()
  for (fam in list(glmmTMB::nbinom1(), glmmTMB::nbinom2(), glmmTMB::beta_family(), Gamma("log"))) {
    f <- if (fam$family %in% c("beta", "Gamma")) b ~ x + (1 | site) else nb ~ x + (1 | site)
    m <- glmmTMB::glmmTMB(f, data = d, family = fam)
    ans <- R2(m)
    expect_true(all(is.finite(ans)) && length(ans) == 3)
    expect_equal(unname(R2(m, m)), rep(0, 3))
    if (fam$family == "nbinom2") expect_equal(ans, R2(m, MASS::glm.nb(nb ~ 1, data = d)), tolerance = 1e-5)
    if (fam$family == "Gamma") expect_equal(ans, R2(m, glm(b ~ 1, data = d, family = fam)), tolerance = 1e-5)
  }
})

test_that("a constant nbinom12 baseline has just one estimable shape", {
  skip_if_not_installed("glmmTMB")
  skip_if_not("nbinom12" %in% getNamespaceExports("glmmTMB"))
  set.seed(25)
  d <- data.frame(x = runif(500, -1, 1))
  mu <- exp(1 + 2 * d$x)
  d$nb <- rnbinom(nrow(d), mu = mu, size = mu / (1.5 + mu / 6))
  m <- glmmTMB::glmmTMB(nb ~ x, data = d, family = glmmTMB::nbinom12())
  r <- MASS::glm.nb(nb ~ 1, data = d)
  expect_equal(as.numeric(logLik(null_model(m))), as.numeric(logLik(r)), tolerance = 1e-6)
  ll <- as.numeric(logLik(m))
  ll0 <- as.numeric(logLik(r))
  expect_equal(R2_lik(m), (1 - exp(2 * (ll0 - ll) / nrow(d))) / (1 - exp(2 * ll0 / nrow(d))),
               tolerance = 1e-6)
})

test_that("glmmTMB retains offsets in the dispersion and zero-inflation components", {
  skip_if_not_installed("glmmTMB")
  d <- family_example(TRUE)
  d$o <- log(d$n)
  z <- glmmTMB::glmmTMB(counts ~ x + (1 | site), data = d, family = poisson(),
                         ziformula = ~ 1 + offset(o))
  r <- glmmTMB::glmmTMB(counts ~ 1, data = d, family = poisson(), ziformula = ~ 1 + offset(o))
  expect_equal(R2_pred(z), R2_pred(z, r))
  expect_equal(R2_lik(z), R2_lik(z, r))
  expect_error(R2_resid(z), "constant zero inflation")
  g <- glmmTMB::glmmTMB(b ~ x + (1 | site), data = d, dispformula = ~ 1 + offset(o))
  r <- glmmTMB::glmmTMB(b ~ 1, data = d, dispformula = ~ 1 + offset(o))
  expect_equal(R2(g), R2(g, r), tolerance = 1e-5)
  expect_equal(R2_diagnostics(r)$method, "ML")
  expect_error(R2(g, list()), "mod.r")
  expect_error(R2_resid(z, sigma2_d = "NS"), "constant zero inflation")
})

test_that("glmmTMB checks the requested family, link and likelihood method", {
  skip_if_not_installed("glmmTMB")
  d <- family_example()
  m <- glmmTMB::glmmTMB(counts ~ x + (1 | site), data = d, family = poisson())
  expect_error(R2_resid(m, sigma2_d = "NS"), "s2w")
  m$modelInfo$priors <- list("prior")
  expect_error(R2_lik(m), "priors")
  m$modelInfo$family <- gaussian("log")
  expect_error(R2_resid(m), "identity")
  m$modelInfo$family <- inverse.gaussian()
  expect_error(R2(m), "Unsupported glmmTMB family")
})

test_that("Gaussian precision and likelihood weights only support prediction together", {
  skip_if_not_installed("glmmTMB")
  for (w in list(rep(2, 32), mtcars$cyl)) {
    d <- transform(mtcars, weight = w)
    m <- glmmTMB::glmmTMB(mpg ~ wt, data = d, weights = weight)
    for (r in list(lm(mpg ~ wt, d, weights = weight), glm(mpg ~ wt, data = d, weights = weight))) {
      expect_error(R2_lik(m, r), "precision weights")
      expect_error(R2_resid(m, r), "precision weights")
      expect_match(R2_diagnostics(m, r)$lik_status, "precision weights")
      expect_message(a <- R2_compare(m, list(same = r)), "precision weights")
      expect_true(is.na(a$R2_lik) && is.na(a$R2_resid))
      expect_equal(a$R2_pred, 0, tolerance = 1e-5)
    }
    expect_equal(R2(m), R2(m, update(m, . ~ 1)), tolerance = 1e-5)
  }
})

test_that("diagnostics include random effects in zero inflation", {
  skip_if_not_installed("glmmTMB")
  set.seed(49)
  d <- data.frame(g = factor(rep(1:30, each = 20)), x = rnorm(600))
  d$y <- rpois(600, exp(.5 + d$x * .3)) * rbinom(600, 1, plogis(rnorm(30, sd = 2)[d$g]))
  m <- glmmTMB::glmmTMB(y ~ x, ziformula = ~ 1 + (1 | g), data = d, family = poisson())
  expect_equal(R2_diagnostics(m)$method, "Laplace")
})

test_that("a failed automatic likelihood baseline retains implicit scores", {
  skip_if_not_installed("glmmTMB")
  m <- glmmTMB::glmmTMB(cyl ~ wt, data = mtcars, family = poisson())
  failed <- null_model(m)
  failed$sdr$pdHess <- FALSE
  score <- calculate_r2
  baseline <- automatic_baseline
  environment(baseline) <- list2env(list(null_model = function(mod) failed), parent = environment(baseline))
  environment(score) <- list2env(list(automatic_baseline = baseline), parent = environment(score))
  expect_message(ans <- score(m, NULL, rep(TRUE, 3)), "Hessian")
  expect_equal(ans, R2(m, lik = FALSE))
  expect_error(score(m, NULL, c(TRUE, FALSE, FALSE), strict = TRUE), "Hessian")
  gaussian_fit <- glmmTMB::glmmTMB(mpg ~ wt, data = mtcars)
  failed <- null_model(gaussian_fit)
  failed$sdr$pdHess <- FALSE
  expect_message(pred <- score(gaussian_fit, NULL, rep(TRUE, 3)), "R2_lik, R2_resid")
  expect_equal(pred, c(R2_pred = R2_pred(gaussian_fit)))
})
