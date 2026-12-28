test_that("binomial working residuals use proportions in both models", {
  d <- lme4::cbpp
  m <- glm(cbind(incidence, size - incidence) ~ period, family = binomial("probit"), data = d)
  r <- glm(cbind(incidence, size - incidence) ~ I(period == 1), family = binomial("probit"), data = d)
  expect_equal(R2_resid(m, m), 0)
  expect_equal(R2_resid(m, r), 1 - (1 - R2_resid(m)) / (1 - R2_resid(r)))
  expect_equal(R2(m), R2(m, update(m, . ~ 1)))
  p <- glm(incidence / size ~ period, weights = size, family = binomial("probit"), data = d)
  expect_equal(R2(m), R2(p))
})

test_that("GLMM residual R2 accounts for the design of the random slopes", {
  d <- lme4::cbpp
  d$x <- as.numeric(d$period)
  m <- lme4::glmer(cbind(incidence, size - incidence) ~ x + (0 + x | herd),
                   family = binomial(), data = d)
  v <- var(as.vector(model.matrix(m) %*% lme4::fixef(m))) +
    mean(d$x^2) * lme4::VarCorr(m)[[1]][1, 1]
  expect_equal(R2_resid(m, sigma2_d = "NS"), v / (v + pi^2 / 3))
  expect_equal(R2_resid(m, m), 0)
})

test_that("binomial residual scales use the requested link and variance convention", {
  m <- glm(am ~ wt, data = mtcars, family = binomial())
  v <- var(predict(m))
  w <- var(resid(m, type = "working"))
  expect_equal(R2_resid(m), v / (v + w))
  expect_equal(R2_resid(m, sigma2_d = "NS"), v / (v + pi^2 / 3))
  expect_equal(R2_resid(m, sigma2_d = "rNS"), v / (v + 0.8768809 * pi^2 / 3))
  p <- update(m, family = binomial("probit"))
  expect_equal(R2_resid(p, sigma2_d = "NS"), var(predict(p)) / (1 + var(predict(p))))
  expect_error(R2_resid(p, sigma2_d = "rNS"), "s2w")
  expect_error(R2_resid(update(m, family = binomial("cloglog")), sigma2_d = "NS"), "s2w")
  expect_error(R2_resid(m, sigma2_d = "delta"), "unavailable")
})

test_that("a Poisson square-root link uses its own working derivative", {
  m <- glm(cyl ~ wt, data = mtcars, family = poisson("sqrt"))
  eta <- predict(m)
  errors <- (mtcars$cyl - eta^2) / (2 * eta)
  expect_equal(R2_resid(m), var(eta) / (var(eta) + var(errors)))
})

test_that("factors and numeric binomial outcomes compare in either position", {
  d <- transform(mtcars, response = factor(am, labels = c("auto", "manual")))
  m <- glm(response ~ wt, data = d, family = binomial())
  r <- glm(am ~ 1, data = d, family = binomial())
  expect_equal(R2(m, r), R2(update(m, am ~ wt)))
  expect_equal(R2(m), R2(m, r))
  expect_error(R2(m, update(r, I(1 - am) ~ 1)), "same response")
})

test_that("GLMM predictor variance includes the offset and fixed effects only", {
  d <- lme4::cbpp
  d$o <- log(d$size) / 3
  m <- lme4::glmer(cbind(incidence, size - incidence) ~ period + offset(o) + (1 | herd),
                   data = d, family = binomial())
  r <- glm(cbind(incidence, size - incidence) ~ 1 + offset(o), data = d, family = binomial())
  vf <- var(predict(m, re.form = NA)) + lme4::VarCorr(m)$herd[1, 1]
  vr <- var(predict(r))
  expect_equal(R2_resid(m, sigma2_d = "NS"), 1 - (vr + pi^2 / 3) / (vf + pi^2 / 3))
  expect_equal(R2(m), R2(m, r))
  expect_equal(R2_pred(m), 1 - var(d$incidence / d$size - fitted(m)) /
                 var(d$incidence / d$size - fitted(r)))
})

test_that("glm.nb estimates a separate shape for each likelihood and refit", {
  set.seed(231)
  d <- data.frame(x = rnorm(160), o = runif(160, 0, .4), w = rep(1:2, 80))
  d$y <- rnbinom(160, mu = exp(1 + d$o + .6 * d$x), size = 2)
  m <- MASS::glm.nb(y ~ x + offset(o), data = d, weights = w)
  r <- MASS::glm.nb(y ~ offset(o), data = d, weights = w)
  expect_equal(R2(m), R2(m, r))
  expect_equal(R2_diagnostics(m)$reduced_model, "glm.nb")
  ll <- function(f) sum(d$w * dnbinom(d$y, size = f$theta, mu = fitted(f), log = TRUE))
  expect_equal(R2_lik(m), (1 - exp(2 * (ll(r) - ll(m)) / nrow(d))) /
                 (1 - exp(2 * ll(r) / nrow(d))))
  fraction <- function(f) 1 / (1 + var(predict(f)) / var(resid(f, type = "working")))
  expect_equal(R2_resid(m), 1 - fraction(m) / fraction(r))
  expect_equal(R2_pred(m), 1 - var(d$y - fitted(m)) / var(d$y - fitted(r)))
  expect_equal(R2_compare(m, list(same = m))$R2_lik, 0)
  expect_error(R2(m, glm(y ~ x, d, family = poisson())), "negbin")
  f <- MASS::glm.nb(y ~ x, data = d, link = sqrt)
  expect_error(R2(m, f), "family and link")
  expect_equal(R2(f), R2(f, MASS::glm.nb(y ~ 1, data = d, link = sqrt)))
  b <- R2_boot(f, nsim = 2, seed = 31)
  d$y <- simulate(f, seed = 31)[[1]]
  expect_equal(b$draws[1, ], R2(MASS::glm.nb(y ~ x, data = d, link = sqrt)))
})

test_that("Gamma residual R2 uses the fitted derivative and random effects", {
  for (link in c("inverse", "log", "identity")) {
    m <- glm(mpg ~ wt, mtcars, family = Gamma(link))
    v <- var(predict(m))
    expect_equal(R2_resid(m), v / (v + var(resid(m, type = "working"))))
    expect_equal(R2_resid(m, m), 0)
    expect_error(R2_resid(m, sigma2_d = "NS"), "s2w")
  }
  g <- lme4::glmer(Reaction ~ Days + (1 | Subject), data = lme4::sleepstudy,
                   family = Gamma("log"))
  v <- var(predict(g, re.form = NA)) + lme4::VarCorr(g)$Subject[1, 1]
  expect_equal(R2_resid(g), v / (v + var(resid(g, type = "working"))))
})

test_that("factor responses with several levels match the 0/1 coding used by glm", {
  set.seed(31)
  d <- data.frame(x = rnorm(200), g = factor(rep(1:20, 10)))
  d$b <- rbinom(200, 1, plogis(d$x + rnorm(20)[d$g]))
  d$f <- factor(ifelse(d$b == 0, "a", sample(c("b", "c"), 200, TRUE)))
  m <- glm(f ~ x, data = d, family = binomial())
  b <- glm(b ~ x, data = d, family = binomial())
  expect_equal(R2(m), R2(b))
  expect_equal(R2(m, b), c(R2_lik = 0, R2_resid = 0, R2_pred = 0))
  m <- lme4::glmer(f ~ x + (1 | g), data = d, family = binomial())
  b <- lme4::glmer(b ~ x + (1 | g), data = d, family = binomial())
  expect_equal(R2(m), R2(b), tolerance = 1e-6)
  y <- response_generator(m)()
  expect_setequal(y, 0:1)
})

test_that("alternative binomial scales are rejected for every other family", {
  expect_error(R2_resid(glm(gear ~ wt, data = mtcars, family = poisson()), sigma2_d = "NS"), "s2w")
  expect_error(R2_resid(glm(mpg ~ wt, data = mtcars, family = Gamma("log")), sigma2_d = "rNS"), "s2w")
})

test_that("glmer.nb fits with their own theta can be compared", {
  set.seed(3)
  d <- data.frame(x = rnorm(200), g = factor(rep(1:20, 10)))
  d$y <- rnbinom(200, mu = exp(0.8 * d$x + rnorm(20, sd = 0.5)[d$g]), size = 1.5)
  m <- lme4::glmer.nb(y ~ x + (1 | g), data = d)
  r <- lme4::glmer.nb(y ~ 1 + (1 | g), data = d)
  g <- MASS::glm.nb(y ~ x, data = d)
  expect_false(family(m)$family == family(r)$family)
  # Discrete correction of Nagelkerke with the two fitted likelihoods.
  target <- function(r) {
    -expm1(-2 * as.numeric(logLik(m) - logLik(r)) / 200) / -expm1(2 * as.numeric(logLik(r)) / 200)
  }
  for (reduced in list(r, g)) {
    expect_equal(R2_lik(m, reduced), target(reduced))
    v <- function(f) var(d$y - as.vector(fitted(f)))
    expect_equal(R2_pred(m, reduced), 1 - v(m) / v(reduced))
  }
  p <- lme4::glmer(y ~ 1 + (1 | g), data = d, family = poisson())
  expect_error(R2(m, p), "family and link")
  # A theta fixed by the user is part of the family, not an estimate.
  f <- function(theta) glm(y ~ x, data = d, family = MASS::negative.binomial(theta))
  expect_error(R2(f(1), f(2)), "family and link")
})

test_that("the automatic glmer.nb baseline estimates its own theta with a warning", {
  set.seed(3)
  d <- data.frame(x = rnorm(200), g = factor(rep(1:20, 10)), o = runif(200))
  d$y <- rnbinom(200, mu = exp(d$o + 0.8 * d$x + rnorm(20, sd = 0.5)[d$g]), size = 1.5)
  m <- lme4::glmer.nb(y ~ x + offset(o) + (1 | g), data = d)
  r <- MASS::glm.nb(y ~ offset(o), data = d)
  fixed <- glm(y ~ offset(o), data = d, family = family(m))
  expect_warning(a <- R2_lik(m), "estimates its own theta")
  expect_equal(a, R2_lik(m, r))
  expect_warning(b <- R2_lik(m, fixed), "keeps it fixed")
  expect_lt(a, b)
  expect_warning(expect_error(R2_boot(m, fixed, nsim = 2, resid = FALSE), "Estimate theta"),
                 "keeps it fixed")
  expect_warning(expect_message(b <- R2(m), "R2_resid"), "estimates its own theta")
  expect_equal(b[["R2_pred"]], R2_pred(m, r))
  expect_no_warning(R2_lik(m, r))
  expect_equal(R2_diagnostics(m)$reduced_model, "glm.nb")
  w <- capture_warnings(z <- R2_boot(m, nsim = 2, seed = 8, resid = FALSE))
  expect_equal(sum(grepl("own theta", w)), 1)
  expect_false(any(grepl("own theta", z$warnings)))
  p <- lme4::glmer(y ~ x + (1 | g), data = d, family = poisson())
  expect_no_warning(R2_lik(p))
})

test_that("fixed-shape negative binomial fits retain their numerical theta", {
  set.seed(3)
  d <- data.frame(x = rnorm(200), g = factor(rep(1:20, 10)))
  d$y <- rnbinom(200, mu = exp(0.8 * d$x + rnorm(20, sd = 0.5)[d$g]), size = 1.5)
  m <- lme4::glmer(y ~ x + (1 | g), data = d, family = MASS::negative.binomial(30))
  ref <- function(theta) glm(y ~ 1, data = d, family = MASS::negative.binomial(theta))
  expect_no_warning(a <- R2_lik(m))
  expect_equal(a, R2_lik(m, ref(30)))
  expect_gt(a, 0)
  expect_equal(R2_diagnostics(m)$reduced_model, "glm")
  expect_error(R2_lik(m, ref(0.01)), "theta")
  expect_error(R2_diagnostics(m, MASS::glm.nb(y ~ 1, data = d)), "theta")
  expect_error(R2_lik(ref(1.00001), ref(1.00002)), "theta")
  expect_equal(nb_theta(response_refitter(m)(d$y)), 30)
  expect_equal(R2_boot(m, nsim = 2, seed = 1, resid = FALSE)$draws,
               R2_boot(m, ref(30), nsim = 2, seed = 1, resid = FALSE)$draws)
})

test_that("a reduced fit from update() of glmer.nb gives a warning about its fixed theta", {
  set.seed(3)
  d <- data.frame(x = rnorm(200), g = factor(rep(1:20, 10)))
  d$y <- rnbinom(200, mu = exp(0.8 * d$x + rnorm(20, sd = 0.5)[d$g]), size = 1.5)
  m <- lme4::glmer.nb(y ~ x + (1 | g), data = d)
  r <- update(m, . ~ . - x)
  expect_equal(nb_theta(r), nb_theta(m))
  expect_warning(a <- R2_lik(m, r), "Fit mod.r with lme4::glmer.nb")
  expect_no_warning(b <- R2_lik(m, lme4::glmer.nb(y ~ 1 + (1 | g), data = d)))
  expect_gt(a, b)
  w <- capture_warnings(R2_compare(m, list(x = r), diagnostics = TRUE))
  expect_equal(sum(grepl("keeps it fixed", w)), 1)
  z <- suppressWarnings(R2_boot(m, r, nsim = 2, resid = FALSE,
                                bootstrap = function(...) list(m, r)))
  expect_true(all(is.na(z$warnings)))
  # Both shapes were fixed by the user, so nothing is estimated in one only.
  f <- lme4::glmer(y ~ x + (1 | g), data = d, family = MASS::negative.binomial(2))
  g <- suppressWarnings(update(f, . ~ . - x)) # lme4 convergence check
  expect_no_warning(R2_lik(f, g))
})
