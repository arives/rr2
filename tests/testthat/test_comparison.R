test_that("comparisons require the same responses, observations and weights", {
  m <- lm(mpg ~ wt, mtcars)
  r <- lm(mpg ~ 1, mtcars)
  expect_equal(R2(m, lm(mpg ~ 1, mtcars[32:1, ])), R2(m, r))
  for (fun in list(R2_lik, R2_resid, R2_pred, partialR2, partialR2adj)) {
    expect_error(fun(m, mod.r = lm(hp ~ 1, mtcars)), "same response")
    expect_error(fun(m, mod.r = lm(mpg ~ 1, mtcars[-1, ])), "same observations")
    expect_error(fun(m, mod.r = lm(mpg ~ 1, mtcars, weights = cyl)), "same weights")
  }
  d <- mtcars
  rownames(d) <- NULL
  expect_error(R2(m, lm(mpg ~ 1, d)), "same observations")
  expect_error(R2(m, NA), "mod.r")
})

test_that("binomial trials match across response encodings", {
  d <- lme4::cbpp
  m <- glm(cbind(incidence, size - incidence) ~ period, family = binomial(), data = d)
  r <- glm(incidence / size ~ 1, weights = size, family = binomial(), data = d)
  expect_equal(R2(m, r), R2(m))
  expect_error(R2(m, update(r, weights = 2 * size)), "trials")
})

test_that("GLS comparisons use the retained rows with na.exclude", {
  d <- mtcars
  d$wt[3] <- NA
  m <- nlme::gls(mpg ~ wt, d, na.action = na.exclude, method = "ML")
  expect_equal(R2_pred(m), R2_pred(m, lm(mpg ~ 1, d[-3, ])))
  expect_error(R2_pred(m, lm(mpg ~ 1, d)), "same observations")
})

test_that("zero weights and empty binomial groups are excluded from all measures", {
  d <- mtcars
  d$w <- c(0, rep(1, nrow(d) - 1))
  d$mpg[1] <- 999
  expect_equal(R2(lm(mpg ~ wt, d, weights = w)), R2(lm(mpg ~ wt, d[-1, ])))
  m <- glm(am ~ wt, data = d, weights = w, family = binomial())
  expect_equal(R2(m), R2(glm(am ~ wt, data = d[-1, ], family = binomial())))
  d <- lme4::cbpp
  d$size[1] <- d$incidence[1] <- 0
  m <- glm(cbind(incidence, size - incidence) ~ period, family = binomial(), data = d)
  expect_equal(R2(m), R2(update(m, data = d[-1, ])))
})

test_that("lmerTest fits retain lme4 results in either comparison position", {
  skip_if_not_installed("lmerTest")
  d <- lme4::sleepstudy
  m <- lmerTest::lmer(Reaction ~ Days + (1 | Subject), d, REML = FALSE)
  r <- lmerTest::lmer(Reaction ~ 1 + (1 | Subject), d, REML = FALSE)
  f <- lme4::lmer(Reaction ~ Days + (1 | Subject), d, REML = FALSE)
  g <- lme4::lmer(Reaction ~ 1 + (1 | Subject), d, REML = FALSE)
  expect_equal(R2(m), R2(f))
  expect_equal(R2(m, r), R2(f, g))
})

test_that("null models preserve offsets and weights on the rows used", {
  d <- mtcars
  d$disp[3] <- NA
  m <- lm(mpg ~ disp + offset(wt), data = d, weights = cyl, na.action = na.exclude)
  r <- lm(mpg ~ offset(wt), data = d[-3, ], weights = cyl)
  expect_equal(R2(m), R2(m, r))
  m <- glm(cyl ~ disp + offset(log(wt)), data = d, weights = gear,
           family = poisson(), na.action = na.exclude)
  r <- glm(cyl ~ offset(log(wt)), data = d[-3, ], weights = gear, family = poisson())
  expect_equal(R2(m), R2(m, r))
})

test_that("invalid reduced LMMs are rejected by each method", {
  m <- lme4::lmer(Reaction ~ Days + (1 | Subject), lme4::sleepstudy, REML = FALSE)
  for (fun in list(R2_lik, R2_pred, R2_resid)) {
    expect_error(fun(m, glm(mpg ~ wt, mtcars, family = gaussian())), "mod.r")
  }
})

test_that("requested measures retain names and undefined estimates remain visible", {
  m <- lm(mpg ~ wt + disp, mtcars)
  for (r in list(NULL, update(m, . ~ wt))) {
    expected <- c(R2_lik = R2_lik(m, r), R2_resid = R2_resid(m, r), R2_pred = R2_pred(m, r))
    for (i in 1:7) {
      keep <- as.logical(intToBits(i)[1:3])
      expect_equal(R2(m, r, lik = keep[1], resid = keep[2], pred = keep[3]), expected[keep])
    }
  }
  expect_error(R2(m, lik = FALSE, resid = FALSE, pred = FALSE), "at least one")
  expect_error(R2(list()), "Unsupported")
  expect_error(partialR2(m, 1), "mod.r")
  constant <- lm(rep(0, 10) ~ 1)
  x <- R2(constant, lik = FALSE)
  expect_equal(names(x), c("R2_resid", "R2_pred"))
  expect_true(all(is.nan(x)))
})

test_that("all comparison entry points reject the same incompatible models", {
  d <- mtcars
  m <- glm(am ~ wt, data = d, family = binomial())
  r <- update(m, family = binomial("probit"))
  for (fun in list(R2, R2_diagnostics, R2_lik, R2_resid, R2_pred, R2_boot)) {
    expect_error(fun(m, r), "family and link")
  }
  expect_error(R2_compare(m, list(probit = r)), "probit.*link")
})

test_that("GLMM scores ignore zero weights in both fits and count only fitted rows", {
  set.seed(12)
  d <- data.frame(x = rnorm(200), g = factor(rep(1:20, 10)), w = 1)
  d$y <- rpois(200, exp(0.5 * d$x + rnorm(20)[d$g]))
  d$w[1] <- 0
  fit <- function(data) lme4::glmer(y ~ x + (1 | g), data, weights = w, family = poisson())
  clean <- fit(d[-1, ])
  m <- fit(d)
  d$y[1] <- 1000
  changed <- fit(d)
  r <- glm(y ~ 1, data = d[200:1, ], weights = w, family = poisson())
  expect_equal(R2_diagnostics(m)$n, 199L)
  expect_equal(n_obs(m), R2_diagnostics(m)$n)
  expect_equal(R2(m), R2(clean), tolerance = 1e-5)
  expect_equal(R2(changed, r), R2(clean), tolerance = 1e-5)
  expect_equal(R2(changed, m), c(R2_lik = 0, R2_resid = 0, R2_pred = 0), tolerance = 1e-6)
})

test_that("glmer omits empty groups with na.exclude and unequal trial totals", {
  d <- lme4::cbpp
  d$size[2] <- d$incidence[2] <- 0
  d$period[4] <- NA
  fit <- function(data) lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd),
                                     data, family = binomial(), na.action = na.exclude)
  m <- fit(d)
  clean <- fit(d[-c(2, 4), ])
  expect_equal(R2(m), R2(clean), tolerance = 1e-5)
  expect_equal(n_obs(m), nrow(d) - 2L)
  expect_equal(R2_pred(m, clean), 0, tolerance = 1e-5)
})

test_that("lmer fits with zero-weight rows are rejected in both positions", {
  d <- lme4::sleepstudy
  d$w <- 1
  d$w[1:3] <- 0
  m <- lme4::lmer(Reaction ~ Days + (1 | Subject), d, weights = w, REML = FALSE)
  clean <- lme4::lmer(Reaction ~ Days + (1 | Subject), d[-(1:3), ], weights = w, REML = FALSE)
  for (fun in list(R2, R2_lik, R2_resid, R2_pred, R2_diagnostics)) {
    expect_error(fun(m), "zero weight")
    expect_error(fun(clean, m), "zero weight")
  }
  # An lm baseline omits the same rows itself.
  r <- lm(Reaction ~ 1, d, weights = w)
  expect_equal(R2(clean, r), R2(clean))
})

test_that("measure flags must be individual logical values", {
  m <- lm(mpg ~ wt, mtcars)
  for (flag in list(c(TRUE, TRUE), NA, NULL, "invalid")) {
    expect_error(R2(m, lik = flag), "TRUE or FALSE")
    expect_error(R2(m, resid = flag), "TRUE or FALSE")
    expect_error(R2(m, pred = flag), "TRUE or FALSE")
  }
})

test_that("Gaussian glm likelihood excludes zero-weight rows", {
  d <- transform(mtcars, w = cyl)
  d$w[2] <- 0
  m <- glm(mpg ~ wt, data = d, weights = w)
  expect_equal(R2_lik(m), R2_lik(update(m, data = d[-2, ])))
  expect_equal(R2_lik(m), R2_lik(lm(mpg ~ wt, data = d, weights = w)))
})

test_that("phyr checks retained rows of independent baselines", {
  d <- community_example()$data
  m <- suppressMessages(phyr::pglmm(g ~ x + (1 | site), d, REML = FALSE))
  extra <- rbind(transform(d, w = 1), transform(d[1, ], w = 0))
  r <- lm(g ~ 1, data = extra[nrow(extra):1, ], weights = w)
  expect_equal(R2(m, r), R2(m, lm(g ~ 1, d)))
})
