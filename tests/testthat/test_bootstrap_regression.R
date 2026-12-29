test_that("bootstrap preserves offsets, omitted rows and binomial group sizes", {
  d <- mtcars
  d$wt[5] <- NA
  m <- lm(mpg ~ wt + offset(hp), d, weights = cyl, na.action = na.exclude)
  b <- R2_boot(m, nsim = 3, seed = 7)
  y <- simulate(lm(mpg ~ wt + offset(hp), d, weights = cyl), seed = 7)[[1]]
  expect_equal(b$draws[1, ], R2(lm(y ~ wt + offset(hp), d[-5, ], weights = cyl)))
  d <- lme4::cbpp
  g <- glm(cbind(incidence, size - incidence) ~ period, data = d, family = binomial())
  p <- glm(incidence / size ~ 1, data = d, weights = size, family = binomial())
  expect_equal(R2_boot(g, p, nsim = 5, seed = 2)$draws, R2_boot(g, nsim = 5, seed = 2)$draws)
})

test_that("mixed model simulation draws new random effects for each paired refit", {
  d <- lme4::sleepstudy
  m <- lme4::lmer(Reaction ~ Days + (1 | Subject), d, REML = FALSE)
  r <- lm(Reaction ~ Days, d)
  b <- R2_boot(m, r, nsim = 3, seed = 1)
  y <- simulate(m, seed = 1, re.form = NA)[[1]]
  expect_equal(b$draws[1, ], R2(lme4::refit(m, y), lm(y ~ Days, d)))
})

test_that("weighted LMM simulations respect offsets and row precision", {
  d <- lme4::sleepstudy
  d$w <- d$Days + 1
  m <- lme4::lmer(Reaction ~ Days + offset(w) + (1 | Subject), d, weights = w, REML = FALSE)
  set.seed(13)
  re <- rnorm(nlevels(d$Subject), sd = sqrt(lme4::VarCorr(m)$Subject[1, 1]))
  y <- predict(m, re.form = NA) + re[d$Subject] + rnorm(nrow(d), sd = sigma(m) / sqrt(d$w))
  set.seed(13)
  expect_equal(as.numeric(response_generator(m, NULL)()), as.numeric(y))
})

test_that("refitters handle an empty design and re-estimate negative binomial shape", {
  m <- lm(mpg ~ 0, mtcars)
  expect_true(all(is.finite(R2_boot(m, nsim = 3, seed = 1)$draws)))
  set.seed(10)
  d <- data.frame(x = rnorm(100), o = runif(100), y = rnbinom(100, mu = 4, size = 1))
  r <- MASS::glm.nb(y ~ x + offset(o), data = d)
  d$y <- rnbinom(100, mu = 6, size = 4)
  expect_equal(response_refitter(r, NULL)(d$y)$theta, MASS::glm.nb(y ~ x + offset(o), data = d)$theta)
})

test_that("mixed model bootstrap uses only fitted rows under na.exclude", {
  d <- lme4::sleepstudy
  d$Days[3] <- NA
  m <- lme4::lmer(Reaction ~ Days + (1 | Subject), d, na.action = na.exclude, REML = FALSE)
  expect_equal(R2_boot(m, nsim = 3, seed = 5)$draws,
               R2_boot(update(m, na.action = na.omit), nsim = 3, seed = 5)$draws)
  g <- lme4::cbpp
  g$period[4] <- NA
  f <- lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd),
                   data = g, na.action = na.exclude, family = binomial())
  expect_equal(R2_boot(f, nsim = 3, seed = 2)$draws,
               R2_boot(update(f, na.action = na.omit), nsim = 3, seed = 2)$draws)
})

test_that("Poisson simulations use the fitted means including the offset", {
  m <- glm(cyl ~ wt + offset(log(disp)), data = mtcars, family = poisson())
  set.seed(12)
  y <- rpois(nrow(mtcars), fitted(m))
  expected <- R2(glm(y ~ wt + offset(log(disp)), data = mtcars, family = poisson()))
  expect_equal(R2_boot(m, nsim = 2, seed = 12)$draws[1, ], expected)
})

test_that("zero-weight rows cannot affect Gaussian bootstrap draws", {
  d <- transform(mtcars, w = as.numeric(cyl != 4))
  m <- lm(mpg ~ wt, d, weights = w)
  r <- lm(mpg ~ wt, d[d$w > 0, ])
  expect_equal(R2_boot(m, nsim = 3, seed = 12)$draws, R2_boot(r, nsim = 3, seed = 12)$draws)
})

test_that("unsupported response simulation fails before running bootstraps", {
  q <- glm(am ~ wt, data = mtcars, family = quasibinomial())
  expect_error(R2_boot(q, nsim = 2, lik = FALSE, resid = FALSE), "simulator")
  b <- glm(am ~ wt, data = mtcars, family = binomial())
  b$prior.weights[1] <- 0.5
  expect_error(response_generator(b, NULL), "integers")
})

test_that("GLMM simulations use binary indicators for factors and counts for Poisson", {
  set.seed(105)
  d <- data.frame(group = factor(rep(1:20, each = 15)), x = rnorm(300))
  eta <- d$x / 2 + rnorm(20)[d$group]
  d$z <- factor(rbinom(nrow(d), 1, plogis(eta)), labels = c("absent", "present"))
  d$y <- rpois(nrow(d), exp(eta))
  b <- lme4::glmer(z ~ x + (1 | group), data = d, family = binomial())
  p <- lme4::glmer(y ~ x + (1 | group), data = d, family = poisson())
  z <- simulate(b, seed = 90, re.form = NA)[[1]]
  y <- simulate(p, seed = 90, re.form = NA)[[1]]
  set.seed(90)
  expect_equal(response_generator(b, NULL)(), as.numeric(z == "present"))
  set.seed(90)
  expect_equal(response_generator(p, NULL)(), as.numeric(y))
})

test_that("automatic bootstrap cannot pool repeated groups into larger binomial trials", {
  d <- lme4::cbpp
  m <- glm(cbind(incidence, size - incidence) ~ period, data = d, weights = 1 + as.numeric(period),
           family = binomial())
  expect_error(R2_boot(m, nsim = 2), "repeated binomial groups")
  b <- R2_boot(m, nsim = 2, bootstrap = function(...) list(m, NULL))
  expect_equal(b$draws[1, ], R2(m))
})

test_that("glmer.nb re-estimates shape for both members of a bootstrap pair", {
  set.seed(3)
  d <- data.frame(x = rnorm(200), g = factor(rep(1:20, 10)), o = runif(200))
  d$y <- rnbinom(200, mu = exp(d$o + 0.8 * d$x + rnorm(20, sd = 0.5)[d$g]), size = 1.5)
  full <- function(d) lme4::glmer.nb(y ~ x + offset(o) + (1 | g), data = d)
  reduced <- function(d) lme4::glmer.nb(y ~ offset(o) + (1 | g), data = d)
  m <- full(d)
  r <- reduced(d)
  set.seed(8)
  pair <- paired_refits(m, r, NULL)()
  d$y <- simulate(m, seed = 8, re.form = NA)[[1]]
  a <- full(d)
  b <- reduced(d)
  expect_false(isTRUE(all.equal(nb_theta(a), nb_theta(m))))
  expect_equal(nb_theta(pair[[1]]), nb_theta(a), tolerance = 1e-5)
  expect_equal(nb_theta(pair[[2]]), nb_theta(b), tolerance = 1e-5)
  expect_equal(R2_lik(pair[[1]], pair[[2]]), R2_lik(a, b), tolerance = 1e-6)
  expect_equal(R2_pred(pair[[1]], pair[[2]]), R2_pred(a, b), tolerance = 1e-6)
})

test_that("Gamma simulations use the common likelihood shape on retained rows", {
  d <- transform(mtcars, w = rep(c(1, 10), 16))
  d$w[2] <- 0
  m <- glm(mpg ~ wt, data = d, family = Gamma("log"), weights = w)
  mu <- fitted(m)[-2]
  d <- d[-2, ]
  ll <- function(a) sum(d$w * dgamma(d$mpg, shape = a, rate = a / mu, log = TRUE))
  a <- optimize(ll, c(1, 1000), maximum = TRUE, tol = 1e-9)$maximum
  set.seed(88)
  y <- rgamma(nrow(d), shape = a, rate = a / mu)
  set.seed(88)
  expect_equal(response_generator(m)(), y, tolerance = 1e-6)
  clean <- glm(mpg ~ wt, data = d, family = Gamma("log"), weights = w)
  expect_equal(R2_boot(m, nsim = 3, seed = 88)$draws, R2_boot(clean, nsim = 3, seed = 88)$draws)
})
