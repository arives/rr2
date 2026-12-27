test_that("paired bootstrap agrees with manually refitting the same responses", {
  m <- lm(mpg ~ wt + hp, mtcars)
  r <- lm(mpg ~ hp, mtcars[32:1, ])
  set.seed(25)
  state <- .Random.seed
  b <- R2_boot(m, r, nsim = 12, level = 0.9, seed = 7)
  expect_identical(.Random.seed, state)
  expect_equal(b$intervals$estimate, unname(R2(m, r)))
  ys <- simulate(m, nsim = 12, seed = 7)
  manual <- vapply(ys, function(y) {
    R2(lm(y ~ wt + hp, mtcars), lm(y ~ hp, mtcars))
  }, numeric(3))
  expect_equal(unname(b$draws), unname(t(manual)))
  expect_equal(b$intervals$lower, unname(apply(manual, 1, quantile, 0.05)))
  expect_equal(b$intervals$upper, unname(apply(manual, 1, quantile, 0.95)))
  expect_equal(R2_boot(m, nsim = 4, seed = 7, lik = FALSE)$intervals$measure,
               c("R2_resid", "R2_pred"))
})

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

test_that("bootstrap preserves failed replicates and reports warnings", {
  m <- lm(mpg ~ wt, data = mtcars)
  k <- 0
  custom <- function(mod, mod.r) {
    k <<- k + 1
    if (k == 1) stop("failed fit")
    if (k == 2) warning("near boundary")
    list(mod, mod.r)
  }
  expect_warning(b <- R2_boot(m, nsim = 4, bootstrap = custom), "1 of 4")
  expect_true(all(is.na(b$draws[1, ])))
  expect_true(all(b$intervals$used == 3))
  expect_equal(b$failures[1], "failed fit")
  expect_equal(b$warnings[2], "near boundary")
  expect_error(R2_boot(m, nsim = 1), "nsim")
  expect_error(R2_boot(m, level = 1), "level")
  expect_error(R2_boot(m, nsim = 2, bootstrap = function(...) stop("failed")), "All bootstrap")
})

test_that("PGLS bootstrap draws use the fitted tree covariance and matched tips", {
  set.seed(42)
  phy <- ape::rtree(35)
  d <- data.frame(x = rnorm(35), y = rnorm(35), row.names = sample(phy$tip.label))
  m <- phylolm::phylolm(y ~ x, d, phy)
  r <- lm(y ~ x, d)
  set.seed(1)
  y <- fitted(m) + as.vector(crossprod(chol(m$sigma2 * ape::vcv(phy)), rnorm(35)))
  b <- R2_boot(m, r, phy = phy, nsim = 3, seed = 1)
  d$y <- y[rownames(d)]
  expect_equal(b$draws[1, ], R2(phylolm::phylolm(y ~ x, d, phy), lm(y ~ x, d), phy))
  expect_match(R2_diagnostics(m)$pred_status, "phy")
})

test_that("grouped GLS bootstrap keeps weights, correlation blocks and row order", {
  set.seed(93)
  d <- as.data.frame(nlme::Orthodont)
  d <- d[sample(nrow(d)), ]
  m <- nlme::gls(distance ~ age, d, method = "ML",
                 correlation = nlme::corAR1(form = ~ 1 | Subject),
                 weights = nlme::varFixed(~ age))
  blocks <- nlme::corMatrix(m$modelStruct$corStruct)
  y <- fitted(m)
  set.seed(12)
  for (g in names(blocks)) {
    idx <- which(d$Subject == g)
    y[idx] <- y[idx] + m$sigma * sqrt(d$age[idx]) *
      as.vector(crossprod(chol(blocks[[g]]), rnorm(length(idx))))
  }
  b <- R2_boot(m, nsim = 3, seed = 12, resid = FALSE)
  d$distance <- y
  expect_equal(b$draws[1, ], R2(update(m, data = d), resid = FALSE))
})

test_that("phylogenetic binary simulators retain the original tip labels", {
  set.seed(14)
  phy <- ape::rtree(55)
  d <- data.frame(x = rnorm(55), y = rnorm(55), row.names = sample(phy$tip.label))
  d$y <- d$x + ape::rTraitCont(phy)[rownames(d)]
  d$z <- rbinom(55, 1, plogis(d$y))
  for (m in list(phylolm::phyloglm(z ~ x, d, phy), binaryPGLMM(z ~ x, d, phy))) {
    set.seed(10)
    pair <- paired_refits(m, glm(z ~ 1, data = d, family = binomial()), phy)()
    expect_equal(fit_rows(pair[[1]]), phy$tip.label)
    expect_silent(validate_pair(pair[[1]], pair[[2]]))
  }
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
