test_that("lme and lmer agree on ordinary mixed models", {
  d <- lme4::sleepstudy
  m <- nlme::lme(Reaction ~ Days, random = ~ Days | Subject, data = d, method = "ML")
  l <- lme4::lmer(Reaction ~ Days + (Days | Subject), d, REML = FALSE)
  expect_equal(R2(m), R2(l), tolerance = 1e-4)
  expect_equal(R2(m), R2(m, lm(Reaction ~ 1, d)))
  r <- nlme::lme(Reaction ~ 1, random = ~ Days | Subject, data = d, method = "ML")
  expect_equal(R2_resid(m, r), 1 - sigma(m)^2 / sigma(r)^2)
  expect_equal(R2_pred(m, r), 1 - var(resid(m)) / var(resid(r)))
  expect_equal(unname(R2(m, m)), rep(0, 3))
  reml <- nlme::lme(Reaction ~ Days, random = ~ Days | Subject, data = d)
  expect_error(R2_lik(m, reml), "ML")
  expect_message(ans <- R2(reml), "ML")
  expect_equal(names(ans), c("R2_resid", "R2_pred"))
  expect_equal(R2_diagnostics(reml)$method, "REML")
  expect_error(R2(m, lm(Days ~ 1, d)), "same response")
})

test_that("lme conditions within shuffled residual blocks using fitted variances", {
  set.seed(48)
  d <- as.data.frame(nlme::Orthodont)
  d <- d[sample(nrow(d)), ]
  d$distance[5] <- NA
  m <- nlme::lme(distance ~ age, d, random = ~ 1 | Subject, method = "ML",
                 correlation = nlme::corAR1(.3, form = ~ 1 | Subject, fixed = TRUE),
                 weights = nlme::varFixed(~ age), na.action = na.exclude)
  d <- d[-5, ]
  r <- lm(distance ~ 1, d[nrow(d):1, ])
  errors <- na.omit(resid(m))
  for (i in split(seq_len(nrow(d)), d$Subject)) {
    V <- .3^abs(outer(seq_along(i), seq_along(i), "-")) * sqrt(outer(d$age[i], d$age[i]))
    errors[i] <- tip_errors(V, errors[i])
  }
  expect_equal(R2_pred(m, r), 1 - var(errors) / var(d$distance))
  expect_equal(R2_resid(m), 1 - sigma(m)^2 * mean(d$age) / mean(resid(r)^2))
  expect_equal(R2(m), R2(m, r))
  expect_equal(R2_diagnostics(m)$n, nrow(d))
  expect_equal(R2_boot(m, r, nsim = 2, seed = 9)$intervals$used, rep(2, 3))
})

test_that("lme draws include new random coefficients at every nesting level", {
  d <- as.data.frame(nlme::Oats)
  m <- nlme::lme(yield ~ nitro, d, random = ~ 1 | Block/Variety, method = "ML")
  set.seed(8)
  y <- fitted(m, level = 0)
  for (g in c("Variety", "Block")) {
    group <- factor(m$groups[[g]])
    scale <- sqrt(nlme::pdMatrix(m$modelStruct$reStruct[[g]])[1, 1])
    y <- y + sigma(m) * scale * rnorm(nlevels(group))[group]
  }
  y <- y + sigma(m) * rnorm(nrow(d))
  b <- R2_boot(m, nsim = 2, seed = 8)
  d$yield <- y
  expect_equal(b$draws[1, ], R2(nlme::lme(yield ~ nitro, d, random = ~ 1 | Block/Variety, method = "ML")))
})

test_that("lme matches residual groups nested more finely than the random effects", {
  set.seed(90)
  d <- as.data.frame(nlme::Oats)
  d <- d[sample(nrow(d)), ]
  m <- nlme::lme(yield ~ nitro, d, random = ~ 1 | Block, method = "ML", keep.data = FALSE,
                 correlation = nlme::corAR1(.2, form = ~ 1 | Block/Variety, fixed = TRUE))
  e <- resid(m)
  for (i in split(seq_len(nrow(d)), interaction(d$Block, d$Variety))) {
    V <- .2^abs(outer(seq_along(i), seq_along(i), "-"))
    e[i] <- tip_errors(V, e[i])
  }
  expect_equal(R2_pred(m), 1 - var(e) / var(d$yield))
  d <- d[-1, ]
  expect_error(lme_data(m), "original lme data")
})

test_that("a GLS baseline can drop the random effects while retaining correlated errors", {
  d <- as.data.frame(nlme::Orthodont)
  m <- nlme::lme(distance ~ age, d, random = ~ 1 | Subject, method = "ML",
                 correlation = nlme::corAR1(.2, form = ~ 1 | Subject, fixed = TRUE),
                 weights = nlme::varFixed(~ age))
  r <- nlme::gls(distance ~ age, d, method = "ML",
                 correlation = nlme::corAR1(.2, form = ~ 1 | Subject, fixed = TRUE),
                 weights = nlme::varFixed(~ age))
  expect_equal(R2_resid(m, r), 1 - sigma(m)^2 / sigma(r)^2)
  error_var <- function(fit) {
    e <- resid(fit)
    for (i in split(seq_len(nrow(d)), d$Subject)) {
      V <- .2^abs(outer(seq_along(i), seq_along(i), "-")) * sqrt(outer(d$age[i], d$age[i]))
      e[i] <- tip_errors(V, e[i])
    }
    var(e)
  }
  expect_equal(R2_pred(m, r), 1 - error_var(m) / error_var(r))
  expect_equal(R2_lik(m, r), 1 - exp(2 * as.numeric(logLik(r) - logLik(m)) / nrow(d)))
  expect_equal(R2_diagnostics(m, r)$resid_status, "available")
})
