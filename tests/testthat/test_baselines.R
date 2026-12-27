test_that("automatic baselines match independent intercept-only regressions", {
  d <- lme4::sleepstudy
  m <- lme4::lmer(Reaction ~ Days + (1 | Subject), d, REML = FALSE)
  r <- lm(Reaction ~ 1, d)
  expect_equal(R2(m), R2(m, r))
  f <- lm(Reaction ~ Days, d)
  expect_equal(R2(f), R2(f, r))
  expect_equal(unname(R2(f)), rep(summary(f)$r.squared, 3))

  d <- lme4::cbpp
  m <- lme4::glmer(cbind(incidence, size - incidence) ~ period + (1 | herd),
                   data = d, family = binomial())
  r <- glm(cbind(incidence, size - incidence) ~ 1, data = d, family = binomial())
  expect_equal(R2(m), R2(m, r))
  f <- update(r, . ~ period)
  expect_equal(R2(f), R2(f, r))
})

test_that("crossed random effects use an independent baseline by default", {
  set.seed(172)
  d <- expand.grid(site = factor(1:10), sp = factor(1:12))
  d$x <- rnorm(nrow(d))
  d$y <- d$x + rnorm(10)[d$site] + rnorm(12)[d$sp] + rnorm(nrow(d))
  m <- lme4::lmer(y ~ x + (1 | site) + (1 | sp), d, REML = FALSE)
  expect_equal(R2(m), R2(m, lm(y ~ 1, d)))
})

test_that("PGLS uses the same baseline for each fitted transformation", {
  ex <- tree_example()
  d <- ex$data
  phy <- ex$phy
  r <- lm(y ~ 1, d)
  # Fix the parameters so the test never depends on an optimizer boundary.
  pars <- c(lambda = 0.7, OUrandomRoot = 0.4, OUfixedRoot = 0.4,
            kappa = 0.8, delta = 1.2, EB = -0.3)
  for (model in c("BM", names(pars))) {
    k <- if (model == "BM") NULL else pars[[model]]
    m <- phylolm::phylolm(y ~ x, d, phy, model = model, lower.bound = k,
                          upper.bound = k, starting.value = k)
    expect_equal(R2(m, phy = phy), R2(m, r, phy = phy), info = model)
  }
  d$sp <- rownames(d)
  d$v <- diag(ape::vcv(phy))[d$sp]
  g <- nlme::gls(y ~ x, d, method = "ML", weights = nlme::varFixed(~v),
                 correlation = ape::corPagel(0.7, phy, form = ~sp, fixed = TRUE))
  expect_equal(R2(g), R2(g, r))
})

test_that("binary phylogenetic models use an independent binomial baseline", {
  ex <- tree_example()
  d <- ex$data
  r <- glm(z ~ 1, data = d, family = binomial())
  m <- binaryPGLMM(z ~ x, data = d, phy = ex$phy)
  expect_message(auto <- R2(m), "binaryPGLMM.*R2_lik")
  expect_equal(names(auto), c("R2_resid", "R2_pred"))
  expect_equal(auto, R2(m, r, lik = FALSE))
  f <- phylolm::phyloglm(z ~ x, data = d, phy = ex$phy)
  expect_message(auto <- R2(f), "phyloglm.*R2_lik")
  expect_equal(auto, c(R2_lik = R2_lik(f, r)))
})
