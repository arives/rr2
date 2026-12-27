context("testing regression model comparisons")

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

# Direct calculation with one solve per observation, for comparison.
tip_errors <- function(V, r) {
  vapply(seq_along(r), function(i) {
    r[i] - V[i, -i] %*% solve(V[-i, -i], r[-i])
  }, numeric(1))
}

test_that("conditional prediction agrees with deleting each tip", {
  set.seed(7)
  phy <- ape::rtree(25)
  d <- data.frame(y = rnorm(25), x = rnorm(25), row.names = sample(phy$tip.label))
  m <- phylolm::phylolm(y ~ x, data = d, phy = phy, model = "BM")
  r <- lm(y ~ x, data = d)
  V <- ape::vcv(phy)
  errors <- tip_errors(V, m$y - fitted(m))
  expect_equal(R2_pred(m, r, phy = phy), 1 - var(errors) / var(resid(r)), tolerance = 1e-10)
  expect_equal(R2_pred(m, m, phy = phy), 0)
})

test_that("GLS predictions respect groups, weights and original row order", {
  set.seed(4)
  d <- as.data.frame(nlme::Orthodont)
  d <- d[sample(nrow(d)), ]
  m <- nlme::gls(distance ~ age, d, correlation = nlme::corAR1(form = ~ 1 | Subject),
                 weights = nlme::varFixed(~ age), method = "ML")
  V <- nlme::corMatrix(m$modelStruct$corStruct)
  errors <- unlist(lapply(names(V), function(g) {
    idx <- which(d$Subject == g)
    D <- diag(sqrt(d$age[idx]))
    tip_errors(D %*% V[[g]] %*% D, resid(m)[idx])
  }))
  expect_equal(R2_pred(m), 1 - var(errors) / var(d$distance), tolerance = 1e-10)
  r <- nlme::gls(distance ~ age, d, method = "ML")
  expect_equal(R2_pred(r), 1 - var(resid(r)) / var(d$distance))
  expect_equal(R2_pred(m, r), 1 - var(errors) / var(resid(r)))
})
