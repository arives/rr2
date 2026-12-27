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

test_that("OU and early burst predictions use the fitted covariance on uneven trees", {
  set.seed(172)
  phy <- ape::rtree(30)
  d <- data.frame(x = rnorm(30), y = rnorm(30), row.names = phy$tip.label)
  d$y <- d$x + d$y
  C <- ape::vcv(phy)
  distance <- ape::cophenetic.phylo(phy)
  for (model in c("EB", "OUfixedRoot", "OUrandomRoot")) {
    k <- if (model == "EB") -0.4 else 0.35
    fit <- function(tree, par) {
      phylolm::phylolm(y ~ x, data = d, phy = tree, model = model,
                       lower.bound = par, upper.bound = par, starting.value = par)
    }
    m <- fit(phy, k)
    # Direct covariance from shared ancestry and pairwise distances.
    V <- switch(model, EB = expm1(k * C) / k,
                OUfixedRoot = exp(-k * distance) * -expm1(-2 * k * C),
                OUrandomRoot = exp(-k * distance))
    errors <- tip_errors(V, m$y - fitted(m))
    expect_equal(R2_pred(m, phy = phy), 1 - var(errors) / var(d$y), tolerance = 1e-9)
    scaled <- phy
    scaled$edge.length <- phy$edge.length * 1e5
    m2 <- fit(scaled, k / 1e5)
    expect_equal(R2(m2, phy = scaled), R2(m, phy = phy), tolerance = 1e-8)
  }
})

test_that("measurement error and omitted tips are reflected in both PGLS measures", {
  set.seed(5)
  phy <- ape::rtree(40)
  V <- ape::vcv(phy)
  d <- data.frame(x = rnorm(40), y = drop(t(chol(V + 3 * diag(40))) %*% rnorm(40)),
                  row.names = phy$tip.label)
  m <- phylolm::phylolm(y ~ x, data = d, phy = phy, measurement_error = TRUE)
  V <- m$sigma2 * V + m$sigma2_error * diag(40)
  errors <- tip_errors(V, m$y - fitted(m))
  expect_equal(R2_pred(m, phy = phy), 1 - var(errors) / var(d$y))
  v <- m$sigma2 * sum(phy$edge.length) / 40 + m$sigma2_error
  expect_equal(R2_resid(m, phy = phy), 1 - v / mean((d$y - mean(d$y))^2))
  pruned <- ape::drop.tip(phy, 2)
  m <- phylolm::phylolm(y ~ x, data = d[-2, ], phy = pruned)
  expect_equal(R2(m, phy = phy), R2(m, phy = pruned))
  expect_error(R2(m, phy = ape::drop.tip(phy, 1)), "tip labels")
})

test_that("phylogenetic GLS uses independent baselines and is invariant to tip order", {
  set.seed(512)
  phy <- ape::rtree(35)
  d <- data.frame(x = rnorm(35), y = rnorm(35), sp = phy$tip.label,
                  v = diag(ape::vcv(phy)), row.names = phy$tip.label)
  fit <- function(data) {
    nlme::gls(y ~ x, data, correlation = ape::corBrownian(phy = phy, form = ~sp),
              weights = nlme::varFixed(~ v), method = "ML")
  }
  m <- fit(d)
  r <- nlme::gls(y ~ 1, data = d, method = "ML")
  expect_equal(R2_resid(m, r), R2_resid(m))
  expect_equal(R2_resid(m), 1 - m$sigma^2 * sum(phy$edge.length) / (35 * r$sigma^2))
  expect_equal(R2_resid(fit(d[sample(35), ])), R2_resid(m))
  rw <- nlme::gls(y ~ x, data = d, weights = nlme::varFixed(~ v), method = "ML")
  expect_equal(R2_resid(m, rw), R2_resid(m, lm(y ~ x, data = d, weights = 1/v)))
  expect_equal(R2_resid(m, rw), R2_resid(m, lm(y ~ x, data = d, weights = 10/v)))
  expect_equal(tree_length(ape::vcv(phy) + 1), sum(phy$edge.length) + 1)
})
