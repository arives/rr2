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
