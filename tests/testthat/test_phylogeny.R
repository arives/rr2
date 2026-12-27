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

test_that("transf_phy applies the fitted parameter at full precision after pruning", {
  ex <- tree_example()
  phy <- ape::drop.tip(ex$phy, c(2, 5))
  d <- ex$data[phy$tip.label, ]
  C <- ape::vcv(phy)
  k <- 0.123456789
  lambda <- phylolm::phylolm(y ~ x, d, phy, model = "lambda",
                              lower.bound = k, upper.bound = k, starting.value = k)
  tr <- transf_phy(lambda, ex$phy)
  expect_s3_class(tr, "phylo")
  expected <- C * k
  diag(expected) <- diag(C)
  expect_equal(ape::vcv(tr), expected, tolerance = 1e-11)
  eb <- phylolm::phylolm(y ~ x, d, phy, model = "EB",
                          lower.bound = -k, upper.bound = -k, starting.value = -k)
  expect_equal(ape::vcv(transf_phy(eb, phy)), expm1(-k * C) / -k, tolerance = 1e-11)
  bm <- phylolm::phylolm(y ~ x, d, phy)
  expect_equal(ape::vcv(transf_phy(bm, ex$phy)), C)
  expect_error(transf_phy(bm, NULL), "phylogeny")
  bad <- phy
  bad$tip.label[2] <- bad$tip.label[1]
  expect_error(transf_phy(bm, bad), "unique tip labels")
  # Earlier fits may only carry names on the design matrix.
  names(bm$y) <- NULL
  bm$sigma2_error <- NULL
  expect_equal(ape::vcv(transf_phy(bm, ex$phy)), C)
  expect_equal(phylolm_covariance(bm, ex$phy), bm$sigma2 * C)
  rownames(bm$X) <- NULL
  expect_error(transf_phy(bm, ex$phy), "match the fitted observations")
})

test_that("OU residual scaling counts a random root once and uses diffusion units", {
  set.seed(12)
  phy <- ape::rcoal(32)
  d <- data.frame(y = rnorm(32), x = rnorm(32), row.names = phy$tip.label)
  alpha <- 0.31
  m <- phylolm::phylolm(y ~ x, d, phy, model = "OUrandomRoot", lower.bound = alpha,
                         upper.bound = alpha, starting.value = alpha)
  # A stationary OU process has unit correlation at distance zero.
  V <- exp(-alpha * ape::cophenetic.phylo(phy))
  # Sum independent path increments using the actual edge endpoints.
  heights <- ape::node.depth.edgelength(phy)
  depth <- exp(-2 * alpha * (max(heights) - heights))
  length.total <- min(depth) + sum(depth[phy$edge[, 2]] - depth[phy$edge[, 1]])
  variance <- m$sigma2 / (2 * alpha)
  expect_equal(phylolm_covariance(m, phy), variance * V, tolerance = 1e-9)
  expect_equal(R2_resid(m, phy = phy),
               1 - variance * length.total / sum((d$y - mean(d$y))^2))
  r <- phylolm::phylolm(y ~ 1, d, phy)
  expect_equal(R2_resid(m, r, phy = phy),
               1 - variance * length.total / (r$sigma2 * sum(phy$edge.length)))
})
