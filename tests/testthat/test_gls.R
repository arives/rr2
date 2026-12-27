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
