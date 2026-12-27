test_that("binaryPGLMM aligns tips and recovers from extreme starting logits", {
  set.seed(141)
  phy <- ape::rtree(24)
  d <- data.frame(x = rnorm(24), y = rep(0:1, 12), row.names = phy$tip.label)
  m <- binaryPGLMM(y ~ x, d, phy)
  shuffled <- binaryPGLMM(y ~ x, d[24:1, ], phy)
  expect_equal(m$B, shuffled$B)
  expect_equal(m$y, shuffled$y)
  large <- binaryPGLMM(y ~ x, d, phy, B.init = c(1000, 0))
  expect_true(all(is.finite(large$mu)))
  expect_equal(large$B, m$B, tolerance = 1e-5)
  rownames(d)[1] <- "unknown"
  expect_error(binaryPGLMM(y ~ x, d, phy), "tip labels")
  rownames(d) <- NULL
  expect_warning(unnamed <- binaryPGLMM(y ~ x, d, phy), "tree order")
  expect_equal(unnamed$B, m$B)
})
