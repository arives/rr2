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

test_that("binaryPGLMM rejects malformed trees and responses before fitting", {
  ex <- tree_example()
  d <- ex$data
  phy <- ex$phy
  expect_error(binaryPGLMM(z ~ x, d, list()), "phylo")
  expect_error(binaryPGLMM(z ~ x, d[-1, ], phy), "Number of rows")
  expect_error(binaryPGLMM(z ~ x, transform(d, z = 1), phy), "always")
  expect_error(binaryPGLMM(y ~ x, d, phy), "binary response")
  bad <- phy
  bad$tip.label[2] <- bad$tip.label[1]
  expect_error(binaryPGLMM(z ~ x, d, bad), "unique tip labels")
  bad$tip.label <- NULL
  expect_error(binaryPGLMM(z ~ x, d, bad), "no tip labels")
  bad <- phy
  bad$edge.length <- NULL
  expect_error(binaryPGLMM(z ~ x, d, bad), "no branch lengths")
})

test_that("binaryPGLMM counts phylogenetic variation once and compares fitted means", {
  ex <- tree_example()
  d <- ex$data
  expect_warning(m <- binaryPGLMM(z ~ x, d, ex$phy, B.init = 0), "B.init")
  r <- binaryPGLMM(z ~ 1, d, ex$phy)
  v <- var(drop(m$X %*% m$B)) + m$s2 * exp(mean(log(diag(m$VCV))))
  expect_equal(R2_resid(m, sigma2_d = "NS"), v / (v + pi^2 / 3))
  expect_equal(R2_pred(m, r), 1 - var(m$y - drop(m$mu)) / var(r$y - drop(r$mu)))
  expect_equal(R2_pred(m, m), 0)
  expect_error(R2_lik(m), "binaryPGLMM")
  expect_error(R2_pred(m, glm(z ~ 1, data = d, family = binomial("probit"))), "logit")
})

test_that("binaryPGLMM rejects offsets and identifies fits missing rr2 fields", {
  ex <- tree_example()
  d <- ex$data
  expect_error(binaryPGLMM(z ~ x + offset(y), d, ex$phy), "offset")
  m <- binaryPGLMM(z ~ x, d, ex$phy)
  other <- m
  other$y <- other$phy <- NULL
  expect_error(R2_diagnostics(other), "rr2::binaryPGLMM")
  expect_error(R2(m, other), "rr2::binaryPGLMM")
})

test_that("failed variance optimization excludes a binaryPGLMM refit", {
  ex <- tree_example()
  m <- binaryPGLMM(z ~ x, ex$data, ex$phy, maxit.reml = 1)
  expect_equal(m$optim_code, 1)
  expect_match(m$convergeflag, "optimization failed")
  expect_error(check_refit(m), "did not converge")
  expect_error(binaryPGLMM(z ~ x, ex$data, ex$phy, maxit.pql = 0), "maxit.pql")
})
