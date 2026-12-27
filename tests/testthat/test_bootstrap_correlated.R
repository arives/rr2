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
  ex <- tree_example()
  phy <- ex$phy
  d <- ex$data
  for (m in list(phylolm::phyloglm(z ~ x, d, phy), binaryPGLMM(z ~ x, d, phy))) {
    set.seed(10)
    pair <- paired_refits(m, glm(z ~ 1, data = d, family = binomial()), phy)()
    expect_equal(fit_rows(pair[[1]]), phy$tip.label)
    expect_silent(validate_pair(pair[[1]], pair[[2]]))
  }
})
