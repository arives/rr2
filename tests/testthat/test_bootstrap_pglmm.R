test_that("paired phyr refits agree with the models fitted to one simulated response", {
  skip_if_not(utils::packageVersion("phyr") >= "1.9.9")
  set.seed(81)
  d <- data.frame(x = rnorm(80), s = factor(rep(1:10, 8)))
  d$y <- d$x + rnorm(10)[d$s] + rnorm(80)
  m <- phyr::pglmm(y ~ x + (1 | s), d, REML = FALSE)
  r <- phyr::pglmm(y ~ 1 + (1 | s), d[80:1, ], REML = FALSE)
  b <- R2_boot(m, r, nsim = 3, seed = 3)
  d$y <- simulate(m, seed = 3, re.form = NA)[[1]]
  mf <- phyr::pglmm(y ~ x + (1 | s), d, REML = FALSE)
  rf <- phyr::pglmm(y ~ 1 + (1 | s), d[80:1, ], REML = FALSE)
  expect_equal(b$draws[1, ], R2(mf, rf), tolerance = 1e-6)
  expect_equal(R2_diagnostics(m, r)$method, "ML")
})

test_that("phylogenetic simulation and refitting follow the fitted tip order", {
  skip_if_not(utils::packageVersion("phyr") >= "1.9.9")
  set.seed(19)
  phy <- ape::rtree(40)
  d <- data.frame(x = rnorm(40), row.names = sample(phy$tip.label))
  d$y <- d$x + ape::rTraitCont(phy)[rownames(d)] + rnorm(40, sd = 0.4)
  m <- phyr::pglmm_compare(y ~ x, data = d, phy = phy, REML = FALSE)
  r <- lm(y ~ x, d)
  draw <- paired_refits(m, r, NULL)
  set.seed(12)
  pair <- suppressMessages(draw())
  sim <- simulate(m, seed = 12, re.form = NA)
  expect_equal(pglmm_response(pair[[1]]), sim[rownames(m$X), 1])
  expect_equal(unname(model.response(model.frame(pair[[2]]))), sim[rownames(d), 1])
  expect_true(all(is.finite(R2(pair[[1]], pair[[2]]))))
})

test_that("phylogenetic GLMM bootstrap respects trial encodings and omitted rows", {
  skip_if_not(utils::packageVersion("phyr") >= "1.9.9")
  set.seed(18)
  d <- data.frame(s = factor(rep(1:12, 8)), x = rnorm(96), n = rep(4:7, 24))
  d$k <- rbinom(96, d$n, plogis(d$x + rnorm(12)[d$s]))
  d$x[5] <- NA
  m <- suppressMessages(phyr::pglmm(cbind(k, n-k) ~ x + (1 | s), d, family = "binomial",
                                     REML = FALSE, add.obs.re = FALSE, na.action = na.exclude))
  r <- suppressMessages(phyr::pglmm(k/n ~ 1 + (1 | s), d[-5, ], weights = n,
                                     family = "binomial", REML = FALSE, add.obs.re = FALSE))
  pair <- suppressMessages(paired_refits(m, r, NULL)())
  expect_equal(pglmm_response(pair[[1]]), pglmm_response(pair[[2]]))
  expect_equal(pglmm_size(pair[[2]]), d$n[-5])
  expect_equal(R2_diagnostics(m, r)$method, "Laplace")
})

test_that("automatic phyr bootstrap requires an identifiable design and simulator", {
  skip_if_not(utils::packageVersion("phyr") >= "1.9.9")
  d <- family_example()
  m <- suppressMessages(phyr::pglmm(counts ~ x + (1 | site), d, family = "poisson",
                                    add.obs.re = FALSE, REML = FALSE))
  bad <- m
  bad$bayes <- TRUE
  expect_error(response_generator(bad), "Bayesian")
  bad <- m
  bad$prior.weights <- rep(2, nrow(d))
  expect_error(response_generator(bad), "weights")
  bad <- m
  bad$call <- NULL
  expect_error(response_refitter(bad), "stored formula")
  bad <- m
  bad$data <- bad$data[-1, ]
  expect_error(response_refitter(bad), "fitted rows")
  bad <- m
  bad$data$.rr2_y <- 0
  expect_error(response_refitter(bad), "Reserved")
  bad <- m
  bad$data$x[1] <- bad$data$x[1] + 1
  expect_error(suppressMessages(response_refitter(bad)(d$counts)), "design changed")
})

test_that("known sampling variances are preserved in both refits", {
  skip_if_not("samp_var" %in% names(formals(phyr::pglmm)))
  skip_if_not(utils::packageVersion("phyr") >= "1.9.9")
  d <- family_example()
  d$vi <- runif(nrow(d), 0.05, 0.2)
  d$y <- d$x + rnorm(20)[d$site] + rnorm(nrow(d), sd = sqrt(d$vi + 0.3))
  m <- phyr::pglmm(y ~ x + (1 | site), d, samp_var = vi, REML = FALSE)
  r <- phyr::pglmm(y ~ 1 + (1 | site), d, samp_var = vi, REML = FALSE)
  pair <- paired_refits(m, r, NULL)()
  expect_equal(pair[[1]]$samp_var, m$samp_var)
  expect_equal(pair[[2]]$samp_var, r$samp_var)
  expect_message(ans <- R2(pair[[1]], pair[[2]]), "pglmm_heterogeneity")
  expect_equal(names(ans), c("R2_lik", "R2_pred"))
})

test_that("bootstrap forwards the beta residual scale to both refits", {
  skip_if_not(utils::packageVersion("phyr") >= "1.9.9")
  d <- family_example()
  m <- phyr::pglmm(b ~ x + (1 | site), d, family = "beta", REML = FALSE)
  r <- phyr::pglmm(b ~ 1 + (1 | site), d, family = "beta", REML = FALSE)
  b <- R2_boot(m, r, nsim = 2, seed = 52, sigma2_d = "delta")
  d$b <- simulate(m, re.form = NA, seed = 52)[[1]]
  mf <- phyr::pglmm(b ~ x + (1 | site), d, family = "beta", REML = FALSE)
  rf <- phyr::pglmm(b ~ 1 + (1 | site), d, family = "beta", REML = FALSE)
  expect_equal(b$draws[1, ], R2(mf, rf, sigma2_d = "delta"), tolerance = 1e-6)
})
