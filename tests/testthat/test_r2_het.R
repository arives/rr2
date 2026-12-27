context("explained heterogeneity")

set.seed(55)
d <- data.frame(study = factor(rep(1:20, each = 5)), x = rnorm(100), vi = runif(100, 0.04, 0.25))
d$y <- 0.7 * d$x + rnorm(20)[d$study] + rnorm(100, sd = sqrt(0.4 + d$vi))

test_that("known sampling error is excluded with and without a residual term", {
  skip_if_not("samp_var" %in% names(formals(phyr::pglmm)))
  for (res in c(TRUE, FALSE)) {
    m <- phyr::pglmm(y ~ x + (1 | study), data = d, samp_var = vi, add.obs.re = res)
    r <- phyr::pglmm(y ~ 1 + (1 | study), data = d, samp_var = vi, add.obs.re = res)
    expected <- 1 - sum(m$s2r, m$s2resid) / sum(r$s2r, r$s2resid)
    expect_equal(R2_het(m, r), expected)
    expect_equal(R2_het(m, m), 0)
    expect_error(R2_resid(m, r), "R2_het")
    expect_message(ans <- R2(m, r), "R2_het")
    expect_equal(names(ans), c("R2_lik", "R2_pred"))
    expect_error(R2_het(m), "mod.r")
    expect_error(R2_het(m, lm(y ~ 1, data = d)), "samp_var")
    other <- r
    other$samp_var[1] <- 2 * other$samp_var[1]
    expect_error(R2_het(m, other), "sampling variances")
    other <- r
    other$REML <- !r$REML
    expect_error(R2_het(m, other), "REML")
    r$s2r[] <- 0
    if (res) r$s2resid[] <- 0
    expect_error(R2_het(m, r), "zero heterogeneity")
    expect_equal(R2_het(r, m), 1)
  }
})

test_that("slope contributions are invariant to the units of the covariate", {
  skip_if_not("samp_var" %in% names(formals(phyr::pglmm)))
  set.seed(99)
  d$z <- rnorm(nrow(d))
  d$y <- d$y + d$z * rnorm(20)[d$study]
  fit <- function(d) {
    m <- phyr::pglmm(y ~ x + (1 | study) + (z | study), data = d, samp_var = vi)
    r <- phyr::pglmm(y ~ 1 + (1 | study) + (z | study), data = d, samp_var = vi)
    # The diagonal of Z G Z' has one intercept and one slope per row.
    h <- function(f) mean(f$s2r[["1|study"]] + d$z^2 * f$s2r[["z|study"]]) + unname(f$s2resid)
    expect_gt(m$s2r[["z|study"]], 0)
    expect_equal(R2_het(m, r), 1 - h(m) / h(r))
    expect_lt(R2_het(r, m), 0)
    R2_het(m, r)
  }
  expect_equal(fit(d), fit(transform(d, z = 2 * z)), tolerance = 1e-5)
})

test_that("phylogenetic variances use the scale of the covariance matrix", {
  skip_if_not("samp_var" %in% names(formals(phyr::pglmm)))
  set.seed(127)
  tree <- ape::rcoal(20, tip.label = levels(d$study))
  tree$edge.length <- 3 * tree$edge.length
  fit <- function(f) suppressMessages(phyr::pglmm(f, data = d, cov_ranef = list(study = tree),
                                                 samp_var = vi, standardize_cov = "none"))
  m <- fit(y ~ x + (1 | study__))
  r <- fit(y ~ 1 + (1 | study__))
  h <- function(f) sum(f$s2r * f$scale_factors[names(f$s2r)], f$s2resid)
  expect_equal(R2_het(m, r), 1 - h(m) / h(r))
})

test_that("comparative models agree with phyr's total heterogeneity", {
  skip_if_not("samp_var" %in% names(formals(phyr::pglmm_compare)))
  skip_if_not("pglmm_heterogeneity" %in% getNamespaceExports("phyr"))
  set.seed(401)
  tree <- ape::rcoal(nrow(d), tip.label = rownames(d))
  d$y <- d$y + ape::rTraitCont(tree, sigma = 2)[rownames(d)]
  fit <- function(f) suppressMessages(phyr::pglmm_compare(f, data = d, phy = tree, samp_var = vi))
  m <- fit(y ~ x)
  r <- fit(y ~ 1)
  h <- function(f) phyr::pglmm_heterogeneity(f)$table["total", "Variance"]
  expect_equal(R2_het(m, r), 1 - h(m) / h(r))
})
