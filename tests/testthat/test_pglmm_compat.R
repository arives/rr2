test_that("community variance matches slopes, nested terms and covariance scales by name", {
  x <- c(1, 2, 3)
  m <- list(s2r = c("1|a" = 4, "x|a" = 9), s2n = c("1|obs" = 2),
            random.effects = list("1|obs" = list(diag(3)), "x|a" = list(x, 1:3, NULL),
                                  "1|a" = list(1, 1:3, NULL)),
            scale_factors = c("1|obs" = 1, "x|a" = 2, "1|a" = 2),
            spatial = list(cor = c("1+x|a" = -0.5)))
  expect_equal(pglmm_ranef_var(m), 2 + 2 * mean(4 + 9 * x^2 - 6 * x))
  m$spatial <- m$scale_factors <- NULL
  m$random.effects[["x|a"]][[3]] <- diag(2, 3)
  expect_equal(pglmm_ranef_var(m), 2 + 4 + 18 * mean(x^2))
})

test_that("sparse Bayesian summaries support slopes, fitted means and offsets", {
  # The relevant fields of an INLA fit, without requiring INLA.
  d <- data.frame(x = c(-1, 0, 2, 3), y = c(2, 1, 3, 8), o = log(1:4))
  m <- structure(list(bayes = TRUE, bayes_sparse = list(method = "precision"),
                      family = "poisson", formula = y ~ x + offset(o), data = d,
                      Y = d$y, X = model.matrix(~ x, d), B = c(0.1, 0.2),
                      mu = data.frame(mean = c(1, 1.5, 3.5, 7)),
                      random.effects = list("x|sp" = NULL, "1|obs" = NULL),
                      re_terms = list("x|sp" = list(lhs = "x")),
                      s2r = c("x|sp" = 0.5), s2n = c("1|obs" = 0.1),
                      scale_factors = c("x|sp" = 1, "1|obs" = 1)),
                 class = "communityPGLMM")
  r <- glm(y ~ 1 + offset(o), family = poisson(), data = d)
  expect_equal(pglmm_ranef_var(m), 0.5 * mean(d$x^2) + 0.1)
  expect_equal(R2_pred(m), 1 - var(d$y - m$mu$mean) / var(d$y - fitted(r)))
  expect_equal(suppressMessages(R2(m)), suppressMessages(R2(m, r)))
  expect_equal(suppressMessages(R2(m, m)), c(R2_resid = 0, R2_pred = 0))
})

test_that("old and new comparative covariance representations give the same variance", {
  phy <- ape::read.tree(text = "((a:1,b:2):1,c:1);")
  V <- 2 * ape::vcv(phy)
  m <- list(phy = phy, s2n = c("1|obs" = 0.5, "1|sp__" = 3),
            scale_factors = c("1|obs" = 1, "1|sp__" = mean(diag(V))))
  expected <- 3 * prod(diag(V))^(1 / 3) + 0.5
  expect_equal(pglmm_compare_ranef_var(m), expected)
  m$vcv.phy <- list(V)
  expect_equal(pglmm_compare_ranef_var(m), expected)
  m$s2n <- 3
  expect_equal(pglmm_compare_ranef_var(m), expected - 0.5)
  m$scale_factors <- m$vcv.phy <- NULL
  expect_equal(pglmm_compare_ranef_var(m), (expected - 0.5) / mean(diag(V)))
})

test_that("unnamed legacy terms match nested and non-nested variances", {
  # Stored variances are in s2r, s2n order even if nested terms occur first.
  m <- list(s2r = 2, s2n = 3,
            random.effects = list(list(list(diag(c(2, 4)))), list(1:3, 1:3, NULL)))
  expect_equal(pglmm_ranef_var(m), 2 * mean((1:3)^2) + 3 * 3)
  m$s2r <- 1:2
  expect_error(pglmm_ranef_var(m), "match the random terms")
  m <- list(s2r = c("x|a" = 1), random.effects = list("1|b" = list(1, 1:3, NULL)))
  expect_error(pglmm_ranef_var(m), "match the random terms")
  m$bayes_sparse <- list()
  expect_error(pglmm_ranef_var(m), "Missing covariate")
})

test_that("legacy INLA fits recover trials and the correct zero-inflation family", {
  m <- list(family = "zeroinflatedbinomial1", bayes = TRUE, Y = c(1, 3, 0),
            inla.model = list(.args = list(Ntrials = c(2, 4, 6))))
  expect_equal(pglmm_response(m), c(0.5, 0.75, 0))
  expect_equal(pglmm_link(m), "logit")
  expect_equal(pglmm_zi_family(m), "binomial")
  m$inla.model <- NULL
  expect_equal(pglmm_size(m), 1)
  m$family <- "zeroinflatedpoisson1"
  expect_equal(pglmm_zi_family(m), "poisson")
  m$family <- "zeroinflatednbinomial1"
  expect_equal(pglmm_zi_family(m), "nbinomial")
})

test_that("Gaussian comparative residuals use the fitted scale for any tree units", {
  phy <- ape::read.tree(text = "((a:1,b:2):1,c:1);")
  # Mean tip depth = 2, total length = 5. This target scale is neither
  # the original depth nor the unit mean diagonal.
  m <- structure(list(phy = phy, X = matrix(1, 3, 1), s2resid = 0.7, s2n = 2,
                      scale_factors = c("1|sp__" = 1.5)), class = "pglmm_compare")
  expected <- 0.7 + 2 * (1.5 / 2) * 5 / 3
  expect_equal(pglmm_resid_var(m), expected)
  m$phy$edge.length <- 100 * phy$edge.length
  expect_equal(pglmm_resid_var(m), expected)
  m$scale_factors <- NULL
  m$vcv.phy <- list(ape::vcv(phy) * 1.5 / 2)
  expect_equal(pglmm_resid_var(m), expected)
  m$vcv.phy <- NULL
  expect_equal(pglmm_resid_var(m), 0.7 + 2 * 500 / 3)
})

test_that("Gaussian predictions include the fixed trend on the response scale", {
  # Crossed random effects and a large positive mean as in a legacy phyr fit.
  d <- expand.grid(site = 1:4, sp = 1:3)
  y <- 150 + 20 * d$site + 3 * d$sp + sin(seq_len(nrow(d)))
  V <- 4 * outer(d$site, d$site, "==") + 2 * outer(d$sp, d$sp, "==")
  A <- V + diag(0.7, nrow(d))
  make_fit <- function(f) {
    X <- model.matrix(f, d)
    B <- solve(crossprod(X, solve(A, X)), crossprod(X, solve(A, y)))
    structure(list(Y = y, X = X, B = B, H = y - X %*% B, iV = solve(A),
                   s2resid = 0.7, family = "gaussian", bayes = FALSE, REML = FALSE),
              class = "communityPGLMM")
  }
  m <- make_fit(~ site)
  r <- make_fit(~ 1)
  for (method in c("tip_rm", "nearest_node")) {
    errors <- function(fit) {
      h <- y - drop(fit$X %*% fit$B)
      if (method == "tip_rm") return(tip_errors(A, h))
      h - drop(V %*% solve(A, h))
    }
    total <- 1 - var(errors(m)) / var(y)
    partial <- 1 - var(errors(m)) / var(errors(r))
    expect_equal(R2_pred(m, gaussian.pred = method), total)
    expect_equal(R2_pred(m, r, gaussian.pred = method), partial)
    expect_equal(R2_compare(m, list(total = NULL, trend = r), lik = FALSE,
                            resid = FALSE, gaussian.pred = method)$R2_pred, c(total, partial))
    if (method == "tip_rm") expect_equal(R2_pred(m), total)
  }
  expect_error(R2_pred(m, gaussian.pred = "other"), "tip_rm")

  # Reproduce the residual-only phyr implementation even with current phyr.
  old_predict <- function(x, gaussian.pred) {
    h <- as.numeric(x$H)
    data.frame(Y_hat = h - tip_errors(A, h))
  }
  score <- pred_r2.pglmm
  environment(score) <- list2env(list(pglmm_predicted_values = old_predict),
                                 parent = environment(score))
  expect_equal(score(m, NULL, gaussian.pred = "tip_rm"), 1 - var(tip_errors(A, drop(m$H))) / var(y))
})
