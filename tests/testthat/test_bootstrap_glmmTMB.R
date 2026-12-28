test_that("glmmTMB paired bootstrap uses the same draw in both row orders", {
  skip_if_not_installed("glmmTMB")
  d <- lme4::sleepstudy
  m <- glmmTMB::glmmTMB(Reaction ~ Days + (1 | Subject), data = d)
  r <- glmmTMB::glmmTMB(Reaction ~ 1 + (1 | Subject), data = d[nrow(d):1, ])
  b <- R2_boot(m, r, nsim = 2, seed = 7)
  d$Reaction <- simulate(m, seed = 7)[[1]]
  manual <- R2(glmmTMB::glmmTMB(Reaction ~ Days + (1 | Subject), data = d),
               glmmTMB::glmmTMB(Reaction ~ 1 + (1 | Subject), data = d[nrow(d):1, ]))
  expect_equal(b$draws[1, ], manual)
  d$Days[1] <- 3
  expect_error(response_refitter(m)(d$Reaction), "design changed")
  m$sdr$pdHess <- FALSE
  expect_error(check_refit(m), "Hessian")
  expect_match(R2_diagnostics(m)$lik_status, "Hessian")
})

test_that("glmmTMB paired refits preserve grouped binomial counts and trial weights", {
  skip_if_not_installed("glmmTMB")
  d <- family_example()
  d$x[2] <- NA
  m <- glmmTMB::glmmTMB(cbind(k, n-k) ~ x + (1 | site), data = d, family = binomial(),
                         na.action = na.exclude)
  r <- glmmTMB::glmmTMB(k/n ~ 1, data = d[-2, ], family = binomial(), weights = n)
  set.seed(42)
  pair <- paired_refits(m, r, NULL)()
  y <- simulate(m, seed = 42)[[1]]
  expect_equal(comparison_data(pair[[1]])$y, y[, 1] / rowSums(y))
  expect_equal(comparison_data(pair[[1]]), comparison_data(pair[[2]]))
  expect_equal(comparison_data(pair[[1]])$w, d$n[-2])
})

test_that("glmmTMB bootstrap keeps offsets and zero inflation", {
  skip_if_not_installed("glmmTMB")
  d <- family_example(TRUE)
  d$o <- log(d$n)
  m <- glmmTMB::glmmTMB(counts ~ x + (1 | site), data = d, family = poisson(),
                         offset = o, ziformula = ~ 1)
  y <- simulate(m, seed = 18)[[1]]
  f <- response_refitter(m)(y)
  expect_equal(tmb_offset(f), d$o)
  expect_equal(tmb_zi(f), "constant")
  expect_equal(comparison_data(f)$y, as.numeric(y))
})
