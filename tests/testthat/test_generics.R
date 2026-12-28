# Every registered class needs the methods without a usable default.
test_that("each supported class has the required methods and reduced classes", {
  ns <- environment(fit_type)
  has <- function(generic, classes) {
    any(vapply(paste(generic, classes, sep = "."), exists, logical(1), envir = ns, inherits = FALSE))
  }
  for (type in names(fit_types)) {
    classes <- fit_types[[type]]$class
    expect_equal(classes[1], type)
    required <- c("pred_r2", "resid_r2", "response_generator", "response_refitter")
    if (type == "phyloglm") required <- required[-(1:2)]
    for (generic in required) expect_true(has(generic, classes), label = paste(generic, type))
    expect_true(all(fit_types[[type]]$reduced %in% names(fit_types)))
  }
})

test_that("classes that only inherit from a supported class are not accepted", {
  a <- aov(mpg ~ factor(cyl), mtcars)
  expect_equal(fit_type(a), "unsupported")
  expect_error(R2(a), "Unsupported")
  expect_error(R2(NULL), "Unsupported")
  expect_equal(fit_type(lm(mpg ~ wt, mtcars)), "lm")
})

test_that("methods are registered, so generics can be passed to other functions", {
  fits <- list(lm(mpg ~ wt, mtcars), nlme::gls(mpg ~ wt, mtcars))
  f <- n_obs
  expect_equal(eval(quote(lapply(fits, f)), list(fits = fits, f = f), globalenv()), list(32L, 32L))
})

test_that("unregistered lm subclasses cannot bypass the registry", {
  ordinary <- lm(mpg ~ 1, mtcars)
  for (other in list(aov(mpg ~ factor(cyl), mtcars), MASS::rlm(mpg ~ wt, mtcars))) {
    for (fun in list(partialR2, partialR2adj)) {
      expect_error(fun(other, ordinary), "fitted by lm")
      expect_error(fun(ordinary, other), "fitted by lm")
    }
  }
  d <- community_example()$data
  m <- suppressMessages(phyr::pglmm(g ~ x + (1 | site), d, REML = FALSE))
  r <- glm(g ~ 1, data = d)
  class(r) <- c("gam", "glm", "lm")
  r$method <- "REML"
  for (fun in list(R2, R2_lik, R2_resid, R2_pred, R2_diagnostics)) {
    expect_error(fun(m, r), "mod.r must be")
  }
  expect_error(R2_compare(m, list(bad = r)), "bad.*mod.r must be")
  expect_error(R2_boot(m, r, nsim = 2), "mod.r must be")
})
