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
