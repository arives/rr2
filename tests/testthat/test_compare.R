test_that("named comparisons reproduce individual totals and partial R2s", {
  m <- lm(mpg ~ wt + hp, data = mtcars)
  r <- list(total = NULL, weight = update(m, . ~ hp), horsepower = update(m, . ~ wt))
  tab <- R2_compare(m, r, diagnostics = TRUE)
  expect_equal(tab$comparison, names(r))
  expect_equal(tab$baseline, c("automatic", "supplied", "supplied"))
  for (i in seq_along(r)) expect_equal(unlist(tab[i, 2:4]), R2(m, r[[i]]))
  expect_true(all(is.na(R2_compare(m, r, pred = FALSE)$R2_pred)))
  expect_error(R2_compare(m, unname(r)), "names")
  expect_error(R2_compare(m, list(a = NULL, a = NULL)), "unique")
  expect_error(R2_compare(m, list(total = NULL, wrong = lm(hp ~ 1, mtcars))), "wrong.*response")
})

test_that("comparison columns stay numeric when availability varies", {
  m <- nlme::gls(mpg ~ wt, mtcars, method = "ML")
  r <- list(total = NULL, restricted = nlme::gls(mpg ~ 1, mtcars))
  tab <- suppressMessages(R2_compare(m, r, diagnostics = TRUE))
  expect_true(is.finite(tab$R2_lik[1]))
  expect_true(is.na(tab$R2_lik[2]))
  expect_match(tab$lik_status[2], "Refit")
  expect_true(all(is.na(tab$R2_resid)))
  expect_equal(tab$R2_pred[2], R2_pred(m, r[[2]]))
})

test_that("comparison tables preserve labels, selected measures and their settings", {
  m <- glm(am ~ wt + mpg, data = mtcars, family = binomial())
  r <- update(m, . ~ wt)
  tab <- R2_compare(m, list("miles per gallon" = r, total = NULL), pred = FALSE,
                    sigma2_d = "rNS", diagnostics = TRUE)
  expect_equal(tab$comparison, c("miles per gallon", "total"))
  expect_equal(tab$R2_resid, c(R2_resid(m, r, "rNS"), R2_resid(m, sigma2_d = "rNS")))
  expect_true(all(is.na(tab$R2_pred)))
  expect_true(all(tab$pred_status == "available"))
  expect_equal(tab$reduced_model, c("glm", "glm"))
  for (invalid in list(list(), m, list(NULL), setNames(list(NULL), ""), setNames(list(NULL), NA_character_))) {
    expect_error(R2_compare(m, invalid), "nonempty")
  }
})

test_that("a comparison with no available requested measures keeps its row", {
  m <- glm(am ~ wt, data = mtcars, family = quasibinomial())
  expect_message(out <- R2(m, resid = FALSE, pred = FALSE), "quasi")
  expect_length(out, 0)
  expect_message(tab <- R2_compare(m, list(total = NULL), resid = FALSE,
                                   pred = FALSE, diagnostics = TRUE), "quasi")
  expect_equal(tab$comparison, "total")
  expect_true(all(is.na(tab[2:4])))
  expect_match(tab$lik_status, "quasi")
})

test_that("a NULL entry gives the same values as R2 without a reduced model", {
  m <- lm(mpg ~ wt, mtcars)
  expect_equal(unlist(R2_compare(m, list(total = NULL))[-1]), R2(m))
})
