test_that("refit_bootstrap resamples clusters and refits", {
  fit <- lm(mpg ~ wt, data = mtcars)
  b <- refit_bootstrap(fit, cluster = "cyl", R = 20, statistic = coef,
                       data = mtcars, seed = 1)
  expect_s3_class(b, "flex_bootstrap")
  expect_equal(dim(b$t), c(20L, 2L))
  expect_equal(b$n_failed, 0L)
  expect_equal(b$t0, unname(coef(fit)))
})

test_that("refit_bootstrap is reproducible with a seed and resamples rows", {
  fit <- lm(mpg ~ wt, data = mtcars)
  b1 <- refit_bootstrap(fit, R = 10, statistic = coef, data = mtcars,
                        seed = 42)
  b2 <- refit_bootstrap(fit, R = 10, statistic = coef, data = mtcars,
                        seed = 42)
  expect_equal(b1$t, b2$t)
  expect_null(b1$cluster)
})

test_that("refit_bootstrap counts failed refits", {
  fit <- lm(mpg ~ wt, data = mtcars)
  b <- suppressWarnings(
    refit_bootstrap(fit, R = 3, statistic = function(m) {
      if (identical(m, fit)) coef(m) else stop("boom")
    }, data = mtcars, seed = 1)
  )
  expect_equal(b$n_failed, 3L)
  expect_true(all(is.na(b$t)))
  expect_error(refit_bootstrap(fit, R = 3, data = mtcars), "statistic")
  expect_error(refit_bootstrap(fit, R = 3, statistic = coef), "data")
  expect_error(refit_bootstrap(fit, cluster = "nope", statistic = coef,
                               data = mtcars), "not in `data`")
})
