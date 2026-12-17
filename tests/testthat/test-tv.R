# Expected bases are written out by hand from the definitions:
#   step:  B[t, k] = 1 if t >= k
#   level: B[t, k] = 1 if t == k
#   hinge: B[t, k] = max(t - k + 1, 0)
# Each row is then multiplied by x.

year <- c(2016, 2017, 2018)
x <- c(1, 2, 3)

test_that("step basis matches the hand calculation", {
  m <- tv(x, time = year)
  expected <- rbind(c(1, 0, 0), c(2, 2, 0), c(3, 3, 3))
  expect_equal(unclass(m)[, ], expected, ignore_attr = TRUE)
  expect_equal(colnames(m), c("year2016", "year_step2017", "year_step2018"))
  expect_s3_class(m, "flex_tv")
  expect_s3_class(m, "tv")
  expect_equal(attr(m, "levels"), year)
  expect_equal(attr(m, "basis"), "step")
})

test_that("level and hinge bases match the hand calculation", {
  expect_equal(unclass(tv(x, time = year, basis = "level"))[, ],
               diag(c(1, 2, 3)), ignore_attr = TRUE)
  hinge <- rbind(c(1, 0, 0), c(2, 1, 0), c(3, 2, 1)) * x
  m <- tv(x, time = year, basis = "hinge")
  expect_equal(unclass(m)[, ], hinge, ignore_attr = TRUE)
  expect_equal(colnames(m),
               c("year_hinge2016", "year_hinge2017", "year_hinge2018"))
})

test_that("intercepts, factors and fixed levels work", {
  m <- tv(1, time = year)
  expect_equal(unclass(m)[, 1], c(1, 1, 1))
  f <- factor(c("b", "a", "b"), levels = c("b", "a"))
  mf <- tv(c(1, 1, 1), time = f, basis = "level")
  expect_equal(colnames(mf), c("fb", "fa"))
  expect_equal(unclass(mf)[, ], rbind(c(1, 0), c(0, 1), c(1, 0)),
               ignore_attr = TRUE)
  fixed <- tv(1, time = 2017, levels = year)
  expect_equal(unclass(fixed)[1, ], c(1, 1, 0), ignore_attr = TRUE)
})

test_that("unknown periods are handled as requested", {
  expect_error(tv(1, time = 2020, levels = year), "not in the estimation data")
  near <- tv(1, time = 2020, levels = year, new_time = "nearest")
  expect_equal(unclass(near)[1, ], c(1, 1, 1), ignore_attr = TRUE)
  expect_error(tv(x, time = year, basis = "smooth"), "smooth terms")
  expect_error(tv(c("a", "b", "c"), time = year), "must be numeric")
  expect_error(tv(x, time = c(2016, 2016, 2016)), "fewer than two")
  expect_error(tv(c(1, 2), time = year), "different lengths")
})

test_that("predictions reuse the estimation periods", {
  d <- data.frame(y = c(2, 3, 5, 4, 6, 9), x = c(1, 2, 3, 2, 3, 1),
                  year = rep(2016:2018, 2))
  fit <- lm(y ~ tv(x, time = year), data = d)
  b <- unname(coef(fit))
  # At year 2017 with x = 1 the step columns are (1, 1, 0).
  expect_equal(unname(predict(fit, newdata = data.frame(x = 1, year = 2017))),
               b[1] + b[2] + b[3])
  pv <- attr(terms(fit), "predvars")
  expect_equal(eval(pv[[3]]$levels), 2016:2018)
})
