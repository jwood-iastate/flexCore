test_that("standardized draws match the hand calculation", {
  # Triangular quantile on [-1, 1]: sqrt(2U) - 1 below 1/2, 1 - sqrt(2(1 - U)) above
  expect_equal(rp_standardize(c(0.125, 0.5, 0.875), "t"), c(-0.5, 0, 0.5))
  expect_equal(rp_standardize(c(0.25, 0.75), "u"), c(-0.5, 0.5))
  expect_equal(rp_standardize(0.975, "n"), qnorm(0.975))
  expect_equal(rp_standardize(0.3, "g"), 0.3)
  expect_error(rp_standardize(0.5, "beta"), "Unknown random-parameter")
})

test_that("coefficient draws follow each parameterization", {
  U <- list(matrix(0.5), matrix(0.5), matrix(1), matrix(0))
  B <- rp_coefficients(U, c("n", "ln", "u", "t"), mu = c(1, 0.5, 2, 3),
                       scale = c(1, 1, 0.5, 2))
  expect_equal(B[[1]][1, 1], 1)
  expect_equal(B[[2]][1, 1], exp(0.5))
  expect_equal(B[[3]][1, 1], 2.5)   # upper end of [2 - 0.5, 2 + 0.5]
  expect_equal(B[[4]][1, 1], 1)     # lower end of [3 - 2, 3 + 2]
})

test_that("gamma draws have the stated mean and SD", {
  U <- rp_draws(1, R = 4096, K = 1, rp_draw_settings("halton_shifted", seed = 1))
  b <- rp_coefficients(unclass(U), "g", mu = 2, scale = 1)[[1]][1, ]
  expect_equal(mean(b), 2, tolerance = 0.005)
  expect_equal(sd(b), 1, tolerance = 0.02)
})

test_that("correlated normal draws have covariance L L'", {
  L <- matrix(c(1, 0.5, 0, sqrt(0.75)), 2, 2)
  U <- unclass(rp_draws(1, R = 8192, K = 2,
                        rp_draw_settings("halton_shifted", seed = 2)))
  B <- rp_coefficients(U, c("n", "n"), mu = c(0, 1), L = L)
  draws <- cbind(B[[1]][1, ], B[[2]][1, ])
  expect_equal(unname(cov(draws)), L %*% t(L), tolerance = 0.02)
  expect_equal(colMeans(draws), c(0, 1), tolerance = 0.01)
  # Mixed normal and non-normal terms now go through the copula
  Bg <- rp_coefficients(U, c("n", "g"), mu = c(0, 1), L = L)
  expect_true(all(Bg[[2]] > 0))
  expect_equal(Bg[[1]], B[[1]])
})

test_that("heterogeneity in means and variances follows the stated form", {
  loc <- rp_locations(c(1, 2), c("n", "g"), n = 2,
                      X_het_mean = matrix(c(1, 2)),
                      het_mean_coefs = c(0.1, 0.5),
                      X_het_var = matrix(c(0, 1)), het_var_coefs = log(2))
  expect_equal(loc$mu[, 1], c(1.1, 1.2))
  expect_equal(loc$mu[, 2], 2 * exp(c(0.5, 1)))
  expect_equal(loc$multiplier, c(1, 2))
})

test_that("the linear predictor sums X times each coefficient", {
  B <- list(matrix(c(1, 2), 1), matrix(c(3, 4), 1))
  expect_equal(rp_linear_predictor(cbind(1, 2), B), matrix(c(7, 10), 1))
  expect_error(rp_linear_predictor(cbind(1), B), "one column per")
})
