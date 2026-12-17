mgf_numeric <- function(density, lower, upper, t) {
  integrate(function(b) exp(t * b) * density(b), lower, upper)$value
}

test_that("closed-form MGFs match numerical integration", {
  expect_equal(rp_log_mgf("n", 1, mu = 0.2, sigma = 0.5), 0.2 + 0.125)
  expect_equal(rp_mgf("u", 0.7, mu = 1, sigma = 0.5),
               mgf_numeric(function(b) dunif(b, 0.5, 1.5), 0.5, 1.5, 0.7))
  tri <- function(b) pmax(0, 1 - abs(b - 1) / 2) / 2   # on [-1, 3]
  expect_equal(rp_mgf("t", -0.4, mu = 1, sigma = 2),
               mgf_numeric(tri, -1, 3, -0.4))
  expect_equal(rp_mgf("g", 0.5, mu = 2, sigma = 1),
               mgf_numeric(function(b) dgamma(b, shape = 4, rate = 2), 0,
                           60, 0.5))   # a finite range: exp(t b) overflows near Inf
  expect_equal(rp_log_mgf("u", 1e-10, mu = 2, sigma = 1), 2e-10)
})

test_that("existence and degenerate cases are reported", {
  expect_identical(rp_mean_exists("ln", c(-1, 0, 1), mu = 0, sigma = 1),
                   c(TRUE, TRUE, FALSE))
  expect_identical(rp_mean_exists("g", c(1, 3), mu = 2, sigma = 1),
                   c(TRUE, FALSE))
  expect_equal(rp_log_mgf("g", 3, mu = 2, sigma = 1), Inf)
  expect_equal(rp_log_mgf("ln", 1, mu = 0, sigma = 1), Inf)
  expect_equal(rp_log_mgf("ln", 0, mu = 0, sigma = 1), 0)
  expect_equal(rp_log_mgf("ln", 2, mu = 0.3, sigma = 0), 2 * exp(0.3))
})

test_that("the lognormal Laplace approximation is accurate for t < 0", {
  skip_if_not_installed("lamW")
  num <- mgf_numeric(function(b) dlnorm(b, 0.2, 0.6), 0, Inf, -0.8)
  expect_equal(rp_mgf("ln", -0.8, mu = 0.2, sigma = 0.6), num,
               tolerance = 0.01)
})

test_that("the multivariate normal log-link mean includes covariance", {
  # x = (1, 2): x'mu = 0.1 + 0.4 = 0.5; x'Sigma x = 1 + 2 + 8 = 11
  Sigma <- matrix(c(1, 0.5, 0.5, 2), 2)
  expect_equal(rp_mvn_log_mgf(cbind(1, 2), c(0.1, 0.2), Sigma), 0.5 + 5.5)
})
