U2 <- unclass(rp_draws(1, R = 8192, K = 2,
                       rp_draw_settings("halton_shifted", seed = 21)))

test_that("a diagonal Cholesky factor gives the uncorrelated draws", {
  for (pair in list(c("t", "u"), c("ln", "g"))) {
    mu <- if (pair[2] == "g") c(0.3, 2) else c(1, -0.5)
    sc <- c(0.4, 0.7)
    a <- rp_coefficients(U2, pair, mu = mu, scale = sc)
    b <- rp_coefficients(U2, pair, mu = mu, L = diag(sc))
    expect_equal(b, a, tolerance = 1e-8)
  }
})

test_that("closed-form moments of each margin are reproduced", {
  # Variances: triangular with half-width s, s^2 / 6; uniform, s^2 / 3;
  # lognormal mean exp(mu + s^2 / 2); gamma mean mu and SD s.
  m <- rp_copula_moments(c("t", "u", "ln", "g"), mu = c(1, 0, 0.2, 2),
                         L = diag(c(0.6, 0.9, 0.3, 0.5)))
  expect_equal(m$mean, c(1, 0, exp(0.2 + 0.045), 2), tolerance = 1e-5)
  expect_equal(diag(m$cov), c(0.36 / 6, 0.81 / 3,
                              (exp(0.09) - 1) * exp(0.4 + 0.09), 0.25),
               tolerance = 1e-4)
})

test_that("copula draws match the quadrature moments", {
  L <- matrix(c(0.5, 0.3, 0, 0.4), 2)
  B <- rp_coefficients(U2, c("t", "ln"), mu = c(1, 0), L = L)
  draws <- cbind(B[[1]][1, ], B[[2]][1, ])
  m <- rp_copula_moments(c("t", "ln"), mu = c(1, 0), L = L)
  expect_equal(colMeans(draws), m$mean, tolerance = 0.005)
  expect_equal(unname(cov(draws)), m$cov, tolerance = 0.03)
  expect_true(m$cov[1, 2] > 0)
})

test_that("an upper-triangular factor is rejected", {
  expect_error(rp_coefficients(U2, c("t", "u"), mu = 0,
                               L = matrix(c(1, 0, 0.5, 1), 2)),
               "lower triangular")
})

test_that("compact copula derivatives expand to the engine's form", {
  set.seed(3)
  Z <- replicate(3, matrix(rnorm(12), 3, 4), simplify = FALSE)
  L <- matrix(c(0.6, 0.2, -0.3, 0, 0.5, 0.25, 0, 0, 0.4), 3)
  for (d in c("n", "ln", "t", "u", "g")) {
    ct <- rp_copula_term(Z, 3, d, L, mu = 1.2, multiplier = c(1, 0.8, 1.1),
                         deriv = TRUE)
    eng <- rp_coefficient_derivatives(lapply(Z, pnorm), c("n", "n", d),
                                      mu = c(0, 0, 1.2), L = L,
                                      multiplier = c(1, 0.8, 1.1))[[3]]
    expect_equal(ct$beta, eng$beta, tolerance = 1e-10)
    expect_equal(ct$deviation, ct$beta - 1.2, tolerance = 1e-10)
    for (l in 1:3) {
      expect_equal(ct$a * L[3, l] + ct$b * Z[[l]], eng$d_chol[[l]],
                   tolerance = 1e-8)
    }
  }
  g <- rp_gamma_copula(c(-1, 0, 1), mu = 2, sd = 0.5)$c
  expect_equal(g, qgamma(pnorm(c(-1, 0, 1)), shape = 16, rate = 8),
               tolerance = 1e-12)
})
