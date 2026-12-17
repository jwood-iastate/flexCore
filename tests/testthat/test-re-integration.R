# Random-intercept and random-slope integration (CORE-01b, part 3).

pois_logf <- function(y) function(eta) {
  m <- exp(eta)
  list(l = dpois(y, m, log = TRUE), d1 = y - m, d2 = -m)
}
norm_logf <- function(y) function(eta) {
  list(l = dnorm(y, eta, log = TRUE), d1 = y - eta, d2 = rep(-1, length(y)))
}
group_design <- function(g, s) {
  A <- matrix(0, length(g), max(g))
  A[cbind(seq_along(g), g)] <- s
  A
}

g <- c(1, 1, 1, 2, 2, 3, 3, 3, 3)
yn <- c(1.2, 0.4, 0.9, 2.1, 2.5, -0.3, 0.2, 0.6, 0.1)
eta0 <- seq(0.1, 0.9, by = 0.1)

test_that("Laplace and AGHQ are exact for normal outcomes", {
  s <- 0.8
  exact <- sum(vapply(1:3, function(j) {
    r <- (yn - eta0)[g == j]
    n <- length(r)
    c2 <- s^2 / (1 + n * s^2)
    -n / 2 * log(2 * pi) - log(1 + n * s^2) / 2 -
      (sum(r^2) - c2 * sum(r)^2) / 2
  }, numeric(1)))
  A <- group_design(g, s)
  md <- re_mode(numeric(3), eta0, A, norm_logf(yn))
  expect_equal(re_laplace(md), exact, tolerance = 1e-10)
  for (k in c(1, 5)) {
    expect_equal(re_aghq(md, g, 1, eta0, A, norm_logf(yn), n_nodes = k),
                 exact, tolerance = 1e-10)
  }
})

test_that("AGHQ matches one-dimensional integration for Poisson counts", {
  y <- c(0, 2, 1, 4, 3, 1, 0, 2, 5)
  s <- 0.6
  exact <- sum(vapply(1:3, function(j) {
    i <- g == j
    f <- function(u) vapply(u, function(v)
      exp(sum(dpois(y[i], exp(eta0[i] + s * v), log = TRUE))),
      numeric(1)) * dnorm(u)
    log(integrate(f, -10, 10, rel.tol = 1e-12)$value)
  }, numeric(1)))
  A <- group_design(g, s)
  md <- re_mode(numeric(3), eta0, A, pois_logf(y))
  expect_equal(re_aghq(md, g, 1, eta0, A, pois_logf(y), n_nodes = 25),
               exact, tolerance = 1e-9)
  expect_equal(re_aghq(md, g, 1, eta0, A, pois_logf(y), n_nodes = 1),
               re_laplace(md), tolerance = 1e-12)
  # Laplace is close but not exact for counts
  expect_lt(abs(re_laplace(md) - exact), 0.05)
  expect_gt(abs(re_laplace(md) - exact), 1e-6)
})

test_that("AGHQ converges for correlated random slopes", {
  y <- c(0, 2, 1, 4, 3, 1, 0, 2, 5)
  x <- c(-1, 0.5, 1, -0.4, 0.8, -1.2, 0.3, 0.9, 1.5)
  Lam <- matrix(c(0.5, 0.2, 0, 0.3), 2)
  A <- matrix(0, 9, 6)
  for (i in 1:9) A[i, (g[i] - 1) * 2 + 1:2] <- c(1, x[i]) %*% Lam
  md <- re_mode(numeric(6), eta0, A, pois_logf(y))
  l15 <- re_aghq(md, g, 2, eta0, A, pois_logf(y), n_nodes = 15)
  l25 <- re_aghq(md, g, 2, eta0, A, pois_logf(y), n_nodes = 25)
  expect_equal(l15, l25, tolerance = 1e-9)
  expect_equal(re_aghq(md, g, 2, eta0, A, pois_logf(y), n_nodes = 1),
               re_laplace(md), tolerance = 1e-12)
})

test_that("crossed designs use Laplace; AGHQ checks its layout", {
  y <- c(0, 2, 1, 4, 3, 1, 0, 2, 5)
  h <- c(1, 2, 1, 2, 1, 2, 1, 2, 1)
  A <- cbind(group_design(g, 0.5), group_design(h, 0.3))
  md <- re_mode(numeric(5), eta0, A, pois_logf(y))
  expect_true(is.finite(re_laplace(md)))
  expect_error(re_aghq(md, g, 2, eta0, A, pois_logf(y)), "q columns")
  expect_null(re_mode(0, 0, matrix(1), function(eta)
    list(l = NA, d1 = NA, d2 = NA)))
})
