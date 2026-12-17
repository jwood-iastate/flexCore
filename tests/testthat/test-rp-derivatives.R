# The analytic score of a small simulated Poisson model is compared with a
# central-difference gradient of the simulated log-likelihood, holding the
# uniform draws fixed (common random numbers).

unit <- c(1, 1, 2, 2, 3, 3)
y <- c(0, 2, 1, 4, 3, 1)
X <- cbind(c(0.5, 1, -0.3, 0.8, 1.2, -0.6), c(1, 0.4, 0.9, -0.5, 0.2, 1.1))
Xhm <- matrix(c(0.2, 0.2, -0.4, -0.4, 1, 1))
Xhv <- matrix(c(0.1, 0.1, 0.5, 0.5, -0.3, -0.3))
U <- rp_expand(rp_draws(3, R = 200, K = 2,
                        rp_draw_settings("halton_shifted", seed = 11)), unit)

sim_ll <- function(theta, dists, correlated = FALSE) {
  p <- unpack(theta, correlated)
  loc <- rp_locations(p$location, dists, nrow(X), Xhm, p$het_mean, Xhv,
                      p$het_var)
  B <- rp_coefficients(U, dists, loc$mu, p$scale, p$L, loc$multiplier)
  eta <- 0.1 + rp_linear_predictor(X, B)
  ll <- dpois(y, exp(eta), log = TRUE)
  sum(rp_sim_loglik(ll, unit)$loglik)
}

unpack <- function(theta, correlated) {
  if (correlated) {
    L <- matrix(0, 2, 2)
    L[lower.tri(L, diag = TRUE)] <- theta[3:5]
    return(list(location = theta[1:2], scale = NULL, L = L,
                het_mean = theta[6:7], het_var = theta[8]))
  }
  list(location = theta[1:2], scale = theta[3:4], L = NULL,
       het_mean = theta[5:6], het_var = theta[7])
}

analytic <- function(theta, dists, correlated = FALSE) {
  p <- unpack(theta, correlated)
  loc <- rp_locations(p$location, dists, nrow(X), Xhm, p$het_mean, Xhv,
                      p$het_var)
  B <- rp_coefficients(U, dists, loc$mu, p$scale, p$L, loc$multiplier)
  mu <- exp(0.1 + rp_linear_predictor(X, B))
  s <- rp_sim_loglik(dpois(y, mu, log = TRUE), unit)
  A <- s$weights[as.character(unit), ] * (y - mu)   # Poisson: d log f / d eta
  terms <- rp_score_terms(A, X, U, dists, p$location, p$scale, p$L,
                          Xhm, p$het_mean, Xhv, p$het_var)
  colSums(terms$all)
}

numeric_grad <- function(f, theta, h = 1e-6) {
  vapply(seq_along(theta), function(j) {
    e <- replace(numeric(length(theta)), j, h)
    (f(theta + e) - f(theta - e)) / (2 * h)
  }, numeric(1))
}

check_grad <- function(dists, theta, correlated = FALSE, tolerance = 1e-6) {
  num <- numeric_grad(function(t) sim_ll(t, dists, correlated), theta)
  expect_equal(unname(analytic(theta, dists, correlated)), num,
               tolerance = tolerance)
}

test_that("score terms match numerical gradients for n and ln terms", {
  check_grad(c("n", "ln"), c(0.2, -0.5, 0.3, 0.4, 0.1, -0.2, 0.3))
})

test_that("score terms match numerical gradients for t and u terms", {
  check_grad(c("t", "u"), c(0.1, 0.3, 0.5, -0.4, 0.2, 0.1, -0.2))
})

test_that("score terms match numerical gradients for gamma terms", {
  check_grad(c("g", "n"), c(0.6, 0.1, 0.25, 0.3, 0.2, -0.1, 0.2),
             tolerance = 1e-5)
})

test_that("score terms match numerical gradients for correlated normals", {
  check_grad(c("n", "n"), c(0.1, -0.2, 0.4, 0.15, 0.3, 0.1, 0.2, -0.3),
             correlated = TRUE)
})

test_that("score terms match numerical gradients for copula-linked terms", {
  check_grad(c("t", "ln"), c(0.1, -0.3, 0.35, 0.2, 0.3, 0.15, -0.1, 0.2),
             correlated = TRUE)
  check_grad(c("g", "u"), c(0.8, 0.2, 0.3, 0.1, 0.25, 0.1, -0.2, 0.2),
             correlated = TRUE, tolerance = 1e-5)
})

test_that("derivative lists have the documented structure", {
  d <- rp_coefficient_derivatives(U, c("ln", "g"), mu = c(0.2, 1),
                                  scale = c(0.5, -0.3))
  expect_named(d[[1]], c("beta", "d_location", "d_scale", "d_log_multiplier"))
  expect_equal(dim(d[[2]]$d_scale), c(6L, 200L))
  L <- diag(2)
  dc <- rp_coefficient_derivatives(U, c("n", "n"), mu = 0, L = L)
  expect_null(dc[[1]]$d_chol[[2]])
  expect_equal(dc[[2]]$d_chol[[1]], qnorm(U[[1]]))
})
