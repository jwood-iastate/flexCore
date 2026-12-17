# Unit a has rows 1-2, unit b row 3. Per-draw likelihoods:
#   unit a: 0.2*0.5, 0.4*0.5, 0.1*0.5 = 0.10, 0.20, 0.05 (sum 0.35)
#   unit b: 0.3, 0.3, 0.6 (sum 1.2)
ll <- log(rbind(c(0.2, 0.4, 0.1), c(0.5, 0.5, 0.5), c(0.3, 0.3, 0.6)))
unit <- c("a", "a", "b")

test_that("simulated log-likelihoods and weights match the hand calculation", {
  s <- rp_sim_loglik(ll, unit)
  expect_equal(unname(s$loglik), log(c(0.35, 1.2) / 3))
  expect_equal(unname(s$weights["a", ]), c(0.10, 0.20, 0.05) / 0.35)
  expect_equal(unname(s$weights["b", ]), c(0.25, 0.25, 0.5))
  expect_equal(s$units, c("a", "b"))
})

test_that("conditional means and SDs match the hand calculation", {
  # Unit a with values 1, 2, 3: mean (0.1 + 0.4 + 0.15) / 0.35 = 13/7,
  # second moment (0.1 + 0.8 + 0.45) / 0.35 = 27/7, variance 20/49.
  s <- rp_sim_loglik(ll, unit)
  vals <- matrix(c(1, 2, 3), 3, 3, byrow = TRUE)
  out <- rp_conditional(s$weights, vals, unit = unit)
  expect_equal(out$mean[1:2], c(13 / 7, 13 / 7))
  expect_equal(out$sd[1], sqrt(20) / 7)
  expect_equal(out$mean[3], 0.25 + 0.5 + 1.5)
})

test_that("extreme and degenerate likelihoods are handled", {
  s <- rp_sim_loglik(matrix(c(-1000, -1001), 1))
  expect_equal(unname(s$loglik), -1000 + log((1 + exp(-1)) / 2))
  d <- rp_sim_loglik(matrix(-Inf, 1, 3))
  expect_true(d$degenerate[[1]])
  expect_equal(unname(d$loglik), -Inf)
  expect_equal(unname(d$weights[1, ]), rep(1 / 3, 3))
})

test_that("conditional weights recover a conjugate Normal posterior", {
  # y | beta ~ N(beta, 1), beta ~ N(0, 1), y = 1: posterior N(0.5, 0.5)
  U <- unclass(rp_draws(1, R = 20000, K = 1,
                        rp_draw_settings("halton_shifted", seed = 3)))
  beta <- rp_coefficients(U, "n", mu = 0, scale = 1)[[1]]
  s <- rp_sim_loglik(dnorm(1, beta, 1, log = TRUE))
  post <- rp_conditional(s$weights, beta)
  expect_equal(post$mean, 0.5, tolerance = 0.01)
  expect_equal(post$sd, sqrt(0.5), tolerance = 0.01)
  expect_equal(unname(s$loglik), dnorm(1, 0, sqrt(2), log = TRUE),
               tolerance = 1e-3)
})
