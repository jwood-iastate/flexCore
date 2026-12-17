y <- c(0, 2, 1, 4, 3)
x <- c(0.5, 1, -0.3, 0.8, 1.2)
ll <- function(settings, R) {
  U <- rp_expand(rp_draws(5, R = R, K = 1, settings), 1:5)
  B <- rp_coefficients(U, "n", mu = 0.6, scale = 0.4)
  l <- dpois(y, exp(0.1 + rp_linear_predictor(cbind(x), B)), log = TRUE)
  sum(rp_sim_loglik(l, 1:5)$loglik)
}

test_that("draw noise shrinks with more draws and is reproducible", {
  a <- rp_draw_noise(ll, R = c(20, 2000), n_rep = 8)
  expect_s3_class(a, "flex_draw_noise")
  expect_equal(dim(attr(a, "values")), c(8L, 2L))
  expect_lt(a$sd[2], a$sd[1])
  expect_identical(rp_draw_noise(ll, R = c(20, 2000), n_rep = 8), a)
  # Both converge on the same integral
  expect_equal(a$mean[1], a$mean[2], tolerance = 0.01)
  expect_output(print(a), "across 8 draw seeds")
})

test_that("draw noise warns above the threshold and refuses plain Halton", {
  expect_warning(rp_draw_noise(ll, R = 5, n_rep = 4, threshold = 0),
                 class = "flex_warning_draws")
  expect_error(rp_draw_noise(ll, R = 50, settings = rp_draw_settings("halton")),
               "do not depend on the seed")
  expect_error(rp_draw_noise(ll, R = 50, seeds = 1), "two seeds")
})

test_that("draw-check results follow flexSUR's table", {
  r <- new_check_draws(c(a = 1, b = 0.2, c = -3), c(c = -3.3, a = 1.5, b = 0.25),
                       se = c(0.1, 0.05, NA), se_new = c(0.2, 0.1, 0.06),
                       loglik = -120.4, loglik_new = -120.1,
                       draws = 200, draws_new = 400)
  expect_s3_class(r, "flex_check_draws")
  expect_equal(r$table$estimate_new, c(1.5, 0.25, -3.3))
  expect_equal(r$table$rel_change, c(0.5, 0.05, 0.1))
  expect_equal(r$table$std.error_new, c(0.1, 0.06, 0.2))
  expect_equal(r$max_rel_coef, 0.5)
  expect_equal(r$max_rel_se, 0.01)
  expect_equal(r$loglik[["change"]], 0.3)
  expect_output(print(r), "200 -> 400 draws")
})
