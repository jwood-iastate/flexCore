# Halton points written out by hand: base 2 gives 1/2, 1/4, 3/4, 1/8, ...;
# base 3 gives 1/3, 2/3, 1/9, 4/9, ...; point 11 in base 2 (1011) is 0.1101
# in binary = 0.8125 and point 12 (1100) is 0.0011 = 0.1875.

test_that("Halton points match the hand calculation", {
  h <- halton_points(4, 2)
  expect_equal(h[, 1], c(0.5, 0.25, 0.75, 0.125))
  expect_equal(h[, 2], c(1, 2, 1 / 3, 4 / 3) / 3)
  expect_equal(halton_points(2, 2, start = 3), h[3:4, ])
})

test_that("the randtoolbox implementation agrees with the internal one", {
  skip_if_not_installed("randtoolbox")
  expect_equal(halton_points(50, 4, start = 11, impl = "randtoolbox"),
               halton_points(50, 4, start = 11), tolerance = 1e-14)
})

test_that("per-unit blocks follow the documented layout", {
  d <- rp_draws(2, R = 2, K = 1, rp_draw_settings("halton", burn = 0L))
  expect_equal(d[[1]], rbind(c(0.5, 0.25), c(0.75, 0.125)))
  d10 <- rp_draws(2, R = 2, K = 1, rp_draw_settings("halton"))
  expect_equal(d10[[1]][1, ], c(0.8125, 0.1875))
})

test_that("shifted draws rotate each unit's block and keep the caller's stream", {
  s <- rp_draw_settings("halton_shifted", seed = 5, burn = 0L, clamp = FALSE)
  set.seed(1)
  before <- runif(1)
  set.seed(1)
  d <- rp_draws(2, R = 2, K = 1, s)
  after <- runif(1)
  expect_equal(before, after)
  set.seed(5)
  shift <- runif(2)
  expect_equal(d[[1]], (rbind(c(0.5, 0.25), c(0.75, 0.125)) + shift) %% 1)
})

test_that("pseudo, scrambled and shared draws behave as documented", {
  p <- rp_draws(2, R = 3, K = 2, rp_draw_settings("pseudo", seed = 3))
  set.seed(3)
  u <- runif(12)
  expect_equal(p[[2]], matrix(u[7:12], 2, 3))
  s1 <- rp_draws(3, R = 4, K = 2, rp_draw_settings("halton_scrambled", seed = 1))
  s2 <- rp_draws(3, R = 4, K = 2, rp_draw_settings("halton_scrambled", seed = 1))
  s3 <- rp_draws(3, R = 4, K = 2, rp_draw_settings("halton_scrambled", seed = 2))
  expect_identical(s1, s2)
  expect_false(identical(unclass(s1), unclass(s3)))
  expect_true(all(unlist(s1) > 0 & unlist(s1) < 1))
  shared <- rp_draws(5, R = 4, K = 1, rp_draw_settings("halton", per_unit = FALSE))
  expect_equal(nrow(shared[[1]]), 1L)
  rows <- rp_expand(shared, unit = c(1, 2, 3))[[1]]
  expect_equal(rows[1, ], rows[3, ])
})

test_that("rp_expand maps units to rows and checks its input", {
  d <- rp_draws(2, R = 2, K = 1, rp_draw_settings("halton", burn = 0L))
  x <- rp_expand(d, unit = c(2, 1, 2))[[1]]
  expect_equal(x[1, ], c(0.75, 0.125))
  expect_equal(x[2, ], c(0.5, 0.25))
  expect_error(rp_expand(d, unit = 3), "more units")
  expect_error(rp_draws(0, R = 2, K = 1), "positive whole")
  expect_error(rp_draw_settings_legacy("flexCountReg",
                                       type = "halton_scrambled"),
               "draw_version 4")
})
