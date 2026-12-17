# Expected values below are hand calculations, independent of package code.
#
# Normal-Normal: z = 10, s2 = 4, prior N(6, 1).
#   weight on z = 1 / (1 + 4) = 0.2; posterior mean = 0.2 * 10 + 0.8 * 6 = 6.8
#   posterior variance = 1 * 4 / (1 + 4) = 0.8
#   future observation with variance 2: predictive variance = 0.8 + 2 = 2.8
#
# Gamma-Poisson: prior Gamma(shape 2, rate 3), y = 4, exposure 2.
#   posterior Gamma(6, 5): rate mean 6 / 5 = 1.2, rate variance 6 / 25 = 0.24
#   future count at exposure 3: mean 3 * 1.2 = 3.6,
#   variance 3 * 1.2 + 9 * 0.24 = 3.6 + 2.16 = 5.76

test_that("Normal-Normal mock reproduces the hand-calculated values", {
  fit <- mock_normal()
  latent <- function(summary) {
    predict_target(fit, target = "latent_mean", summary = summary,
                   uncertainty = "plugin", history = normal_history)$estimate
  }
  expect_equal(latent("mean"), 6.8)
  expect_equal(latent("variance"), 0.8)
  future <- predict_target(fit, newdata = data.frame(obs_var = 2),
                           target = "future_outcome", summary = "variance",
                           uncertainty = "plugin", history = normal_history)
  expect_equal(future$estimate, 2.8)
  expect_equal(predict_target(fit, target = "marginal_mean")$estimate, 6)
})

test_that("gamma-Poisson mock reproduces the hand-calculated values", {
  fit <- mock_gamma_poisson()
  value <- function(target, scale, summary, newdata = NULL) {
    predict_target(fit, newdata = newdata, target = target, scale = scale,
                   summary = summary, uncertainty = "plugin",
                   history = gp_history)$estimate
  }
  expect_equal(value("latent_mean", "rate", "mean"), 1.2)
  expect_equal(value("latent_mean", "rate", "variance"), 0.24)
  nd <- data.frame(exposure = 3)
  expect_equal(value("future_outcome", "response", "mean", nd), 3.6)
  expect_equal(value("future_outcome", "response", "variance", nd), 5.76)
})

test_that("results carry labels and metadata", {
  res <- predict_target(mock_normal(), target = "latent_mean",
                        uncertainty = "plugin", history = normal_history)
  expect_flex_prediction(res)
  expect_equal(res$unit_status, "known")
  expect_equal(res$n_history, 1L)
  meta <- attr(res, "flex_meta")
  expect_equal(meta$contract_version, flex_contract_version())
  expect_equal(meta$model_class, "mock_normal")
})
