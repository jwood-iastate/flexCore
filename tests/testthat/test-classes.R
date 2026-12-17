test_that("vocabulary and registry agree", {
  expect_setequal(flex_vocabulary()$target, flex_target_registry()$target)
  expect_true(all(flex_target_registry()$conditioning %in%
                    c("none", "history", "optional")))
})

test_that("flex_targets validates its values", {
  expect_s3_class(new_flex_targets(), "flex_targets")
  expect_equal(nrow(new_flex_targets()), 0L)
  expect_error(new_flex_targets(target = "nonsense"), "Unknown target")
  expect_error(new_flex_targets(target = c("latent_mean", "latent_mean")),
               "same combination twice")
  expect_equal(nrow(targets(1)), 0L)
})

test_that("flex_prediction validates its rows", {
  expect_error(flex_prediction(1, target = "nonsense"), "unknown target")
  expect_error(flex_prediction(1, target = "marginal_mean", lower = 2,
                               upper = 1), "lower exceeds upper")
  expect_error(flex_prediction(0.5, target = "future_outcome",
                               summary = "probability"), "need `at`")
  expect_error(flex_prediction(1, target = "latent_mean",
                               unit_status = "known", n_history = 0L),
               "n_history")
  expect_error(flex_prediction(c(1, 2), target = "marginal_mean",
                               unit_id = c("a", "b", "c")),
               "length 1 or 2")
})

test_that("predictions bind and convert to a provider table", {
  fit <- mock_gamma_poisson()
  p <- bind_flex_predictions(
    predict_target(fit, target = "latent_mean", scale = "rate",
                   uncertainty = "plugin", history = gp_history),
    predict_target(fit, target = "latent_mean", scale = "rate",
                   summary = "variance", uncertainty = "plugin",
                   history = gp_history)
  )
  expect_equal(nrow(p), 2L)
  prov <- as_provider_table(p)
  expect_flex_provider(prov)
  expect_equal(prov$estimate, 1.2)
  expect_equal(prov$variance, 0.24)
  expect_false(attr(prov, "joint_available"))
})

test_that("flex_provider rejects invalid tables", {
  expect_error(flex_provider("a", "w", "unit_coefficients", 1),
               "not allowed in a provider")
  expect_error(flex_provider(c("a", "a"), "w", "latent_mean", c(1, 2)),
               "duplicate")
  expect_error(flex_provider("a", "w", "latent_mean", 1, variance = -1),
               "negative")
  expect_error(flex_provider("a", "w", "latent_mean", 1, joint_id = "j1"),
               "joint_id")
})

test_that("conditions carry their classes", {
  cnd <- tryCatch(abort_unsupported_target(target = "latent_mean"),
                  error = function(e) e)
  expect_s3_class(cnd, "flex_error_unsupported_target")
  expect_s3_class(cnd, "flex_error")
  expect_warning(warn_marginal_fallback(c("u1", "u2")),
                 class = "flex_warning_marginal_fallback")
  expect_warning(warn_draws("Increase the draws."),
                 class = "flex_warning_draws")
  expect_error(abort_leakage(), class = "flex_error_leakage")
})
