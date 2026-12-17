test_that("both mock models conform to the contract", {
  expect_conformance(mock_normal(), newdata = data.frame(obs_var = 2),
                     history = normal_history)
  expect_conformance(mock_gamma_poisson(),
                     newdata = data.frame(exposure = 3),
                     history = gp_history)
})

test_that("a mislabeled result is reported", {
  problems <- check_conformance(mock_broken(), error = FALSE)
  expect_true(any(grepl("labels do not match", problems)))
  expect_true(any(grepl("unknown target name", problems, ignore.case = TRUE)))
  expect_error(check_conformance(mock_broken()), "Conformance problems")
})

test_that("unsupported and history errors have their classes", {
  fit <- mock_normal()
  expect_error(predict_target(fit, target = "unit_coefficients"),
               class = "flex_error_unsupported_target")
  expect_error(predict_target(fit, target = "nonsense"),
               class = "flex_error_unsupported_target")
  expect_error(predict_target(fit, target = "latent_mean",
                              uncertainty = "plugin"),
               class = "flex_error_missing_history")
  expect_error(predict_target(1, target = "marginal_mean"),
               class = "flex_error_unsupported_target")
})
