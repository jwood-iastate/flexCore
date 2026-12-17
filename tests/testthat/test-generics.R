test_that("component_probs() is an alias of class_probs()", {
  local_mock <- structure(list(), class = "mock_lc")
  registerS3method("class_probs", "mock_lc",
                   function(object, newdata = NULL, conditioning = "prior",
                            history = NULL, ...) {
                     matrix(c(0.25, 0.75), nrow = 1,
                            dimnames = list(NULL, c("class1", "class2")))
                   },
                   envir = asNamespace("flexCore"))
  expect_identical(component_probs(local_mock), class_probs(local_mock))
})

test_that("generics dispatch and fail clearly without a method", {
  generics <- list(unit_coefs, class_probs, rpar_summary, temporal_effects,
                   temporal_tests, smoothest, eff, check_draws,
                   as_provider_table)
  for (g in generics) expect_error(g(1), "no applicable method")
  expect_error(bootstrap_lrtest(1, 2), "no applicable method")
})
