# Two mock model classes that implement the flexCore generics with closed
# forms. They exercise the contract; they are not part of the package.

# Normal-Normal: an estimate z with known sampling variance s2, and a
# fixed prior theta ~ N(prior_mean, prior_var).
mock_normal <- function(prior_mean = 6, prior_var = 1) {
  structure(list(prior_mean = prior_mean, prior_var = prior_var),
            class = c("mock_normal", "flex_model"))
}

targets.mock_normal <- function(object, ...) {
  new_flex_targets(
    target = c("marginal_mean", "latent_mean", "latent_mean",
               "future_outcome", "future_outcome"),
    summary = c("mean", "mean", "variance", "mean", "variance"),
    uncertainty = c("none", "plugin", "plugin", "plugin", "plugin"),
    reference = "Conjugate Normal-Normal formulas"
  )
}

predict_target.mock_normal <- function(object, newdata = NULL, target,
                                       scale = "response", summary = "mean",
                                       uncertainty = "none", history = NULL,
                                       ...) {
  check_target_supported(object, target, scale, summary, uncertainty)
  meta <- flex_meta(object, package = "flexCore", family = "Normal",
                    hierarchy = "Normal-Normal")
  if (target == "marginal_mean") {
    return(flex_prediction(object$prior_mean, target = target,
                           uncertainty = uncertainty, unit_status = "new",
                           n_history = 0L, meta = meta))
  }
  if (is.null(history)) abort_missing_history(target)
  w <- object$prior_var / (object$prior_var + history$se2)
  post_mean <- w * history$estimate + (1 - w) * object$prior_mean
  post_var <- object$prior_var * history$se2 / (object$prior_var + history$se2)
  est <- if (summary == "mean") post_mean else post_var
  if (target == "future_outcome" && summary == "variance") {
    est <- post_var + newdata$obs_var
  }
  flex_prediction(est, target = target, summary = summary,
                  uncertainty = uncertainty, unit_id = history$unit_id,
                  unit_status = "known", n_history = 1L, meta = meta)
}

# Gamma-Poisson: count y at exposure E with rate lambda ~ Gamma(shape, rate).
mock_gamma_poisson <- function(shape = 2, rate = 3) {
  structure(list(shape = shape, rate = rate),
            class = c("mock_gamma_poisson", "flex_model"))
}

targets.mock_gamma_poisson <- function(object, ...) {
  new_flex_targets(
    target = c("marginal_mean", "latent_mean", "latent_mean",
               "future_outcome", "future_outcome"),
    scale = c("rate", "rate", "rate", "response", "response"),
    summary = c("mean", "mean", "variance", "mean", "variance"),
    uncertainty = c("none", "plugin", "plugin", "plugin", "plugin"),
    reference = "Conjugate gamma-Poisson formulas"
  )
}

predict_target.mock_gamma_poisson <- function(object, newdata = NULL, target,
                                              scale = "response",
                                              summary = "mean",
                                              uncertainty = "none",
                                              history = NULL, ...) {
  check_target_supported(object, target, scale, summary, uncertainty)
  meta <- flex_meta(object, package = "flexCore", family = "Poisson",
                    hierarchy = "gamma-Poisson")
  if (target == "marginal_mean") {
    return(flex_prediction(object$shape / object$rate, target = target,
                           scale = scale, uncertainty = uncertainty,
                           unit_status = "new", n_history = 0L, meta = meta))
  }
  if (is.null(history)) abort_missing_history(target)
  a <- object$shape + history$count
  b <- object$rate + history$exposure
  rate_mean <- a / b
  rate_var <- a / b^2
  if (target == "latent_mean") {
    est <- if (summary == "mean") rate_mean else rate_var
    exposure <- NA_real_
  } else {
    exposure <- newdata$exposure
    est <- if (summary == "mean") exposure * rate_mean else
      exposure * rate_mean + exposure^2 * rate_var
  }
  flex_prediction(est, target = target, scale = scale, summary = summary,
                  uncertainty = uncertainty, unit_id = history$unit_id,
                  unit_status = "known", n_history = 1L,
                  exposure = exposure, meta = meta)
}

# A model that advertises a target but mislabels its result.
mock_broken <- function() structure(list(), class = c("mock_broken", "flex_model"))

targets.mock_broken <- function(object, ...) {
  new_flex_targets(target = "marginal_mean")
}

predict_target.mock_broken <- function(object, newdata = NULL, target, ...) {
  flex_prediction(1, target = "typical_mean")
}

local({
  ns <- asNamespace("flexCore")
  for (cls in c("mock_normal", "mock_gamma_poisson", "mock_broken")) {
    registerS3method("targets", cls, get(paste0("targets.", cls)),
                     envir = ns)
    registerS3method("predict_target", cls,
                     get(paste0("predict_target.", cls)), envir = ns)
  }
})

normal_history <- data.frame(unit_id = "batch-1", estimate = 10, se2 = 4)
gp_history <- data.frame(unit_id = "site-1", count = 4, exposure = 2)
