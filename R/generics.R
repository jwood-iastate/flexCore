#' Predictions with an explicit target
#'
#' The structured prediction interface of the flexverse packages. Every
#' method returns a [flex_prediction()] labeled with the target, scale,
#' summary, uncertainty type and conditioning information. Existing
#' `predict()` methods keep their own defaults and return values.
#'
#' Methods should call [check_target_supported()] first, raise
#' [abort_missing_history()] when a history-conditioned target has no
#' history, and never use rows after `history_cutoff` or held-out outcomes.
#'
#' @param object A fitted model.
#' @param newdata Covariates, exposure and keys for the rows to predict.
#' @param target A target from [flex_target_registry()].
#' @param scale,summary,uncertainty Labels from [flex_vocabulary()].
#' @param history Outcomes and keys of the units' earlier observations,
#'   used by history-conditioned targets.
#' @param unit Unit identifiers to predict for, when `newdata` holds more.
#' @param exposure,horizon Exposure and horizon for future outcomes.
#' @param level Interval level.
#' @param ... Passed to methods.
#' @returns A `flex_prediction` data frame.
#' @examples
#' # A toy model class whose marginal mean is a fixed number
#' toy <- structure(list(mean = 6), class = "toy_model")
#' targets.toy_model <- function(object, ...) {
#'   new_flex_targets(target = "marginal_mean", reference = "Fixed mean")
#' }
#' predict_target.toy_model <- function(object, newdata = NULL, target,
#'                                      scale = "response", summary = "mean",
#'                                      uncertainty = "none", history = NULL,
#'                                      ...) {
#'   check_target_supported(object, target, scale, summary, uncertainty)
#'   flex_prediction(object$mean, target = target, uncertainty = uncertainty,
#'                   unit_status = "new", n_history = 0L,
#'                   meta = flex_meta(object, package = "flexCore"))
#' }
#' # check_target_supported() looks up targets() from inside flexCore, so
#' # the methods are registered, as a package's NAMESPACE would do
#' registerS3method("targets", "toy_model", targets.toy_model,
#'                  envir = asNamespace("flexCore"))
#' predict_target(toy, target = "marginal_mean")
#' # An unsupported target raises a classed condition
#' try(predict_target(toy, target = "latent_mean"))
#' @export
predict_target <- function(object, newdata = NULL, target,
                           scale = "response", summary = "mean",
                           uncertainty = "none", history = NULL, unit = NULL,
                           exposure = NULL, horizon = NULL, level = 0.95,
                           ...) {
  UseMethod("predict_target")
}

#' @rdname predict_target
#' @export
predict_target.default <- function(object, newdata = NULL, target,
                                   scale = "response", summary = "mean",
                                   uncertainty = "none", history = NULL,
                                   unit = NULL, exposure = NULL,
                                   horizon = NULL, level = 0.95, ...) {
  abort_unsupported_target(
    object, if (missing(target)) NA_character_ else target, scale, summary,
    uncertainty, detail = "No predict_target() method exists for it.")
}

#' Supported prediction targets
#'
#' Returns the combinations of target, scale, summary and uncertainty type
#' that [predict_target()] supports for a fitted model.
#'
#' @param object A fitted model.
#' @param ... Passed to methods.
#' @returns A `flex_targets` table (see [new_flex_targets()]). The default
#'   method returns an empty table.
#' @examples
#' toy <- structure(list(), class = "toy_model")
#' targets.toy_model <- function(object, ...) {
#'   new_flex_targets(target = c("marginal_mean", "future_outcome"),
#'                    uncertainty = c("none", "plugin"),
#'                    reference = "Toy model")
#' }
#' targets(toy)
#' # Without a method: an empty table
#' targets(structure(list(), class = "other_model"))
#' @export
targets <- function(object, ...) UseMethod("targets")

#' @rdname targets
#' @export
targets.default <- function(object, ...) new_flex_targets()

#' Unit-specific coefficients
#'
#' Posterior means and standard deviations of each unit's random
#' coefficients, given its history: the `unit_coefficients` target in a
#' compact data frame.
#'
#' @param object A fitted model with random parameters or random effects.
#' @param newdata Rows that identify the units.
#' @param history Outcomes and keys of the units' observations.
#' @param ... Passed to methods.
#' @returns A data frame with one row per unit, class (or `"Overall"`) and
#'   random term, and columns `unit_id`, `class`, `term`, `estimate` and
#'   `std_error`.
#' @examples
#' # A model package registers a method for its fitted-model class
#' unit_coefs.toy_model <- function(object, newdata = NULL, history = NULL,
#'                                  ...) {
#'   data.frame(unit_id = c("a", "b"), class = "Overall", term = "x",
#'              estimate = c(0.8, 1.3), std_error = c(0.20, 0.25))
#' }
#' unit_coefs(structure(list(), class = "toy_model"))
#' @export
unit_coefs <- function(object, newdata = NULL, history = NULL, ...) {
  UseMethod("unit_coefs")
}

#' Class membership probabilities
#'
#' Prior probabilities from the membership model, posterior probabilities
#' given each unit's outcomes, or (for panel models) the prior updated with
#' the unit's earlier rows. `component_probs()` is an alias.
#'
#' @param object A fitted latent-class or finite-mixture model.
#' @param newdata Rows for which probabilities are computed.
#' @param conditioning `"prior"`, `"posterior"` or `"history"`. Methods may
#'   support a subset.
#' @param history Earlier rows used when `conditioning = "history"`.
#' @param ... Passed to methods.
#' @returns A matrix with one row per unit or observation and one column
#'   per class, with core metadata as attributes.
#' @examples
#' class_probs.toy_model <- function(object, newdata = NULL,
#'                                   conditioning = "prior", history = NULL,
#'                                   ...) {
#'   matrix(c(0.3, 0.7), nrow = 1, dimnames = list(NULL, c("class1", "class2")))
#' }
#' class_probs(structure(list(), class = "toy_model"))
#' @export
class_probs <- function(object, newdata = NULL,
                        conditioning = c("prior", "posterior", "history"),
                        history = NULL, ...) {
  UseMethod("class_probs")
}

#' @rdname class_probs
#' @export
component_probs <- function(object, ...) class_probs(object, ...)

#' Summary of random parameters
#'
#' The population distribution of each random parameter: distribution,
#' location and scale, mean, standard deviation, median, 5th and 95th
#' percentiles and share above zero, by class where relevant.
#'
#' @param object A fitted model with random parameters.
#' @param ... Passed to methods.
#' @returns A list with a `terms` data frame.
#' @examples
#' rpar_summary.toy_model <- function(object, ...) {
#'   list(terms = data.frame(term = "x", distribution = "n", mean = 0.5,
#'                           sd = 0.2))
#' }
#' rpar_summary(structure(list(), class = "toy_model"))$terms
#' @export
rpar_summary <- function(object, ...) UseMethod("rpar_summary")

#' Time-varying effects
#'
#' `temporal_effects()` returns the effect of each [tv()] term in each
#' period with standard errors and intervals. `temporal_tests()` returns
#' Wald tests that the period effects are equal, overall and between
#' adjacent periods.
#'
#' @param object A fitted model with time-varying terms.
#' @param term Terms to report; `NULL` for all.
#' @param level Interval level.
#' @param vcov An optional covariance matrix of the coefficients.
#' @param adjust Multiplicity adjustment passed to [stats::p.adjust()].
#' @param ... Passed to methods.
#' @returns A data frame. `temporal_effects()` has at least the columns
#'   `part`, `term`, `period`, `estimate`, `std_error`, `lower` and
#'   `upper`.
#' @examples
#' temporal_effects.toy_model <- function(object, term = NULL, level = 0.95,
#'                                        vcov = NULL, ...) {
#'   data.frame(term = "x", period = c("2020", "2021"),
#'              estimate = c(0.4, 0.6), std.error = c(0.1, 0.1))
#' }
#' temporal_effects(structure(list(), class = "toy_model"))
#' @export
temporal_effects <- function(object, term = NULL, level = 0.95, vcov = NULL,
                             ...) {
  UseMethod("temporal_effects")
}

#' @rdname temporal_effects
#' @export
temporal_tests <- function(object, term = NULL, vcov = NULL,
                           adjust = "none", ...) {
  UseMethod("temporal_tests")
}

#' Estimated smooth functions
#'
#' Evaluates smooth terms on a grid with pointwise and simultaneous
#' confidence bands.
#'
#' @param object A fitted model with smooth terms.
#' @param term Terms to evaluate; `NULL` for all.
#' @param n Grid size.
#' @param level Band level.
#' @param nsim Simulations used for simultaneous bands.
#' @param seed Random seed for the simulations.
#' @param ... Passed to methods.
#' @returns A data frame with one row per term and grid point.
#' @examples
#' smoothest.toy_model <- function(object, term = NULL, n = 100, level = 0.95,
#'                                 nsim = 10000, seed = NULL, ...) {
#'   x <- seq(0, 1, length.out = n)
#'   data.frame(smooth = "s(x)", x = x, estimate = sin(2 * pi * x))
#' }
#' head(smoothest(structure(list(), class = "toy_model"), n = 5))
#' @export
smoothest <- function(object, term = NULL, n = 100, level = 0.95,
                      nsim = 10000, seed = NULL, ...) {
  UseMethod("smoothest")
}

#' Covariate effects
#'
#' Average or at-means marginal effects, elasticities, semi-elasticities and
#' ratio effects of covariates on a stated target. For log-link models,
#' `type = "ratio"` gives incidence rate ratios or rate ratios; each method
#' documents when a coefficient IRR exp(beta) is valid and when the ratio of
#' predicted means is reported instead.
#'
#' @param object A fitted model.
#' @param newdata Rows over which effects are averaged.
#' @param variables Variables to report; `NULL` for all.
#' @param type `"ame"`, `"mem"`, `"elasticity"`, `"semi_elasticity"` or
#'   `"ratio"`.
#' @param target The target whose change is reported, usually
#'   `"marginal_mean"`.
#' @param indicator How binary variables are handled: `"discrete_change"`
#'   or `"pseudo_elasticity"`.
#' @param conditioning Class probabilities used for mixtures.
#' @param uncertainty `"delta"`, `"bootstrap"` or `"none"`.
#' @param level Interval level.
#' @param by Optional grouping variables.
#' @param ... Passed to methods.
#' @returns A data frame with one row per variable (and group).
#' @examples
#' # A model package registers an eff() method for its fitted-model class
#' eff.toy_model <- function(object, newdata = NULL, variables = NULL,
#'                           type = "ame", ...) {
#'   data.frame(variable = "x", type = type, estimate = object$slope)
#' }
#' eff(structure(list(slope = 0.5), class = "toy_model"))
#' @export
eff <- function(object, newdata = NULL, variables = NULL,
                type = c("ame", "mem", "elasticity", "semi_elasticity",
                         "ratio"),
                target = "marginal_mean",
                indicator = c("discrete_change", "pseudo_elasticity"),
                conditioning = "prior",
                uncertainty = c("delta", "bootstrap", "none"),
                level = 0.95, by = NULL, ...) {
  UseMethod("eff")
}

#' Check simulation draws
#'
#' Refits a simulation-based model from its solution with more draws and new
#' random shifts, and reports how much the log-likelihood, estimates and
#' standard errors change.
#'
#' @param object A model fitted by maximum simulated likelihood.
#' @param multiplier Factor by which the number of draws is increased.
#' @param seed Seed for the new draws.
#' @param ... Passed to methods.
#' @returns An object with a print method.
#' @examples
#' # A method refits the model with more draws and reports the changes
#' # through new_check_draws()
#' check_draws.toy_model <- function(object, multiplier = 2, seed = NULL, ...) {
#'   new_check_draws(c(b = 1), c(b = 1.02), loglik = -50.2,
#'                   loglik_new = -50.1, draws = 100,
#'                   draws_new = 100 * multiplier)
#' }
#' check_draws(structure(list(), class = "toy_model"))
#' @export
check_draws <- function(object, multiplier = 2, seed = NULL, ...) {
  UseMethod("check_draws")
}

#' Parametric bootstrap likelihood-ratio test
#'
#' Tests a restricted model against a larger one in which it is nested,
#' simulating the reference distribution of the likelihood-ratio statistic
#' from the fitted restricted model.
#'
#' @param restricted,full The nested and the larger fitted models.
#' @param B Number of bootstrap samples.
#' @param seed Random seed.
#' @param ... Passed to methods.
#' @returns An object of class `htest`.
#' @examples
#' bootstrap_lrtest.toy_model <- function(restricted, full, B = 199,
#'                                        seed = NULL, ...) {
#'   structure(list(statistic = c(LR = 4.2), parameter = c(B = B),
#'                  p.value = 0.06, method = "Parametric bootstrap LR test",
#'                  data.name = "restricted vs full"), class = "htest")
#' }
#' m <- structure(list(), class = "toy_model")
#' bootstrap_lrtest(m, m, B = 99)
#' @export
bootstrap_lrtest <- function(restricted, full, B = 199, seed = NULL, ...) {
  UseMethod("bootstrap_lrtest")
}

#' Convert predictions to a provider table
#'
#' @param x An object holding predictions, usually a [flex_prediction()].
#' @param ... Passed to methods.
#' @returns A [flex_provider()] table.
#' @examples
#' p <- flex_prediction(estimate = c(6.8, 1.9), target = "latent_mean",
#'                      uncertainty = "plugin", unit_id = c("s1", "s2"),
#'                      period = "after", std_error = c(0.9, 0.5),
#'                      unit_status = "known", n_history = 1L,
#'                      meta = flex_meta(package = "flexCore"))
#' as_provider_table(p)
#' @export
as_provider_table <- function(x, ...) UseMethod("as_provider_table")

#' @rdname as_provider_table
#' @export
as_provider_table.flex_prediction <- function(x, ...) {
  validate_flex_prediction(x)
  plain <- x
  attr(plain, "flex_meta") <- NULL
  class(plain) <- "data.frame"
  keep <- plain$target %in% .provider_targets
  means <- plain[keep & plain$summary == "mean", , drop = FALSE]
  if (!nrow(means)) {
    stop("No mean rows for provider targets (", paste(.provider_targets,
         collapse = ", "), ") were found.", call. = FALSE)
  }
  vars <- plain[keep & plain$summary == "variance", , drop = FALSE]
  key <- function(d) paste(d$unit_id, d$period, d$target, d$scale,
                           sep = "\r")
  variance <- vars$estimate[match(key(means), key(vars))]
  from_se <- means$std_error^2
  variance <- ifelse(is.na(variance), from_se, variance)
  flex_provider(unit_id = means$unit_id, window_id = means$period,
                target = means$target, estimate = means$estimate,
                variance = variance, scale = means$scale,
                exposure = means$exposure, uncertainty = means$uncertainty,
                history_cutoff = means$history_cutoff)
}
