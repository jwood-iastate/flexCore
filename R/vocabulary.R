# Target definitions. `conditioning` says whether a target needs a unit's
# history ("history"), never uses it ("none"), or may use it ("optional").
.flex_target_table <- data.frame(
  target = c("marginal_mean", "typical_mean", "unit_coefficients",
             "plugin_mean", "conditional_mean", "latent_mean",
             "future_outcome", "class_membership"),
  conditioning = c("none", "none", "history", "history", "history",
                   "history", "optional", "optional"),
  definition = c(
    "E[Y | x] integrated over every random effect and random parameter: the expected outcome for a new unit.",
    "The mean function evaluated at the mean of the random-parameter distribution. Not a population average under a nonlinear link.",
    "E[beta_i | the unit's history], with conditional standard deviations and covariance.",
    "The mean function evaluated at the unit coefficients.",
    "E[mean function | the unit's history], averaged over the coefficient posterior.",
    "E[latent unit quantity | the unit's history]: a latent rate or expected count, a latent unit mean, or latent category probabilities. Includes the family's own unit-level heterogeneity when the declared hierarchy makes it persistent.",
    "The predictive distribution of a new observation at stated covariates, exposure and horizon.",
    "P(class | the unit's history), or prior class probabilities from the membership model when there is no history."
  ),
  stringsAsFactors = FALSE
)

#' The flexCore contract version
#'
#' Model packages record this version in every result and declare the
#' minimum flexCore version they need.
#'
#' @returns A character string such as `"0.1.0"`.
#' @export
#' @examples
#' flex_contract_version()
flex_contract_version <- function() "0.1.0"

#' Prediction-target vocabulary
#'
#' `flex_target_registry()` returns the defined targets with their
#' conditioning requirement and definition. `flex_vocabulary()` returns
#' the allowed values of every labeled field in a [flex_prediction()].
#'
#' @returns `flex_target_registry()`: a data frame with columns `target`,
#'   `conditioning` and `definition`. `flex_vocabulary()`: a named list of
#'   character vectors (`target`, `scale`, `summary`, `uncertainty`,
#'   `unit_status`).
#' @export
#' @examples
#' flex_target_registry()[, c("target", "conditioning")]
#' flex_vocabulary()$uncertainty
flex_target_registry <- function() .flex_target_table

#' @rdname flex_target_registry
#' @export
flex_vocabulary <- function() {
  list(
    target = .flex_target_table$target,
    scale = c("response", "link", "rate", "latent", "observed"),
    summary = c("mean", "variance", "sd", "probability", "cdf", "quantile",
                "interval"),
    uncertainty = c("none", "plugin", "parameter", "refit", "sensitivity"),
    unit_status = c("known", "new")
  )
}

# Targets that use a unit's history when it is supplied.
.history_targets <- function(include_optional = TRUE) {
  keep <- if (include_optional) c("history", "optional") else "history"
  .flex_target_table$target[.flex_target_table$conditioning %in% keep]
}
