.provider_targets <- c("latent_mean", "conditional_mean", "future_outcome",
                       "marginal_mean")

#' Provider tables for intervention evaluation
#'
#' A provider table carries keyed predictions from a model package to
#' flexEffects: one row per unit, window and target, with an estimate, a
#' variance and the uncertainty type. Dependence across units or windows
#' is attached as `joint`, a named list of draw matrices or covariance
#' blocks referenced by `joint_id`. When joint information is absent the
#' table says so, and flexEffects flags any interval that would need it.
#'
#' @param unit_id,window_id Unit and window keys.
#' @param target One of `"latent_mean"`, `"conditional_mean"`,
#'   `"future_outcome"` or `"marginal_mean"`.
#' @param estimate,variance Point estimate and variance.
#' @param scale,uncertainty Labels from [flex_vocabulary()].
#' @param exposure Exposure for each row.
#' @param history_cutoff Last time point used for conditioning, as text.
#' @param joint_id Key into `joint` for rows that share dependence
#'   information, or `NA`.
#' @param joint A named list of draw matrices or covariance blocks, or
#'   `NULL`.
#' @param x A `flex_provider` object, or for [as_provider_table()] a
#'   [flex_prediction()].
#' @returns A `flex_provider` data frame with attributes `schema_version`,
#'   `joint` and `joint_available`.
#' @export
#' @examples
#' flex_provider(unit_id = c("s1", "s2"), window_id = "after",
#'               target = "latent_mean", estimate = c(8, 2),
#'               variance = c(1.5, 0.4), uncertainty = "plugin")
flex_provider <- function(unit_id, window_id, target, estimate,
                          variance = NA_real_, scale = "response",
                          exposure = NA_real_, uncertainty = "none",
                          history_cutoff = NA_character_,
                          joint_id = NA_character_, joint = NULL) {
  n <- length(estimate)
  fill <- function(v, name) {
    if (length(v) == n) return(v)
    if (length(v) == 1L) return(rep(v, n))
    stop(sprintf("`%s` must have length 1 or %d.", name, n), call. = FALSE)
  }
  x <- data.frame(
    unit_id = fill(as.character(unit_id), "unit_id"),
    window_id = fill(as.character(window_id), "window_id"),
    target = fill(as.character(target), "target"),
    scale = fill(as.character(scale), "scale"),
    exposure = fill(as.numeric(exposure), "exposure"),
    estimate = as.numeric(estimate),
    variance = fill(as.numeric(variance), "variance"),
    uncertainty = fill(as.character(uncertainty), "uncertainty"),
    history_cutoff = fill(as.character(history_cutoff), "history_cutoff"),
    joint_id = fill(as.character(joint_id), "joint_id"),
    stringsAsFactors = FALSE
  )
  attr(x, "schema_version") <- flex_contract_version()
  attr(x, "joint") <- joint
  attr(x, "joint_available") <- !is.null(joint)
  class(x) <- c("flex_provider", "data.frame")
  validate_flex_provider(x)
}

#' @rdname flex_provider
#' @export
validate_flex_provider <- function(x) {
  need <- c("unit_id", "window_id", "target", "scale", "exposure", "estimate",
            "variance", "uncertainty", "history_cutoff", "joint_id")
  miss <- setdiff(need, names(x))
  if (length(miss)) {
    stop("A flex_provider needs the columns: ", paste(miss, collapse = ", "),
         ".", call. = FALSE)
  }
  problems <- character()
  bad <- setdiff(unique(x$target), .provider_targets)
  if (length(bad)) {
    problems <- c(problems, sprintf("targets not allowed in a provider: %s",
                                    paste(bad, collapse = ", ")))
  }
  voc <- flex_vocabulary()
  for (field in c("scale", "uncertainty")) {
    bad <- setdiff(unique(x[[field]]), voc[[field]])
    if (length(bad)) {
      problems <- c(problems, sprintf("unknown %s value(s): %s", field,
                                      paste(bad, collapse = ", ")))
    }
  }
  key <- paste(x$unit_id, x$window_id, x$target, x$scale, sep = "\r")
  if (anyDuplicated(key)) {
    problems <- c(problems, "duplicate unit, window, target and scale rows")
  }
  if (any(!is.na(x$variance) & x$variance < 0)) {
    problems <- c(problems, "negative variances")
  }
  joint <- attr(x, "joint")
  ids <- unique(stats::na.omit(x$joint_id))
  if (length(ids) && (is.null(joint) || !all(ids %in% names(joint)))) {
    problems <- c(problems, "joint_id values without matching joint entries")
  }
  if (is.null(attr(x, "schema_version"))) {
    problems <- c(problems, "the schema_version attribute is missing")
  }
  if (length(problems)) {
    stop("Invalid flex_provider: ", paste(problems, collapse = "; "), ".",
         call. = FALSE)
  }
  x
}

#' @export
print.flex_provider <- function(x, ...) {
  cat("<flex_provider>", nrow(x), "row(s); schema",
      attr(x, "schema_version"), "; joint information",
      if (isTRUE(attr(x, "joint_available"))) "attached" else "absent", "\n")
  y <- x
  attributes(y)[c("schema_version", "joint", "joint_available")] <- NULL
  class(y) <- "data.frame"
  print(y, row.names = FALSE, ...)
  invisible(x)
}
