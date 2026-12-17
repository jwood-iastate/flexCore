.flex_prediction_columns <- c(
  "row_id", "unit_id", "period", "target", "scale", "summary", "at", "p",
  "estimate", "std_error", "lower", "upper", "level", "uncertainty",
  "unit_status", "n_history", "history_cutoff", "exposure", "horizon", "flag"
)

#' Metadata for flexverse results
#'
#' Builds the metadata list attached to [flex_prediction()] results:
#' the package and its version, the model class, family and hierarchy,
#' a fit identifier, the draw settings and the contract version.
#'
#' @param object The fitted model, or `NULL`.
#' @param package Name of the package that computed the result.
#' @param family,hierarchy Short descriptions of the outcome family and the
#'   declared hierarchy.
#' @param fit_id An identifier for the fit, such as a hash.
#' @param draws A list describing simulation draws, or `NULL`.
#' @returns A named list.
#' @export
#' @examples
#' flex_meta(package = "flexCore", family = "Normal")
flex_meta <- function(object = NULL, package = NA_character_,
                      family = NA_character_, hierarchy = NA_character_,
                      fit_id = NA_character_, draws = NULL) {
  version <- NA_character_
  if (!is.na(package)) {
    version <- tryCatch(as.character(utils::packageVersion(package)),
                        error = function(e) NA_character_)
  }
  list(package = package, package_version = version,
       model_class = if (is.null(object)) NA_character_ else class(object)[1],
       family = family, hierarchy = hierarchy, fit_id = fit_id,
       draws = draws, contract_version = flex_contract_version())
}

#' Structured prediction results
#'
#' `flex_prediction()` builds the table returned by every
#' [predict_target()] method: one row per unit, period and requested value,
#' labeled with its target, scale, summary, uncertainty type and
#' conditioning information. `validate_flex_prediction()` checks a table
#' against the contract. `bind_flex_predictions()` stacks several tables,
#' keeping the metadata of the first.
#'
#' Scalar arguments are recycled to the length of `estimate`.
#'
#' @param estimate Numeric values of the requested summary.
#' @param target,scale,summary,uncertainty Labels from [flex_vocabulary()].
#' @param unit_id,row_id,period Unit key, row index and period label.
#' @param at,p Values at which a `probability` or `cdf` summary is
#'   evaluated, and probabilities for a `quantile` summary.
#' @param std_error,lower,upper,level Uncertainty of each estimate.
#' @param unit_status `"known"` (seen at estimation and conditioned on its
#'   history) or `"new"`.
#' @param n_history Number of history rows used for conditioning.
#' @param history_cutoff Last time point used for conditioning, as text.
#' @param exposure,horizon Exposure and horizon of the prediction.
#' @param flag Short code for a row-level problem, or `NA`.
#' @param meta Metadata from [flex_meta()].
#' @param x A `flex_prediction` object.
#' @param ... `flex_prediction` objects to stack.
#' @returns A `flex_prediction` data frame.
#' @export
#' @examples
#' flex_prediction(estimate = 6.8, target = "latent_mean",
#'                 uncertainty = "plugin", unit_id = "batch-1",
#'                 unit_status = "known", n_history = 1L,
#'                 meta = flex_meta(package = "flexCore"))
flex_prediction <- function(estimate, target, scale = "response",
                            summary = "mean", uncertainty = "none",
                            unit_id = NA_character_, row_id = NULL,
                            period = NA_character_, at = NA_real_,
                            p = NA_real_, std_error = NA_real_,
                            lower = NA_real_, upper = NA_real_,
                            level = NA_real_, unit_status = NA_character_,
                            n_history = NA_integer_,
                            history_cutoff = NA_character_,
                            exposure = NA_real_, horizon = NA_real_,
                            flag = NA_character_, meta = flex_meta()) {
  n <- length(estimate)
  if (is.null(row_id)) row_id <- seq_len(n)
  fill <- function(v, name) {
    if (length(v) == n) return(v)
    if (length(v) == 1L) return(rep(v, n))
    stop(sprintf("`%s` must have length 1 or %d.", name, n), call. = FALSE)
  }
  x <- data.frame(
    row_id = fill(as.integer(row_id), "row_id"),
    unit_id = fill(as.character(unit_id), "unit_id"),
    period = fill(as.character(period), "period"),
    target = fill(as.character(target), "target"),
    scale = fill(as.character(scale), "scale"),
    summary = fill(as.character(summary), "summary"),
    at = fill(as.numeric(at), "at"),
    p = fill(as.numeric(p), "p"),
    estimate = as.numeric(estimate),
    std_error = fill(as.numeric(std_error), "std_error"),
    lower = fill(as.numeric(lower), "lower"),
    upper = fill(as.numeric(upper), "upper"),
    level = fill(as.numeric(level), "level"),
    uncertainty = fill(as.character(uncertainty), "uncertainty"),
    unit_status = fill(as.character(unit_status), "unit_status"),
    n_history = fill(as.integer(n_history), "n_history"),
    history_cutoff = fill(as.character(history_cutoff), "history_cutoff"),
    exposure = fill(as.numeric(exposure), "exposure"),
    horizon = fill(as.numeric(horizon), "horizon"),
    flag = fill(as.character(flag), "flag"),
    stringsAsFactors = FALSE
  )
  attr(x, "flex_meta") <- meta
  class(x) <- c("flex_prediction", "data.frame")
  validate_flex_prediction(x)
}

#' @rdname flex_prediction
#' @export
validate_flex_prediction <- function(x) {
  problems <- character()
  if (!is.data.frame(x)) stop("A flex_prediction must be a data frame.",
                              call. = FALSE)
  miss <- setdiff(.flex_prediction_columns, names(x))
  if (length(miss)) {
    stop("A flex_prediction needs the columns: ", paste(miss, collapse = ", "),
         ".", call. = FALSE)
  }
  voc <- flex_vocabulary()
  for (field in c("target", "scale", "summary", "uncertainty")) {
    bad <- setdiff(unique(x[[field]]), voc[[field]])
    if (length(bad)) {
      problems <- c(problems, sprintf("unknown %s value(s): %s", field,
                                      paste(bad, collapse = ", ")))
    }
  }
  bad_status <- setdiff(unique(stats::na.omit(x$unit_status)),
                        voc$unit_status)
  if (length(bad_status)) {
    problems <- c(problems, sprintf("unknown unit_status value(s): %s",
                                    paste(bad_status, collapse = ", ")))
  }
  if (!is.numeric(x$estimate)) problems <- c(problems, "estimate must be numeric")
  needs_at <- x$summary %in% c("probability", "cdf")
  if (any(needs_at & is.na(x$at))) {
    problems <- c(problems, "probability and cdf rows need `at`")
  }
  if (any(x$summary == "quantile" & is.na(x$p))) {
    problems <- c(problems, "quantile rows need `p`")
  }
  both <- !is.na(x$lower) & !is.na(x$upper)
  if (any(x$lower[both] > x$upper[both])) {
    problems <- c(problems, "lower exceeds upper")
  }
  hist_known <- x$target %in% .history_targets(include_optional = FALSE) &
    !is.na(x$unit_status) & x$unit_status == "known"
  if (any(hist_known & (is.na(x$n_history) | x$n_history < 1L))) {
    problems <- c(problems,
                  "known-unit rows of history targets need n_history >= 1")
  }
  meta <- attr(x, "flex_meta")
  if (!is.list(meta) || is.null(meta$contract_version)) {
    problems <- c(problems, "the flex_meta attribute with contract_version is missing")
  }
  if (length(problems)) {
    stop("Invalid flex_prediction: ", paste(problems, collapse = "; "), ".",
         call. = FALSE)
  }
  x
}

#' @rdname flex_prediction
#' @export
bind_flex_predictions <- function(...) {
  xs <- list(...)
  if (!length(xs)) stop("Supply at least one flex_prediction.", call. = FALSE)
  meta <- attr(xs[[1]], "flex_meta")
  parts <- lapply(xs, function(x) {
    validate_flex_prediction(x)
    attr(x, "flex_meta") <- NULL
    class(x) <- "data.frame"
    x
  })
  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  attr(out, "flex_meta") <- meta
  class(out) <- c("flex_prediction", "data.frame")
  validate_flex_prediction(out)
}

#' @export
print.flex_prediction <- function(x, ...) {
  meta <- attr(x, "flex_meta")
  cat("<flex_prediction>", nrow(x), "row(s)")
  if (!is.null(meta$model_class) && !is.na(meta$model_class)) {
    cat(" from a", meta$model_class, "model")
  }
  cat("\n")
  y <- x
  attr(y, "flex_meta") <- NULL
  class(y) <- "data.frame"
  shown <- vapply(y, function(col) !all(is.na(col)), logical(1))
  print(y[, shown, drop = FALSE], row.names = FALSE, ...)
  invisible(x)
}
