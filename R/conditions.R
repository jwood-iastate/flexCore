#' Classed conditions for the flexverse packages
#'
#' Model packages raise these conditions so that callers and
#' [check_conformance()] can recognize them by class.
#'
#' * `abort_unsupported_target()`: class `flex_error_unsupported_target`.
#' * `abort_missing_history()`: class `flex_error_missing_history`.
#' * `abort_leakage()`: class `flex_error_leakage`.
#' * `warn_marginal_fallback()`: class `flex_warning_marginal_fallback`.
#' * `warn_draws()`: class `flex_warning_draws`.
#'
#' Every error also inherits from `flex_error`, and every warning from
#' `flex_warning`.
#'
#' @param message A message for the condition.
#' @param class The specific condition class.
#' @param data A named list of extra fields stored in the condition.
#' @param call The call to report.
#' @param type `"error"` or `"warning"`.
#' @param object A fitted model, used to name its class in the message.
#' @param target,scale,summary,uncertainty The requested combination.
#' @param detail Additional explanation appended to the message.
#' @param units Identifiers of the units that fell back to a marginal
#'   prediction.
#' @returns `flex_condition()` returns a condition object. The `abort_*()`
#'   functions signal an error and the `warn_*()` functions a warning.
#' @name flex_conditions
#' @examples
#' cnd <- tryCatch(abort_unsupported_target(target = "latent_mean"),
#'                 error = function(e) e)
#' class(cnd)
NULL

#' @rdname flex_conditions
#' @export
flex_condition <- function(message, class, data = list(), call = NULL,
                           type = c("error", "warning")) {
  type <- match.arg(type)
  structure(
    c(list(message = message, call = call), data),
    class = c(class, paste0("flex_", type), type, "condition")
  )
}

.describe_request <- function(target, scale, summary, uncertainty) {
  parts <- c(target = target, scale = scale, summary = summary,
             uncertainty = uncertainty)
  parts <- parts[!vapply(parts, function(v) is.null(v) || all(is.na(v)),
                         logical(1))]
  if (!length(parts)) return("this request")
  paste(sprintf('%s = "%s"', names(parts), unlist(parts)), collapse = ", ")
}

#' @rdname flex_conditions
#' @export
abort_unsupported_target <- function(object = NULL, target = NULL,
                                     scale = NULL, summary = NULL,
                                     uncertainty = NULL, detail = NULL,
                                     call = sys.call(-1)) {
  what <- if (is.null(object)) "This model" else
    sprintf("A model of class '%s'", class(object)[1])
  msg <- sprintf("%s does not support %s.", what,
                 .describe_request(target, scale, summary, uncertainty))
  if (!is.null(detail)) msg <- paste(msg, detail)
  stop(flex_condition(msg, "flex_error_unsupported_target",
                      data = list(target = target, scale = scale,
                                  summary = summary,
                                  uncertainty = uncertainty),
                      call = call))
}

#' @rdname flex_conditions
#' @export
abort_missing_history <- function(target = NULL, detail = NULL,
                                  call = sys.call(-1)) {
  msg <- sprintf(paste0("Target \"%s\" conditions on a unit's history, but ",
                        "no history (outcomes and unit keys) was supplied."),
                 if (is.null(target)) "?" else target)
  if (!is.null(detail)) msg <- paste(msg, detail)
  stop(flex_condition(msg, "flex_error_missing_history",
                      data = list(target = target), call = call))
}

#' @rdname flex_conditions
#' @export
abort_leakage <- function(detail = NULL, call = sys.call(-1)) {
  msg <- paste("Conditioning would use rows after the history cutoff or",
               "held-out outcomes.")
  if (!is.null(detail)) msg <- paste(msg, detail)
  stop(flex_condition(msg, "flex_error_leakage", call = call))
}

#' @rdname flex_conditions
#' @export
warn_marginal_fallback <- function(units = NULL, call = sys.call(-1)) {
  n <- length(units)
  msg <- sprintf(paste0("%s not found in the estimation data; the new-unit ",
                        "marginal prediction is returned instead."),
                 if (n == 1) "1 unit was" else paste(n, "units were"))
  warning(flex_condition(msg, "flex_warning_marginal_fallback",
                         data = list(units = units), call = call,
                         type = "warning"))
}

#' @rdname flex_conditions
#' @export
warn_draws <- function(detail = NULL, call = sys.call(-1)) {
  msg <- paste("Results depend on the number or type of simulation draws.",
               detail)
  warning(flex_condition(trimws(msg), "flex_warning_draws", call = call,
                         type = "warning"))
}
