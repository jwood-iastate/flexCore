#' Tables of supported targets
#'
#' A model package's [targets()] method returns a `flex_targets` table
#' with one row for each supported combination of target, scale, summary
#' and uncertainty type. `check_target_supported()` raises a
#' `flex_error_unsupported_target` condition when a requested combination
#' is not in that table, so methods can call it first.
#'
#' @param target,scale,summary,uncertainty Character vectors, recycled to a
#'   common length. Values must come from [flex_vocabulary()].
#' @param reference The derivation, test or source behind each row.
#' @param x A `flex_targets` object.
#' @param object A fitted model with a [targets()] method.
#' @returns `new_flex_targets()` and `validate_flex_targets()` return a
#'   `flex_targets` data frame. `check_target_supported()` returns `TRUE`
#'   invisibly or signals an error.
#' @export
#' @examples
#' new_flex_targets(
#'   target = c("latent_mean", "latent_mean"),
#'   summary = c("mean", "variance"),
#'   uncertainty = "plugin",
#'   reference = "Conjugate Normal-Normal formulas"
#' )
new_flex_targets <- function(target = character(), scale = "response",
                             summary = "mean", uncertainty = "none",
                             reference = NA_character_) {
  n <- length(target)
  fill <- function(v) {
    if (n == 0L) return(as.character(v)[0])
    if (length(v) == 1L) rep(v, n) else v
  }
  x <- data.frame(target = as.character(target),
                  scale = fill(scale), summary = fill(summary),
                  uncertainty = fill(uncertainty),
                  reference = fill(as.character(reference)),
                  stringsAsFactors = FALSE)
  class(x) <- c("flex_targets", "data.frame")
  validate_flex_targets(x)
}

#' @rdname new_flex_targets
#' @export
validate_flex_targets <- function(x) {
  voc <- flex_vocabulary()
  need <- c("target", "scale", "summary", "uncertainty", "reference")
  miss <- setdiff(need, names(x))
  if (length(miss)) {
    stop("A flex_targets table needs the columns: ",
         paste(miss, collapse = ", "), ".", call. = FALSE)
  }
  for (field in c("target", "scale", "summary", "uncertainty")) {
    bad <- setdiff(unique(x[[field]]), voc[[field]])
    if (length(bad)) {
      stop(sprintf("Unknown %s value(s) in flex_targets: %s.", field,
                   paste(bad, collapse = ", ")), call. = FALSE)
    }
  }
  key <- paste(x$target, x$scale, x$summary, x$uncertainty, sep = "\r")
  if (anyDuplicated(key)) {
    stop("A flex_targets table lists the same combination twice.",
         call. = FALSE)
  }
  x
}

#' @rdname new_flex_targets
#' @export
check_target_supported <- function(object, target, scale = "response",
                                   summary = "mean", uncertainty = "none") {
  voc <- flex_vocabulary()
  if (length(target) != 1L || !target %in% voc$target) {
    abort_unsupported_target(
      object, target, scale, summary, uncertainty,
      detail = "It is not a flexCore target; see flex_target_registry().",
      call = sys.call(-1))
  }
  tg <- targets(object)
  ok <- any(tg$target == target & tg$scale == scale &
              tg$summary == summary & tg$uncertainty == uncertainty)
  if (!ok) {
    abort_unsupported_target(
      object, target, scale, summary, uncertainty,
      detail = "See targets() for the supported combinations.",
      call = sys.call(-1))
  }
  invisible(TRUE)
}

#' @export
print.flex_targets <- function(x, ...) {
  cat("<flex_targets>", nrow(x), "supported combination(s)\n")
  y <- x
  class(y) <- "data.frame"
  if (nrow(y)) print(y, row.names = FALSE, ...)
  invisible(x)
}
