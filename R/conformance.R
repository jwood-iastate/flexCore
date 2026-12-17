#' Check that a fitted model conforms to the flexCore contract
#'
#' Model packages call these functions in their own test suites.
#' `check_conformance()` verifies that:
#'
#' * [targets()] returns a valid `flex_targets` table;
#' * every combination listed by `targets()` runs through
#'   [predict_target()] and returns a valid, correctly labeled
#'   [flex_prediction()];
#' * a combination that is not listed, and a name that is not a target,
#'   raise a `flex_error_unsupported_target` condition;
#' * history-conditioned results label each unit as known or new;
#' * when `response` is given, changing the outcomes in `newdata` does not
#'   change any prediction that does not condition on history.
#'
#' @param fit A fitted model.
#' @param newdata Data passed to every [predict_target()] call.
#' @param history History passed to targets that condition on it.
#' @param response Name of the outcome column in `newdata`, used for the
#'   held-out invariance check, or `NULL` to skip it.
#' @param error If `TRUE`, signal an error listing every problem; if
#'   `FALSE`, return the problems as a character vector.
#' @param object A `flex_prediction` or `flex_provider` to test.
#' @param ... Passed to [predict_target()].
#' @returns `check_conformance()` returns `TRUE` invisibly (or, with
#'   `error = FALSE`, a possibly empty character vector of problems). The
#'   `expect_*()` functions are testthat expectations and return their
#'   input invisibly.
#' @examples
#' # A toy model class whose marginal mean is a fixed number. A model
#' # package registers these methods through its NAMESPACE; here they are
#' # registered by hand.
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
#' registerS3method("targets", "toy_model", targets.toy_model,
#'                  envir = asNamespace("flexCore"))
#' registerS3method("predict_target", "toy_model", predict_target.toy_model,
#'                  envir = asNamespace("flexCore"))
#' toy <- structure(list(mean = 6), class = "toy_model")
#' check_conformance(toy, error = FALSE)   # no problems: character(0)
#' @export
check_conformance <- function(fit, newdata = NULL, history = NULL,
                              response = NULL, error = TRUE, ...) {
  problems <- character()
  add <- function(...) problems <<- c(problems, sprintf(...))
  tg <- tryCatch(targets(fit), error = function(e) e)
  if (inherits(tg, "error")) {
    add("targets() failed: %s", conditionMessage(tg))
  } else if (!inherits(tg, "flex_targets")) {
    add("targets() must return a flex_targets table.")
  } else {
    ok <- tryCatch({ validate_flex_targets(tg); TRUE },
                   error = function(e) conditionMessage(e))
    if (!isTRUE(ok)) add("targets(): %s", ok)
  }
  if (length(problems)) return(.conformance_result(problems, error))

  history_targets <- .history_targets(include_optional = TRUE)
  results <- vector("list", nrow(tg))
  for (i in seq_len(nrow(tg))) {
    req <- list(target = tg$target[i], scale = tg$scale[i],
                summary = tg$summary[i], uncertainty = tg$uncertainty[i])
    label <- paste(unlist(req), collapse = "/")
    h <- if (req$target %in% history_targets) history else NULL
    res <- tryCatch(
      predict_target(fit, newdata = newdata, target = req$target,
                     scale = req$scale, summary = req$summary,
                     uncertainty = req$uncertainty, history = h, ...),
      error = function(e) e)
    if (inherits(res, "error")) {
      add("%s: predict_target() failed: %s", label, conditionMessage(res))
      next
    }
    ok <- tryCatch({ validate_flex_prediction(res); TRUE },
                   error = function(e) conditionMessage(e))
    if (!isTRUE(ok)) {
      add("%s: %s", label, ok)
      next
    }
    matches <- res$target == req$target & res$scale == req$scale &
      res$summary == req$summary & res$uncertainty == req$uncertainty
    if (!all(matches)) add("%s: result labels do not match the request.", label)
    if (!is.null(h) && anyNA(res$unit_status)) {
      add("%s: history-conditioned rows must set unit_status.", label)
    }
    results[[i]] <- res
  }

  voc <- flex_vocabulary()
  listed <- paste(tg$target, tg$scale, tg$summary, tg$uncertainty)
  unlisted <- setdiff(paste(voc$target, "response mean none"), listed)
  if (length(unlisted)) {
    first <- strsplit(unlisted[1], " ", fixed = TRUE)[[1]]
    res <- tryCatch(
      predict_target(fit, newdata = newdata, target = first[1],
                     scale = first[2], summary = first[3],
                     uncertainty = first[4], history = history, ...),
      error = function(e) e)
    if (!inherits(res, "flex_error_unsupported_target")) {
      add(paste0("An unlisted combination (%s) must raise ",
                 "flex_error_unsupported_target."), unlisted[1])
    }
  }
  res <- tryCatch(predict_target(fit, newdata = newdata,
                                 target = "not_a_target", ...),
                  error = function(e) e)
  if (!inherits(res, "flex_error_unsupported_target")) {
    add("An unknown target name must raise flex_error_unsupported_target.")
  }

  if (!is.null(response) && is.data.frame(newdata) &&
      response %in% names(newdata) && is.numeric(newdata[[response]])) {
    changed <- newdata
    changed[[response]] <- changed[[response]] + 1
    for (i in seq_len(nrow(tg))) {
      if (tg$target[i] %in% history_targets || is.null(results[[i]])) next
      res <- tryCatch(
        predict_target(fit, newdata = changed, target = tg$target[i],
                       scale = tg$scale[i], summary = tg$summary[i],
                       uncertainty = tg$uncertainty[i], ...),
        error = function(e) e)
      if (inherits(res, "error") ||
          !isTRUE(all.equal(res$estimate, results[[i]]$estimate))) {
        add("%s: a history-free prediction changed when held-out outcomes changed.",
            tg$target[i])
      }
    }
  }
  .conformance_result(problems, error)
}

.conformance_result <- function(problems, error) {
  if (!error) return(problems)
  if (length(problems)) {
    stop("Conformance problems:\n- ", paste(problems, collapse = "\n- "),
         call. = FALSE)
  }
  invisible(TRUE)
}

.require_testthat <- function() {
  if (!requireNamespace("testthat", quietly = TRUE)) {
    stop("The testthat package is required for expect_*() helpers.",
         call. = FALSE)
  }
}

#' @rdname check_conformance
#' @export
expect_conformance <- function(fit, newdata = NULL, history = NULL,
                               response = NULL, ...) {
  .require_testthat()
  problems <- check_conformance(fit, newdata = newdata, history = history,
                                response = response, error = FALSE, ...)
  testthat::expect(length(problems) == 0L,
                   paste(c("Conformance problems:", problems),
                         collapse = "\n- "))
  invisible(fit)
}

#' @rdname check_conformance
#' @export
expect_flex_prediction <- function(object) {
  .require_testthat()
  msg <- tryCatch({ validate_flex_prediction(object); NULL },
                  error = function(e) conditionMessage(e))
  testthat::expect(inherits(object, "flex_prediction") && is.null(msg),
                   msg %||% "Object is not a flex_prediction.")
  invisible(object)
}

#' @rdname check_conformance
#' @export
expect_flex_provider <- function(object) {
  .require_testthat()
  msg <- tryCatch({ validate_flex_provider(object); NULL },
                  error = function(e) conditionMessage(e))
  testthat::expect(inherits(object, "flex_provider") && is.null(msg),
                   msg %||% "Object is not a flex_provider.")
  invisible(object)
}
