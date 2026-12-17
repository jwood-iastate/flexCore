#' Refit bootstrap at the cluster level
#'
#' Resamples whole clusters (or rows) with replacement, refits the model to
#' each resample and applies `statistic` to each refit. Hyperparameters and
#' every other fitted quantity are re-estimated in each replicate, which is
#' the `refit` uncertainty type in [flex_vocabulary()]. Failed refits are
#' counted and reported, not silently dropped.
#'
#' The default method refits with [stats::update()] and `data = <resample>`,
#' so it works for any model whose `update()` method accepts new data.
#' Duplicated clusters receive new identifiers, so a model that uses the
#' cluster variable as a grouping factor treats them as distinct clusters.
#' Packages whose refits need more than `update()` provide their own method.
#'
#' @param object A fitted model.
#' @param cluster Name of the cluster variable in `data`, a one-sided
#'   formula naming it, or `NULL` to resample rows.
#' @param R Number of bootstrap replicates.
#' @param statistic A function of a fitted model returning a numeric vector.
#' @param data The data the model was fitted to.
#' @param seed Random seed, or `NULL`.
#' @param x A `flex_bootstrap` object.
#' @param ... Passed to methods.
#' @returns A `flex_bootstrap` list with `t0` (the statistic on the original
#'   fit), `t` (an `R` by `length(t0)` matrix with `NA` rows for failures),
#'   `R`, `n_failed`, `failures` and `cluster`.
#' @export
#' @examples
#' fit <- lm(mpg ~ wt, data = mtcars)
#' b <- refit_bootstrap(fit, cluster = "cyl", R = 50, statistic = coef,
#'                      data = mtcars, seed = 1)
#' b
refit_bootstrap <- function(object, cluster = NULL, R = 199, statistic, ...) {
  UseMethod("refit_bootstrap")
}

#' @rdname refit_bootstrap
#' @export
refit_bootstrap.default <- function(object, cluster = NULL, R = 199,
                                    statistic, data = NULL, seed = NULL,
                                    ...) {
  if (missing(statistic) || !is.function(statistic)) {
    stop("`statistic` must be a function of a fitted model that returns a ",
         "numeric vector.", call. = FALSE)
  }
  if (is.null(data)) {
    stop("`data` must be supplied: the data the model was fitted to.",
         call. = FALSE)
  }
  R <- as.integer(R)
  if (length(R) != 1L || is.na(R) || R < 1L) {
    stop("`R` must be a positive whole number.", call. = FALSE)
  }
  if (inherits(cluster, "formula")) cluster <- all.vars(cluster)[1]
  if (!is.null(cluster) && !cluster %in% names(data)) {
    stop(sprintf("Cluster variable `%s` is not in `data`.", cluster),
         call. = FALSE)
  }
  if (!is.null(seed)) {
    had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    if (had_seed) old_seed <- get(".Random.seed", envir = globalenv())
    on.exit({
      if (had_seed) {
        assign(".Random.seed", old_seed, envir = globalenv())
      } else if (exists(".Random.seed", envir = globalenv(),
                        inherits = FALSE)) {
        rm(".Random.seed", envir = globalenv())
      }
    }, add = TRUE)
    set.seed(seed)
  }
  t0 <- as.numeric(statistic(object))
  groups <- if (is.null(cluster)) seq_len(nrow(data)) else data[[cluster]]
  if (anyNA(groups)) stop("The cluster variable has missing values.",
                          call. = FALSE)
  ids <- unique(groups)
  rows_by_id <- split(seq_len(nrow(data)), factor(groups, levels = ids))
  t <- matrix(NA_real_, nrow = R, ncol = length(t0),
              dimnames = list(NULL, names(statistic(object))))
  failures <- character()
  for (r in seq_len(R)) {
    pick <- sample.int(length(ids), length(ids), replace = TRUE)
    rows <- unlist(rows_by_id[pick], use.names = FALSE)
    boot_data <- data[rows, , drop = FALSE]
    if (!is.null(cluster)) {
      new_id <- rep(seq_along(pick), lengths(rows_by_id[pick]))
      original <- data[[cluster]]
      if (is.factor(original)) new_id <- factor(new_id)
      if (is.character(original)) new_id <- as.character(new_id)
      boot_data[[cluster]] <- new_id
    }
    value <- tryCatch(
      as.numeric(statistic(stats::update(object, data = boot_data))),
      error = function(e) e
    )
    if (inherits(value, "error")) {
      failures <- c(failures, sprintf("replicate %d: %s", r,
                                      conditionMessage(value)))
    } else if (length(value) != length(t0)) {
      failures <- c(failures, sprintf(
        "replicate %d: statistic returned %d value(s), expected %d", r,
        length(value), length(t0)))
    } else {
      t[r, ] <- value
    }
  }
  structure(list(t0 = t0, t = t, R = R, n_failed = length(failures),
                 failures = failures, cluster = cluster),
            class = "flex_bootstrap")
}

#' @rdname refit_bootstrap
#' @export
print.flex_bootstrap <- function(x, ...) {
  cat("<flex_bootstrap>", x$R, "refit replicate(s)",
      if (is.null(x$cluster)) "resampling rows" else
        paste("resampling clusters of", x$cluster), "\n")
  se <- apply(x$t, 2, stats::sd, na.rm = TRUE)
  out <- data.frame(estimate = x$t0, boot_se = se)
  if (!is.null(colnames(x$t))) rownames(out) <- colnames(x$t)
  print(out, ...)
  if (x$n_failed) cat(x$n_failed, "replicate(s) failed; see $failures.\n")
  invisible(x)
}
