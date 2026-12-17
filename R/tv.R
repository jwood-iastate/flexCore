# Time-varying effects (temporal instability): the shared tv() formula
# term. tv(x, time) returns a matrix of basis columns, so it works in every
# formula that goes through model.frame() and model.matrix(). Its
# makepredictcall() method stores the training periods in the terms'
# "predvars", so predictions for new data use the same columns. This is the
# implementation from flexCountReg 1.0.0 and flexSUR 0.0.0.9000, moved here
# so both packages share one function; only the class and helper names
# changed.

#' Time-varying effects in model formulas
#'
#' `tv()` lets the effect of a variable change over time (temporal
#' instability). Used in a model formula, `tv(x, time = year)` replaces the
#' single coefficient of `x` by one effect for each value of `year`,
#' parameterized by a basis chosen for the question being asked.
#' `tv(1, time = year)` gives a time-varying intercept. flexverse packages
#' accept `tv()` in their mean and auxiliary formulas.
#'
#' @param x The numeric variable whose effect varies, or `1` for the
#'   intercept.
#' @param time The time variable (numeric, such as a year, or a factor). Its
#'   distinct values in the estimation data define the periods, in
#'   increasing order (factor level order for a factor).
#' @param basis How the period effects \eqn{\beta_t} are parameterized:
#'   \describe{
#'   \item{`"step"` (default)}{the effect in the first period and the change
#'     at each later period: \eqn{\beta_t = \beta_1 + \sum_{k=2}^t
#'     \Delta_k}. A zero change \eqn{\Delta_k} means equal effects in
#'     periods \eqn{k-1} and \eqn{k}.}
#'   \item{`"level"`}{a separate effect for each period. A zero coefficient
#'     means no effect in that period.}
#'   \item{`"hinge"`}{the cumulative "spline indicators" of Shabab et al.
#'     (2026): \eqn{\beta_t = \sum_k \max(t - k + 1, 0)\,\delta_k}, with
#'     \eqn{t} the period's position (1, 2, ...). A zero \eqn{\delta_k}
#'     means that the trend of the earlier periods continues at period
#'     \eqn{k}, not that the effect stays the same.}
#'   \item{`"smooth"`}{a penalized spline in time. A package that supports
#'     smooth terms rewrites it to the varying-coefficient smooth
#'     `s(time, by = x)` of mgcv before the model is set up; calling `tv()`
#'     directly with this basis is an error.}
#'   }
#'   The step, level and hinge bases give the same fit and the same period
#'   effects; they differ in what the individual coefficients mean.
#' @param levels The periods. Set from the estimation data; give it only to
#'   fix the periods in advance.
#' @param new_time What to do at prediction for a time value that was not in
#'   the estimation data: `"error"` (default), or `"nearest"` to use the
#'   effect of the nearest period (numeric time only).
#' @param ... Arguments for the smooth basis, used by packages that rewrite
#'   `basis = "smooth"`.
#'
#' @details
#' Column names combine the time variable's name with the period label:
#' `year2016` for the first period, `year_step2017` for a step change,
#' `year2017` for a level and `year_hinge2017` for a hinge term. Packages
#' rename columns in their model matrices for display.
#'
#' Use [temporal_effects()] for the effect in each period and
#' [temporal_tests()] to test whether and when the effects change.
#'
#' @returns A numeric matrix with one column per basis function, of class
#'   `c("flex_tv", "tv")`, with attributes `levels` and `basis`.
#'
#' @references
#' Shabab, K. R., Bhowmik, T., Zaki, M. H. and Eluru, N. (2026). A joint
#' count and generalized ordered fractional split approach for addressing
#' temporal instability in road safety analysis. *Analytic Methods in
#' Accident Research*, 51, 100440.
#'
#' @export
#' @examples
#' d <- data.frame(y = c(2, 3, 5, 4, 6, 9), x = c(1, 2, 3, 2, 3, 1),
#'                 year = rep(2016:2018, 2))
#' tv(d$x, time = d$year)
#' tv(d$x, time = d$year, basis = "hinge")
#'
#' # In a formula; predictions reuse the estimation periods
#' fit <- lm(y ~ tv(x, time = year), data = d)
#' predict(fit, newdata = data.frame(x = 1, year = 2017))
tv <- function(x, time, basis = c("step", "level", "hinge", "smooth"),
               levels = NULL, new_time = c("error", "nearest"), ...) {
  basis <- match.arg(basis)
  new_time <- match.arg(new_time)
  if (basis == "smooth") {
    stop("tv(basis = \"smooth\") can only be used in the model formula of a ",
         "flexverse package that supports smooth terms, where it becomes ",
         "s(time, by = x).", call. = FALSE)
  }
  tname <- paste(deparse(substitute(time)), collapse = "")
  if (!is.numeric(x) && !is.logical(x)) {
    stop("tv(): `x` must be numeric (make separate columns for the levels ",
         "of a factor).", call. = FALSE)
  }
  x <- as.numeric(x)
  if (length(x) == 1L) x <- rep(x, length(time))
  if (length(x) != length(time)) {
    stop("tv(): `x` and `time` have different lengths.", call. = FALSE)
  }
  if (is.null(levels)) {
    levels <- if (is.factor(time)) {
      base::levels(droplevels(time))
    } else {
      sort(unique(time[!is.na(time)]))
    }
  }
  if (length(levels) < 2L) {
    stop("tv(): `time` has fewer than two distinct values.", call. = FALSE)
  }
  pos <- .flex_tv_position(time, levels, new_time)
  spec <- .flex_tv_spec(levels, basis, tname)
  out <- spec$B[pos, , drop = FALSE] * x
  dimnames(out) <- list(NULL, spec$names)
  structure(out, class = c("flex_tv", "tv", "matrix", "array"),
            levels = levels, basis = basis)
}

# Positions of time values among the periods; NA time gives NA.
.flex_tv_position <- function(time, levels, new_time = "error") {
  num <- is.numeric(levels)
  pos <- if (num) {
    match(as.numeric(time), levels)
  } else {
    match(as.character(time), as.character(levels))
  }
  bad <- is.na(pos) & !is.na(time)
  if (any(bad)) {
    if (new_time == "nearest" && num) {
      tvals <- as.numeric(time[bad])
      pos[bad] <- vapply(tvals, function(t) which.min(abs(levels - t)),
                         integer(1))
    } else {
      stop("tv(): time value(s) not in the estimation data: ",
           toString(utils::head(unique(time[bad]), 5)),
           if (num) paste0(". Use tv(..., new_time = \"nearest\") to use ",
                           "the nearest period's effect."),
           call. = FALSE)
    }
  }
  pos
}

# Basis matrix (periods x columns) and column names of a basis.
.flex_tv_spec <- function(levels, basis, tname) {
  nt <- length(levels)
  lab <- as.character(levels)
  t <- seq_len(nt)
  switch(basis,
    step = list(B = outer(t, t, `>=`) * 1,
                names = c(paste0(tname, lab[1]),
                          paste0(tname, "_step", lab[-1]))),
    level = list(B = diag(nt), names = paste0(tname, lab)),
    hinge = list(B = pmax(outer(t, t, function(a, b) a - b + 1), 0),
                 names = paste0(tname, "_hinge", lab)))
}

#' @importFrom stats makepredictcall
#' @exportS3Method stats::makepredictcall
makepredictcall.flex_tv <- function(var, call) {
  fn <- call[[1L]]
  nm <- if (is.call(fn)) as.character(fn[[3L]]) else as.character(fn)
  if (!identical(nm, "tv")) return(NextMethod())
  # The periods and the basis as values, so designs on new data do not
  # depend on variables that may have changed since the fit
  call$levels <- attr(var, "levels")
  call$basis <- attr(var, "basis")
  call
}
