# Draw-sensitivity helpers behind check_draws() (CORE-01b, part 4).
# Two checks, from cheap to thorough:
#   rp_draw_noise()      the simulated log-likelihood at fixed parameters
#                        under several draw seeds (no refitting);
#   new_check_draws()    the result of a refit with more draws and new
#                        shifts (flexSUR's check_draws() table), which each
#                        package's check_draws() method builds from its fits.

#' Simulation noise of a log-likelihood
#'
#' Evaluates a simulated log-likelihood at fixed parameters under several
#' draw seeds and, optionally, several numbers of draws. The spread across
#' seeds is the simulation error of the log-likelihood itself; when it is
#' large compared with the differences that matter (a likelihood-ratio
#' test, a comparison of specifications), more draws are needed. Nothing is
#' refitted, so the check is cheap; [check_draws()] refits.
#'
#' @param loglik A function of a draw-settings object (see
#'   [rp_draw_settings()]) and a number of draws `R`, returning the total
#'   simulated log-likelihood at the parameters of interest.
#' @param R Numbers of draws to compare (one or more).
#' @param settings Draw settings whose `seed` is replaced for each
#'   replication. Shifted or scrambled draws, or pseudo-random draws, are
#'   needed for the seeds to matter.
#' @param n_rep Number of seeds per number of draws.
#' @param seeds Optional seeds (length `n_rep`); by default `1:n_rep`.
#' @param threshold Warn (with class `flex_warning_draws`) when the standard
#'   deviation at the largest `R` exceeds this value; `NULL` never warns.
#' @returns A data frame of class `flex_draw_noise` with one row per `R`:
#'   the mean, standard deviation, minimum and maximum of the log-likelihood
#'   across seeds. The individual values are in attribute `values`
#'   (`n_rep` by `length(R)`).
#' @export
#' @examples
#' # Simulated log-likelihood of a Poisson model with a normal random
#' # coefficient, at fixed parameters
#' y <- c(0, 2, 1, 4, 3)
#' x <- c(0.5, 1, -0.3, 0.8, 1.2)
#' ll <- function(settings, R) {
#'   U <- rp_expand(rp_draws(5, R = R, K = 1, settings), 1:5)
#'   B <- rp_coefficients(U, "n", mu = 0.6, scale = 0.4)
#'   l <- dpois(y, exp(0.1 + rp_linear_predictor(cbind(x), B)), log = TRUE)
#'   sum(rp_sim_loglik(l, 1:5)$loglik)
#' }
#' rp_draw_noise(ll, R = c(50, 200), n_rep = 5)
rp_draw_noise <- function(loglik, R, settings = rp_draw_settings(),
                          n_rep = 10L, seeds = NULL, threshold = NULL) {
  if (!is.function(loglik)) stop("`loglik` must be a function.", call. = FALSE)
  if (identical(settings$type, "halton")) {
    stop("Plain Halton draws do not depend on the seed; use shifted, ",
         "scrambled or pseudo-random draws.", call. = FALSE)
  }
  R <- as.integer(R)
  if (is.null(seeds)) seeds <- seq_len(n_rep)
  n_rep <- length(seeds)
  if (n_rep < 2L) stop("At least two seeds are needed.", call. = FALSE)
  vals <- vapply(R, function(r) vapply(seeds, function(s) {
    st <- settings
    st$seed <- s
    loglik(st, r)
  }, numeric(1)), numeric(n_rep))
  vals <- matrix(vals, n_rep, length(R),
                 dimnames = list(paste0("seed", seeds), paste0("R", R)))
  out <- data.frame(R = R, mean = colMeans(vals),
                    sd = apply(vals, 2, stats::sd),
                    min = apply(vals, 2, min), max = apply(vals, 2, max),
                    row.names = NULL)
  attr(out, "values") <- vals
  class(out) <- c("flex_draw_noise", "data.frame")
  if (!is.null(threshold) && out$sd[length(R)] > threshold) {
    warn_draws(sprintf(
      "The simulated log-likelihood has SD %.3g across seeds with %d draws.",
      out$sd[length(R)], R[length(R)]))
  }
  out
}

#' @export
print.flex_draw_noise <- function(x, digits = 4L, ...) {
  cat("Simulated log-likelihood across", nrow(attr(x, "values")),
      "draw seeds\n")
  print(format(as.data.frame(unclass(x)[c("R", "mean", "sd", "min", "max")]),
               digits = digits), row.names = FALSE)
  invisible(x)
}

#' Result of a draw check
#'
#' Builds the result of a [check_draws()] method: the change in the
#' log-likelihood, estimates and standard errors when a model is refitted
#' with more draws and new random shifts. Relative changes are
#' \eqn{|new - old| / \max(|old|, 1)}, as in flexSUR. Each model package
#' refits in its own way and passes both fits' values here, so every
#' package reports the check in the same form.
#'
#' @param coef,coef_new Named estimates of the original fit and the refit
#'   (the refit's are matched by name).
#' @param se,se_new Standard errors in the same order as `coef` and
#'   `coef_new` (`NA` where not available).
#' @param loglik,loglik_new Log-likelihoods.
#' @param draws,draws_new Numbers of draws.
#' @param refit The refitted model, kept for inspection.
#' @returns An object of class `flex_check_draws`: a list with `draws`,
#'   `loglik` (original, new and change), `table` (one row per term),
#'   `max_rel_coef`, `max_rel_se` and `refit`.
#' @export
#' @examples
#' new_check_draws(c(a = 1, b = 0.2), c(a = 1.01, b = 0.25),
#'                 se = c(0.1, 0.05), se_new = c(0.1, 0.06),
#'                 loglik = -120.4, loglik_new = -120.1,
#'                 draws = 200, draws_new = 400)
new_check_draws <- function(coef, coef_new, se = NA_real_, se_new = NA_real_,
                            loglik, loglik_new, draws, draws_new,
                            refit = NULL) {
  if (is.null(names(coef))) stop("`coef` must be named.", call. = FALSE)
  se <- rep_len(as.numeric(se), length(coef))
  se_new <- rep_len(as.numeric(se_new), length(coef_new))
  names(se_new) <- names(coef_new)
  b1 <- coef_new[names(coef)]
  s1 <- se_new[names(coef)]
  rel <- function(new, old) abs(new - old) / pmax(abs(old), 1)
  tab <- data.frame(term = names(coef), estimate = unname(coef),
                    estimate_new = unname(b1),
                    rel_change = unname(rel(b1, coef)),
                    std.error = se, std.error_new = unname(s1),
                    se_rel_change = unname(rel(s1, se)),
                    stringsAsFactors = FALSE)
  structure(list(
    draws = c(original = draws, new = draws_new),
    loglik = c(original = loglik, new = loglik_new,
               change = loglik_new - loglik),
    table = tab,
    max_rel_coef = max(tab$rel_change, na.rm = TRUE),
    max_rel_se = if (all(is.na(tab$se_rel_change))) NA_real_ else
      max(tab$se_rel_change, na.rm = TRUE),
    refit = refit), class = "flex_check_draws")
}

#' @export
print.flex_check_draws <- function(x, digits = 4L, ...) {
  cat("Simulation check: ", x$draws[["original"]], " -> ",
      x$draws[["new"]], " draws (new draw seed)\n", sep = "")
  cat("Log-likelihood: ", format(x$loglik[["original"]], digits = 10L),
      " -> ", format(x$loglik[["new"]], digits = 10L), " (change ",
      format(x$loglik[["change"]], digits = digits), ")\n", sep = "")
  cat("Largest relative change: estimates ",
      format(x$max_rel_coef, digits = digits), ", standard errors ",
      format(x$max_rel_se, digits = digits), "\n", sep = "")
  invisible(x)
}
