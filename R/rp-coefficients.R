# Random-parameter transforms (CORE-01a), following flexCountReg 1.0.0
# (.fcr_prepare_draws, .fcr_rp_locations, generate_random_draws) and
# flexSUR (.fsur_std_draws). Distribution codes and parameterizations:
#   n   normal: mean mu, SD s
#   ln  lognormal: exp(mu + s z), mu and s on the log scale
#   t   symmetric triangular on [mu - s, mu + s]
#   u   uniform on [mu - s, mu + s]
#   g   gamma with mean mu and SD s (shape mu^2 / s^2, rate mu / s^2)

.rp_dist_codes <- c("n", "ln", "t", "u", "g")

.check_dists <- function(dists) {
  bad <- setdiff(dists, .rp_dist_codes)
  if (length(bad)) {
    stop("Unknown random-parameter distribution(s): ",
         paste(bad, collapse = ", "), ". Use n, ln, t, u or g.",
         call. = FALSE)
  }
}

#' Standardized draws of a random-parameter distribution
#'
#' Converts uniform draws to the standardized draws of a distribution:
#' `qnorm(U)` for normal (`"n"`) and lognormal (`"ln"`) terms, the
#' symmetric triangular quantile on \[-1, 1\] (`"t"`), `2U - 1` (`"u"`),
#' and the uniforms themselves for gamma terms (`"g"`), which use their
#' quantile function directly in [rp_coefficients()].
#'
#' @param U A numeric vector or matrix of uniforms.
#' @param dist One distribution code: `"n"`, `"ln"`, `"t"`, `"u"` or `"g"`.
#' @returns An object of the same shape as `U`.
#' @export
#' @examples
#' rp_standardize(c(0.125, 0.5, 0.875), "t")
rp_standardize <- function(U, dist) {
  .check_dists(dist)
  switch(dist,
         n = , ln = stats::qnorm(U),
         t = ifelse(U < 0.5, sqrt(2 * U) - 1, 1 - sqrt(2 * (1 - U))),
         u = 2 * U - 1,
         g = U)
}

#' Locations and scale multipliers with heterogeneity
#'
#' Per-observation locations of the random parameters and scale
#' multipliers, with heterogeneity in means and variances in flexCountReg's
#' current form: the location shift `X_het_mean %*% gamma_k` is added for
#' `n`, `ln`, `t` and `u` terms and multiplies the mean of `g` terms (on the
#' log scale), and every scale is multiplied by `exp(X_het_var %*% delta)`.
#'
#' @param location Locations of the K random parameters.
#' @param dists Distribution codes of the K random parameters.
#' @param n Number of observation rows.
#' @param X_het_mean,het_mean_coefs Design matrix and coefficients for
#'   heterogeneity in means; `het_mean_coefs` holds one column of
#'   `ncol(X_het_mean)` coefficients per random parameter, stacked.
#' @param X_het_var,het_var_coefs Design matrix and coefficients for
#'   heterogeneity in variances.
#' @returns A list with `mu` (an `n` by K matrix), `multiplier` (length
#'   `n`) and `mean_multiplier` (an `n` by K matrix: the factor applied to
#'   the location of each `g` term, 1 for the others).
#' @examples
#' # Two random parameters (normal and gamma) with heterogeneity in means
#' # and variances from one variable z
#' z <- cbind(c(0, 1, 2))
#' loc <- rp_locations(c(0.5, 2), c("n", "g"), n = 3, X_het_mean = z,
#'                     het_mean_coefs = c(0.1, 0.2), X_het_var = z,
#'                     het_var_coefs = 0.1)
#' loc$mu
#' loc$multiplier
#' @export
rp_locations <- function(location, dists, n, X_het_mean = NULL,
                         het_mean_coefs = NULL, X_het_var = NULL,
                         het_var_coefs = NULL) {
  .check_dists(dists)
  K <- length(location)
  mu <- matrix(location, nrow = n, ncol = K, byrow = TRUE)
  log_mult <- matrix(0, n, K)
  if (!is.null(X_het_mean) && !is.null(het_mean_coefs)) {
    shift <- X_het_mean %*% matrix(het_mean_coefs, ncol = K)
    add <- dists != "g"
    mu[, add] <- mu[, add] + shift[, add]
    log_mult[, !add] <- shift[, !add]
  }
  multiplier <- rep(1, n)
  if (!is.null(X_het_var) && !is.null(het_var_coefs)) {
    multiplier <- exp(as.vector(X_het_var %*% het_var_coefs))
  }
  list(mu = mu * exp(log_mult), multiplier = multiplier,
       mean_multiplier = exp(log_mult))
}

#' Coefficient draws and the random part of the linear predictor
#'
#' `rp_coefficients()` turns uniform draws into draws of each random
#' coefficient. Without correlation each term follows its own distribution
#' (see [rp_standardize()] for the parameterizations). With a
#' lower-triangular Cholesky factor `L`, the latent normals `L %*% z` are
#' correlated: normal terms are then jointly normal with covariance
#' `L %*% t(L)`, and other terms are linked through a Gaussian copula, each
#' keeping its own distribution with scale `||L[k, ]||` (see
#' [rp_copula_moments()]). Scales are multiplied by `multiplier`.
#' `rp_linear_predictor()` sums `X[, k] * coefficient_k` over the terms.
#'
#' @param U A list of K matrices of uniforms (rows by draws), for example
#'   from [rp_expand()].
#' @param dists Distribution codes of the K terms.
#' @param mu Locations: a length-K vector or a rows by K matrix (see
#'   [rp_locations()]).
#' @param scale Length-K scales (SD, log-scale SD or half-width; see the
#'   parameterizations). Ignored when `L` is given.
#' @param L Optional lower-triangular Cholesky factor (K by K).
#' @param multiplier Scale multiplier per row (heterogeneity in variances).
#' @param X A rows by K design matrix for the random terms.
#' @param coefficients Coefficient draws from `rp_coefficients()`.
#' @returns `rp_coefficients()`: a list of K matrices (rows by draws).
#'   `rp_linear_predictor()`: a rows by draws matrix.
#' @export
#' @examples
#' U <- rp_expand(rp_draws(2, R = 5, K = 2, rp_draw_settings("halton")),
#'                unit = 1:2)
#' B <- rp_coefficients(U, dists = c("n", "ln"), mu = c(0.5, -1),
#'                      scale = c(0.2, 0.3))
#' rp_linear_predictor(cbind(1, 2), B)
rp_coefficients <- function(U, dists, mu, scale = NULL, L = NULL,
                            multiplier = 1) {
  .check_dists(dists)
  K <- length(dists)
  if (length(U) != K) stop("`U` must hold one matrix per random term.",
                           call. = FALSE)
  n <- nrow(U[[1]])
  R <- ncol(U[[1]])
  mu <- if (is.matrix(mu)) mu else matrix(mu, n, K, byrow = TRUE)
  multiplier <- rep_len(multiplier, n)
  if (!is.null(L)) {
    if (!identical(dim(L), c(K, K))) {
      stop("`L` must be a K by K matrix.", call. = FALSE)
    }
    if (any(L[upper.tri(L)] != 0)) {
      stop("`L` must be lower triangular.", call. = FALSE)
    }
    Z <- lapply(U, stats::qnorm)
    if (any(dists != "n")) {
      return(lapply(seq_len(K), function(k)
        .copula_term(k, dists[k], Z, L, mu[, k], multiplier,
                     deriv = FALSE)$beta))
    }
    return(lapply(seq_len(K), function(k) {
      dev <- matrix(0, n, R)
      for (l in seq_len(K)) {
        if (L[k, l] != 0) dev <- dev + L[k, l] * Z[[l]]
      }
      mu[, k] + multiplier * dev
    }))
  }
  if (length(scale) != K) {
    stop("`scale` must hold one value per random term.", call. = FALSE)
  }
  lapply(seq_len(K), function(k) {
    sd_k <- abs(scale[k]) * multiplier
    if (dists[k] == "g") {
      return(matrix(suppressWarnings(
        stats::qgamma(U[[k]], shape = mu[, k]^2 / sd_k^2,
                      rate = mu[, k] / sd_k^2)), n, R))
    }
    draws <- mu[, k] + sd_k * rp_standardize(U[[k]], dists[k])
    if (dists[k] == "ln") exp(draws) else draws
  })
}

#' @rdname rp_coefficients
#' @export
rp_linear_predictor <- function(X, coefficients) {
  X <- as.matrix(X)
  if (ncol(X) != length(coefficients)) {
    stop("`X` must have one column per random term.", call. = FALSE)
  }
  out <- matrix(0, nrow = nrow(coefficients[[1]]),
                ncol = ncol(coefficients[[1]]))
  for (k in seq_along(coefficients)) out <- out + X[, k] * coefficients[[k]]
  out
}
