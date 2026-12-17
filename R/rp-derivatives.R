# Derivatives of random-coefficient draws and the random-parameter part of
# the score (CORE-01b, part 1). Follows flexCountReg 1.0.0 (rp_gradient.R):
# with posterior draw weights w_ur and the family score s_tr = d log f /
# d eta at each row and draw, the row score is
#   sum_r A_tr d eta_tr / d theta,  A_tr = w_{u(t) r} s_tr,
# and d eta_tr / d theta = sum_k x_tk d beta_tkr / d theta. Gamma terms use
# the derivative of the gamma quantile in its shape by central differences.

# Derivatives of gamma draws beta = qgamma(U, a, b), a = mu^2 / sd^2,
# b = mu / sd^2, in mu and sd (rows x draws). As flexCountReg's
# .fcr_rp_gamma_derivs().
.gamma_derivs <- function(U, mu, sd) {
  a <- mu^2 / sd^2
  b <- mu / sd^2
  h <- .Machine$double.eps^(1 / 3) * a
  q <- function(shape) matrix(suppressWarnings(
    stats::qgamma(U, shape = shape)), nrow(U), ncol(U))
  Q <- q(a)
  dQ <- (q(a + h) - q(a - h)) / (2 * h)
  beta <- Q / b
  list(beta = beta, dmu = 2 * dQ - beta / mu,
       dsd = 2 * (beta - mu * dQ) / sd)
}

#' Derivatives of random-coefficient draws
#'
#' For each random term, returns the coefficient draws and their
#' derivatives with respect to the term's location (after heterogeneity),
#' its scale parameter, the log of the scale multiplier and, for correlated
#' terms, the elements of the Cholesky factor. Parameterizations are those
#' of [rp_coefficients()]:
#'
#' * `n`, `t`, `u`: \eqn{\beta = \mu + s z}, so
#'   \eqn{\partial\beta/\partial\mu = 1} and
#'   \eqn{\partial\beta/\partial s = z};
#' * `ln`: \eqn{\beta = \exp(\mu + s z)}, so both derivatives carry a
#'   factor \eqn{\beta};
#' * `g`: \eqn{\beta = G^{-1}(u; \mu^2/s^2, \mu/s^2)}, differentiated with a
#'   central difference of the quantile in its shape;
#' * correlated normal: \eqn{\beta_k = \mu_k + v (L z)_k}, so
#'   \eqn{\partial\beta_k/\partial L_{kl} = v z_l};
#' * correlated non-normal (Gaussian copula, flexSUR's construction): with
#'   \eqn{w_k = (L z)_k / s_k} and \eqn{s_k = \|L_{k\cdot}\|}, the
#'   derivative in \eqn{L_{kl}} has the form \eqn{a L_{kl} + b z_l}.
#'
#' The effective scale is `abs(scale) * multiplier`; `d_scale` is the
#' derivative with respect to the signed `scale` parameter.
#'
#' @inheritParams rp_coefficients
#' @returns A list with one element per term. Each holds rows by draws
#'   matrices `beta`, `d_location`, `d_log_multiplier` and either `d_scale`
#'   (uncorrelated) or `d_chol` (correlated: a list with one matrix per
#'   column l of the Cholesky factor, `NULL` above the diagonal).
#' @export
#' @examples
#' U <- rp_expand(rp_draws(2, R = 4, K = 1, rp_draw_settings("halton")),
#'                unit = 1:2)
#' d <- rp_coefficient_derivatives(U, "ln", mu = 0.2, scale = 0.5)
#' names(d[[1]])
rp_coefficient_derivatives <- function(U, dists, mu, scale = NULL, L = NULL,
                                       multiplier = 1) {
  .check_dists(dists)
  K <- length(dists)
  n <- nrow(U[[1]])
  R <- ncol(U[[1]])
  mu <- if (is.matrix(mu)) mu else matrix(mu, n, K, byrow = TRUE)
  v <- rep_len(multiplier, n)
  if (!is.null(L)) {
    if (any(L[upper.tri(L)] != 0)) {
      stop("`L` must be lower triangular.", call. = FALSE)
    }
    Z <- lapply(U, stats::qnorm)
    return(lapply(seq_len(K), function(k)
      .copula_term(k, dists[k], Z, L, mu[, k], v, deriv = TRUE)))
  }
  if (length(scale) != K) {
    stop("`scale` must hold one value per random term.", call. = FALSE)
  }
  lapply(seq_len(K), function(k) {
    sgn <- sign(scale[k])
    s_eff <- abs(scale[k]) * v
    if (dists[k] == "g") {
      g <- .gamma_derivs(U[[k]], mu[, k], s_eff)
      return(list(beta = g$beta, d_location = g$dmu,
                  d_scale = g$dsd * v * sgn,
                  d_log_multiplier = g$dsd * s_eff))
    }
    z <- rp_standardize(U[[k]], dists[k])
    if (dists[k] == "ln") {
      beta <- exp(mu[, k] + s_eff * z)
      return(list(beta = beta, d_location = beta,
                  d_scale = beta * z * v * sgn,
                  d_log_multiplier = beta * z * s_eff))
    }
    list(beta = mu[, k] + s_eff * z, d_location = matrix(1, n, R),
         d_scale = z * v * sgn, d_log_multiplier = z * s_eff)
  })
}

#' Random-parameter part of the score
#'
#' Returns each row's contribution to the gradient of the simulated
#' log-likelihood with respect to the random-parameter parameters. With
#' conditional draw weights \eqn{w_{ur}} (from [rp_sim_loglik()]) and the
#' family's score in the linear predictor \eqn{s_{tr}}, pass
#' `A = weights[unit, ] * s`. The row contribution for a parameter
#' \eqn{\theta} is \eqn{\sum_r A_{tr} \sum_k x_{tk}
#' \partial\beta_{tkr}/\partial\theta}; sum the rows of each unit (for
#' example with [rowsum()]) for unit scores, and over all rows for the
#' gradient. Fixed coefficients and distribution parameters belong to the
#' model package.
#'
#' Columns are ordered as the parameters: the K locations, then the K
#' scales (or the Cholesky elements in `lower.tri(diag = TRUE)` order), then
#' the heterogeneity-in-means coefficients (all columns of `X_het_mean` for
#' term 1, then term 2, ...) and the heterogeneity-in-variances
#' coefficients.
#'
#' @param A A rows by draws matrix: the conditional draw weights of each
#'   row's unit times the family score in the linear predictor.
#' @param X A rows by K design matrix for the random terms.
#' @param location Length-K locations before heterogeneity.
#' @inheritParams rp_coefficients
#' @inheritParams rp_locations
#' @returns A list with matrices `location`, `scale` (or `chol`),
#'   `het_mean` and `het_var` (each `NULL` when absent) and `all`, their
#'   column bind.
#' @examples
#' # Score contributions of a normal random coefficient for three rows of
#' # two units, with weights times family scores A
#' U <- rp_expand(rp_draws(2, R = 50, K = 1,
#'                         rp_draw_settings("halton_shifted", seed = 1)),
#'                unit = c(1, 1, 2))
#' X <- cbind(c(0.5, 1, -0.3))
#' A <- matrix(0.02, 3, 50)
#' s <- rp_score_terms(A, X, U, "n", location = 0.2, scale = 0.4)
#' colSums(s$all)
#' @export
rp_score_terms <- function(A, X, U, dists, location, scale = NULL, L = NULL,
                           X_het_mean = NULL, het_mean_coefs = NULL,
                           X_het_var = NULL, het_var_coefs = NULL) {
  X <- as.matrix(X)
  n <- nrow(X)
  K <- length(dists)
  loc <- rp_locations(location, dists, n, X_het_mean, het_mean_coefs,
                      X_het_var, het_var_coefs)
  d <- rp_coefficient_derivatives(U, dists, loc$mu, scale, L,
                                  loc$multiplier)
  rs <- function(M) rowSums(A * M)
  M <- vapply(d, function(dk) rs(dk$d_location), numeric(n))
  M <- matrix(M, n, K)
  out <- list(location = X * M * loc$mean_multiplier)
  colnames(out$location) <- paste0("location", seq_len(K))
  if (is.null(L)) {
    S <- matrix(vapply(d, function(dk) rs(dk$d_scale), numeric(n)), n, K)
    out$scale <- X * S
    colnames(out$scale) <- paste0("scale", seq_len(K))
  } else {
    idx <- which(lower.tri(diag(K), diag = TRUE), arr.ind = TRUE)
    out$chol <- vapply(seq_len(nrow(idx)), function(j) {
      k <- idx[j, 1]
      l <- idx[j, 2]
      X[, k] * rs(d[[k]]$d_chol[[l]])
    }, numeric(n))
    out$chol <- matrix(out$chol, n, nrow(idx))
    colnames(out$chol) <- paste0("chol", idx[, 1], "_", idx[, 2])
  }
  if (!is.null(X_het_mean) && !is.null(het_mean_coefs)) {
    gm <- matrix(1, n, K)
    is_g <- dists == "g"
    gm[, is_g] <- loc$mu[, is_g]
    f <- X * M * gm
    out$het_mean <- do.call(cbind, lapply(seq_len(K), function(k)
      X_het_mean * f[, k]))
    colnames(out$het_mean) <- paste0("het_mean", rep(seq_len(K),
                                     each = ncol(X_het_mean)), "_",
                                     seq_len(ncol(X_het_mean)))
  }
  if (!is.null(X_het_var) && !is.null(het_var_coefs)) {
    hv <- rowSums(matrix(vapply(seq_len(K), function(k)
      X[, k] * rs(d[[k]]$d_log_multiplier), numeric(n)), n, K))
    out$het_var <- X_het_var * hv
    colnames(out$het_var) <- paste0("het_var", seq_len(ncol(X_het_var)))
  }
  blocks <- intersect(c("location", "scale", "chol", "het_mean", "het_var"),
                      names(out))
  out$all <- do.call(cbind, unname(out[blocks]))
  out
}
