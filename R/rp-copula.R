# Correlated non-normal random terms through a Gaussian copula (CORE-01b,
# part 2), following flexSUR (.fsur_term_delta, .fsur_gamma_copula).
# With standard normal draws z, the latent normals are e = L z; term q has
# scale s_q = ||L[q, ]|| and standardized latent w_q = e_q / s_q. Its
# coefficient is the quantile of its own distribution at Phi(w_q), with
# scale v s_q (v the heterogeneity multiplier):
#   n   mu + v e
#   ln  exp(mu + v e)
#   t   mu + v s f_t(Phi(w)),  f_t the triangular quantile on [-1, 1]
#   u   mu + v s (2 Phi(w) - 1)
#   g   G^{-1}(Phi(w); mean mu, SD v s)
# With a diagonal L these are the uncorrelated draws. Derivatives in the
# elements of row q of L take the form a L_ql + b z_l.

#' Gamma quantiles through a Gaussian copula
#'
#' The gamma coefficient with mean `mu` and standard deviation `sd` at the
#' standard normal value `w`, \eqn{G^{-1}(\Phi(w))}, with its derivatives.
#' The upper tail uses `qgamma(lower.tail = FALSE)` so that draws far in the
#' right tail keep their accuracy; a shape above 1e6 uses the normal limit
#' `mu + sd * w`. The shape derivative is a central difference with step
#' `1e-5` times the shape, as in flexSUR.
#'
#' @param w Standard normal values (vector or matrix).
#' @param mu Mean (scalar, or recycled down the rows of `w`).
#' @param sd Standard deviation (as `mu`).
#' @param deriv Return the derivatives as well.
#' @returns A list with `c`, the coefficients, and with `deriv` also `dmu`,
#'   `ds` and `dw`, their derivatives in `mu`, `sd` and `w`.
#' @export
#' @examples
#' rp_gamma_copula(c(-1, 0, 1), mu = 2, sd = 0.5)$c
#' qgamma(pnorm(c(-1, 0, 1)), shape = 16, rate = 8)
rp_gamma_copula <- function(w, mu, sd, deriv = FALSE) {
  sig <- sd + 0 * w
  a <- mu^2 / sig^2
  lam <- mu / sig^2
  nrm <- !is.finite(a) | a > 1e6
  p <- stats::pnorm(-abs(w))
  lo <- w <= 0
  qg <- function(sh) {
    out <- w
    out[] <- NA_real_
    i <- !nrm & lo
    out[i] <- stats::qgamma(p[i], shape = sh[i])
    i <- !nrm & !lo
    out[i] <- stats::qgamma(p[i], shape = sh[i], lower.tail = FALSE)
    out
  }
  g <- qg(a)
  cc <- g / lam
  cc[nrm] <- mu + (sig * w)[nrm]
  out <- list(c = cc)
  if (deriv) {
    h <- 1e-5 * a
    gp <- (qg(a + h) - qg(a - h)) / (2 * h)
    out$dmu <- 2 * gp - g * sig^2 / mu^2
    out$ds <- -2 * mu * gp / sig + 2 * g * sig / mu
    out$dw <- exp(stats::dnorm(w, log = TRUE) -
                    stats::dgamma(g, shape = a, log = TRUE)) / lam
    out$dmu[nrm] <- 1
    out$ds[nrm] <- w[nrm]
    out$dw[nrm] <- sig[nrm]
  }
  out
}

#' One copula-linked random term
#'
#' Coefficient draws of term `q` under correlation, from standard normal
#' draws, with derivatives in compact form. The latent normal is
#' \eqn{e = (L z)_q}, with scale \eqn{s = \|L_{q\cdot}\|} and
#' \eqn{w = e / s}; the coefficient is the quantile of the term's
#' distribution at \eqn{\Phi(w)} with scale `multiplier * s` (see
#' [rp_coefficients()]). The derivative of the coefficient in \eqn{L_{ql}}
#' is \eqn{a L_{ql} + b z_l}, so only `a` and `b` are returned; this is the
#' form flexSUR's likelihood kernel uses. [rp_coefficient_derivatives()]
#' expands it.
#'
#' @param Z A list of standard normal draw matrices, one per term (rows by
#'   draws); entries whose `L[q, l]` is zero may be `NULL`.
#' @param q The term.
#' @param dist Its distribution code.
#' @param L Lower-triangular Cholesky factor of the latent normals.
#' @param mu Location of the term (scalar, or one per row).
#' @param multiplier Scale multiplier (scalar, or one per row).
#' @param deriv Return the derivatives as well.
#' @returns A list with `beta`, the `deviation` `beta - mu` (computed
#'   without the cancellation of subtracting `mu`) and, with `deriv`,
#'   `d_location`,
#'   `d_log_multiplier`, `a` and `b`.
#' @export
#' @examples
#' set.seed(1)
#' Z <- list(matrix(rnorm(6), 2), matrix(rnorm(6), 2))
#' L <- matrix(c(0.5, 0.3, 0, 0.4), 2)
#' rp_copula_term(Z, 2, "t", L, mu = 1)$beta
rp_copula_term <- function(Z, q, dist, L, mu, multiplier = 1, deriv = FALSE) {
  .check_dists(dist)
  K <- nrow(L)
  v <- multiplier
  n <- nrow(Z[[q]])
  R <- ncol(Z[[q]])
  e <- matrix(0, n, R)
  for (l in seq_len(K)) if (L[q, l] != 0) e <- e + L[q, l] * Z[[l]]
  if (dist == "n") {
    out <- list(beta = mu + v * e, deviation = v * e)
    if (deriv) out <- c(out, list(d_location = matrix(1, n, R),
                                  d_log_multiplier = v * e, a = 0, b = v))
    return(out)
  }
  if (dist == "ln") {
    cc <- exp(mu + v * e)
    out <- list(beta = cc, deviation = cc - mu)
    if (deriv) out <- c(out, list(d_location = cc, d_log_multiplier = cc * v * e,
                                  a = 0, b = cc * v))
    return(out)
  }
  # (s is kept away from 0, where the deviation is 0)
  s <- max(sqrt(sum(L[q, ]^2)), 1e-300)
  w <- e / s
  if (dist == "g") {
    gd <- rp_gamma_copula(w, mu, v * s, deriv)
    out <- list(beta = gd$c, deviation = gd$c - mu)
    if (deriv) {
      out$d_location <- gd$dmu
      out$d_log_multiplier <- gd$ds * v * s
      out$a <- gd$ds * v / s - gd$dw * w / s^2
      out$b <- gd$dw / s
    }
    return(out)
  }
  U <- stats::pnorm(w)
  Uc <- stats::pnorm(-w)
  if (dist == "t") {
    f <- ifelse(w < 0, sqrt(2 * U) - 1, 1 - sqrt(2 * Uc))
    fw <- stats::dnorm(w) / sqrt(2 * pmin(U, Uc))
  } else {
    f <- U - Uc
    fw <- 2 * stats::dnorm(w)
  }
  out <- list(beta = mu + v * s * f, deviation = v * s * f)
  if (deriv) out <- c(out, list(d_location = matrix(1, n, R),
                                d_log_multiplier = v * s * f,
                                a = v * (f - fw * w) / s, b = v * fw))
  out
}

# The engine's form: rp_copula_term() with d_chol expanded to one matrix per
# element of row q of L (NULL above the diagonal).
.copula_term <- function(q, dist, Z, L, mu_q, v, deriv = TRUE) {
  out <- rp_copula_term(Z, q, dist, L, mu_q, v, deriv)
  if (!deriv) out$deviation <- NULL
  if (deriv) {
    a <- out$a
    b <- out$b
    out$d_chol <- lapply(seq_len(nrow(L)), function(l)
      if (l <= q) a * L[q, l] + b * Z[[l]])
    out$a <- out$b <- NULL
    out$deviation <- NULL
  }
  out
}

#' Moments of correlated random terms
#'
#' Means and covariance of the random coefficients produced by
#' [rp_coefficients()] with a Cholesky factor `L`, computed by Gauss-Hermite
#' quadrature over pairs of latent normals. Marginal means and variances are
#' those of each term's own distribution with scale `||L[q, ]||`.
#'
#' @param dists Distribution codes of the K terms.
#' @param mu Length-K locations.
#' @param L K by K lower-triangular Cholesky factor of the latent normals.
#' @param n Gauss-Hermite nodes per dimension.
#' @returns A list with `mean` (length K) and `cov` (K by K).
#' @export
#' @examples
#' L <- matrix(c(0.5, 0.3, 0, 0.4), 2)
#' rp_copula_moments(c("t", "ln"), mu = c(1, 0), L = L)
rp_copula_moments <- function(dists, mu, L, n = 48L) {
  .check_dists(dists)
  K <- length(dists)
  gh <- gh_rule(n)
  x1 <- rep(gh$z, n)
  x2 <- rep(gh$z, each = n)
  ww <- rep(gh$w, n) * rep(gh$w, each = n)
  s <- sqrt(rowSums(L^2))
  Rho <- (L %*% t(L)) / outer(s, s)
  coef_at <- function(q, x) {
    Lq <- matrix(0, K, K)
    Lq[q, q] <- s[q]
    .copula_term(q, dists[q], replace(vector("list", K), q, list(matrix(x))),
                 Lq, mu[q], 1, deriv = FALSE)$beta[, 1]
  }
  vals <- lapply(seq_len(K), function(q) coef_at(q, x1))
  mn <- vapply(vals, function(b) sum(ww * b), numeric(1))
  C <- matrix(0, K, K)
  for (q in seq_len(K)) {
    for (l in seq_len(q)) {
      r <- if (q == l) 1 else Rho[q, l]
      x <- r * x1 + sqrt(max(1 - r^2, 0)) * x2
      bl <- if (q == l) vals[[q]] else coef_at(l, x)
      C[q, l] <- C[l, q] <- sum(ww * vals[[q]] * bl) - mn[q] * mn[l]
    }
  }
  list(mean = mn, cov = C)
}
