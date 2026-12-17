# Exact moments of random coefficients (CORE-01a), from flexCountReg
# 1.0.0 (rp_log_mgf, .fcr_rp_mean_exists; Wood and Gayah 2025, Appendix A).

#' Moment generating functions of random coefficients
#'
#' `rp_log_mgf()` returns \eqn{\log E[\exp(t \beta)]} for a random
#' coefficient \eqn{\beta}, with the parameterizations of
#' [rp_coefficients()], and `Inf` where the expectation does not exist.
#' `rp_mgf()` exponentiates it. `rp_mean_exists()` says whether the
#' expectation is finite, from the parameters alone. `rp_mvn_log_mgf()`
#' gives \eqn{\log E[\exp(x'\beta)]} for jointly normal coefficients,
#' \eqn{x'\mu + x'\Sigma x / 2}, including off-diagonal covariance.
#'
#' These give exact new-unit means under a log link: the mean function
#' averaged over the random-parameter law is the fixed part times the MGF
#' of each random term evaluated at its covariate value.
#'
#' Closed forms (Wood and Gayah 2025, Appendix A):
#' * normal: \eqn{t\mu + t^2\sigma^2/2};
#' * uniform on \eqn{[\mu - \sigma, \mu + \sigma]}:
#'   \eqn{t\mu + \log(\sinh(t\sigma)/(t\sigma))};
#' * symmetric triangular on the same support:
#'   \eqn{t(\mu - \sigma) + 2\log|(e^{t\sigma} - 1)/(t\sigma)|};
#' * gamma with mean \eqn{\mu} and SD \eqn{\sigma}:
#'   \eqn{-(\mu^2/\sigma^2)\log(1 - t\sigma^2/\mu)}, infinite when
#'   \eqn{t\sigma^2/\mu \ge 1};
#' * lognormal: infinite for \eqn{t > 0}; for \eqn{t < 0} the Laplace
#'   approximation of Asmussen, Jensen and Rojas-Nandayapa (2016), which
#'   needs the lamW package and is accurate but not exact.
#'
#' @param dist One distribution code: `"n"`, `"ln"`, `"t"`, `"u"` or `"g"`.
#' @param t Values at which the MGF is evaluated (for example covariate
#'   values).
#' @param mu,sigma Location and scale, recycled to the length of `t`.
#' @param X A rows by K matrix of covariate values.
#' @param Sigma A K by K covariance matrix.
#' @returns A numeric vector the length of `t` (or one value per row of
#'   `X`); `rp_mean_exists()` returns a logical vector.
#' @references Asmussen, S., Jensen, J. L. and Rojas-Nandayapa, L. (2016).
#'   On the Laplace transform of the lognormal distribution. *Methodology
#'   and Computing in Applied Probability*, 18, 441-458.
#' @export
#' @examples
#' rp_log_mgf("n", t = 1, mu = 0.2, sigma = 0.5)   # 0.2 + 0.125
#' rp_mgf("g", t = 0.5, mu = 1, sigma = 0.5)
#' rp_mean_exists("ln", t = c(-1, 1), mu = 0, sigma = 1)
rp_log_mgf <- function(dist, t, mu, sigma) {
  .check_dists(dist)
  n <- length(t)
  mu <- rep_len(mu, n)
  sigma <- rep_len(abs(sigma), n)
  ts <- t * sigma
  small <- !is.na(ts) & abs(ts) < 1e-8
  zero <- !is.na(sigma) & sigma == 0
  exists <- rp_mean_exists(dist, t, mu, sigma)
  out <- switch(dist,
    n = t * mu + 0.5 * t^2 * sigma^2,
    u = t * mu + ifelse(small, 0, .log_sinhc(ts)),
    t = ifelse(small, t * mu,
               t * (mu - sigma) + 2 * (.log_abs_expm1(ts) - log(abs(ts)))),
    g = {
      b <- 1 - t * sigma^2 / mu
      o <- rep(Inf, n)
      ok <- !is.na(exists) & exists & !zero
      o[ok] <- -(mu[ok]^2) / sigma[ok]^2 * log(b[ok])
      o[zero] <- t[zero] * mu[zero]
      o[!is.na(mu) & mu <= 0 & !zero] <- NaN
      o
    },
    ln = {
      o <- rep(Inf, n)
      o[!is.na(t) & t == 0] <- 0
      o[zero] <- t[zero] * exp(mu[zero])
      neg <- !is.na(t) & t < 0 & !zero
      if (any(neg)) {
        if (!requireNamespace("lamW", quietly = TRUE)) {
          stop("The lognormal MGF for t < 0 needs the lamW package.",
               call. = FALSE)
        }
        a <- -exp(mu[neg]) * t[neg] * sigma[neg]^2
        w <- lamW::lambertW0(a)
        o[neg] <- -(w^2 + 2 * w) / (2 * sigma[neg]^2) - 0.5 * log1p(w)
      }
      o
    })
  out[is.na(t)] <- NA
  out
}

#' @rdname rp_log_mgf
#' @export
rp_mgf <- function(dist, t, mu, sigma) exp(rp_log_mgf(dist, t, mu, sigma))

#' @rdname rp_log_mgf
#' @export
rp_mean_exists <- function(dist, t, mu, sigma) {
  .check_dists(dist)
  n <- length(t)
  mu <- rep_len(mu, n)
  sigma <- rep_len(abs(sigma), n)
  fin <- is.finite(t) & is.finite(mu) & is.finite(sigma)
  out <- switch(dist,
    n = , u = , t = fin,
    ln = fin & (sigma == 0 | t <= 0),
    g = fin & mu > 0 & (sigma == 0 | t * sigma^2 / mu < 1))
  out[is.na(t) | is.na(mu) | is.na(sigma)] <- NA
  out
}

#' @rdname rp_log_mgf
#' @export
rp_mvn_log_mgf <- function(X, mu, Sigma) {
  X <- as.matrix(X)
  as.vector(X %*% mu) + 0.5 * rowSums((X %*% Sigma) * X)
}

# log(sinh(x) / x) and log|exp(x) - 1|, stable for large |x|
.log_sinhc <- function(x) {
  ax <- abs(x)
  ax + log1p(-exp(-2 * ax)) - log(2) - log(ax)
}
.log_abs_expm1 <- function(x) {
  ifelse(x > 30, x + log1p(-exp(-x)), log(abs(expm1(x))))
}
