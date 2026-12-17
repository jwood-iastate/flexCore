# Laplace and adaptive Gauss-Hermite integration over Gaussian random
# effects (CORE-01b, part 3), following flexCountReg's hier_engine.R.
#
# With u ~ N(0, I) the marginal log-likelihood is
#   log L = log E_u[exp(l(u))],   l(u) = sum_i log f(y_i | eta_i),
#   eta = eta0 + A u,   A = Z Lambda,
# and h(u) = l(u) - u'u / 2. The mode u_hat maximizes h by Newton's method
# with step halving; the negative Hessian there is M = A' D A + I, with
# D_i = -d^2 log f / d eta_i^2.
#   Laplace:  log L = h(u_hat) - log|M| / 2.
#   AGHQ (one grouping term, q effects per group, groups independent):
#     log L_j = -log|R_j|
#               + log sum_k w_k exp(h_j(u_j + R_j^{-1} z_k) + z_k'z_k / 2),
#   with M_j = R_j' R_j and (z_k, w_k) the Gauss-Hermite rule for N(0, I).
# With one node AGHQ is the Laplace approximation.

#' Mode of the random-effects integrand
#'
#' Finds the mode of \eqn{h(u) = \sum_i \log f(y_i \mid \eta_i) - u'u/2},
#' with \eqn{\eta = \eta_0 + A u}, by Newton's method with step halving. This
#' is the first step of [re_laplace()] and [re_aghq()]: model packages supply
#' the log-density of their family as a function of the linear predictor.
#'
#' @param u Starting values of the standardized effects (length `ncol(A)`).
#' @param eta0 Linear predictor without the random effects (one per row).
#' @param A Design of the standardized effects, `Z %*% Lambda` (a matrix or a
#'   sparse `Matrix`), with columns in group-major order for [re_aghq()].
#' @param logf A function of `eta` returning a list with the rows'
#'   (weighted) log-densities `l` and their first and second derivatives in
#'   `eta`, `d1` and `d2`. Model parameters other than `eta` are held in its
#'   closure.
#' @param tol Convergence tolerance on the Newton decrement.
#' @param max_iter Maximum number of Newton steps.
#' @returns A list with the mode `u`, the linear predictor `eta`, the
#'   log-density list `d`, `h` at the mode, the negative Hessian `M`, its
#'   sparse Cholesky factor `ch` and the curvatures `D`; `NULL` when the
#'   log-density or its derivatives are not finite at the start.
#' @export
#' @examples
#' # Normal outcomes with a random intercept for each of two groups
#' y <- c(1.2, 0.4, 2.1, 2.5)
#' A <- cbind(c(1, 1, 0, 0), c(0, 0, 1, 1)) * 0.8
#' logf <- function(eta) list(l = dnorm(y, eta, log = TRUE), d1 = y - eta,
#'                            d2 = rep(-1, length(y)))
#' md <- re_mode(c(0, 0), eta0 = rep(1, 4), A = A, logf = logf)
#' re_laplace(md)
re_mode <- function(u, eta0, A, logf, tol = 1e-10, max_iter = 100L) {
  A <- Matrix::Matrix(A, sparse = TRUE)
  Q <- ncol(A)
  I <- Matrix::Diagonal(Q)
  hval <- function(d, u) sum(d$l) - sum(u^2) / 2
  eta <- eta0 + as.vector(A %*% u)
  d <- logf(eta)
  if (anyNA(d$d1) || anyNA(d$d2)) return(NULL)
  h0 <- hval(d, u)
  if (!is.finite(h0)) return(NULL)
  for (it in seq_len(max_iter)) {
    g <- as.vector(Matrix::crossprod(A, d$d1)) - u
    D <- pmax(-d$d2, 0)
    if (any(!is.finite(D)) || any(!is.finite(g))) return(NULL)
    M <- Matrix::crossprod(A, A * D) + I
    ch <- tryCatch(suppressWarnings(
      Matrix::Cholesky(Matrix::forceSymmetric(M), perm = TRUE, LDL = FALSE)),
      error = function(e) NULL)
    if (is.null(ch)) return(NULL)
    step <- as.vector(Matrix::solve(ch, g))
    dec <- sum(g * step)
    if (!is.finite(dec)) return(NULL)
    if (dec < tol) {
      # A last full Newton step: log|M| is not stationary at the mode, so
      # outer derivatives need the mode to near machine precision
      u1 <- u + step
      eta1 <- eta0 + as.vector(A %*% u1)
      d1 <- logf(eta1)
      if (!anyNA(d1$d1) && !anyNA(d1$d2)) {
        h1 <- hval(d1, u1)
        if (is.finite(h1)) {
          u <- u1
          eta <- eta1
          d <- d1
          h0 <- h1
        }
      }
      break
    }
    s <- 1
    repeat {
      u1 <- u + s * step
      eta1 <- eta0 + as.vector(A %*% u1)
      d1 <- logf(eta1)
      h1 <- if (anyNA(d1$d1) || anyNA(d1$d2)) -Inf else hval(d1, u1)
      if (is.finite(h1) && h1 >= h0 - 1e-12 * abs(h0)) break
      s <- s / 2
      if (s < 1e-10) break
    }
    if (s < 1e-10) break
    u <- u1
    eta <- eta1
    d <- d1
    h0 <- h1
  }
  D <- -d$d2
  M <- Matrix::crossprod(A, A * D) + I
  ch <- if (all(is.finite(D))) tryCatch(suppressWarnings(
    Matrix::Cholesky(Matrix::forceSymmetric(M), perm = TRUE, LDL = FALSE)),
    error = function(e) NULL)
  list(u = u, eta = eta, d = d, h = h0, M = M, ch = ch, D = D)
}

#' Laplace and adaptive Gauss-Hermite marginal log-likelihoods
#'
#' Integrate Gaussian random effects out of a likelihood, starting from the
#' mode found by [re_mode()]. `re_laplace()` handles any design (nested,
#' crossed, slopes); `re_aghq()` handles one grouping term with `q` effects
#' per group, placing a product Gauss-Hermite rule at each group's mode,
#' scaled by its curvature. With one node per dimension `re_aghq()` equals
#' `re_laplace()`; for normal outcomes both are exact.
#'
#' @param md The result of [re_mode()].
#' @param group Group index (1 to J) of each row, for `re_aghq()`.
#' @param q Number of effects per group; the columns of `A` are group-major
#'   (group 1's q effects, then group 2's, and so on).
#' @inheritParams re_mode
#' @param n_nodes Gauss-Hermite nodes per dimension (see [gh_grid()]).
#' @returns The marginal log-likelihood, or `-Inf` when the mode or the
#'   curvature could not be found.
#' @export
#' @examples
#' y <- c(0, 2, 1, 4)
#' A <- cbind(c(1, 1, 0, 0), c(0, 0, 1, 1)) * 0.5
#' logf <- function(eta) { m <- exp(eta)
#'   list(l = dpois(y, m, log = TRUE), d1 = y - m, d2 = -m) }
#' md <- re_mode(c(0, 0), eta0 = rep(0.3, 4), A = A, logf = logf)
#' re_laplace(md)
#' re_aghq(md, group = c(1, 1, 2, 2), q = 1, eta0 = rep(0.3, 4), A = A,
#'         logf = logf, n_nodes = 15)
re_laplace <- function(md) {
  if (is.null(md) || is.null(md$ch)) return(-Inf)
  ld <- as.numeric(Matrix::determinant(md$ch, logarithm = TRUE,
                                       sqrt = FALSE)$modulus)
  md$h - ld / 2
}

#' @rdname re_laplace
#' @export
re_aghq <- function(md, group, q, eta0, A, logf, n_nodes = 9L) {
  if (is.null(md) || is.null(md$ch)) return(-Inf)
  A <- Matrix::Matrix(A, sparse = TRUE)
  rule <- gh_grid(n_nodes, q)
  g <- as.integer(group)
  J <- ncol(A) %/% q
  if (J * q != ncol(A) || max(g) != J) {
    stop("`A` must have q columns per group, groups numbered 1 to J.",
         call. = FALSE)
  }
  idx <- function(a, b) cbind((seq_len(J) - 1L) * q + a,
                              (seq_len(J) - 1L) * q + b)
  Mb <- array(0, c(q, q, J))
  for (a in seq_len(q)) for (b in seq_len(q)) {
    Mb[a, b, ] <- as.vector(md$M[idx(a, b)])
  }
  Rinv <- array(0, c(q, q, J))
  logdetR <- numeric(J)
  for (j in seq_len(J)) {
    R <- tryCatch(chol(Mb[, , j]), error = function(e) NULL)
    if (is.null(R)) return(-Inf)
    Rinv[, , j] <- backsolve(R, diag(q))
    logdetR[j] <- sum(log(diag(R)))
  }
  U <- matrix(md$u, J, q, byrow = TRUE)
  K <- nrow(rule$Z)
  lk <- matrix(0, J, K)
  for (k in seq_len(K)) {
    z <- rule$Z[k, ]
    Uk <- U
    for (a in seq_len(q)) {
      Uk[, a] <- U[, a] + colSums(matrix(Rinv[a, , ], q, J) * z)
    }
    uk <- as.vector(t(Uk))
    eta <- eta0 + as.vector(A %*% uk)
    d <- logf(eta)
    rl <- rowsum(d$l, g, reorder = TRUE)[, 1]
    lk[, k] <- rl - rowSums(Uk^2) / 2 + sum(z^2) / 2 + log(rule$w[k])
  }
  m <- apply(lk, 1, max)
  lj <- m + log(rowSums(exp(lk - m))) - logdetR
  if (any(!is.finite(lj))) return(-Inf)
  sum(lj)
}
