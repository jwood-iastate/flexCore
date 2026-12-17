#' Gauss-Hermite rules and normal integration nodes
#'
#' `gh_rule(n)` returns the n-point Gauss-Hermite rule for expectations over
#' one standard normal variable (nodes `z`, weights `w` summing to 1),
#' computed by the Golub-Welsch eigenvalue method. `gh_grid(n, q)` is the
#' product rule in `q` dimensions. `normal_nodes(K)` returns nodes and
#' weights for expectations over K independent standard normals: product
#' Gauss-Hermite grids of 30, 20, 10 and 7 points per dimension for K up to
#' 4, and beyond that 2048 randomly shifted Halton points (seed 1) with
#' their antithetic copies, as in flexCountReg 1.0.0.
#'
#' @param n Number of nodes per dimension.
#' @param q Number of dimensions.
#' @param K Number of independent standard normal variables.
#' @param impl Halton implementation for `K > 4` (see [halton_points()]).
#' @returns `gh_rule()`: a list with `z` and `w`. `gh_grid()` and
#'   `normal_nodes()`: a list with `Z` (nodes by dimensions) and `w`.
#' @export
#' @examples
#' r <- gh_rule(5)
#' sum(r$w * r$z^2)   # 1, the variance of a standard normal
#' sum(r$w * exp(r$z))   # close to exp(1/2)
gh_rule <- function(n) {
  n <- as.integer(n)
  if (is.na(n) || n < 1L) stop("`n` must be a positive whole number.",
                               call. = FALSE)
  if (n == 1L) return(list(z = 0, w = 1))
  J <- matrix(0, n, n)
  off <- sqrt(seq_len(n - 1L))
  J[cbind(seq_len(n - 1L), 2:n)] <- off
  J[cbind(2:n, seq_len(n - 1L))] <- off
  e <- eigen(J, symmetric = TRUE)
  o <- order(e$values)
  list(z = e$values[o], w = (e$vectors[1, o])^2)
}

#' @rdname gh_rule
#' @export
gh_grid <- function(n, q) {
  r <- gh_rule(n)
  Z <- as.matrix(expand.grid(rep(list(r$z), q)))
  W <- as.matrix(expand.grid(rep(list(r$w), q)))
  list(Z = unname(Z), w = apply(W, 1, prod))
}

#' @rdname gh_rule
#' @export
normal_nodes <- function(K, impl = c("internal", "randtoolbox")) {
  impl <- match.arg(impl)
  K <- as.integer(K)
  if (K <= 4L) {
    g <- gh_grid(c(30L, 20L, 10L, 7L)[K], K)
    return(list(Z = g$Z, w = g$w))
  }
  settings <- rp_draw_settings("halton_shifted", seed = 1L, burn = 0L,
                               per_unit = FALSE, clamp = FALSE,
                               halton_impl = impl)
  U <- rp_draws(1L, 2048L, K, settings)
  Z <- vapply(U, function(m) stats::qnorm(m[1, ]), numeric(2048))
  Z <- rbind(Z, -Z)
  list(Z = Z, w = rep(1 / nrow(Z), nrow(Z)))
}
