#' Simulated likelihood and conditional draw weights
#'
#' `rp_sim_loglik()` aggregates observation log-likelihoods evaluated at
#' each draw into each unit's simulated log-likelihood,
#' \eqn{\log \frac{1}{R}\sum_r \exp(\sum_{t \in u} \ell_{tr})}, computed
#' with a stable log-sum-exp. It also returns each unit's conditional draw
#' weights \eqn{W_{ur} \propto \exp(\sum_t \ell_{tr})}, which weight the
#' draws by the likelihood of the unit's observed outcomes (Train 2009,
#' ch. 11; Wood and Gayah 2025).
#'
#' `rp_conditional()` uses those weights to compute the conditional mean
#' and standard deviation of any function of the draws, given each unit's
#' outcomes: unit coefficients (`unit_coefficients`), the mean function
#' averaged over the coefficient posterior (`conditional_mean`) or any other
#' quantity evaluated draw by draw.
#'
#' @param ll A rows by draws matrix of observation log-likelihoods.
#' @param unit Unit of each row (rows of one unit share draws). `NULL`
#'   treats every row as its own unit.
#' @param weights Conditional draw weights from `rp_sim_loglik()`.
#' @param values A rows by draws matrix of the quantity to average.
#' @returns `rp_sim_loglik()`: a list with `loglik` (one value per unit),
#'   `weights` (units by draws, rows summing to 1, named by unit), `units`
#'   and `degenerate` (units whose likelihood is zero at every draw; their
#'   log-likelihood is `-Inf` and their weights are equal).
#'   `rp_conditional()`: a list with `mean` and `sd`, one value per row of
#'   `values`.
#' @references Wood, J. S. and Gayah, V. V. (2025). Out-of-sample
#'   prediction and interpretation for random parameter generalized linear
#'   models. *Accident Analysis and Prevention*.
#'   \doi{10.1016/j.aap.2025.108147}
#' @export
#' @examples
#' ll <- matrix(log(c(0.2, 0.4, 0.1, 0.3, 0.5, 0.2)), nrow = 2)
#' s <- rp_sim_loglik(ll)
#' s$loglik
#' rp_conditional(s$weights, matrix(c(1, 2, 3, 1, 2, 3), nrow = 2,
#'                                  byrow = TRUE))
rp_sim_loglik <- function(ll, unit = NULL) {
  ll <- as.matrix(ll)
  if (is.null(unit)) unit <- seq_len(nrow(ll))
  if (length(unit) != nrow(ll)) {
    stop("`unit` must have one value per row of `ll`.", call. = FALSE)
  }
  L <- rowsum(ll, group = unit, reorder = FALSE)
  R <- ncol(L)
  m <- apply(L, 1, max)
  ok <- is.finite(m)
  E <- exp(L - m)
  s <- rowSums(E)
  loglik <- m + log(s / R)
  W <- E / s
  if (any(!ok)) {
    W[!ok, ] <- 1 / R
    loglik[!ok] <- -Inf
  }
  list(loglik = stats::setNames(as.numeric(loglik), rownames(L)),
       weights = W, units = rownames(L),
       degenerate = stats::setNames(!ok, rownames(L)))
}

#' @rdname rp_sim_loglik
#' @export
rp_conditional <- function(weights, values, unit = NULL) {
  values <- as.matrix(values)
  idx <- if (is.null(unit)) {
    if (nrow(values) != nrow(weights)) {
      stop("Without `unit`, `values` needs one row per unit.", call. = FALSE)
    }
    seq_len(nrow(values))
  } else {
    match(as.character(unit), rownames(weights))
  }
  if (anyNA(idx)) stop("Some units have no weights.", call. = FALSE)
  if (ncol(values) != ncol(weights)) {
    stop("`values` and `weights` need the same number of draws.",
         call. = FALSE)
  }
  W <- weights[idx, , drop = FALSE]
  m1 <- rowSums(W * values)
  m2 <- rowSums(W * values^2)
  list(mean = unname(m1), sd = unname(sqrt(pmax(m2 - m1^2, 0))))
}
