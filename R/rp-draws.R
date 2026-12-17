# Simulation draws for random parameters (CORE-01a). Built from
# flexCountReg 1.0.0 (.fcr_halton, .fcr_unit_halton, .fcr_seeded_runif)
# and flexSUR (draws.R), which use the same per-unit layout and shifts.

# The first n primes.
.halton_primes <- function(n) {
  p <- integer(0)
  k <- 2L
  while (length(p) < n) {
    if (!length(p) || all(k %% p[p * p <= k] != 0L)) p <- c(p, k)
    k <- k + 1L
  }
  p
}

# Radical inverse in base b of the non-negative integers i. `perms`
# optionally permutes the digit at position j by perms[[j]] (a permutation
# of 0..b-1 that keeps 0, so the expansion stays finite).
.radical_inverse <- function(i, b, perms = NULL) {
  i <- as.numeric(i)
  out <- numeric(length(i))
  f <- 1 / b
  j <- 1L
  while (any(i > 0)) {
    d <- i %% b
    out <- out + (if (is.null(perms)) d else perms[[j]][d + 1]) * f
    i <- (i - d) / b
    f <- f / b
    j <- j + 1L
  }
  out
}

# Evaluate `expr` after set.seed(seed), leaving the caller's stream as it was.
.with_seed <- function(seed, expr) {
  old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
    get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (is.null(old)) {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      rm(".Random.seed", envir = globalenv())
  } else assign(".Random.seed", old, envir = globalenv()))
  set.seed(seed)
  expr
}

#' Halton points
#'
#' Points `start`, ..., `start + n - 1` of the Halton sequence in `dim`
#' dimensions, with the first `dim` primes as bases. Point 1 is
#' (1/2, 1/3, 1/5, ...), as in `randtoolbox::halton()`.
#'
#' @param n Number of points.
#' @param dim Number of dimensions.
#' @param start Index of the first point.
#' @param perms Optional digit permutations, one list per dimension, for
#'   scrambled points (internal implementation only).
#' @param impl `"internal"` (radical inverse computed in R) or
#'   `"randtoolbox"` (requires the randtoolbox package; reproduces
#'   flexCountReg's draws exactly).
#' @returns An `n` by `dim` matrix.
#' @export
#' @examples
#' halton_points(4, 2)
halton_points <- function(n, dim, start = 1, perms = NULL,
                          impl = c("internal", "randtoolbox")) {
  impl <- match.arg(impl)
  n <- as.integer(n)
  dim <- as.integer(dim)
  if (impl == "randtoolbox") {
    if (!is.null(perms)) {
      stop("Digit permutations need impl = \"internal\".", call. = FALSE)
    }
    if (!requireNamespace("randtoolbox", quietly = TRUE)) {
      stop("impl = \"randtoolbox\" needs the randtoolbox package.",
           call. = FALSE)
    }
    h <- as.matrix(randtoolbox::halton(start + n - 1L, dim))
    return(unname(h[start - 1L + seq_len(n), , drop = FALSE]))
  }
  p <- .halton_primes(dim)
  i <- start + seq_len(n) - 1
  out <- vapply(seq_len(dim), function(j)
    .radical_inverse(i, p[j], perms[[j]]), numeric(n))
  matrix(out, n, dim)
}

#' Settings for random-parameter draws
#'
#' `rp_draw_settings()` describes how [rp_draws()] generates uniform draws.
#' `rp_draw_settings_legacy()` returns the settings that reproduce the draws
#' of flexCountReg (draw_version 4) or flexSUR exactly.
#'
#' Draw types:
#' * `"halton"`: plain Halton points.
#' * `"halton_shifted"`: Halton points with each unit's block shifted by its
#'   own uniform amount per dimension, modulo 1 (a Cranley-Patterson
#'   rotation; randomized quasi-Monte Carlo).
#' * `"halton_scrambled"`: Halton points with random digit permutations.
#' * `"pseudo"`: pseudo-random uniforms from [stats::runif()].
#'
#' With `per_unit = TRUE`, unit u uses points `burn + (u - 1) R + 1`, ...,
#' `burn + u R` (Train 2009, sec. 9.3.3), so the simulation errors of
#' different units are not correlated. With `per_unit = FALSE`, every unit
#' shares points `burn + 1`, ..., `burn + R`.
#'
#' @param type Draw type.
#' @param seed Seed for the shifts, permutations or pseudo-random draws;
#'   `NULL` uses seed 0, as flexCountReg does. The caller's random-number
#'   stream is left unchanged.
#' @param burn Number of initial Halton points discarded.
#' @param per_unit Whether each unit gets its own block of draws.
#' @param clamp Whether uniforms are kept within \[2^-40, 1 - 2^-40\] so
#'   quantile functions stay finite.
#' @param halton_impl Implementation passed to [halton_points()].
#' @param package Package whose draws to reproduce.
#' @returns A list of class `flex_rp_draw_settings`.
#' @references Train, K. (2009). *Discrete Choice Methods with
#'   Simulation*, 2nd ed. Cambridge University Press.
#' @export
#' @examples
#' rp_draw_settings("halton_shifted", seed = 1)
#' rp_draw_settings_legacy("flexSUR", seed = 1)
rp_draw_settings <- function(type = c("halton_shifted", "halton",
                                      "halton_scrambled", "pseudo"),
                             seed = NULL, burn = 10L, per_unit = TRUE,
                             clamp = TRUE,
                             halton_impl = c("internal", "randtoolbox")) {
  type <- match.arg(type)
  halton_impl <- match.arg(halton_impl)
  if (type == "halton_scrambled" && halton_impl != "internal") {
    stop("Scrambled draws need halton_impl = \"internal\".", call. = FALSE)
  }
  structure(list(type = type, seed = seed, burn = as.integer(burn),
                 per_unit = isTRUE(per_unit), clamp = isTRUE(clamp),
                 halton_impl = halton_impl),
            class = "flex_rp_draw_settings")
}

#' @rdname rp_draw_settings
#' @export
rp_draw_settings_legacy <- function(package = c("flexCountReg", "flexSUR"),
                                    type = NULL, seed = NULL,
                                    per_unit = TRUE) {
  package <- match.arg(package)
  if (package == "flexCountReg") {
    type <- if (is.null(type)) "halton" else type
    if (!type %in% c("halton", "halton_shifted")) {
      stop("flexCountReg (draw_version 4) uses \"halton\" or ",
           "\"halton_shifted\" draws.", call. = FALSE)
    }
    return(rp_draw_settings(type, seed = seed,
                            burn = if (per_unit) 10L else 0L,
                            per_unit = per_unit, clamp = FALSE,
                            halton_impl = "randtoolbox"))
  }
  type <- if (is.null(type)) "halton_shifted" else type
  rp_draw_settings(type, seed = seed, burn = 10L, per_unit = TRUE,
                   clamp = TRUE, halton_impl = "internal")
}

#' @export
print.flex_rp_draw_settings <- function(x, ...) {
  cat("<flex_rp_draw_settings>", x$type,
      if (x$per_unit) "per-unit draws" else "shared draws",
      "; burn", x$burn, "; seed",
      if (is.null(x$seed)) "NULL (0)" else x$seed,
      "; clamp", x$clamp, "; Halton:", x$halton_impl, "\n")
  invisible(x)
}

#' Uniform draws for random parameters
#'
#' `rp_draws()` generates uniform draws for `n_units` units, `R` draws per
#' unit and `K` random terms. `rp_expand()` maps them to observation rows.
#'
#' @param n_units Number of units (panels, people or rows). Ignored for
#'   shared draws, which use one block for every unit.
#' @param R Number of draws per unit.
#' @param K Number of random terms (dimensions).
#' @param settings Settings from [rp_draw_settings()].
#' @param draws Draws from `rp_draws()`.
#' @param unit Integer unit number (1, 2, ...) of each observation row.
#' @returns `rp_draws()`: a list of `K` matrices of uniforms, each units by
#'   `R` (one row for shared draws), of class `flex_rp_draws`.
#'   `rp_expand()`: a list of `K` matrices, rows by `R`.
#' @export
#' @examples
#' d <- rp_draws(3, R = 4, K = 2, rp_draw_settings("halton"))
#' d[[1]]
#' rp_expand(d, unit = c(1, 1, 2, 3))[[1]]
rp_draws <- function(n_units, R, K, settings = rp_draw_settings()) {
  if (!inherits(settings, "flex_rp_draw_settings")) {
    stop("`settings` must come from rp_draw_settings().", call. = FALSE)
  }
  R <- as.integer(R)
  K <- as.integer(K)
  G <- if (settings$per_unit) as.integer(n_units) else 1L
  if (anyNA(c(G, R, K)) || G < 1L || R < 1L || K < 1L) {
    stop("`n_units`, `R` and `K` must be positive whole numbers.",
         call. = FALSE)
  }
  seed <- if (is.null(settings$seed)) 0L else settings$seed
  type <- settings$type
  if (type == "pseudo") {
    u <- .with_seed(seed, stats::runif(G * R * K))
    U <- lapply(seq_len(K), function(k)
      matrix(u[(k - 1) * G * R + seq_len(G * R)], G, R))
  } else {
    perms <- NULL
    shift <- NULL
    if (type == "halton_scrambled") {
      top <- settings$burn + G * R
      perms <- .with_seed(seed, lapply(.halton_primes(K), function(b) {
        nd <- ceiling(log(top + 1) / log(b)) + 1L
        lapply(seq_len(nd), function(j) c(0L, sample.int(b - 1L)))
      }))
    }
    if (type == "halton_shifted") {
      shift <- .with_seed(seed, matrix(stats::runif(G * K), G, K))
    }
    h <- halton_points(G * R, K, start = settings$burn + 1, perms = perms,
                       impl = settings$halton_impl)
    U <- lapply(seq_len(K), function(k) {
      m <- matrix(h[, k], G, R, byrow = TRUE)
      if (!is.null(shift)) m <- (m + shift[, k]) %% 1
      m
    })
  }
  if (settings$clamp) {
    eps <- 2^-40
    U <- lapply(U, function(m) pmin(pmax(m, eps), 1 - eps))
  }
  structure(U, class = "flex_rp_draws", settings = settings)
}

#' @rdname rp_draws
#' @export
rp_expand <- function(draws, unit) {
  shared <- !attr(draws, "settings")$per_unit
  unit <- as.integer(unit)
  if (anyNA(unit) || any(unit < 1L)) {
    stop("`unit` must hold positive unit numbers.", call. = FALSE)
  }
  if (!shared && max(unit) > nrow(draws[[1]])) {
    stop("`unit` refers to more units than the draws have.", call. = FALSE)
  }
  rows <- if (shared) rep(1L, length(unit)) else unit
  lapply(unclass(draws), function(m) m[rows, , drop = FALSE])
}
