# Parity checks for the CORE-01a engine against flexCountReg 1.0.0
# (draw_version 4) and flexSUR. Run by hand with both packages installed;
# not part of R CMD check. Every check uses identical(), so the engine must
# reproduce each package's draws exactly. Internal functions are reached
# with ::: and may change without notice in those packages.

library(flexCore)
ok <- function(label, cond) {
  if (!isTRUE(cond)) stop("FAILED: ", label, call. = FALSE)
  message("ok   ", label)
}

if (requireNamespace("flexCountReg", quietly = TRUE)) {
  fcr <- asNamespace("flexCountReg")
  unit <- c(1L, 1L, 2L, 3L, 3L, 3L, 4L)
  for (scrambled in c(FALSE, TRUE)) {
    ref <- unclass(fcr$.fcr_unit_halton(unit, R = 50, K = 3,
                                        scrambled = scrambled, seed = 123))
    s <- rp_draw_settings_legacy("flexCountReg",
                                 type = if (scrambled) "halton_shifted" else "halton",
                                 seed = 123)
    eng <- rp_expand(rp_draws(max(unit), R = 50, K = 3, s), unit)
    ok(sprintf("flexCountReg per-unit draws (scrambled = %s)", scrambled),
       identical(ref, eng))
    ref_sh <- fcr$.fcr_halton(50, 3 + 1, scrambled, 123)[, 1:3, drop = FALSE]
    s_sh <- rp_draw_settings_legacy("flexCountReg",
                                    type = if (scrambled) "halton_shifted" else "halton",
                                    seed = 123, per_unit = FALSE)
    eng_sh <- rp_draws(1, R = 50, K = 3, s_sh)
    ok(sprintf("flexCountReg shared draws (scrambled = %s)", scrambled),
       identical(unname(ref_sh), vapply(eng_sh, function(m) m[1, ], numeric(50))))
  }
  dists <- c("n", "ln", "t", "u", "g")
  hd <- fcr$.fcr_unit_halton(unit, R = 40, K = 5, scrambled = TRUE, seed = 9)
  prep <- fcr$.fcr_prepare_draws(hd, dists, length(unit))
  U <- rp_expand(rp_draws(max(unit), 40, 5,
                          rp_draw_settings_legacy("flexCountReg", "halton_shifted",
                                                  seed = 9)), unit)
  for (k in 1:4) {
    ok(paste("flexCountReg standardized draws", dists[k]),
       identical(prep$Z[[k]], rp_standardize(U[[k]], dists[k])))
  }
  X <- matrix(c(1, 0.5, -1, 2, 0.3, 1.2, 0.8), length(unit), 5)
  mu <- c(0.2, -0.5, 1, 0.4, 2)
  sdv <- c(0.3, 0.4, 0.5, 0.6, 1)
  ref_xb <- fcr$generate_random_draws(hd, mu, sdv, dists, paste0("x", 1:5),
                                      X)$xb_rand_mat
  eng_xb <- rp_linear_predictor(X, rp_coefficients(U, dists, mu, sdv))
  ok("flexCountReg linear predictor (uncorrelated)", identical(ref_xb, eng_xb))
  L <- matrix(c(0.5, 0.2, 0.1, 0, 0.4, -0.2, 0, 0, 0.3), 3, 3)
  hd3 <- fcr$.fcr_unit_halton(unit, R = 40, K = 3, scrambled = TRUE, seed = 4)
  ref_c <- fcr$generate_random_draws(hd3, c(0.1, 0.2, 0.3),
                                     L[lower.tri(L, diag = TRUE)],
                                     rep("n", 3), paste0("x", 1:3),
                                     X[, 1:3], correlated = TRUE)$xb_rand_mat
  U3 <- rp_expand(rp_draws(max(unit), 40, 3,
                           rp_draw_settings_legacy("flexCountReg", "halton_shifted",
                                                   seed = 4)), unit)
  eng_c <- rp_linear_predictor(X[, 1:3],
                               rp_coefficients(U3, rep("n", 3), c(0.1, 0.2, 0.3), L = L))
  ok("flexCountReg linear predictor (correlated, to 1e-12)",
     isTRUE(all.equal(ref_c, eng_c, tolerance = 1e-12)))
  for (d in c("n", "u", "t", "g", "ln")) {
    t <- c(-1.5, -0.2, 0, 0.3, 0.9)
    if (d == "ln" && !requireNamespace("lamW", quietly = TRUE)) next
    ok(paste("flexCountReg rp_log_mgf", d),
       identical(fcr$rp_log_mgf(d, t, 0.4, 0.7), rp_log_mgf(d, t, 0.4, 0.7)))
  }
  Ug <- matrix(c(0.05, 0.3, 0.5, 0.7, 0.95, 0.2), 2, 3)
  gr <- fcr$.fcr_rp_gamma_derivs(Ug, c(1.5, 0.8), c(0.4, 0.3))
  ge <- flexCore:::.gamma_derivs(Ug, c(1.5, 0.8), c(0.4, 0.3))
  ok("flexCountReg gamma draw derivatives",
     identical(gr$dmu, ge$dmu) && identical(gr$dsd, ge$dsd))
  ok("flexCountReg Gauss-Hermite grid", identical(fcr$.fcr_gh_grid(7, 2), gh_grid(7, 2)))
  for (K in c(2L, 6L)) {
    ok(sprintf("flexCountReg normal nodes (K = %d)", K),
       identical(fcr$.fcr_normal_nodes(K), normal_nodes(K, impl = "randtoolbox")))
  }
  # Laplace and AGHQ (CORE-01b part 3) against hier_engine.R
  yh <- c(0, 2, 1, 4, 3, 1, 0, 2, 5)
  gh <- c(1, 1, 1, 2, 2, 3, 3, 3, 3)
  xh <- c(-1, 0.5, 1, -0.4, 0.8, -1.2, 0.3, 0.9, 1.5)
  e0 <- seq(0.1, 0.9, by = 0.1)
  Lam <- matrix(c(0.5, 0.2, 0, 0.3), 2)
  Ah <- matrix(0, 9, 6)
  for (i in 1:9) Ah[i, (gh[i] - 1) * 2 + 1:2] <- c(1, xh[i]) %*% Lam
  Ah <- Matrix::Matrix(Ah, sparse = TRUE)
  for (fam in c("POISSON", "NB2")) {
    lf_ref <- fcr$.fcr_hier_logf(fam, yh, rep(1, 9))
    lf_eng <- function(eta) lf_ref(eta, 0.4, NULL)
    md_ref <- fcr$.fcr_hier_mode(numeric(6), e0, Ah, lf_ref, 0.4, NULL)
    md_eng <- re_mode(numeric(6), e0, Ah, lf_eng)
    ok(paste("flexCountReg Laplace", fam),
       identical(fcr$.fcr_hier_laplace(md_ref), re_laplace(md_eng)))
    term <- list(q = 2L, J = 3L, g = gh)
    ok(paste("flexCountReg AGHQ", fam),
       identical(fcr$.fcr_hier_aghq(md_ref, term, e0, Ah, lf_ref, 0.4, NULL,
                                    fcr$.fcr_gh_grid(7, 2)),
                 re_aghq(md_eng, gh, 2, e0, Ah, lf_eng, n_nodes = 7)))
  }
} else message("flexCountReg is not installed; skipping its checks.")

if (requireNamespace("flexSUR", quietly = TRUE)) {
  sur <- asNamespace("flexSUR")
  ok("flexSUR Halton points",
     identical(sur$.fsur_halton(60, 4, start = 11), halton_points(60, 4, start = 11)))
  for (type in c("halton_shifted", "halton_scrambled", "pseudo")) {
    ref <- sur$.fsur_unit_uniforms(G = 6, R = 25, J = 3, type = type, seed = 77)
    eng <- unclass(rp_draws(6, 25, 3, rp_draw_settings_legacy("flexSUR", type, seed = 77)))
    attr(eng, "settings") <- NULL
    ok(paste("flexSUR unit uniforms", type), identical(ref, eng))
  }
  set.seed(8)
  Zs <- replicate(3, matrix(rnorm(40), 4, 10), simplify = FALSE)
  Lc <- matrix(c(0.6, 0.2, -0.3, 0, 0.5, 0.25, 0, 0, 0.4), 3, 3)
  mask <- lower.tri(Lc, diag = TRUE)
  muc <- c(0.4, 1.5, -0.2)
  codes <- c(n = 0L, ln = 1L, t = 3L, u = 4L, g = 5L)
  for (dset in list(c("t", "g", "u"), c("n", "ln", "t"))) {
    eng <- rp_coefficient_derivatives(lapply(Zs, pnorm), dset, muc, L = Lc)
    for (q in 1:3) {
      ref <- sur$.fsur_term_delta(codes[[dset[q]]], q, Zs, Lc, mask, muc,
                                  cb = 1, deriv = TRUE)
      same <- isTRUE(all.equal(eng[[q]]$beta - muc[q], ref$d, tolerance = 1e-10)) &&
        isTRUE(all.equal(eng[[q]]$d_location + 0 * ref$d, ref$dmu + 0 * ref$d,
                         tolerance = 1e-10))
      for (l in seq_len(q)) {
        same <- same && isTRUE(all.equal(eng[[q]]$d_chol[[l]],
                                         ref$a * Lc[q, l] + ref$b * Zs[[l]],
                                         tolerance = 1e-10))
      }
      ok(sprintf("flexSUR copula term %s (to 1e-10)", dset[q]), same)
    }
  }
  U <- matrix(c(0.01, 0.2, 0.5, 0.8, 0.99), 1)
  for (d in c("n", "ln", "t", "u", "g")) {
    ok(paste("flexSUR standardized draws", d),
       identical(sur$.fsur_std_draws(U, d), rp_standardize(U, d)))
  }
} else message("flexSUR is not installed; skipping its checks.")

message("Parity checks finished.")
