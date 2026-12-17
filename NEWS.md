# flexCore 0.1.0

* Initial CRAN submission.

* Suite interface contract version 0.1.0 (CORE-00): generics, target
  vocabulary, `flex_prediction`, `flex_targets` and `flex_provider` tables,
  classed conditions, conformance helpers and a default refit bootstrap.
* `tv()`, the shared time-varying-effect formula term, moved from
  flexCountReg 1.0.0 and flexSUR with class `c("flex_tv", "tv")`.
* Random-parameter engine, first increment (CORE-01a): Halton points,
  draw settings with presets that reproduce flexCountReg (draw_version 4)
  and flexSUR draws, per-unit and shared draws, standardized and
  coefficient draws with heterogeneity and normal correlation, simulated
  log-likelihoods with conditional draw weights, conditional means and SDs,
  exact moments (`rp_log_mgf()`, `rp_mean_exists()`, `rp_mvn_log_mgf()`)
  and Gauss-Hermite rules.
* Derivatives of random-coefficient draws (`rp_coefficient_derivatives()`)
  and the random-parameter part of the score (`rp_score_terms()`) for
  locations, scales, Cholesky elements and heterogeneity in means and
  variances (CORE-01b, part 1).
* Correlated non-normal random terms through a Gaussian copula (flexSUR's
  construction), with analytic derivatives, and `rp_copula_moments()`
  (CORE-01b, part 2).
* Laplace and adaptive Gauss-Hermite integration over Gaussian random
  effects, `re_mode()`, `re_laplace()` and `re_aghq()`, from flexCountReg's
  hierarchical engine (CORE-01b, part 3). 'Matrix' joins Imports.
* Draw-sensitivity helpers (CORE-01b, part 4): `rp_draw_noise()` gives the
  simulation noise of a log-likelihood at fixed parameters across draw seeds,
  and `new_check_draws()` builds the common result of `check_draws()`
  methods (flexSUR's table, with a print method).
* `rp_copula_term()` and `rp_gamma_copula()` are exported: the copula
  building blocks on standard normal draws, with derivatives in flexSUR's
  compact form (CORE-01c).
