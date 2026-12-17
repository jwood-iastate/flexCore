# flexCore

flexCore holds the shared interface of the **flexverse** regression
packages: flexCountReg (on CRAN), flexSUR (on GitHub, under development), 
and the planned flexContReg, flexChoiceReg and flexEffects. It defines the 
generic functions, the prediction-target vocabulary, the result and provider 
tables, the classed conditions and the conformance checks that the packages 
share. It fits no models.

It also provides model-independent tools for random-parameter and
hierarchical models that any package can use: Halton and randomized
quasi-Monte Carlo draws, random coefficients with heterogeneity,
correlation and Gaussian-copula dependence, simulated likelihoods and their
derivatives, closed-form moments, draw-sensitivity checks, and Laplace and
adaptive Gauss-Hermite integration over Gaussian random effects.

## Why it exists

- **No masking.** Each shared function is defined once here, and each
  package adds methods. Loading several flexverse packages together hides
  nothing.
- **Explicit targets.** Every prediction states its target (for example
  `latent_mean` or `unit_coefficients`), scale, summary, uncertainty type and
  conditioning history, so different empirical Bayes estimands are never
  confused.
- **Checked conformance.** `expect_conformance()` lets each package test its
  methods against the contract.

## Installation

```r
# From CRAN, once released
install.packages("flexCore")

# Development version
# install.packages("remotes")
remotes::install_github("jwood-iastate/flexCore")
```
