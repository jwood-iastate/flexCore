# flexCore

flexCore holds the shared interface of the **flexverse** packages:
flexCountReg, flexContReg, flexChoiceReg, flexSUR and flexEffects.
Several of these are planned. flexCountReg in future verions will
use this. It defines the generic functions, the prediction-target 
vocabulary, the result and provider tables, the classed 
conditions and the conformance checks that the packages share. 
It fits no models.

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
# install.packages("remotes")
remotes::install_github("jwood-iastate/flexCore")
```

## Status

Development version 0.0.0.9000, contract version 0.1.0. The random-parameter
and integration engine is being added in increments: CORE-01a (draws,
transforms, simulated likelihoods, conditional weights, moments and
Gauss-Hermite rules) is in place; CORE-01b adds derivatives, correlated
non-normal terms and adaptive quadrature.
