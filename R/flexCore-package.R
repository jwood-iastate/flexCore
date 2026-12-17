#' flexCore: shared interfaces for the flexverse packages
#'
#' flexCore defines the generics, the prediction-target vocabulary, the
#' result and provider tables, the classed conditions and the conformance
#' checks that the flexverse packages share. It fits no models. Model
#' packages register methods on the generics and re-export them.
#'
#' The contract is versioned; see [flex_contract_version()] and
#' `vignette("suite-contract", package = "flexCore")`.
#'
#' @keywords internal
"_PACKAGE"
