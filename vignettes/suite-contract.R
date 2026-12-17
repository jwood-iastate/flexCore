## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>")

## ----setup--------------------------------------------------------------------
library(flexCore)
flex_contract_version()

## -----------------------------------------------------------------------------
flex_target_registry()[, c("target", "conditioning")]

## -----------------------------------------------------------------------------
str(flex_vocabulary()[c("scale", "summary", "uncertainty")])

## -----------------------------------------------------------------------------
flex_prediction(
  estimate = 6.8, target = "latent_mean", uncertainty = "plugin",
  unit_id = "batch-1", unit_status = "known", n_history = 1L,
  meta = flex_meta(package = "flexCore", family = "Normal",
                   hierarchy = "Normal-Normal")
)

## -----------------------------------------------------------------------------
cnd <- tryCatch(abort_unsupported_target(target = "latent_mean"),
                error = function(e) e)
class(cnd)

## -----------------------------------------------------------------------------
flex_provider(unit_id = c("s1", "s2"), window_id = "after",
              target = "latent_mean", estimate = c(8, 2),
              variance = c(1.5, 0.4), uncertainty = "plugin")

