# One-off parity check: flexCore::tv() against flexCountReg 1.0.0's tv().
# Run by hand with flexCountReg installed; not part of R CMD check.
stopifnot(requireNamespace("flexCountReg", quietly = TRUE))
grid <- expand.grid(basis = c("step", "level", "hinge"),
                    stringsAsFactors = FALSE)
year <- c(2016, 2017, 2018, 2019, 2017, 2016)
x <- c(0.5, 1, 1.5, 2, 2.5, 3)
for (b in grid$basis) {
  a <- flexCore::tv(x, time = year, basis = b)
  r <- flexCountReg::tv(x, time = year, basis = b)
  stopifnot(identical(unclass(a)[, ], unclass(r)[, ]),
            identical(colnames(a), colnames(r)),
            identical(attr(a, "levels"), attr(r, "levels")))
}
message("flexCore::tv() matches flexCountReg::tv() for every basis.")
