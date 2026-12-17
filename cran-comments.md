## Submission

This is the first submission of flexCore. It holds the shared generic
functions and the random-parameter and integration tools of the 'flexverse'
regression packages. 'flexCountReg' (on CRAN) and 'flexSUR' (to be
submitted) will import it; the other packages named in the documentation
are in development.

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.
* Words that the incoming check may flag as possibly misspelled in the
  Description are correct: 'flexverse' (the name of the package family),
  Halton, Gauss-Hermite and Monte Carlo (names of methods).

## Test environments

* Windows 11, R 4.6.2 (local)
* win-builder: R-devel and R-release
* R-hub: Linux (R-devel), macOS (R-release)

## Notes for the reviewers

* The random-parameter tools reproduce the simulation draws of
  'flexCountReg' and 'flexSUR' exactly; the scripts that check this are in
  `dev/` on GitHub and are not part of the package.
* Functions that take a `seed` restore the caller's random-number stream
  on exit, so they do not change `.Random.seed` in the user's session.
