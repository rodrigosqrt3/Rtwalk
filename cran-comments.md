## Test environments
* local Windows 11, R 4.6.2
<!-- TODO before submitting: add win-builder (R-devel, R-release) and the GitHub Actions
     platforms (Ubuntu, macOS, Windows) once they have been run on this version. -->

## R CMD check results
There were 0 ERRORs, 0 WARNINGs, and 0 NOTEs.

## Submission Comments
This is an update to the existing CRAN package `Rtwalk` (2.3.0). It adds
features and does not change the draws of existing code: the same seed gives
the same chains as in 2.3.0, which the tests check against stored output.

New in 2.4.0:

- `twalk_native()` lets the target be a log density written in C++, through the
  installed header `Rtwalk.h` (`inst/include`). The package itself does not
  link to anything new. The tests that compile a target with
  `Rcpp::sourceCpp()` are skipped on CRAN.
- `twalk_until()`, `twalk_efficiency()` and `twalk_init()` to run chains until
  the diagnostics are good enough, to report the effective draws per
  evaluation, and to generate dispersed starting points.
- Standard accessors for results (`as.matrix()`, `as.data.frame()`,
  `as.array()`, `coef()`, `vcov()`, `confint()`), and `citation("Rtwalk")`.
- The compiled engine no longer allocates memory at each iteration.
- `coda` moved from Imports to Suggests; its S3 methods are registered
  when `coda` is loaded (`@exportS3Method`).
- Four new vignettes ("Getting started with Rtwalk", a peaks-over-threshold
  analysis, "Rtwalk and the MCMC ecosystem" and "Compiled targets"). The last
  two are precomputed because they use suggested packages or compile C++.
  The latter is precomputed, like the existing long ones, because it compiles
  C++ and reports timings.

Thank you for your time and consideration.
