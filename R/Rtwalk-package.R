#' Rtwalk: An MCMC Sampler Using the t-Walk Algorithm
#'
#' Implements the t-walk of Christen & Fox (2010), a general-purpose MCMC
#' sampler for continuous distributions that requires no tuning. The main
#' function is [twalk()]; see also [twalk_control()], [twalk_continue()],
#' [twalk_step()], [summary.twalk()] and [plot.twalk()].
#'
#' A typical workflow: generate starting points with [twalk_init()], run
#' [twalk()], extend the run until the diagnostics are good enough with
#' [twalk_until()], and compare costs with [twalk_efficiency()]. The result
#' has the usual accessors ([twalk-estimates]) and converts to `coda` and
#' `posterior` objects ([coda-methods], [posterior-methods]). A log density
#' written in C++ can be used with [twalk_native()].
#'
#' Vignettes:
#' * `vignette("getting_started", package = "Rtwalk")`: a complete analysis,
#'   start to finish.
#' * `vignette("bayesian_extremes", package = "Rtwalk")`: a target with a
#'   restricted support (peaks over threshold) and return levels.
#' * `vignette("ecosystem", package = "Rtwalk")`: `posterior`, `bayesplot`,
#'   `coda`, `rstan` and Bayes factors with `bridgesampling`.
#' * `vignette("native_targets", package = "Rtwalk")`: log densities in C++.
#' * `vignette("penalised_twalk", package = "Rtwalk")`: the penalised move for
#'   multimodal targets.
#' * `vignette("validation_study", package = "Rtwalk")`: correctness checks
#'   against known targets.
#' * `vignette("reproducing_christen_fox", package = "Rtwalk")`: the
#'   experiments of the original article.
#' * `vignette("sampler_comparison", package = "Rtwalk")`: a benchmark
#'   against other general-purpose samplers.
#'
#' @references Christen, J. A. and Fox, C. (2010). A general purpose sampling
#'   algorithm for continuous distributions (the t-walk). *Bayesian Analysis*,
#'   5(2), 263--282. \doi{10.1214/10-BA603}
#'
#' @keywords internal
"_PACKAGE"
