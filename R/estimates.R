#' Draws and posterior estimates from a t-walk result
#'
#' Standard accessors, so that a `twalk` result can be used like the fits of
#' other MCMC packages: `as.matrix()`, `as.data.frame()` and `as.array()` give
#' the draws (the last one in the iterations x chains x parameters layout used
#' by `bayesplot` and `rstan`), and `coef()`, `vcov()` and `confint()` give the
#' posterior mean, covariance matrix and equal-tailed credible intervals.
#'
#' The accessors that return draws keep all of them by default
#' (`burnin_frac = 0`), as [coda::as.mcmc()] does. The ones that return
#' estimates discard the first 20% of every chain, as [summary.twalk()] does.
#'
#' @param x,object A `twalk` object.
#' @param burnin_frac Fraction of each chain discarded as burn-in.
#' @param row.names,optional As in [as.data.frame()].
#' @param parm A character vector of parameter names or a vector of positions;
#'   all parameters by default.
#' @param level The probability of the credible intervals.
#' @param ... Not used.
#' @return `as.matrix()`: a matrix with one row per draw (the chains one after
#'   the other) and one column per parameter. `as.data.frame()`: the same as a
#'   data frame with an extra column `.chain`. `as.array()`: an array with
#'   dimensions iteration, chain and parameter. `coef()`: the vector of
#'   posterior means. `vcov()`: the posterior covariance matrix. `confint()`:
#'   a matrix with the lower and upper limits, in the format of
#'   [stats::confint()].
#' @seealso [summary.twalk()], [posterior::as_draws_array()]
#' @examples
#' set.seed(1)
#' log_post <- function(x) -0.5 * sum((x - c(1, -2))^2)
#' fit <- twalk(log_post, 4000, x0 = c(0, 0), xp0 = c(1, 1),
#'              n_chains = 2, n_cores = 1, show_progress = FALSE)
#' coef(fit)
#' confint(fit, level = 0.9)
#' dim(as.array(fit))
#' @name twalk-estimates
#' @importFrom stats coef vcov confint cov
NULL

.twalk_draws_list <- function(x, burnin_frac) {
  if (!is.numeric(burnin_frac) || length(burnin_frac) != 1L ||
      is.na(burnin_frac) || burnin_frac < 0 || burnin_frac >= 1) {
    stop("`burnin_frac` must be a number in [0, 1).", call. = FALSE)
  }
  chains <- lapply(.primary_chains(x), function(chain) {
    chain <- as.matrix(chain)
    if (nrow(chain) == 0L) {
      stop("A chain has no stored draws.", call. = FALSE)
    }
    keep <- seq.int(floor(burnin_frac * nrow(chain)) + 1L, nrow(chain))
    chain[keep, , drop = FALSE]
  })
  # The same rule as in summary(): unnamed or partly named parameters are
  # called theta1, theta2, ...
  names_ <- colnames(chains[[1L]])
  if (is.null(names_) || anyNA(names_) || any(names_ == "")) {
    names_ <- paste0("theta", seq_len(ncol(chains[[1L]])))
  }
  lapply(chains, function(chain) {
    colnames(chain) <- names_
    chain
  })
}

#' @rdname twalk-estimates
#' @method as.matrix twalk
#' @export
as.matrix.twalk <- function(x, burnin_frac = 0, ...) {
  do.call(rbind, .twalk_draws_list(x, burnin_frac))
}

#' @rdname twalk-estimates
#' @method as.data.frame twalk
#' @export
as.data.frame.twalk <- function(x, row.names = NULL, optional = FALSE,
                                burnin_frac = 0, ...) {
  chains <- .twalk_draws_list(x, burnin_frac)
  data <- as.data.frame(do.call(rbind, chains), stringsAsFactors = FALSE)
  data$.chain <- rep(seq_along(chains), vapply(chains, nrow, integer(1)))
  if (!is.null(row.names)) row.names(data) <- row.names
  data
}

#' @rdname twalk-estimates
#' @method as.array twalk
#' @export
as.array.twalk <- function(x, burnin_frac = 0, ...) {
  chains <- .twalk_draws_list(x, burnin_frac)
  n_iter <- nrow(chains[[1L]])
  if (any(vapply(chains, nrow, integer(1)) != n_iter)) {
    stop("All chains must have the same length to build an array.",
         call. = FALSE)
  }
  out <- array(
    NA_real_,
    dim = c(n_iter, length(chains), ncol(chains[[1L]])),
    dimnames = list(
      iteration = NULL,
      chain = seq_along(chains),
      parameter = colnames(chains[[1L]])
    )
  )
  for (k in seq_along(chains)) {
    out[, k, ] <- chains[[k]]
  }
  out
}

#' @rdname twalk-estimates
#' @method coef twalk
#' @export
coef.twalk <- function(object, burnin_frac = 0.2, ...) {
  colMeans(as.matrix.twalk(object, burnin_frac))
}

#' @rdname twalk-estimates
#' @method vcov twalk
#' @export
vcov.twalk <- function(object, burnin_frac = 0.2, ...) {
  stats::cov(as.matrix.twalk(object, burnin_frac))
}

#' @rdname twalk-estimates
#' @method confint twalk
#' @export
confint.twalk <- function(object, parm, level = 0.95, burnin_frac = 0.2, ...) {
  if (!is.numeric(level) || length(level) != 1L || is.na(level) ||
      level <= 0 || level >= 1) {
    stop("`level` must be a single number in (0, 1).", call. = FALSE)
  }
  draws <- as.matrix.twalk(object, burnin_frac)
  if (missing(parm)) parm <- colnames(draws)
  if (is.character(parm) && !all(parm %in% colnames(draws))) {
    stop("Unknown parameter in `parm`.", call. = FALSE)
  }
  draws <- draws[, parm, drop = FALSE]
  probs <- c((1 - level) / 2, 1 - (1 - level) / 2)
  out <- t(apply(draws, 2, stats::quantile, probs = probs, names = FALSE))
  dimnames(out) <- list(
    colnames(draws),
    paste(format(100 * probs, trim = TRUE, digits = 3), "%")
  )
  out
}
