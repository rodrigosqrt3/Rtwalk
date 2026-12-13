#' Generate starting points for the t-walk
#'
#' The t-walk needs two different starting points per chain, both inside the
#' support of the target, and the chains should start from dispersed points
#' for R-hat to be informative. `twalk_init()` draws such points around a
#' rough guess of the location of the target: each coordinate is the guess
#' plus Gaussian noise with standard deviation `scale`, and a point is
#' accepted when the log posterior is finite there. The result can be passed
#' directly to [twalk()].
#'
#' If no point is accepted after a batch of `max_tries / 10` draws, the noise
#' is halved, so that targets with a small support still get valid points
#' (always close to `center` in that case). If `center` itself is inside the
#' support, a modest `scale` is enough; otherwise use a larger one.
#'
#' The points are drawn with R's random number generator, so [set.seed()]
#' makes them reproducible.
#'
#' @param log_posterior Log-density function, as in [twalk()].
#' @param center Numeric vector with a rough guess of the location of the
#'   target (for example, a maximum likelihood estimate). Its names, if any,
#'   are used as parameter names.
#' @param ... Additional arguments passed to `log_posterior`.
#' @param scale Standard deviation of the noise: a single number or one value
#'   per parameter. It should be of the order of the spread of the target,
#'   or larger, to disperse the chains.
#' @param n_chains Number of chains; one pair of points is generated for each.
#' @param max_tries Maximum number of draws per point.
#'
#' @note `scale`, `n_chains` and `max_tries` come after `...` so that they
#'   must be named in full, and cannot capture by partial matching an
#'   argument meant for `log_posterior`.
#'
#' @return A list with `x0` and `xp0`: numeric vectors when `n_chains = 1`,
#'   and matrices with one row per chain otherwise.
#'
#' @examples
#' log_post <- function(x) {
#'   if (x[2] <= 0) return(-Inf)           # second parameter must be positive
#'   sum(dnorm(x[1], 0, x[2], log = TRUE)) - x[2]
#' }
#' set.seed(1)
#' init <- twalk_init(log_post, center = c(mu = 0, sigma = 1), scale = 2,
#'                    n_chains = 4)
#' init$x0
#' fit <- twalk(log_post, n_iter = 2000, x0 = init$x0, xp0 = init$xp0,
#'              n_chains = 4, n_cores = 1, show_progress = FALSE)
#' @seealso [twalk()]
#' @export
twalk_init <- function(log_posterior, center, ..., scale = 1, n_chains = 1,
                       max_tries = 1000) {
  if (!is.function(log_posterior)) {
    stop("`log_posterior` must be a function.", call. = FALSE)
  }
  if (!is.numeric(center) || length(center) == 0L || any(!is.finite(center))) {
    stop("`center` must be a non-empty finite numeric vector.", call. = FALSE)
  }
  n_dim <- length(center)
  if (!is.numeric(scale) || !(length(scale) %in% c(1L, n_dim)) ||
      any(!is.finite(scale)) || any(scale <= 0)) {
    stop("`scale` must be positive, with one value or one per parameter.",
         call. = FALSE)
  }
  if (!.is_positive_integer(n_chains)) {
    stop("`n_chains` must be a positive integer.", call. = FALSE)
  }
  if (!.is_positive_integer(max_tries) || max_tries < 10) {
    stop("`max_tries` must be an integer of at least 10.", call. = FALSE)
  }

  eval_fun <- .make_log_posterior(log_posterior, list(...))
  scale <- rep_len(scale, n_dim)
  param_names <- names(center)
  batch <- as.integer(max_tries %/% 10L)

  draw_point <- function() {
    factor <- 1
    for (try in seq_len(max_tries)) {
      if (try > 1L && (try - 1L) %% batch == 0L) factor <- factor / 2
      candidate <- center + factor * scale * rnorm(n_dim)
      names(candidate) <- param_names
      value <- .initial_log_posterior(eval_fun, candidate)$value
      if (is.finite(value)) return(candidate)
    }
    stop(
      sprintf(
        paste0("No point inside the support was found in %d draws around ",
               "`center`. Provide a `center` closer to the support or a ",
               "different `scale`."),
        max_tries
      ),
      call. = FALSE
    )
  }

  x0 <- t(vapply(seq_len(n_chains), function(i) draw_point(), numeric(n_dim)))
  xp0 <- t(vapply(seq_len(n_chains), function(i) draw_point(), numeric(n_dim)))
  if (n_dim == 1L) {
    x0 <- matrix(x0, ncol = 1L)
    xp0 <- matrix(xp0, ncol = 1L)
  }
  colnames(x0) <- colnames(xp0) <- param_names

  if (n_chains == 1L) {
    return(list(
      x0 = stats::setNames(x0[1L, ], param_names),
      xp0 = stats::setNames(xp0[1L, ], param_names)
    ))
  }
  list(x0 = x0, xp0 = xp0)
}
