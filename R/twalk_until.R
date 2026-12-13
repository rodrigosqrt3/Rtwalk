#' Run the t-walk until it has converged
#'
#' Extends a previous [twalk()] result, in blocks, until the convergence
#' diagnostics reach the requested values or an iteration budget is used up.
#' It saves the usual loop of running, checking [summary.twalk()] and calling
#' [twalk_continue()] again. Because every block continues the chains exactly,
#' the result is the same as a single long run of the same length.
#'
#' After each block the diagnostics of [calculate_diagnostics()] are computed
#' on the draws kept after discarding `burnin_frac` of each chain. The run
#' stops when, for every parameter, the bulk and the tail effective sample
#' sizes are at least `ess` and R-hat is below `rhat`. By default each block
#' is as long as the run so far, so the number of iterations doubles and the
#' diagnostics are computed only a few times.
#'
#' Stopping a run as soon as a diagnostic is satisfied is a common practice,
#' but it is not free of bias: the diagnostics are noisy, and a run that
#' stopped at the first favourable value may be slightly shorter than one
#' that would have been needed. Use a comfortable `ess` (the default is
#' 1000) and, if the chains are the basis of an important conclusion, look at
#' [plot.twalk()] as well. With a single chain, R-hat is computed from the
#' two halves of the chain and cannot detect a chain stuck in one mode; use
#' several chains started from dispersed points for multimodal targets.
#'
#' @param object An object of class `twalk`, usually a short initial run.
#' @param log_posterior The log-posterior function used to create `object`.
#' @param ... Additional arguments passed to `log_posterior`.
#' @param ess Minimum bulk and tail effective sample size required for every
#'   parameter (in total, over all chains).
#' @param rhat Maximum R-hat allowed for every parameter.
#' @param max_iter Maximum number of iterations per chain, including those
#'   already in `object`. The run stops at this budget even if the targets
#'   were not reached.
#' @param block_iter Number of iterations per chain added at each step. By
#'   default, the number of iterations run so far, so that the length doubles.
#' @param burnin_frac Fraction of each chain discarded as burn-in when the
#'   diagnostics are computed.
#' @param n_cores Number of cores for multi-chain runs (see [twalk()]). The
#'   worker processes are started once and reused for every block.
#' @param cluster Optional cluster to run the chains on (see [twalk()]); it
#'   is used only when there is more than one chain.
#' @param show_progress Logical; whether to report the diagnostics after each
#'   block.
#'
#' @note The options after `...` must be named in full, so that an argument
#'   meant for `log_posterior` is never taken for one of them by partial
#'   matching.
#'
#' @return The extended object of class `twalk`, with an additional element
#'   `stopping`, a list with `converged` (logical), `min_ess_bulk`,
#'   `min_ess_tail`, `max_rhat` and `n_blocks` (the number of blocks added).
#'   A warning is issued if the targets were not reached.
#'
#' @examples
#' log_post <- function(x) -0.5 * sum(x^2)
#' set.seed(1)
#' fit <- twalk(log_post, n_iter = 1000, n_chains = 2, n_cores = 1,
#'              x0 = rbind(c(-2, 2), c(2, -2)), xp0 = rbind(c(-1, 1), c(1, -1)),
#'              show_progress = FALSE)
#' fit <- twalk_until(fit, log_post, ess = 400, max_iter = 20000,
#'                    show_progress = FALSE)
#' fit$stopping$converged
#' fit$n_iter
#' @seealso [twalk_continue()], [twalk_efficiency()]
#' @export
twalk_until <- function(object, log_posterior, ..., ess = 1000, rhat = 1.01,
                        max_iter = 1e6, block_iter = NULL,
                        burnin_frac = 0.2, n_cores = NULL, cluster = NULL,
                        show_progress = TRUE) {
  if (!inherits(object, "twalk")) {
    stop("`object` must be a `twalk` result.", call. = FALSE)
  }
  if (!is.function(log_posterior)) {
    stop("`log_posterior` must be a function.", call. = FALSE)
  }
  .check_cluster(cluster)
  if (!is.null(n_cores) && !.is_positive_integer(n_cores)) {
    stop("`n_cores` must be NULL or a positive integer.", call. = FALSE)
  }
  is_number <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  if (!is_number(ess) || ess <= 0) {
    stop("`ess` must be one positive number.", call. = FALSE)
  }
  if (!is_number(rhat) || rhat <= 1) {
    stop("`rhat` must be one number larger than 1.", call. = FALSE)
  }
  if (!is_number(max_iter) || max_iter < 1) {
    stop("`max_iter` must be one positive number.", call. = FALSE)
  }
  if (!is.null(block_iter) && !.is_positive_integer(block_iter)) {
    stop("`block_iter` must be NULL or a positive integer.", call. = FALSE)
  }
  if (!is.logical(show_progress) || length(show_progress) != 1L ||
      is.na(show_progress)) {
    stop("`show_progress` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is_number(burnin_frac) || burnin_frac < 0 || burnin_frac >= 1) {
    stop("`burnin_frac` must be a number in [0, 1).", call. = FALSE)
  }

  thin <- if (is.null(object$thin)) 1L else as.integer(object$thin)
  fit <- object
  blocks <- 0L

  # One set of workers serves every block, instead of starting a new cluster
  # each time the run is extended.
  if (is.null(cluster) && !.is_native_target(log_posterior)) {
    n_chains <- max(1L, length(object$individual_chains))
    workers <- .cores_to_use(n_chains, n_cores, NULL)
    if (workers > 1L) {
      cluster <- parallel::makeCluster(workers)
      on.exit(parallel::stopCluster(cluster), add = TRUE)
    }
  }

  check <- function(fit) {
    chains <- .prepare_mcmc_chains(.primary_chains(fit), burnin_frac)
    table <- .diagnostics_table(chains)
    worst <- function(x, f) if (all(is.na(x))) NA_real_ else f(x, na.rm = TRUE)
    list(
      # An undefined diagnostic (NA) counts as not reached.
      reached = !anyNA(table[c("ESS_bulk", "ESS_tail", "Rhat")]) &&
        all(table$ESS_bulk >= ess) && all(table$ESS_tail >= ess) &&
        all(table$Rhat < rhat),
      min_ess_bulk = worst(table$ESS_bulk, min),
      min_ess_tail = worst(table$ESS_tail, min),
      max_rhat = worst(table$Rhat, max)
    )
  }

  repeat {
    # The diagnostics need a few draws in every chain; before that the
    # targets are simply not reached. Any other problem is not hidden.
    enough <- all(vapply(.primary_chains(fit), function(chain) {
      nrow(chain) - floor(burnin_frac * nrow(chain)) >= 4L
    }, logical(1)))
    status <- if (enough) {
      check(fit)
    } else {
      list(reached = FALSE, min_ess_bulk = NA_real_,
           min_ess_tail = NA_real_, max_rhat = NA_real_)
    }
    if (show_progress) {
      message(sprintf(
        "%d iterations per chain: min ESS bulk %s, min ESS tail %s, max R-hat %s",
        fit$n_iter, format(round(status$min_ess_bulk), nsmall = 0),
        format(round(status$min_ess_tail), nsmall = 0),
        format(round(status$max_rhat, 3), nsmall = 3)
      ))
    }

    remaining <- floor(max_iter) - fit$n_iter
    if (status$reached || remaining < thin || isTRUE(fit$interrupted)) break

    step <- if (is.null(block_iter)) fit$n_iter else as.integer(block_iter)
    step <- as.integer(min(max(step, thin), remaining))
    fit <- twalk_continue(
      fit, log_posterior, n_iter = step, n_cores = n_cores,
      show_progress = FALSE, cluster = cluster, ...
    )
    blocks <- blocks + 1L
  }

  fit$stopping <- list(
    converged = status$reached,
    min_ess_bulk = status$min_ess_bulk,
    min_ess_tail = status$min_ess_tail,
    max_rhat = status$max_rhat,
    n_blocks = blocks
  )

  if (!status$reached) {
    warning(
      sprintf(
        paste0("The convergence targets (ESS >= %g, R-hat < %g) were not ",
               "reached after %d iterations per chain."),
        ess, rhat, fit$n_iter
      ),
      call. = FALSE
    )
  }
  fit
}
