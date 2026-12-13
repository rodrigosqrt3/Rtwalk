#' Use a compiled C++ log density as the target
#'
#' Evaluating the log posterior in R is the main cost of the t-walk for
#' cheap targets: each iteration calls back into R, which takes tens of
#' microseconds before the model does any work. A native target is evaluated
#' in C++ with no such call, and the sampler is typically one to two orders
#' of magnitude faster.
#'
#' `twalk_native()` wraps an external pointer to a C++ log density (see
#' below) in an ordinary function, so the result can be given to [twalk()],
#' [twalk_continue()], [twalk_until()], [twalk_init()] and [twalk_step()] in
#' place of an R log posterior. Chains are the same as those of an R function
#' that computes the same values (up to floating-point rounding).
#'
#' @section Writing the target:
#' Include `Rtwalk.h` (installed with the package), write a function
#' `double f(const double *x, int n)` that returns the log density, and return
#' `Rtwalk::target_xptr(&f)` to R. Return `-Inf` outside the support. For a
#' target with data, pass a lambda that captures them, or derive a class from
#' `Rtwalk::Target`. With [Rcpp::sourceCpp()] the line
#' `// [[Rcpp::depends(Rtwalk)]]` makes the header available; in a package, add
#' `Rtwalk` to `LinkingTo`. A complete example is in the vignette
#' `native_targets`.
#'
#' @section Limitations:
#' * The pointer lives in the current R session: it cannot be saved with
#'   [saveRDS()] or sent to other processes. Chains therefore run one after
#'   the other (the C++ target is fast enough that this is usually a gain
#'   over parallel R chains), and `n_cores` is ignored.
#' * Extra arguments (`...`) cannot be passed to a native target; put the data
#'   inside the C++ object.
#' * A C++ exception derived from `std::exception` is reported as an error in
#'   the evaluation, which the sampler treats like any other error in the log
#'   posterior (see [twalk()]). Do not call R functions from the target.
#'
#' @param target An external pointer created by `Rtwalk::target_xptr()`.
#' @return A function of one argument (the parameter vector) that evaluates the
#'   target, with the pointer attached. It can be called from R, which is
#'   useful to test the target.
#' @seealso [twalk()]
#' @examples
#' \donttest{
#' if (requireNamespace("Rcpp", quietly = TRUE)) {
#'   Rcpp::sourceCpp(code = '
#'     // [[Rcpp::depends(Rtwalk)]]
#'     #include <Rtwalk.h>
#'     double log_normal(const double *x, int n) {
#'       double s = 0.0;
#'       for (int i = 0; i < n; ++i) s += x[i] * x[i];
#'       return -0.5 * s;
#'     }
#'     // [[Rcpp::export]]
#'     SEXP log_normal_ptr() { return Rtwalk::target_xptr(&log_normal); }
#'   ')
#'   target <- twalk_native(log_normal_ptr())
#'   target(c(1, 2))
#'   fit <- twalk(target, 5000, x0 = c(0, 0), xp0 = c(1, 1), show_progress = FALSE)
#'   summary(fit)
#' }
#' }
#' @export
twalk_native <- function(target) {
  if (!twalk_native_valid(target)) {
    stop(
      "`target` must be a live external pointer created by ",
      "`Rtwalk::target_xptr()`.", call. = FALSE
    )
  }
  force(target)
  evaluate <- function(params) twalk_native_eval(target, params)
  attr(evaluate, "twalk_native") <- target
  class(evaluate) <- c("twalk_native", "function")
  evaluate
}

#' @export
print.twalk_native <- function(x, ...) {
  cat("<native C++ target for Rtwalk>\n")
  invisible(x)
}

.is_native_target <- function(f) {
  !is.null(attr(f, "twalk_native", exact = TRUE))
}
