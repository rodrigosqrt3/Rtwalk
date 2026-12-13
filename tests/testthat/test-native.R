native_code <- '
#include <Rtwalk.h>
#include <cmath>
#include <stdexcept>

static double log_normal(const double *x, int n) {
  double s = 0.0;
  for (int i = 0; i < n; ++i) s += x[i] * x[i];
  return -0.5 * s;
}

// Exponential on x[0] > 0, standard normal on the other coordinates
static double log_half(const double *x, int n) {
  if (x[0] <= 0.0) return R_NegInf;
  double s = x[0];
  for (int i = 1; i < n; ++i) s += 0.5 * x[i] * x[i];
  return -s;
}

// Throws outside |x[0]| < 3
static double log_throwing(const double *x, int n) {
  (void)n;
  if (std::fabs(x[0]) > 3.0) throw std::runtime_error("outside the box");
  return -0.5 * x[0] * x[0];
}

// Returns NaN above 2 (an invalid value, not a position outside the support)
static double log_nan(const double *x, int n) {
  (void)n;
  if (x[0] > 2.0) return R_NaN;
  return -0.5 * x[0] * x[0];
}

// [[Rcpp::export]]
SEXP nan_ptr() { return Rtwalk::target_xptr(&log_nan); }

// [[Rcpp::export]]
SEXP normal_ptr() { return Rtwalk::target_xptr(&log_normal); }

// [[Rcpp::export]]
SEXP half_ptr() { return Rtwalk::target_xptr(&log_half); }

// [[Rcpp::export]]
SEXP throwing_ptr() { return Rtwalk::target_xptr(&log_throwing); }

// A lambda with captured data
// [[Rcpp::export]]
SEXP shifted_ptr(double mu) {
  return Rtwalk::target_xptr([mu](const double *x, int n) {
    double s = 0.0;
    for (int i = 0; i < n; ++i) s += (x[i] - mu) * (x[i] - mu);
    return -0.5 * s;
  });
}
'

native_env <- local({
  env <- NULL
  function() {
    if (is.null(env)) {
      skip_on_cran()
      skip_if_not_installed("Rcpp")
      include <- system.file("include", package = "Rtwalk")
      skip_if(!nzchar(include) || !file.exists(file.path(include, "Rtwalk.h")),
              "Rtwalk.h not found")
      old <- Sys.getenv("PKG_CPPFLAGS", unset = NA)
      Sys.setenv(PKG_CPPFLAGS = paste0("-I", shQuote(include)))
      on.exit(if (is.na(old)) Sys.unsetenv("PKG_CPPFLAGS") else Sys.setenv(PKG_CPPFLAGS = old))
      e <- new.env()
      ok <- tryCatch({
        suppressWarnings(Rcpp::sourceCpp(code = native_code, env = e))
        TRUE
      }, error = function(err) FALSE)
      skip_if(!ok, "could not compile the native test targets")
      env <<- e
    }
    env
  }
})

r_normal <- function(x) -0.5 * sum(x^2)

test_that("a native target gives the same chains as the equivalent R function", {
  e <- native_env()
  nat <- twalk_native(e$normal_ptr())
  expect_equal(nat(c(1, 2)), -2.5)
  expect_s3_class(nat, "twalk_native")
  expect_true(is.function(nat))

  for (engine in c("cpp", "R")) {
    ctrl <- twalk_control(engine = engine)
    set.seed(5)
    a <- twalk(r_normal, 600, x0 = c(0, 0, 0), xp0 = c(1, 1, 1),
               show_progress = FALSE, control = ctrl)
    set.seed(5)
    b <- twalk(nat, 600, x0 = c(0, 0, 0), xp0 = c(1, 1, 1),
               show_progress = FALSE, control = ctrl)
    expect_equal(a$samples, b$samples, tolerance = 1e-10)
    expect_equal(a$n_evaluations, b$n_evaluations)
  }
})

test_that("native targets respect the support and captured data", {
  e <- native_env()
  half <- twalk_native(e$half_ptr())
  expect_equal(half(c(-1, 0)), -Inf)
  set.seed(6)
  fit <- twalk(half, 4000, x0 = c(1, 0), xp0 = c(2, 1), show_progress = FALSE)
  expect_true(all(fit$samples[, 1] > 0))

  shifted <- twalk_native(e$shifted_ptr(5))
  expect_equal(shifted(c(5, 5)), 0)
  set.seed(7)
  fit <- twalk(shifted, 6000, x0 = c(4, 4), xp0 = c(6, 6), show_progress = FALSE)
  expect_equal(unname(colMeans(fit$samples)), c(5, 5), tolerance = 0.3)
})

test_that("a C++ exception is an error in the evaluation, not a crash", {
  e <- native_env()
  thr <- twalk_native(e$throwing_ptr())
  expect_error(thr(c(5)), "outside the box")
  set.seed(8)
  expect_warning(
    fit <- twalk(thr, 1500, x0 = 0, xp0 = 1, show_progress = FALSE),
    "outside the box|error"
  )
  expect_gt(fit$n_errors, 0L)
  expect_true(all(abs(fit$samples) <= 3))
})

test_that("a native target that returns NaN fails like an R function does", {
  e <- native_env()
  bad <- twalk_native(e$nan_ptr())
  r_bad <- function(x) if (x[1] > 2) NaN else -0.5 * x[1]^2
  set.seed(12)
  msg_r <- tryCatch(
    twalk(r_bad, 3000, x0 = 0, xp0 = 1, show_progress = FALSE),
    error = conditionMessage
  )
  set.seed(12)
  msg_native <- tryCatch(
    twalk(bad, 3000, x0 = 0, xp0 = 1, show_progress = FALSE),
    error = conditionMessage
  )
  expect_match(msg_native, "finite value")
  expect_equal(msg_native, msg_r)
})

test_that("chains of a native target do not depend on n_cores", {
  e <- native_env()
  nat <- twalk_native(e$normal_ptr())
  x0 <- rbind(c(0, 0), c(1, -1)); xp0 <- rbind(c(1, 1), c(-1, 2))
  set.seed(9)
  a <- twalk(nat, 400, x0 = x0, xp0 = xp0, n_chains = 2, n_cores = 1,
             show_progress = FALSE)
  set.seed(9)
  expect_message(
    b <- twalk(nat, 400, x0 = x0, xp0 = xp0, n_chains = 2, n_cores = 2),
    "native C\\+\\+ target"
  )
  expect_equal(a$samples, b$samples)
})

test_that("native targets work with the high-level helpers", {
  e <- native_env()
  nat <- twalk_native(e$normal_ptr())
  set.seed(10)
  init <- twalk_init(nat, center = c(0, 0), scale = 2, n_chains = 2)
  fit <- twalk(nat, 500, x0 = init$x0, xp0 = init$xp0, n_chains = 2,
               n_cores = 1, show_progress = FALSE)
  more <- twalk_continue(fit, nat, 300, n_cores = 1, show_progress = FALSE)
  expect_equal(nrow(more$individual_chains[[1]]$samples), 800L)
  out <- twalk_until(fit, nat, ess = 50, rhat = 1.2, max_iter = 20000,
                     n_cores = 1, show_progress = FALSE)
  expect_true(out$stopping$converged)
})

test_that("native targets print and reject dead or foreign pointers", {
  e <- native_env()
  nat <- twalk_native(e$normal_ptr())
  expect_output(print(nat), "native C\\+\\+ target")
  dead <- unserialize(serialize(e$normal_ptr(), NULL))
  expect_error(twalk_native_eval(dead, c(1, 2)), "native|valid")
  expect_error(twalk_native_eval(NULL, c(1, 2)), "native")
})

test_that("misuse of native targets is reported clearly", {
  e <- native_env()
  nat <- twalk_native(e$normal_ptr())
  expect_error(twalk_native(NULL), "external pointer")
  expect_error(twalk_native(function(x) 0), "external pointer")
  expect_error(
    twalk(nat, 100, x0 = c(0, 0), xp0 = c(1, 1), show_progress = FALSE, a = 1),
    "extra arguments"
  )
  dead <- unserialize(serialize(e$normal_ptr(), NULL))
  expect_error(twalk_native(dead), "external pointer")
})
