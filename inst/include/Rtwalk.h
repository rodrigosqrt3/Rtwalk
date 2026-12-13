// Rtwalk.h: public C++ interface for native (compiled) targets.
//
// A native target evaluates the log density in C++, so the sampler does not
// call back into R at every iteration. In a file compiled with
// Rcpp::sourceCpp() or in your own package (LinkingTo: Rtwalk):
//
//   // [[Rcpp::depends(Rtwalk)]]
//   #include <Rtwalk.h>
//
//   double log_normal(const double* x, int n) {
//     double s = 0.0;
//     for (int i = 0; i < n; ++i) s += x[i] * x[i];
//     return -0.5 * s;                    // -Inf outside the support
//   }
//
//   // [[Rcpp::export]]
//   SEXP log_normal_ptr() { return Rtwalk::target_xptr(&log_normal); }
//
// and in R: twalk(twalk_native(log_normal_ptr()), n_iter, x0, xp0).
//
// The same function, double f(const double*, int), is accepted as the
// objective by the standalone header-only t-walk twalk-cpp
// (https://github.com/rodrigosqrt3/twalk-cpp), which draws the very same
// chains when driven by R's random number generator.
//
// For a target with data, derive from Rtwalk::Target (or pass a lambda that
// captures it by value to target_xptr()); the object is deleted when R
// garbage collects the pointer.

#ifndef RTWALK_H
#define RTWALK_H

#include <Rcpp.h>
#include <type_traits>

namespace Rtwalk {

// Tag that identifies external pointers created by target_xptr().
inline SEXP target_tag() {
  return Rf_install("Rtwalk_target");
}

// A log density. Return -Inf outside the support; NaN and +Inf are errors.
// An exception derived from std::exception is reported to R as an error in
// the evaluation, which the sampler treats as a proposal outside the support.
class Target {
 public:
  virtual ~Target() {}
  virtual double operator()(const double* x, int n) = 0;
};

namespace detail {
template <class F>
class CallableTarget : public Target {
 public:
  explicit CallableTarget(const F& f) : f_(f) {}
  double operator()(const double* x, int n) { return f_(x, n); }

 private:
  F f_;
};
}  // namespace detail

// External pointer owning `target` (it must have been created with `new`).
inline SEXP target_xptr(Target* target) {
  Rcpp::XPtr<Target> ptr(target, true, target_tag(), R_NilValue);
  return ptr;
}

// External pointer for a function pointer, lambda or functor with signature
// double(const double*, int).
template <class F,
          class = typename std::enable_if<
            !std::is_convertible<F, Target*>::value>::type>
inline SEXP target_xptr(const F& f) {
  return target_xptr(new detail::CallableTarget<F>(f));
}

}  // namespace Rtwalk

#endif  // RTWALK_H
