// Compiled t-walk engine.
//
// This file is a line-by-line translation of the reference implementation in
// R/twalk_engine.R (Christen & Fox, 2010). Random numbers are drawn from R's
// generator in exactly the same order as the reference implementation, so
// both engines produce identical chains for the same seed; the test suite
// checks this property. The optional fifth move is the gradient-free
// penalised move of Medina-Aguayo & Christen (2022).
//
// The engine is resumable: its state lives in an external pointer. When the
// user's log posterior raises an R error, the error unwinds out of
// `twalk_engine_run()` (Rcpp's unwind protection keeps the C++ state
// consistent), the R driver records it, calls `twalk_engine_reject_pending()`
// and resumes sampling. This avoids wrapping every evaluation in `tryCatch()`.

#include <Rcpp.h>
#include <cfloat>
#include <cmath>
#include <vector>

#include "../inst/include/Rtwalk.h"

using namespace Rcpp;

namespace {

// The target of a native twalk_native() function: the pointer stored in its
// "twalk_native" attribute, checked to be a live Rtwalk target.
Rtwalk::Target* native_target(SEXP ptr) {
  if (TYPEOF(ptr) != EXTPTRSXP || R_ExternalPtrTag(ptr) != Rtwalk::target_tag()) {
    stop("Not a native Rtwalk target: create one with Rtwalk::target_xptr().");
  }
  Rtwalk::Target* target = static_cast<Rtwalk::Target*>(R_ExternalPtrAddr(ptr));
  if (target == NULL) {
    stop("The native target pointer is no longer valid. External pointers "
         "cannot be saved or sent to other R processes: create it again.");
  }
  return target;
}

enum Kernel { TRAVERSE = 0, WALK = 1, BLOW = 2, HOP = 3, PENALTY = 4 };
const int N_KERNELS = 5;

struct TwalkEngine {
  int n;
  int n_iter;
  int thin;
  int offset;  // iterations already run before this call, modulo 	hin: keeps the thinning grid of a continued chain
  int n_store;
  int iter;
  int n_evals;

  std::vector<double> x, xp;
  double lp_x, lp_xp;

  double p_phi, aw, at;
  double cum_probs[4];
  double penalty_prob, penalty_kappa;
  bool store_companion;

  NumericMatrix out_x, out_xp;
  NumericVector out_lp_x, out_lp_xp;
  RObject names;

  int proposed[N_KERNELS], accepted[N_KERNELS], moved[N_KERNELS];

  // State of an iteration interrupted while evaluating the log posterior.
  bool pending;

  // Compiled target used by the current call to `twalk_engine_run()`, or NULL
  // when the log posterior is an ordinary R function.
  Rtwalk::Target* native;

  // Work buffers reused by every transition (no allocation per iteration).
  std::vector<double> h, phi, u, noise, delta, new_x, new_xp, scale, z;
};

TwalkEngine* get_engine(SEXP ptr) {
  XPtr<TwalkEngine> engine(ptr);
  if (engine.get() == NULL) {
    stop("Invalid t-walk engine state.");
  }
  return engine.get();
}

// Same operations, in the same order, as `simulate_beta()` in R.
double simulate_beta(double at) {
  if (unif_rand() < (at - 1.0) / (2.0 * at)) {
    return std::exp(1.0 / (at + 1.0) * std::log(unif_rand()));
  }
  return std::exp(1.0 / (1.0 - at) * std::log(unif_rand()));
}

// -log g(h | a, b) for the Blow (centre b) and Hop (centre a) proposals,
// matching `log_density_blow()` and `log_density_hop()` in R. Only called
// with n_phi > 0: proposals that select no coordinate are identity moves.
double neg_log_density(const std::vector<double>& h,
                       const std::vector<double>& a,
                       const std::vector<double>& b,
                       const std::vector<double>& phi,
                       int n_phi, bool hop) {
  double sigma = 0.0;
  for (std::size_t j = 0; j < h.size(); ++j) {
    double s = phi[j] * std::fabs(b[j] - a[j]);
    if (s > sigma) sigma = s;
  }
  if (hop) sigma = sigma / 3.0;
  if (sigma < DBL_EPSILON) sigma = DBL_EPSILON;

  const std::vector<double>& centre = hop ? a : b;
  long double ss = 0.0;
  for (std::size_t j = 0; j < h.size(); ++j) {
    if (phi[j] != 0.0) {
      double d = h[j] - centre[j];
      ss += d * d;
    }
  }

  return (n_phi / 2.0) * std::log(2.0 * M_PI) + n_phi * std::log(sigma) +
    0.5 * static_cast<double>(ss) / (sigma * sigma);
}

void store_iteration(TwalkEngine* e) {
  e->iter += 1;
  const int total = e->offset + e->iter;
  if (total % e->thin != 0) {
    return;
  }

  int row = total / e->thin - 1;
  for (int j = 0; j < e->n; ++j) {
    e->out_x(row, j) = e->x[j];
  }
  e->out_lp_x[row] = e->lp_x;

  if (e->store_companion) {
    for (int j = 0; j < e->n; ++j) {
      e->out_xp(row, j) = e->xp[j];
    }
    e->out_lp_xp[row] = e->lp_xp;
  }
}

double checked_native_log_posterior(TwalkEngine* e,
                                    const std::vector<double>& h) {
  double lp;
  e->pending = true;
  try {
    lp = (*e->native)(h.data(), static_cast<int>(h.size()));
  } catch (std::exception& ex) {
    stop("%s", ex.what());
  }
  e->pending = false;
  e->n_evals += 1;

  if (ISNAN(lp) || lp == R_PosInf) {
    stop("`log_posterior` must return a finite value or -Inf outside the support.");
  }
  return lp;
}

double checked_log_posterior(TwalkEngine* e, SEXP call,
                             const std::vector<double>& h) {
  if (e->native != NULL) {
    return checked_native_log_posterior(e, h);
  }
  NumericVector params(h.begin(), h.end());
  if (!e->names.isNULL()) {
    params.attr("names") = e->names;
  }
  SETCADR(call, params);

  e->pending = true;
  Shield<SEXP> value(Rcpp_fast_eval(call, R_GlobalEnv));
  e->pending = false;
  e->n_evals += 1;

  int type = TYPEOF(value);
  if ((type != REALSXP && type != INTSXP) || Rf_length(value) != 1 ||
      Rf_isFactor(value)) {
    stop("`log_posterior` must return a single numeric value.");
  }

  double lp;
  if (type == INTSXP) {
    int v = INTEGER(value)[0];
    lp = (v == NA_INTEGER) ? NA_REAL : static_cast<double>(v);
  } else {
    lp = REAL(value)[0];
  }

  if (ISNAN(lp) || lp == R_PosInf) {
    stop("`log_posterior` must return a finite value or -Inf outside the support.");
  }

  return lp;
}

// Common shift of the penalised move. Mirrors `penalty_shift()` in
// R/twalk_engine.R (Medina-Aguayo & Christen, 2022, Algorithm 2).
void penalty_shift(const std::vector<double>& x, const std::vector<double>& xp,
                   double kappa, std::vector<double>& delta,
                   std::vector<double>& scale, std::vector<double>& z) {
  const std::size_t n = x.size();
  int n_active = 0;
  for (std::size_t j = 0; j < n; ++j) {
    scale[j] = std::fabs(x[j] - xp[j]);
    if (scale[j] > 0.0) n_active += 1;
  }
  if (n_active == 0) {
    for (std::size_t j = 0; j < n; ++j) delta[j] = 0.0;
    return;
  }

  double zeta;
  while (true) {
    zeta = norm_rand();
    for (std::size_t j = 0; j < n; ++j) z[j] = norm_rand();
    double omega = unif_rand();
    if (zeta == 0.0) continue;  // # nocov
    long double ss = 0.0;
    for (std::size_t j = 0; j < n; ++j) {
      if (scale[j] > 0.0) ss += z[j] * z[j];
    }
    double q = (kappa * kappa * static_cast<double>(ss)) / (zeta * zeta);
    double phi = 1.0 - std::exp(-(n_active + 2.0) / 2.0 * std::log1p(q / 2.0));
    if (!(phi < omega)) break;
  }

  for (std::size_t j = 0; j < n; ++j) {
    delta[j] = kappa * scale[j] * z[j] / std::fabs(zeta);
  }
}

bool all_finite(const std::vector<double>& v) {
  for (std::size_t j = 0; j < v.size(); ++j) {
    if (!R_FINITE(v[j])) return false;
  }
  return true;
}

// Penalised move: both points are shifted by the same vector, by equation (5)
// of Medina-Aguayo & Christen (2022) or, when `swap` is true, with their
// labels exchanged (equation 6). Mirrors `penalty_step()` in R.
void penalty_step(TwalkEngine* e, SEXP call, bool swap) {
  const int n = e->n;
  e->proposed[PENALTY] += 1;

  std::vector<double>& delta = e->delta;
  std::vector<double>& new_x = e->new_x;
  std::vector<double>& new_xp = e->new_xp;
  penalty_shift(e->x, e->xp, e->penalty_kappa, delta, e->scale, e->z);
  const std::vector<double>& first = swap ? e->xp : e->x;
  const std::vector<double>& second = swap ? e->x : e->xp;
  for (int j = 0; j < n; ++j) {
    new_x[j] = first[j] + delta[j];
    new_xp[j] = second[j] + delta[j];
  }

  bool identity = true;
  for (int j = 0; j < n; ++j) {
    if (new_x[j] != e->x[j] || new_xp[j] != e->xp[j]) {
      identity = false;
      break;
    }
  }

  double alpha = 0.0;
  double lp_new_x = e->lp_x;
  double lp_new_xp = e->lp_xp;
  if (identity) {
    alpha = 1.0;
  } else if (all_finite(new_x) && all_finite(new_xp)) {
    lp_new_x = checked_log_posterior(e, call, new_x);
    if (R_FINITE(lp_new_x)) {
      lp_new_xp = checked_log_posterior(e, call, new_xp);
      if (R_FINITE(lp_new_xp)) {
        double log_alpha = (lp_new_x + lp_new_xp) - (e->lp_x + e->lp_xp);
        alpha = (log_alpha >= 0.0) ? 1.0 : std::exp(log_alpha);
      }
    }
  }

  if (unif_rand() < alpha) {
    e->x = new_x;
    e->xp = new_xp;
    e->lp_x = lp_new_x;
    e->lp_xp = lp_new_xp;
    e->accepted[PENALTY] += 1;
    if (!identity) e->moved[PENALTY] += 1;
  }

  store_iteration(e);
}

// One t-walk transition. Mirrors `.engine_r_step()` in R/twalk_engine.R.
void step(TwalkEngine* e, SEXP call) {
  const int n = e->n;

  double u_kernel = unif_rand();
  int kernel = HOP;
  for (int k = 0; k < 3; ++k) {
    if (u_kernel < e->cum_probs[k]) {
      kernel = k;
      break;
    }
  }
  if (kernel == HOP && e->penalty_prob > 0.0 &&
      u_kernel >= 1.0 - e->penalty_prob) {
    kernel = PENALTY;
  }
  bool move_xp = unif_rand() < 0.5;

  if (kernel == PENALTY) {
    penalty_step(e, call, move_xp);
    return;
  }

  // `a` is the point being moved and `b` the other point: the paper's
  // proposals (x, h(x', x)) and (h(x, x'), x') respectively.
  std::vector<double>& a = move_xp ? e->xp : e->x;
  const std::vector<double>& b = move_xp ? e->x : e->xp;
  double& lp_a = move_xp ? e->lp_xp : e->lp_x;

  std::vector<double>& h = e->h;
  std::vector<double>& phi = e->phi;
  int n_phi = 0;
  double beta = 0.0;

  if (kernel == TRAVERSE) {
    beta = simulate_beta(e->at);
    for (int j = 0; j < n; ++j) {
      phi[j] = (unif_rand() < e->p_phi) ? 1.0 : 0.0;
      n_phi += (phi[j] != 0.0);
      h[j] = (phi[j] != 0.0) ? b[j] + beta * (b[j] - a[j]) : a[j];
    }
  } else if (kernel == WALK) {
    std::vector<double>& u = e->u;
    for (int j = 0; j < n; ++j) u[j] = unif_rand();
    for (int j = 0; j < n; ++j) {
      phi[j] = (unif_rand() < e->p_phi) ? 1.0 : 0.0;
      n_phi += (phi[j] != 0.0);
    }
    const double aw = e->aw;
    for (int j = 0; j < n; ++j) {
      double z = (aw / (1.0 + aw)) * (aw * (u[j] * u[j]) + 2.0 * u[j] - 1.0);
      z = z * phi[j];
      h[j] = a[j] + (a[j] - b[j]) * z;
    }
  } else {
    for (int j = 0; j < n; ++j) {
      phi[j] = (unif_rand() < e->p_phi) ? 1.0 : 0.0;
      n_phi += (phi[j] != 0.0);
    }
    double sigma = 0.0;
    for (int j = 0; j < n; ++j) {
      double s = phi[j] * std::fabs(b[j] - a[j]);
      if (s > sigma) sigma = s;
    }
    if (kernel == HOP) sigma = sigma / 3.0;
    if (sigma < DBL_EPSILON) sigma = DBL_EPSILON;

    std::vector<double>& noise = e->noise;
    for (int j = 0; j < n; ++j) noise[j] = norm_rand() * phi[j];

    for (int j = 0; j < n; ++j) {
      if (kernel == BLOW) {
        h[j] = b[j] * phi[j] + sigma * noise[j] + a[j] * (1.0 - phi[j]);
      } else {
        h[j] = (phi[j] != 0.0) ? a[j] + sigma * noise[j] : a[j];
      }
    }
  }

  e->proposed[kernel] += 1;

  double alpha = 0.0;
  double lp_h = lp_a;

  if (n_phi == 0) {
    // Identity proposal: accepted with probability one, no evaluation needed.
    alpha = 1.0;
  } else {
    bool degenerate = false;
    if (kernel != TRAVERSE) {
      degenerate = true;
      for (int j = 0; j < n; ++j) {
        if (h[j] != b[j]) {
          degenerate = false;
          break;
        }
      }
    }

    if (!degenerate) {
      lp_h = checked_log_posterior(e, call, h);

      if (R_FINITE(lp_h)) {
        double log_alpha = lp_h - lp_a;
        if (kernel == TRAVERSE) {
          log_alpha = log_alpha + (n_phi - 2) * std::log(beta);
        } else if (kernel == BLOW || kernel == HOP) {
          bool hop = (kernel == HOP);
          double w1 = neg_log_density(h, a, b, phi, n_phi, hop);
          double w2 = neg_log_density(a, h, b, phi, n_phi, hop);
          log_alpha = log_alpha + (w1 - w2);
        }
        alpha = (log_alpha >= 0.0) ? 1.0 : std::exp(log_alpha);
      }
    }
  }

  if (unif_rand() < alpha) {
    bool changed = false;
    for (int j = 0; j < n; ++j) {
      if (h[j] != a[j]) {
        changed = true;
        break;
      }
    }
    a = h;
    lp_a = lp_h;
    e->accepted[kernel] += 1;
    if (changed) e->moved[kernel] += 1;
  }

  store_iteration(e);
}

}  // namespace

// [[Rcpp::export]]
SEXP twalk_engine_new(NumericVector x0, NumericVector xp0,
                      double lp_x0, double lp_xp0,
                      int n_iter, int thin, double p_phi,
                      double aw, double at, NumericVector cum_probs,
                      bool store_companion, SEXP names,
                      double penalty_prob, double penalty_kappa,
                      int offset = 0) {
  TwalkEngine* e = new TwalkEngine();
  e->n = x0.size();
  e->n_iter = n_iter;
  e->thin = thin;
  e->offset = offset;
  e->n_store = (offset + n_iter) / thin;
  e->iter = 0;
  e->n_evals = 0;
  e->x.assign(x0.begin(), x0.end());
  e->xp.assign(xp0.begin(), xp0.end());
  e->lp_x = lp_x0;
  e->lp_xp = lp_xp0;
  e->p_phi = p_phi;
  e->aw = aw;
  e->at = at;
  e->penalty_prob = penalty_prob;
  e->penalty_kappa = penalty_kappa;
  for (int k = 0; k < 4; ++k) {
    e->cum_probs[k] = cum_probs[k];
  }
  for (int k = 0; k < N_KERNELS; ++k) {
    e->proposed[k] = 0;
    e->accepted[k] = 0;
    e->moved[k] = 0;
  }
  e->store_companion = store_companion;
  e->out_x = NumericMatrix(e->n_store, e->n);
  e->out_lp_x = NumericVector(e->n_store);
  if (store_companion) {
    e->out_xp = NumericMatrix(e->n_store, e->n);
    e->out_lp_xp = NumericVector(e->n_store);
  }
  e->names = names;
  e->pending = false;
  e->native = NULL;
  e->h.assign(e->n, 0.0);
  e->phi.assign(e->n, 0.0);
  e->u.assign(e->n, 0.0);
  e->noise.assign(e->n, 0.0);
  e->delta.assign(e->n, 0.0);
  e->new_x.assign(e->n, 0.0);
  e->new_xp.assign(e->n, 0.0);
  e->scale.assign(e->n, 0.0);
  e->z.assign(e->n, 0.0);

  XPtr<TwalkEngine> ptr(e, true);
  return ptr;
}

// [[Rcpp::export]]
int twalk_engine_run(SEXP ptr, Function log_posterior, int n_steps) {
  TwalkEngine* e = get_engine(ptr);
  if (e->pending) {
    stop("The t-walk engine has a pending evaluation; reject it first.");
  }

  Language call(log_posterior, R_NilValue);
  SEXP native_ptr = Rf_getAttrib(log_posterior, Rf_install("twalk_native"));
  e->native = (native_ptr == R_NilValue) ? NULL : native_target(native_ptr);
  int last = e->iter + n_steps;
  if (last > e->n_iter) last = e->n_iter;

  RNGScope rng_scope;
  while (e->iter < last) {
    if (e->iter % 1024 == 0) {
      checkUserInterrupt();
    }
    step(e, call);
  }

  return e->iter;
}

// Evaluate a native target from R (used for the starting points and by the
// R engine, which treats a native target as an ordinary function).
// [[Rcpp::export]]
double twalk_native_eval(SEXP ptr, NumericVector params) {
  Rtwalk::Target* target = native_target(ptr);
  return (*target)(params.begin(), static_cast<int>(params.size()));
}

// [[Rcpp::export]]
bool twalk_native_valid(SEXP ptr) {
  return TYPEOF(ptr) == EXTPTRSXP && R_ExternalPtrTag(ptr) == Rtwalk::target_tag() &&
    R_ExternalPtrAddr(ptr) != NULL;
}

// Complete an iteration whose log-posterior evaluation raised an error: the
// proposal is treated as outside the support (alpha = 0). The acceptance
// uniform is still drawn, as it is for any proposal with alpha = 0.
// [[Rcpp::export]]
int twalk_engine_reject_pending(SEXP ptr) {
  TwalkEngine* e = get_engine(ptr);
  if (!e->pending) {
    stop("The t-walk engine has no pending evaluation.");
  }
  e->pending = false;
  {
    RNGScope rng_scope;
    unif_rand();
  }
  store_iteration(e);
  return e->iter;
}

// [[Rcpp::export]]
bool twalk_engine_pending(SEXP ptr) {
  return get_engine(ptr)->pending;
}

// [[Rcpp::export]]
int twalk_engine_iter(SEXP ptr) {
  return get_engine(ptr)->iter;
}

// [[Rcpp::export]]
List twalk_engine_result(SEXP ptr) {
  TwalkEngine* e = get_engine(ptr);
  int n_done = (e->offset + e->iter) / e->thin;

  NumericMatrix samples = e->out_x;
  NumericVector lp = e->out_lp_x;
  if (n_done == 0) {
    samples = NumericMatrix(0, e->n);
    lp = NumericVector(0);
  } else if (n_done < e->n_store) {
    samples = e->out_x(Range(0, n_done - 1), _);
    lp = e->out_lp_x[Range(0, n_done - 1)];
  }

  RObject companion = R_NilValue;
  RObject companion_lp = R_NilValue;
  if (e->store_companion) {
    if (n_done < e->n_store) {
      if (n_done == 0) {
        companion = NumericMatrix(0, e->n);
        companion_lp = NumericVector(0);
      } else {
        NumericMatrix cs = e->out_xp(Range(0, n_done - 1), _);
        NumericVector clp = e->out_lp_xp[Range(0, n_done - 1)];
        companion = cs;
        companion_lp = clp;
      }
    } else {
      companion = e->out_xp;
      companion_lp = e->out_lp_xp;
    }
  }

  IntegerVector proposed(N_KERNELS), accepted(N_KERNELS), moved(N_KERNELS);
  for (int k = 0; k < N_KERNELS; ++k) {
    proposed[k] = e->proposed[k];
    accepted[k] = e->accepted[k];
    moved[k] = e->moved[k];
  }

  return List::create(
    _["samples"] = samples,
    _["companion_samples"] = companion,
    _["log_posterior"] = lp,
    _["companion_log_posterior"] = companion_lp,
    _["proposed"] = proposed,
    _["accepted"] = accepted,
    _["moved"] = moved,
    _["x"] = NumericVector(e->x.begin(), e->x.end()),
    _["xp"] = NumericVector(e->xp.begin(), e->xp.end()),
    _["lp_x"] = e->lp_x,
    _["lp_xp"] = e->lp_xp,
    _["iter"] = e->iter,
    _["n_evals"] = e->n_evals
  );
}
