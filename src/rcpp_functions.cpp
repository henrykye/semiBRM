// Gaussian Nadaraya-Watson kernels and Klein-Spady scores for semiBRM.
//
// Leave-one-out sums skip the current observation in place. They do not
// allocate an (n-1) submatrix on every iteration. OpenMP regions read plain
// buffers only and apply num_threads() on the pragma; they never call
// omp_set_num_threads().

#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using Rcpp::NumericMatrix;
using Rcpp::NumericVector;
using Rcpp::IntegerVector;

static const double INV_SQRT_2PI = 0.39894228040143267794;
static const double Z_CUTOFF = 38.0;
static const double PROB_EPS = 1e-10;

inline int clamp_threads(int n_cores) {
  return n_cores < 1 ? 1 : n_cores;
}

inline double gauss_kernel(double z, double h) {
  if (!(h > 0.0) || std::fabs(z) >= Z_CUTOFF) return 0.0;
  return std::exp(-0.5 * z * z) * INV_SQRT_2PI / h;
}

inline void require_positive_h(double h, const char* what) {
  if (!(h > 0.0) || !std::isfinite(h)) {
    Rcpp::stop("Bandwidth %s must be positive and finite.", what);
  }
}

// -----------------------------------------------------------------------------
// Univariate Gaussian Nadaraya-Watson
// -----------------------------------------------------------------------------

inline void univar_eval_loop(const std::vector<double>& y,
                             const std::vector<double>& x,
                             const std::vector<double>& args,
                             double h,
                             bool leave_one_out,
                             int nt,
                             std::vector<double>& out) {
  const int n = static_cast<int>(x.size());
  const int n_args = static_cast<int>(args.size());
  nt = clamp_threads(nt);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
  for (int a = 0; a < n_args; ++a) {
    const double arg = args[a];
    const int skip = leave_one_out ? a : -1;
    double S0 = 0.0;
    double S1 = 0.0;
    for (int j = 0; j < n; ++j) {
      if (j == skip) continue;
      const double w = gauss_kernel((x[j] - arg) / h, h);
      if (!(w > 0.0)) continue;
      S0 += w;
      S1 += y[j] * w;
    }
    if (!(S0 > 0.0) || !std::isfinite(S0) || !std::isfinite(S1)) {
      out[a] = NA_REAL;
    } else {
      const double p = S1 / S0;
      out[a] = std::isfinite(p) ? p : NA_REAL;
    }
  }
  (void)nt;
}

// [[Rcpp::export(.GaussianUnivar)]]
NumericVector GaussianUnivar(const NumericVector& Y,
                             const NumericVector& X,
                             const NumericVector& args,
                             double H) {
  if (Y.size() != X.size()) {
    Rcpp::stop("Unconformable sizes: \"Y\" and \"X\".");
  }
  require_positive_h(H, "H");
  const int n = Y.size();
  std::vector<double> y(n), x(n), ev(args.size());
  for (int i = 0; i < n; ++i) {
    y[i] = Y[i];
    x[i] = X[i];
  }
  for (int i = 0; i < args.size(); ++i) ev[i] = args[i];
  std::vector<double> out(ev.size());
  univar_eval_loop(y, x, ev, H, false, 1, out);
  return Rcpp::wrap(out);
}

// [[Rcpp::export(.GaussianUnivarOMP)]]
NumericVector GaussianUnivarOMP(const NumericVector& Y,
                                const NumericVector& X,
                                const NumericVector& args,
                                double H,
                                int n_cores = 1) {
  if (Y.size() != X.size()) {
    Rcpp::stop("Unconformable sizes: \"Y\" and \"X\".");
  }
  require_positive_h(H, "H");
  const int n = Y.size();
  std::vector<double> y(n), x(n), ev(args.size());
  for (int i = 0; i < n; ++i) {
    y[i] = Y[i];
    x[i] = X[i];
  }
  for (int i = 0; i < args.size(); ++i) ev[i] = args[i];
  std::vector<double> out(ev.size());
  univar_eval_loop(y, x, ev, H, false, n_cores, out);
  return Rcpp::wrap(out);
}

// [[Rcpp::export(.GaussianUnivarLeaveOneOut)]]
NumericVector GaussianUnivarLeaveOneOut(const NumericVector& Y,
                                        const NumericVector& X,
                                        double H) {
  if (Y.size() != X.size()) {
    Rcpp::stop("Unconformable sizes: \"Y\" and \"X\".");
  }
  if (Y.size() < 2) {
    Rcpp::stop("Leave-one-out estimation needs at least two observations.");
  }
  require_positive_h(H, "H");
  const int n = Y.size();
  std::vector<double> y(n), x(n);
  for (int i = 0; i < n; ++i) {
    y[i] = Y[i];
    x[i] = X[i];
  }
  std::vector<double> out(n);
  univar_eval_loop(y, x, x, H, true, 1, out);
  return Rcpp::wrap(out);
}

// [[Rcpp::export(.GaussianUnivarLeaveOneOutOMP)]]
NumericVector GaussianUnivarLeaveOneOutOMP(const NumericVector& Y,
                                           const NumericVector& X,
                                           double H,
                                           int n_cores = 1) {
  if (Y.size() != X.size()) {
    Rcpp::stop("Unconformable sizes: \"Y\" and \"X\".");
  }
  if (Y.size() < 2) {
    Rcpp::stop("Leave-one-out estimation needs at least two observations.");
  }
  require_positive_h(H, "H");
  const int n = Y.size();
  std::vector<double> y(n), x(n);
  for (int i = 0; i < n; ++i) {
    y[i] = Y[i];
    x[i] = X[i];
  }
  std::vector<double> out(n);
  univar_eval_loop(y, x, x, H, true, n_cores, out);
  return Rcpp::wrap(out);
}

// -----------------------------------------------------------------------------
// Multivariate product-kernel Nadaraya-Watson
// -----------------------------------------------------------------------------

inline double mv_weight(const double* X, int n, int j,
                        const double* arg, const double* h, int d) {
  double w = 1.0;
  for (int c = 0; c < d; ++c) {
    if (!(h[c] > 0.0)) return NA_REAL;
    const double z = (X[j + static_cast<size_t>(n) * c] - arg[c]) / h[c];
    const double kc = gauss_kernel(z, h[c]);
    if (!(kc > 0.0)) return 0.0;
    w *= kc;
    if (w == 0.0) return 0.0;
  }
  return w;
}

inline void multivar_eval_loop(const std::vector<double>& y,
                               const std::vector<double>& X,
                               int n, int d,
                               const std::vector<double>& args,
                               int n_args,
                               const std::vector<double>& h,
                               bool leave_one_out,
                               int nt,
                               std::vector<double>& out) {
  // `args` is column-major with n_args rows and d columns, matching R.
  nt = clamp_threads(nt);
  const double* Xp = X.data();
  const double* hp = h.data();
  const double* ap = args.data();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
  for (int a = 0; a < n_args; ++a) {
    double arg_stack[64];
    std::vector<double> arg_heap;
    double* arg = arg_stack;
    if (d > 64) {
      arg_heap.resize(d);
      arg = arg_heap.data();
    }
    for (int c = 0; c < d; ++c) {
      arg[c] = ap[a + static_cast<size_t>(n_args) * c];
    }
    const int skip = leave_one_out ? a : -1;
    double S0 = 0.0;
    double S1 = 0.0;
    bool bad_h = false;
    for (int j = 0; j < n; ++j) {
      if (j == skip) continue;
      const double w = mv_weight(Xp, n, j, arg, hp, d);
      if (std::isnan(w)) {
        bad_h = true;
        break;
      }
      if (!(w > 0.0)) continue;
      S0 += w;
      S1 += y[j] * w;
    }
    if (bad_h || !(S0 > 0.0) || !std::isfinite(S0) || !std::isfinite(S1)) {
      out[a] = NA_REAL;
    } else {
      const double p = S1 / S0;
      out[a] = std::isfinite(p) ? p : NA_REAL;
    }
  }
  (void)nt;
}

inline void copy_matrix_colmajor(const NumericMatrix& M, std::vector<double>& dest) {
  const int n = M.nrow();
  const int d = M.ncol();
  dest.resize(static_cast<size_t>(n) * d);
  for (int c = 0; c < d; ++c) {
    for (int i = 0; i < n; ++i) {
      dest[i + static_cast<size_t>(n) * c] = M(i, c);
    }
  }
}

// [[Rcpp::export(.GaussianMultivar)]]
NumericVector GaussianMultivar(const NumericVector& Y,
                               const NumericMatrix& X,
                               const NumericMatrix& args,
                               const NumericVector& H) {
  if (Y.size() != X.nrow()) {
    Rcpp::stop("Unconformable sizes: \"Y\" and \"X\".");
  }
  if (X.ncol() != args.ncol() || X.ncol() != H.size()) {
    Rcpp::stop("Unconformable sizes: \"X\", \"args\", and \"H\".");
  }
  const int n = X.nrow();
  const int d = X.ncol();
  const int n_args = args.nrow();
  std::vector<double> y(n), Xm, Am, h(d);
  for (int i = 0; i < n; ++i) y[i] = Y[i];
  copy_matrix_colmajor(X, Xm);
  copy_matrix_colmajor(args, Am);
  for (int c = 0; c < d; ++c) {
    h[c] = H[c];
    require_positive_h(h[c], "H");
  }
  std::vector<double> out(n_args);
  multivar_eval_loop(y, Xm, n, d, Am, n_args, h, false, 1, out);
  return Rcpp::wrap(out);
}

// [[Rcpp::export(.GaussianMultivarOMP)]]
NumericVector GaussianMultivarOMP(const NumericVector& Y,
                                  const NumericMatrix& X,
                                  const NumericMatrix& args,
                                  const NumericVector& H,
                                  int n_cores = 1) {
  if (Y.size() != X.nrow()) {
    Rcpp::stop("Unconformable sizes: \"Y\" and \"X\".");
  }
  if (X.ncol() != args.ncol() || X.ncol() != H.size()) {
    Rcpp::stop("Unconformable sizes: \"X\", \"args\", and \"H\".");
  }
  const int n = X.nrow();
  const int d = X.ncol();
  const int n_args = args.nrow();
  std::vector<double> y(n), Xm, Am, h(d);
  for (int i = 0; i < n; ++i) y[i] = Y[i];
  copy_matrix_colmajor(X, Xm);
  copy_matrix_colmajor(args, Am);
  for (int c = 0; c < d; ++c) {
    h[c] = H[c];
    require_positive_h(h[c], "H");
  }
  std::vector<double> out(n_args);
  multivar_eval_loop(y, Xm, n, d, Am, n_args, h, false, n_cores, out);
  return Rcpp::wrap(out);
}

// [[Rcpp::export(.GaussianMultivarLeaveOneOut)]]
NumericVector GaussianMultivarLeaveOneOut(const NumericVector& Y,
                                          const NumericMatrix& X,
                                          const NumericVector& H) {
  if (Y.size() != X.nrow()) {
    Rcpp::stop("Unconformable sizes: \"Y\" and \"X\".");
  }
  if (X.ncol() != H.size()) {
    Rcpp::stop("Unconformable sizes: \"X\" and \"H\".");
  }
  if (Y.size() < 2) {
    Rcpp::stop("Leave-one-out estimation needs at least two observations.");
  }
  const int n = X.nrow();
  const int d = X.ncol();
  std::vector<double> y(n), Xm, h(d);
  for (int i = 0; i < n; ++i) y[i] = Y[i];
  copy_matrix_colmajor(X, Xm);
  for (int c = 0; c < d; ++c) {
    h[c] = H[c];
    require_positive_h(h[c], "H");
  }
  std::vector<double> out(n);
  multivar_eval_loop(y, Xm, n, d, Xm, n, h, true, 1, out);
  return Rcpp::wrap(out);
}

// [[Rcpp::export(.GaussianMultivarLeaveOneOutOMP)]]
NumericVector GaussianMultivarLeaveOneOutOMP(const NumericVector& Y,
                                             const NumericMatrix& X,
                                             const NumericVector& H,
                                             int n_cores = 1) {
  if (Y.size() != X.nrow()) {
    Rcpp::stop("Unconformable sizes: \"Y\" and \"X\".");
  }
  if (X.ncol() != H.size()) {
    Rcpp::stop("Unconformable sizes: \"X\" and \"H\".");
  }
  if (Y.size() < 2) {
    Rcpp::stop("Leave-one-out estimation needs at least two observations.");
  }
  const int n = X.nrow();
  const int d = X.ncol();
  std::vector<double> y(n), Xm, h(d);
  for (int i = 0; i < n; ++i) y[i] = Y[i];
  copy_matrix_colmajor(X, Xm);
  for (int c = 0; c < d; ++c) {
    h[c] = H[c];
    require_positive_h(h[c], "H");
  }
  std::vector<double> out(n);
  multivar_eval_loop(y, Xm, n, d, Xm, n, h, true, n_cores, out);
  return Rcpp::wrap(out);
}

// -----------------------------------------------------------------------------
// Klein-Spady leave-one-out log-likelihood and analytical score
// -----------------------------------------------------------------------------

// [[Rcpp::export(.ks_loglik_grad)]]
Rcpp::List ks_loglik_grad(const NumericVector& y,
                          const NumericVector& v,
                          const NumericMatrix& Z,
                          double h,
                          const NumericVector& trim,
                          int n_cores = 1) {
  const int n = y.size();
  const int p = Z.ncol();
  if (v.size() != n) Rcpp::stop("Unconformable sizes: \"y\" and \"v\".");
  if (trim.size() != n) Rcpp::stop("Unconformable sizes: \"trim\" and \"y\".");
  if (p > 0 && Z.nrow() != n) Rcpp::stop("Unconformable sizes: \"Z\" and \"y\".");
  if (n < 2) Rcpp::stop("Need at least two observations.");
  require_positive_h(h, "h");

  std::vector<double> yv(n), vv(n), trimv(n);
  for (int i = 0; i < n; ++i) {
    yv[i] = y[i];
    vv[i] = v[i];
    trimv[i] = trim[i];
    if (!std::isfinite(yv[i]) || !std::isfinite(vv[i])) {
      Rcpp::stop("Non-finite values in the response or index.");
    }
  }
  std::vector<double> Zv(static_cast<size_t>(n) * static_cast<size_t>(std::max(p, 0)));
  for (int k = 0; k < p; ++k) {
    for (int i = 0; i < n; ++i) {
      Zv[i + static_cast<size_t>(n) * k] = Z(i, k);
      if (!std::isfinite(Zv[i + static_cast<size_t>(n) * k])) {
        Rcpp::stop("Non-finite values in the regressors.");
      }
    }
  }
  const double* Zp = Zv.data();

  // Bandwidth derivative: h = c * sd(v), with sd the unbiased sample sd.
  double vbar = 0.0;
  std::vector<double> zbar(p, 0.0);
  for (int i = 0; i < n; ++i) {
    vbar += vv[i];
    for (int k = 0; k < p; ++k) zbar[k] += Zp[i + static_cast<size_t>(n) * k];
  }
  vbar /= static_cast<double>(n);
  for (int k = 0; k < p; ++k) zbar[k] /= static_cast<double>(n);
  double ss = 0.0;
  for (int i = 0; i < n; ++i) {
    const double d = vv[i] - vbar;
    ss += d * d;
  }
  const double sd = std::sqrt(ss / (n - 1.0));
  std::vector<double> dh(p, 0.0);
  if (sd > 1e-14) {
    for (int k = 0; k < p; ++k) {
      double num = 0.0;
      for (int i = 0; i < n; ++i) {
        num += (vv[i] - vbar) * (Zp[i + static_cast<size_t>(n) * k] - zbar[k]);
      }
      const double dsdk = num / ((n - 1.0) * sd);
      dh[k] = (h / sd) * dsdk;
    }
  }

  std::vector<double> prob(n, NA_REAL);
  std::vector<double> ll(n, 0.0);
  std::vector<double> score(static_cast<size_t>(n) * static_cast<size_t>(std::max(p, 0)), 0.0);
  const int nt = clamp_threads(n_cores);

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
  for (int i = 0; i < n; ++i) {
    double S0 = 0.0, S1 = 0.0;
    double dS0_stack[64], dS1_stack[64];
    std::vector<double> dS0_heap, dS1_heap;
    double* dS0 = dS0_stack;
    double* dS1 = dS1_stack;
    if (p > 64) {
      dS0_heap.assign(p, 0.0);
      dS1_heap.assign(p, 0.0);
      dS0 = dS0_heap.data();
      dS1 = dS1_heap.data();
    } else if (p > 0) {
      std::fill(dS0_stack, dS0_stack + p, 0.0);
      std::fill(dS1_stack, dS1_stack + p, 0.0);
    }

    const double vi = vv[i];
    for (int j = 0; j < n; ++j) {
      if (j == i) continue;
      const double z = (vv[j] - vi) / h;
      const double w = gauss_kernel(z, h);
      if (!(w > 0.0)) continue;
      const double yj = yv[j];
      S0 += w;
      S1 += yj * w;
      if (p == 0) continue;
      const double z_over_h = z / h;
      const double hterm = (z * z - 1.0) / h;
      for (int k = 0; k < p; ++k) {
        const double dZ = Zp[i + static_cast<size_t>(n) * k] - Zp[j + static_cast<size_t>(n) * k];
        const double dw = w * (z_over_h * dZ + hterm * dh[k]);
        dS0[k] += dw;
        dS1[k] += yj * dw;
      }
    }

    double Praw = 0.5;
    bool ok = (S0 > 0.0) && std::isfinite(S0) && std::isfinite(S1);
    if (ok) {
      Praw = S1 / S0;
      if (!std::isfinite(Praw)) {
        ok = false;
        Praw = 0.5;
      }
    }
    if (Praw < 0.0) Praw = 0.0;
    if (Praw > 1.0) Praw = 1.0;
    prob[i] = Praw;

    if (!(trimv[i] > 0.5)) continue;
    // Smooth map into (eps, 1-eps) so the log-likelihood stays finite and
    // differentiable when a kernel probability hits 0 or 1.
    const double P = (1.0 - 2.0 * PROB_EPS) * Praw + PROB_EPS;
    const double yi = yv[i];
    ll[i] = yi * std::log(P) + (1.0 - yi) * std::log(1.0 - P);
    if (!ok || p == 0) continue;
    const double wgt = (yi - P) / (P * (1.0 - P)) * (1.0 - 2.0 * PROB_EPS);
    const double S02 = S0 * S0;
    for (int k = 0; k < p; ++k) {
      const double dP = (dS1[k] * S0 - S1 * dS0[k]) / S02;
      score[static_cast<size_t>(i) * p + k] = wgt * dP;
    }
  }
  (void)nt;

  double loglik = 0.0;
  NumericVector grad(p);
  for (int k = 0; k < p; ++k) grad[k] = 0.0;
  for (int i = 0; i < n; ++i) {
    loglik += ll[i];
    for (int k = 0; k < p; ++k) grad[k] += score[static_cast<size_t>(i) * p + k];
  }
  NumericMatrix sm(n, p);
  for (int i = 0; i < n; ++i) {
    for (int k = 0; k < p; ++k) sm(i, k) = score[static_cast<size_t>(i) * p + k];
  }
  return Rcpp::List::create(
    Rcpp::Named("loglik") = loglik,
    Rcpp::Named("gradient") = grad,
    Rcpp::Named("score") = sm,
    Rcpp::Named("prob") = Rcpp::wrap(prob)
  );
}

// -----------------------------------------------------------------------------
// Link, derivative, density, and E[Z | v] (leave-one-out)
// -----------------------------------------------------------------------------

// [[Rcpp::export(.ks_link_stats)]]
Rcpp::List ks_link_stats(const NumericVector& y,
                         const NumericVector& v,
                         const NumericMatrix& Z,
                         double h,
                         int n_cores = 1) {
  const int n = y.size();
  const int p = Z.ncol();
  if (v.size() != n) Rcpp::stop("Unconformable sizes: \"y\" and \"v\".");
  if (p > 0 && Z.nrow() != n) Rcpp::stop("Unconformable sizes: \"Z\" and \"y\".");
  if (n < 2) Rcpp::stop("Need at least two observations.");
  require_positive_h(h, "h");

  std::vector<double> yv(n), vv(n);
  for (int i = 0; i < n; ++i) {
    yv[i] = y[i];
    vv[i] = v[i];
  }
  std::vector<double> Zv(static_cast<size_t>(n) * static_cast<size_t>(std::max(p, 0)));
  for (int k = 0; k < p; ++k) {
    for (int i = 0; i < n; ++i) Zv[i + static_cast<size_t>(n) * k] = Z(i, k);
  }
  const double* Zp = Zv.data();

  std::vector<double> G(n, NA_REAL), g(n, 0.0), dens(n, 0.0);
  std::vector<double> EZ(static_cast<size_t>(n) * static_cast<size_t>(std::max(p, 0)), 0.0);
  const int nt = clamp_threads(n_cores);

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
  for (int i = 0; i < n; ++i) {
    double S0 = 0.0, S1 = 0.0, dS0 = 0.0, dS1 = 0.0;
    std::vector<double> SZ(p, 0.0);
    const double vi = vv[i];
    for (int j = 0; j < n; ++j) {
      if (j == i) continue;
      const double z = (vv[j] - vi) / h;
      const double w = gauss_kernel(z, h);
      if (!(w > 0.0)) continue;
      const double yj = yv[j];
      const double dw = z * w / h; // derivative w.r.t. the evaluation point
      S0 += w;
      S1 += yj * w;
      dS0 += dw;
      dS1 += yj * dw;
      for (int k = 0; k < p; ++k) SZ[k] += Zp[j + static_cast<size_t>(n) * k] * w;
    }
    if (!(S0 > 0.0) || !std::isfinite(S0)) continue;
    const double P = S1 / S0;
    G[i] = std::isfinite(P) ? P : NA_REAL;
    const double deriv = (dS1 * S0 - S1 * dS0) / (S0 * S0);
    g[i] = std::isfinite(deriv) ? deriv : 0.0;
    dens[i] = S0 / (n - 1.0);
    for (int k = 0; k < p; ++k) {
      EZ[static_cast<size_t>(i) * p + k] = SZ[k] / S0;
    }
  }
  (void)nt;

  NumericMatrix EZm(n, p);
  for (int i = 0; i < n; ++i) {
    for (int k = 0; k < p; ++k) EZm(i, k) = EZ[static_cast<size_t>(i) * p + k];
  }
  return Rcpp::List::create(
    Rcpp::Named("G") = Rcpp::wrap(G),
    Rcpp::Named("g") = Rcpp::wrap(g),
    Rcpp::Named("density") = Rcpp::wrap(dens),
    Rcpp::Named("EZ") = EZm
  );
}

// Probability, derivative, and density at arbitrary evaluation points.
// [[Rcpp::export(.nw_gaussian_eval)]]
Rcpp::List nw_gaussian_eval(const NumericVector& y,
                            const NumericVector& x,
                            const NumericVector& args,
                            double h,
                            int n_cores = 1) {
  if (y.size() != x.size()) Rcpp::stop("Unconformable sizes: \"y\" and \"x\".");
  if (x.size() < 1) Rcpp::stop("Need at least one training observation.");
  require_positive_h(h, "h");
  const int n = x.size();
  const int m = args.size();
  std::vector<double> yv(n), xv(n), av(m);
  for (int i = 0; i < n; ++i) {
    yv[i] = y[i];
    xv[i] = x[i];
  }
  for (int i = 0; i < m; ++i) av[i] = args[i];
  std::vector<double> prob(m, NA_REAL), deriv(m, 0.0), dens(m, 0.0);
  const int nt = clamp_threads(n_cores);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(nt)
#endif
  for (int a = 0; a < m; ++a) {
    double S0 = 0.0, S1 = 0.0, dS0 = 0.0, dS1 = 0.0;
    const double arg = av[a];
    for (int j = 0; j < n; ++j) {
      const double z = (xv[j] - arg) / h;
      const double w = gauss_kernel(z, h);
      if (!(w > 0.0)) continue;
      const double dw = z * w / h;
      S0 += w;
      S1 += yv[j] * w;
      dS0 += dw;
      dS1 += yv[j] * dw;
    }
    dens[a] = S0 / static_cast<double>(n);
    if (!(S0 > 0.0) || !std::isfinite(S0)) continue;
    const double P = S1 / S0;
    prob[a] = std::isfinite(P) ? P : NA_REAL;
    const double g = (dS1 * S0 - S1 * dS0) / (S0 * S0);
    deriv[a] = std::isfinite(g) ? g : 0.0;
  }
  (void)nt;
  return Rcpp::List::create(
    Rcpp::Named("prob") = Rcpp::wrap(prob),
    Rcpp::Named("deriv") = Rcpp::wrap(deriv),
    Rcpp::Named("density") = Rcpp::wrap(dens)
  );
}
