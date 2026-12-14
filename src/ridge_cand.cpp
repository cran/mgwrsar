// ============================================================================
// ridge_cand.cpp — Candidate fits of one bandwidth of tdsb_mgwr()
// ============================================================================
// At one bandwidth, tdsb_mgwr() compares the ridge step fitted on several
// subsets of the coefficients (the active set, its entry and its exit
// candidates). Only the criterion of each candidate is needed: its residual
// and the trace (or the diagonal) of the composite hat matrix after the step.
// With the notation of ridge_step.cpp, for the subset A of the coefficients,
//     fitted value at i     x_iA' (M_iAA + D_A)^{-1} b_iA
//     (H)_ii                w_ii x_iA' (M_iAA + D_A)^{-1} x_iA
//     (H S)_ii              x_iA' (M_iAA + D_A)^{-1} c_iA
// where M_i = sum_j w_ij x_j x_j', b_i = sum_j w_ij x_j r_j and
// c_i = sum_j w_ij x_j S(j, i) are computed once for all the coefficients
// (ridge_moments_cpp) and every candidate reads its sub-blocks
// (ridge_cand_cpp). The weights are normalised to sum to one at each location.
//
// OpenMP is optional (MGWRSAR_OPENMP=1 at build time); without it the loops
// are sequential and `nthreads` is ignored.

#include <Rcpp.h>
#include <cmath>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

Rcpp::List ridge_moments_cpp(const Rcpp::NumericMatrix& Wd,
                             const Rcpp::IntegerMatrix& indexG,
                             const Rcpp::NumericMatrix& X,
                             const Rcpp::NumericVector& r,
                             const Rcpp::NumericMatrix& S,
                             int nthreads) {
  const int n  = Wd.nrow();
  const int m  = Wd.ncol();
  const int k  = X.ncol();
  const int gl = indexG.nrow();
  if (gl != n || indexG.ncol() < m)
    Rcpp::stop("ridge_moments_cpp: indexG must have nrow(Wd) rows and at least ncol(Wd) columns");
  if (X.nrow() != n || r.size() != n || k < 1)
    Rcpp::stop("ridge_moments_cpp: X and r must have nrow(Wd) rows");
  if (S.nrow() != n || S.ncol() != n)
    Rcpp::stop("ridge_moments_cpp: S must be n x n");

  const double* w  = Wd.begin();
  const int*    g  = indexG.begin();
  const double* x  = X.begin();
  const double* rr = r.begin();
  const double* ss = S.begin();

  for (int j = 0; j < m; ++j) {
    const int* gj = g + static_cast<std::size_t>(j) * gl;
    for (int i = 0; i < n; ++i)
      if (gj[i] < 1 || gj[i] > n)
        Rcpp::stop("ridge_moments_cpp: indexG entries must lie in 1..nrow(X)");
  }

  Rcpp::NumericMatrix M(n, k * k), b(n, k), c(n, k);
  Rcpp::NumericVector wself(n);
  Rcpp::LogicalVector ok(n);
  double* Mo = M.begin(); double* bo = b.begin(); double* co = c.begin();
  double* wo = wself.begin(); int* oko = LOGICAL(ok);

  std::vector<double> xt(static_cast<std::size_t>(n) * k);
  for (int a = 0; a < k; ++a)
    for (int i = 0; i < n; ++i)
      xt[static_cast<std::size_t>(i) * k + a] = x[i + static_cast<std::size_t>(a) * n];

  if (nthreads < 1) nthreads = 1;
#ifdef _OPENMP
#pragma omp parallel num_threads(nthreads)
#endif
  {
    std::vector<double> Ml(static_cast<std::size_t>(k) * k), bl(k), cl(k);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int i = 0; i < n; ++i) {
      std::fill(Ml.begin(), Ml.end(), 0.0);
      std::fill(bl.begin(), bl.end(), 0.0);
      std::fill(cl.begin(), cl.end(), 0.0);
      const double* si = ss + static_cast<std::size_t>(i) * n;   // column i of S
      double ws = 0.0, wii = 0.0;
      for (int j = 0; j < m; ++j) {
        const double wij = w[i + static_cast<std::size_t>(j) * n];
        if (wij == 0.0) continue;
        const int s = g[i + static_cast<std::size_t>(j) * gl] - 1;
        const double* xs = xt.data() + static_cast<std::size_t>(s) * k;
        const double rs = rr[s];
        const double ssi = si[s];
        ws += wij;
        if (s == i) wii += wij;
        for (int a = 0; a < k; ++a) {
          const double wxa = wij * xs[a];
          bl[a] += wxa * rs;
          cl[a] += wxa * ssi;
          double* Ma = Ml.data() + static_cast<std::size_t>(a) * k;
          for (int q = 0; q <= a; ++q) Ma[q] += wxa * xs[q];
        }
      }
      const bool good = (ws > 0.0) && std::isfinite(ws);
      oko[i] = good ? 1 : 0;
      if (!good) continue;
      wo[i] = wii / ws;
      for (int a = 0; a < k; ++a) {
        bo[i + static_cast<std::size_t>(a) * n] = bl[a] / ws;
        co[i + static_cast<std::size_t>(a) * n] = cl[a] / ws;
        for (int q = 0; q <= a; ++q) {
          const double v = Ml[static_cast<std::size_t>(a) * k + q] / ws;
          Mo[i + static_cast<std::size_t>(a * k + q) * n] = v;
          Mo[i + static_cast<std::size_t>(q * k + a) * n] = v;
        }
      }
    }
  }
  return Rcpp::List::create(Rcpp::Named("M") = M, Rcpp::Named("b") = b, Rcpp::Named("c") = c,
                            Rcpp::Named("wself") = wself, Rcpp::Named("ok") = ok);
}

// Candidate on the subset `idx` (1-based columns of X) with the penalties
// `pen` (one per element of idx). Returned: the fitted values of the step,
// the diagonal of its hat matrix H and the diagonal of H S; `ok` is FALSE
// where the penalised system is not positive definite (zeros there).
Rcpp::List ridge_cand_cpp(const Rcpp::NumericMatrix& M,
                          const Rcpp::NumericMatrix& b,
                          const Rcpp::NumericMatrix& c,
                          const Rcpp::NumericVector& wself,
                          const Rcpp::LogicalVector& okm,
                          const Rcpp::NumericMatrix& X,
                          const Rcpp::IntegerVector& idx,
                          const Rcpp::NumericVector& pen,
                          int nthreads) {
  const int n  = X.nrow();
  const int k  = X.ncol();
  const int ka = idx.size();
  if (M.nrow() != n || M.ncol() != k * k || b.nrow() != n || b.ncol() != k ||
      c.nrow() != n || c.ncol() != k || wself.size() != n || okm.size() != n)
    Rcpp::stop("ridge_cand_cpp: moments and X do not conform");
  if (ka < 1 || pen.size() != ka)
    Rcpp::stop("ridge_cand_cpp: idx and pen must have the same positive length");
  std::vector<int> id(ka);
  for (int a = 0; a < ka; ++a) {
    if (idx[a] < 1 || idx[a] > k) Rcpp::stop("ridge_cand_cpp: idx out of range");
    id[a] = idx[a] - 1;
  }
  const double* Mi = M.begin(); const double* bi = b.begin(); const double* ci = c.begin();
  const double* x = X.begin(); const double* pp = pen.begin(); const double* wi = wself.begin();
  const int* okin = LOGICAL(okm);

  Rcpp::NumericVector fit(n), dH(n), dHS(n);
  Rcpp::LogicalVector ok(n);
  double* fo = fit.begin(); double* ho = dH.begin(); double* hso = dHS.begin(); int* oko = LOGICAL(ok);

  if (nthreads < 1) nthreads = 1;
#ifdef _OPENMP
#pragma omp parallel num_threads(nthreads)
#endif
  {
    std::vector<double> L(static_cast<std::size_t>(ka) * ka), z(ka);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int i = 0; i < n; ++i) {
      bool good = okin[i] != 0;
      if (good) {
        // Cholesky of the sub-block plus the penalty (lower triangle)
        for (int a = 0; a < ka; ++a) {
          for (int q = 0; q <= a; ++q)
            L[static_cast<std::size_t>(a) * ka + q] = Mi[i + static_cast<std::size_t>(id[a] * k + id[q]) * n];
          L[static_cast<std::size_t>(a) * ka + a] += pp[a];
        }
        for (int a = 0; a < ka && good; ++a) {
          double* La = L.data() + static_cast<std::size_t>(a) * ka;
          for (int q = 0; q <= a; ++q) {
            const double* Lq = L.data() + static_cast<std::size_t>(q) * ka;
            double sum = La[q];
            for (int t = 0; t < q; ++t) sum -= La[t] * Lq[t];
            if (q == a) {
              if (!(sum > 0.0) || !std::isfinite(sum)) { good = false; break; }
              La[a] = std::sqrt(sum);
            } else {
              La[q] = sum / Lq[q];
            }
          }
        }
      }
      oko[i] = good ? 1 : 0;
      if (!good) continue;
      // z = (M + D)^{-1} x_i, then the three inner products
      for (int a = 0; a < ka; ++a) z[a] = x[i + static_cast<std::size_t>(id[a]) * n];
      for (int a = 0; a < ka; ++a) {
        const double* La = L.data() + static_cast<std::size_t>(a) * ka;
        double sum = z[a];
        for (int q = 0; q < a; ++q) sum -= La[q] * z[q];
        z[a] = sum / La[a];
      }
      for (int a = ka - 1; a >= 0; --a) {
        double sum = z[a];
        for (int q = a + 1; q < ka; ++q) sum -= L[static_cast<std::size_t>(q) * ka + a] * z[q];
        z[a] = sum / L[static_cast<std::size_t>(a) * ka + a];
      }
      double f = 0.0, h = 0.0, hs = 0.0;
      for (int a = 0; a < ka; ++a) {
        const std::size_t off = i + static_cast<std::size_t>(id[a]) * n;
        f  += z[a] * bi[off];
        hs += z[a] * ci[off];
        h  += z[a] * x[off];
      }
      fo[i] = f; ho[i] = wi[i] * h; hso[i] = hs;
    }
  }
  return Rcpp::List::create(Rcpp::Named("fit") = fit, Rcpp::Named("dH") = dH,
                            Rcpp::Named("dHS") = dHS, Rcpp::Named("ok") = ok);
}

// ----------------------------------------------------------------------------
// Several right-hand sides (probe mode of tdsb_mgwr())
// ----------------------------------------------------------------------------
// Same local systems, with the residual r replaced by the Q columns of R (the
// residual of the response and the residuals of the probe vectors): M as in
// ridge_moments_cpp, and B(i, a * Q + q) = sum_j w_ij x_ja R(j, q). No hat
// matrix is involved: the trace of the composite smoother is estimated from
// the fitted values of the probes.
Rcpp::List ridge_moments_multi_cpp(const Rcpp::NumericMatrix& Wd,
                                   const Rcpp::IntegerMatrix& indexG,
                                   const Rcpp::NumericMatrix& X,
                                   const Rcpp::NumericMatrix& R,
                                   int nthreads) {
  const int n  = Wd.nrow();
  const int m  = Wd.ncol();
  const int k  = X.ncol();
  const int Q  = R.ncol();
  const int gl = indexG.nrow();
  if (gl != n || indexG.ncol() < m)
    Rcpp::stop("ridge_moments_multi_cpp: indexG must have nrow(Wd) rows and at least ncol(Wd) columns");
  if (X.nrow() != n || R.nrow() != n || k < 1 || Q < 1)
    Rcpp::stop("ridge_moments_multi_cpp: X and R must have nrow(Wd) rows");

  const double* w = Wd.begin();
  const int*    g = indexG.begin();
  const double* x = X.begin();
  const double* r = R.begin();

  for (int j = 0; j < m; ++j) {
    const int* gj = g + static_cast<std::size_t>(j) * gl;
    for (int i = 0; i < n; ++i)
      if (gj[i] < 1 || gj[i] > n)
        Rcpp::stop("ridge_moments_multi_cpp: indexG entries must lie in 1..nrow(X)");
  }

  Rcpp::NumericMatrix M(n, k * k), B(n, k * Q);
  Rcpp::LogicalVector ok(n);
  double* Mo = M.begin(); double* Bo = B.begin(); int* oko = LOGICAL(ok);

  // X and R transposed: the values of a site are contiguous
  const std::size_t nn = static_cast<std::size_t>(n);
  std::vector<double> xt(nn * k), rt(nn * Q);
  for (int a = 0; a < k; ++a)
    for (int i = 0; i < n; ++i) xt[i * static_cast<std::size_t>(k) + a] = x[i + a * nn];
  for (int q = 0; q < Q; ++q)
    for (int i = 0; i < n; ++i) rt[i * static_cast<std::size_t>(Q) + q] = r[i + q * nn];

  if (nthreads < 1) nthreads = 1;
#ifdef _OPENMP
#pragma omp parallel num_threads(nthreads)
#endif
  {
    std::vector<double> Ml(static_cast<std::size_t>(k) * k), Bl(static_cast<std::size_t>(k) * Q);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int i = 0; i < n; ++i) {
      std::fill(Ml.begin(), Ml.end(), 0.0);
      std::fill(Bl.begin(), Bl.end(), 0.0);
      double ws = 0.0;
      for (int j = 0; j < m; ++j) {
        const double wij = w[i + j * nn];
        if (wij == 0.0) continue;
        const std::size_t s = static_cast<std::size_t>(g[i + static_cast<std::size_t>(j) * gl] - 1);
        const double* xs = xt.data() + s * k;
        const double* rs = rt.data() + s * Q;
        ws += wij;
        for (int a = 0; a < k; ++a) {
          const double wxa = wij * xs[a];
          double* Ba = Bl.data() + static_cast<std::size_t>(a) * Q;
          for (int q = 0; q < Q; ++q) Ba[q] += wxa * rs[q];
          double* Ma = Ml.data() + static_cast<std::size_t>(a) * k;
          for (int c = 0; c <= a; ++c) Ma[c] += wxa * xs[c];
        }
      }
      const bool good = (ws > 0.0) && std::isfinite(ws);
      oko[i] = good ? 1 : 0;
      if (!good) continue;
      for (int a = 0; a < k; ++a) {
        for (int q = 0; q < Q; ++q)
          Bo[i + (static_cast<std::size_t>(a) * Q + q) * nn] = Bl[static_cast<std::size_t>(a) * Q + q] / ws;
        for (int c = 0; c <= a; ++c) {
          const double v = Ml[static_cast<std::size_t>(a) * k + c] / ws;
          Mo[i + static_cast<std::size_t>(a * k + c) * nn] = v;
          Mo[i + static_cast<std::size_t>(c * k + a) * nn] = v;
        }
      }
    }
  }
  return Rcpp::List::create(Rcpp::Named("M") = M, Rcpp::Named("B") = B, Rcpp::Named("ok") = ok);
}

// Candidate on the subset `idx` for the Q right-hand sides. Returned: the
// fitted values of the step, n x Q; with want_beta = 1 the local coefficients
// of the first right-hand side (n x length(idx)); with want_beta = 2 those of
// every right-hand side, n x (length(idx) * Q), column a * Q + q.
Rcpp::List ridge_cand_multi_cpp(const Rcpp::NumericMatrix& M,
                                const Rcpp::NumericMatrix& B,
                                const Rcpp::LogicalVector& okm,
                                const Rcpp::NumericMatrix& X,
                                const Rcpp::IntegerVector& idx,
                                const Rcpp::NumericVector& pen,
                                int want_beta,
                                int nthreads) {
  const int n  = X.nrow();
  const int k  = X.ncol();
  const int ka = idx.size();
  if (M.nrow() != n || M.ncol() != k * k || B.nrow() != n || B.ncol() % k != 0 || B.ncol() < k || okm.size() != n)
    Rcpp::stop("ridge_cand_multi_cpp: moments and X do not conform");
  if (ka < 1 || pen.size() != ka)
    Rcpp::stop("ridge_cand_multi_cpp: idx and pen must have the same positive length");
  const int Q = B.ncol() / k;
  std::vector<int> id(ka);
  for (int a = 0; a < ka; ++a) {
    if (idx[a] < 1 || idx[a] > k) Rcpp::stop("ridge_cand_multi_cpp: idx out of range");
    id[a] = idx[a] - 1;
  }
  const double* Mi = M.begin(); const double* Bi = B.begin();
  const double* x = X.begin(); const double* pp = pen.begin();
  const int* okin = LOGICAL(okm);
  const std::size_t nn = static_cast<std::size_t>(n);

  Rcpp::NumericMatrix fit(n, Q);
  const int nb = want_beta == 2 ? ka * Q : (want_beta == 1 ? ka : 0);
  Rcpp::NumericMatrix beta(nb > 0 ? n : 0, nb);
  Rcpp::LogicalVector ok(n);
  double* fo = fit.begin(); double* be = nb > 0 ? beta.begin() : nullptr; int* oko = LOGICAL(ok);

  if (nthreads < 1) nthreads = 1;
#ifdef _OPENMP
#pragma omp parallel num_threads(nthreads)
#endif
  {
    std::vector<double> L(static_cast<std::size_t>(ka) * ka), z(ka), xi(ka);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int i = 0; i < n; ++i) {
      bool good = okin[i] != 0;
      if (good) {
        for (int a = 0; a < ka; ++a) {
          for (int c = 0; c <= a; ++c)
            L[static_cast<std::size_t>(a) * ka + c] = Mi[i + static_cast<std::size_t>(id[a] * k + id[c]) * nn];
          L[static_cast<std::size_t>(a) * ka + a] += pp[a];
        }
        for (int a = 0; a < ka && good; ++a) {
          double* La = L.data() + static_cast<std::size_t>(a) * ka;
          for (int c = 0; c <= a; ++c) {
            const double* Lc = L.data() + static_cast<std::size_t>(c) * ka;
            double sum = La[c];
            for (int t = 0; t < c; ++t) sum -= La[t] * Lc[t];
            if (c == a) {
              if (!(sum > 0.0) || !std::isfinite(sum)) { good = false; break; }
              La[a] = std::sqrt(sum);
            } else {
              La[c] = sum / Lc[c];
            }
          }
        }
      }
      oko[i] = good ? 1 : 0;
      if (!good) continue;
      for (int a = 0; a < ka; ++a) xi[a] = x[i + static_cast<std::size_t>(id[a]) * nn];
      for (int q = 0; q < Q; ++q) {
        for (int a = 0; a < ka; ++a) z[a] = Bi[i + (static_cast<std::size_t>(id[a]) * Q + q) * nn];
        for (int a = 0; a < ka; ++a) {
          const double* La = L.data() + static_cast<std::size_t>(a) * ka;
          double sum = z[a];
          for (int t = 0; t < a; ++t) sum -= La[t] * z[t];
          z[a] = sum / La[a];
        }
        for (int a = ka - 1; a >= 0; --a) {
          double sum = z[a];
          for (int t = a + 1; t < ka; ++t) sum -= L[static_cast<std::size_t>(t) * ka + a] * z[t];
          z[a] = sum / L[static_cast<std::size_t>(a) * ka + a];
        }
        double f = 0.0;
        for (int a = 0; a < ka; ++a) f += z[a] * xi[a];
        fo[i + q * nn] = f;
        if (want_beta == 2)
          for (int a = 0; a < ka; ++a) be[i + (static_cast<std::size_t>(a) * Q + q) * nn] = z[a];
        else if (want_beta == 1 && q == 0)
          for (int a = 0; a < ka; ++a) be[i + a * nn] = z[a];
      }
    }
  }
  return Rcpp::List::create(Rcpp::Named("fit") = fit, Rcpp::Named("beta") = beta, Rcpp::Named("ok") = ok);
}

// ----------------------------------------------------------------------------
// Probe mode, cheap form
// ----------------------------------------------------------------------------
// The trace of H (I - S) estimated on the probes z_q with residuals
// r_q = (I - S) z_q is
//     mean_q z_q' H r_q = sum_i sum_j H(i, j) C(j, i),  C = RZ Z' / m,
// so that the candidates of a bandwidth only need, besides M_i and b_i, the
// vector c_i = sum_j w_ij x_j C(j, i): the moments of ridge_moments_cpp with
// S replaced by C, whose entries are scalar products of m terms. Cost
// O(n v (m + K)) instead of O(n v K m), and the candidates are then read by
// ridge_cand_cpp (its dHS is here the contribution of location i to the
// estimated trace of H (I - S)).
Rcpp::List ridge_moments_probe_cpp(const Rcpp::NumericMatrix& Wd,
                                   const Rcpp::IntegerMatrix& indexG,
                                   const Rcpp::NumericMatrix& X,
                                   const Rcpp::NumericVector& r,
                                   const Rcpp::NumericMatrix& RZ,
                                   const Rcpp::NumericMatrix& Z,
                                   int nthreads) {
  const int n  = Wd.nrow();
  const int m  = Wd.ncol();
  const int k  = X.ncol();
  const int Q  = RZ.ncol();
  const int gl = indexG.nrow();
  if (gl != n || indexG.ncol() < m)
    Rcpp::stop("ridge_moments_probe_cpp: indexG must have nrow(Wd) rows and at least ncol(Wd) columns");
  if (X.nrow() != n || r.size() != n || k < 1)
    Rcpp::stop("ridge_moments_probe_cpp: X and r must have nrow(Wd) rows");
  if (RZ.nrow() != n || Z.nrow() != n || Z.ncol() != Q || Q < 1)
    Rcpp::stop("ridge_moments_probe_cpp: RZ and Z must be n x probes");

  const double* w  = Wd.begin();
  const int*    g  = indexG.begin();
  const double* x  = X.begin();
  const double* rr = r.begin();
  const double* rz = RZ.begin();
  const double* zz = Z.begin();
  const std::size_t nn = static_cast<std::size_t>(n);

  for (int j = 0; j < m; ++j) {
    const int* gj = g + static_cast<std::size_t>(j) * gl;
    for (int i = 0; i < n; ++i)
      if (gj[i] < 1 || gj[i] > n)
        Rcpp::stop("ridge_moments_probe_cpp: indexG entries must lie in 1..nrow(X)");
  }

  Rcpp::NumericMatrix M(n, k * k), b(n, k), c(n, k);
  Rcpp::NumericVector wself(n);
  Rcpp::LogicalVector ok(n);
  double* Mo = M.begin(); double* bo = b.begin(); double* co = c.begin();
  double* wo = wself.begin(); int* oko = LOGICAL(ok);

  std::vector<double> xt(nn * k), rt(nn * Q), zt(nn * Q);
  for (int a = 0; a < k; ++a)
    for (int i = 0; i < n; ++i) xt[i * static_cast<std::size_t>(k) + a] = x[i + a * nn];
  for (int q = 0; q < Q; ++q)
    for (int i = 0; i < n; ++i) {
      rt[i * static_cast<std::size_t>(Q) + q] = rz[i + q * nn];
      zt[i * static_cast<std::size_t>(Q) + q] = zz[i + q * nn] / Q;
    }

  if (nthreads < 1) nthreads = 1;
#ifdef _OPENMP
#pragma omp parallel num_threads(nthreads)
#endif
  {
    std::vector<double> Ml(static_cast<std::size_t>(k) * k), bl(k), cl(k);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int i = 0; i < n; ++i) {
      std::fill(Ml.begin(), Ml.end(), 0.0);
      std::fill(bl.begin(), bl.end(), 0.0);
      std::fill(cl.begin(), cl.end(), 0.0);
      const double* zi = zt.data() + static_cast<std::size_t>(i) * Q;
      double ws = 0.0, wii = 0.0;
      for (int j = 0; j < m; ++j) {
        const double wij = w[i + j * nn];
        if (wij == 0.0) continue;
        const std::size_t s = static_cast<std::size_t>(g[i + static_cast<std::size_t>(j) * gl] - 1);
        const double* xs = xt.data() + s * k;
        const double* rs = rt.data() + s * Q;
        double cji = 0.0;                       // C(s, i) = mean_q r_q(s) z_q(i)
        for (int q = 0; q < Q; ++q) cji += rs[q] * zi[q];
        const double res = rr[s];
        ws += wij;
        if (static_cast<int>(s) == i) wii += wij;
        for (int a = 0; a < k; ++a) {
          const double wxa = wij * xs[a];
          bl[a] += wxa * res;
          cl[a] += wxa * cji;
          double* Ma = Ml.data() + static_cast<std::size_t>(a) * k;
          for (int t = 0; t <= a; ++t) Ma[t] += wxa * xs[t];
        }
      }
      const bool good = (ws > 0.0) && std::isfinite(ws);
      oko[i] = good ? 1 : 0;
      if (!good) continue;
      wo[i] = wii / ws;
      for (int a = 0; a < k; ++a) {
        bo[i + a * nn] = bl[a] / ws;
        co[i + a * nn] = cl[a] / ws;
        for (int t = 0; t <= a; ++t) {
          const double v = Ml[static_cast<std::size_t>(a) * k + t] / ws;
          Mo[i + static_cast<std::size_t>(a * k + t) * nn] = v;
          Mo[i + static_cast<std::size_t>(t * k + a) * nn] = v;
        }
      }
    }
  }
  return Rcpp::List::create(Rcpp::Named("M") = M, Rcpp::Named("b") = b, Rcpp::Named("c") = c,
                            Rcpp::Named("wself") = wself, Rcpp::Named("ok") = ok);
}

// Ridge step on the columns of Xa applied to the Q columns of R: the row i of
// the hat matrix of the step, h_ij = w_ij x_i' (M_i + D)^{-1} x_j, is formed
// and applied at once, fit(i, q) = sum_j h_ij R(j, q), in O(n v (k^2 + Q))
// without storing it. `beta` holds the local coefficients of the first column.
Rcpp::List ridge_step_apply_cpp(const Rcpp::NumericMatrix& Wd,
                                const Rcpp::IntegerMatrix& indexG,
                                const Rcpp::NumericMatrix& Xa,
                                const Rcpp::NumericMatrix& R,
                                const Rcpp::NumericVector& pen,
                                int nthreads) {
  const int n  = Wd.nrow();
  const int m  = Wd.ncol();
  const int k  = Xa.ncol();
  const int Q  = R.ncol();
  const int gl = indexG.nrow();
  if (gl != n || indexG.ncol() < m)
    Rcpp::stop("ridge_step_apply_cpp: indexG must have nrow(Wd) rows and at least ncol(Wd) columns");
  if (Xa.nrow() != n || R.nrow() != n || k < 1 || Q < 1 || pen.size() != k)
    Rcpp::stop("ridge_step_apply_cpp: Xa, R and pen do not conform");

  const double* w = Wd.begin();
  const int*    g = indexG.begin();
  const double* x = Xa.begin();
  const double* r = R.begin();
  const double* pp = pen.begin();
  const std::size_t nn = static_cast<std::size_t>(n);

  for (int j = 0; j < m; ++j) {
    const int* gj = g + static_cast<std::size_t>(j) * gl;
    for (int i = 0; i < n; ++i)
      if (gj[i] < 1 || gj[i] > n)
        Rcpp::stop("ridge_step_apply_cpp: indexG entries must lie in 1..nrow(Xa)");
  }

  Rcpp::NumericMatrix beta(n, k), fit(n, Q);
  Rcpp::LogicalVector ok(n);
  double* bo = beta.begin(); double* fo = fit.begin(); int* oko = LOGICAL(ok);

  std::vector<double> xt(nn * k), rt(nn * Q);
  for (int a = 0; a < k; ++a)
    for (int i = 0; i < n; ++i) xt[i * static_cast<std::size_t>(k) + a] = x[i + a * nn];
  for (int q = 0; q < Q; ++q)
    for (int i = 0; i < n; ++i) rt[i * static_cast<std::size_t>(Q) + q] = r[i + q * nn];

  if (nthreads < 1) nthreads = 1;
#ifdef _OPENMP
#pragma omp parallel num_threads(nthreads)
#endif
  {
    std::vector<double> L(static_cast<std::size_t>(k) * k), bl(k), z(k), fl(Q);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int i = 0; i < n; ++i) {
      std::fill(L.begin(), L.end(), 0.0);
      std::fill(bl.begin(), bl.end(), 0.0);
      double ws = 0.0;
      for (int j = 0; j < m; ++j) {
        const double wij = w[i + j * nn];
        if (wij == 0.0) continue;
        const std::size_t s = static_cast<std::size_t>(g[i + static_cast<std::size_t>(j) * gl] - 1);
        const double* xs = xt.data() + s * k;
        const double r0 = rt[s * Q];
        ws += wij;
        for (int a = 0; a < k; ++a) {
          const double wxa = wij * xs[a];
          bl[a] += wxa * r0;
          double* La = L.data() + static_cast<std::size_t>(a) * k;
          for (int t = 0; t <= a; ++t) La[t] += wxa * xs[t];
        }
      }
      bool good = (ws > 0.0) && std::isfinite(ws);
      if (good) {
        for (int a = 0; a < k; ++a) {
          bl[a] /= ws;
          double* La = L.data() + static_cast<std::size_t>(a) * k;
          for (int t = 0; t <= a; ++t) La[t] /= ws;
          La[a] += pp[a];
        }
        for (int a = 0; a < k && good; ++a) {
          double* La = L.data() + static_cast<std::size_t>(a) * k;
          for (int t = 0; t <= a; ++t) {
            const double* Lt = L.data() + static_cast<std::size_t>(t) * k;
            double sum = La[t];
            for (int u = 0; u < t; ++u) sum -= La[u] * Lt[u];
            if (t == a) {
              if (!(sum > 0.0) || !std::isfinite(sum)) { good = false; break; }
              La[a] = std::sqrt(sum);
            } else {
              La[t] = sum / Lt[t];
            }
          }
        }
      }
      oko[i] = good ? 1 : 0;
      if (!good) continue;
      // beta of the first column, and z = (M + D)^{-1} x_i
      for (int a = 0; a < k; ++a) z[a] = x[i + a * nn];
      for (int rhs = 0; rhs < 2; ++rhs) {
        std::vector<double>& v = (rhs == 0) ? bl : z;
        for (int a = 0; a < k; ++a) {
          const double* La = L.data() + static_cast<std::size_t>(a) * k;
          double sum = v[a];
          for (int u = 0; u < a; ++u) sum -= La[u] * v[u];
          v[a] = sum / La[a];
        }
        for (int a = k - 1; a >= 0; --a) {
          double sum = v[a];
          for (int u = a + 1; u < k; ++u) sum -= L[static_cast<std::size_t>(u) * k + a] * v[u];
          v[a] = sum / L[static_cast<std::size_t>(a) * k + a];
        }
      }
      for (int a = 0; a < k; ++a) bo[i + a * nn] = bl[a];
      std::fill(fl.begin(), fl.end(), 0.0);
      for (int j = 0; j < m; ++j) {
        const double wij = w[i + j * nn];
        if (wij == 0.0) continue;
        const std::size_t s = static_cast<std::size_t>(g[i + static_cast<std::size_t>(j) * gl] - 1);
        const double* xs = xt.data() + s * k;
        double d = 0.0;
        for (int a = 0; a < k; ++a) d += z[a] * xs[a];
        const double h = wij / ws * d;
        const double* rs = rt.data() + s * Q;
        for (int q = 0; q < Q; ++q) fl[q] += h * rs[q];
      }
      for (int q = 0; q < Q; ++q) fo[i + q * nn] = fl[q];
    }
  }
  return Rcpp::List::create(Rcpp::Named("beta") = beta, Rcpp::Named("fit") = fit, Rcpp::Named("ok") = ok);
}
