// ============================================================================
// ridge_step.cpp — One step of the ridge learner of tdsb_mgwr()
// ============================================================================
// For each location i, with the kernel weights w_ij of its neighbours
// (row i of Wd, neighbour order: column j weights the site indexG(i, j),
// 1-based) normalised to sum to one, the local ridge regression of the
// residual r on the columns of Xa is
//     beta_i = (M_i + D)^{-1} b_i,
//     M_i = sum_j w_ij x_j x_j',   b_i = sum_j w_ij x_j r_j,   D = diag(pen).
// Returned: the n x k matrix of the beta_i, and the rows of the hat matrix of
// the step in neighbour order, Hn(i, j) = w_ij x_i' (M_i + D)^{-1} x_j, so
// that the fitted value at i is sum_j Hn(i, j) r_j. The row i of the hat
// matrix uses the row i of Xi on its left side: Xi = Xa gives the hat matrix
// of the step; a row of Xi with some entries set to zero gives the hat matrix
// of a step whose increments of those coefficients are not applied at i (local
// freezing of tdsb_mgwr()). `ok` is FALSE at the
// locations whose penalised system is not positive definite (beta and hat
// row left at zero there).
//
// Only the first ncol(Wd) columns of indexG are read. Site i is row i of Xa.
// OpenMP is optional (MGWRSAR_OPENMP=1 at build time); without it the loop is
// sequential and `nthreads` is ignored.

#include <Rcpp.h>
#include <cmath>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

Rcpp::List ridge_step_cpp(const Rcpp::NumericMatrix& Wd,
                          const Rcpp::IntegerMatrix& indexG,
                          const Rcpp::NumericMatrix& Xa,
                          const Rcpp::NumericMatrix& Xi,
                          const Rcpp::NumericVector& r,
                          const Rcpp::NumericVector& pen,
                          int nthreads) {
  const int n  = Wd.nrow();
  const int m  = Wd.ncol();
  const int k  = Xa.ncol();
  const int nx = Xa.nrow();
  const int gl = indexG.nrow();

  if (gl != n)
    Rcpp::stop("ridge_step_cpp: nrow(indexG) must equal nrow(Wd)");
  if (indexG.ncol() < m)
    Rcpp::stop("ridge_step_cpp: indexG must have at least ncol(Wd) columns");
  if (Xi.nrow() != n || Xi.ncol() != k)
    Rcpp::stop("ridge_step_cpp: Xi must have the dimensions of Xa");
  if (nx != n || r.size() != n)
    Rcpp::stop("ridge_step_cpp: Xa and r must have nrow(Wd) rows");
  if (pen.size() != k)
    Rcpp::stop("ridge_step_cpp: pen must have ncol(Xa) elements");
  if (k < 1)
    Rcpp::stop("ridge_step_cpp: Xa must have at least one column");

  const double* w = Wd.begin();
  const int*    g = indexG.begin();
  const double* x = Xa.begin();
  const double* xl = Xi.begin();
  const double* rr = r.begin();
  const double* pp = pen.begin();

  // Index range checked up front: Rcpp::stop() must not be called from inside
  // a parallel region.
  for (int j = 0; j < m; ++j) {
    const int* gj = g + static_cast<std::size_t>(j) * gl;
    for (int i = 0; i < n; ++i) {
      const int idx = gj[i];
      if (idx < 1 || idx > nx)
        Rcpp::stop("ridge_step_cpp: indexG entries must lie in 1..nrow(Xa)");
    }
  }

  Rcpp::NumericMatrix beta(n, k);
  Rcpp::NumericMatrix Hn(n, m);
  Rcpp::LogicalVector ok(n);
  double* bo = beta.begin();
  double* ho = Hn.begin();
  int* oko = LOGICAL(ok);

  // Xa transposed (covariate index fastest): the k values of a site are
  // contiguous.
  std::vector<double> xt(static_cast<std::size_t>(nx) * k);
  for (int a = 0; a < k; ++a)
    for (int i = 0; i < nx; ++i)
      xt[static_cast<std::size_t>(i) * k + a] = x[i + static_cast<std::size_t>(a) * nx];

  if (nthreads < 1) nthreads = 1;
#ifdef _OPENMP
#pragma omp parallel num_threads(nthreads)
#endif
  {
    std::vector<double> M(static_cast<std::size_t>(k) * k);
    std::vector<double> b(k), z(k), wx(k);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int i = 0; i < n; ++i) {
      std::fill(M.begin(), M.end(), 0.0);
      std::fill(b.begin(), b.end(), 0.0);
      double ws = 0.0;
      for (int j = 0; j < m; ++j) {
        const double wij = w[i + static_cast<std::size_t>(j) * n];
        if (wij == 0.0) continue;
        const int s = g[i + static_cast<std::size_t>(j) * gl] - 1;
        const double* xs = xt.data() + static_cast<std::size_t>(s) * k;
        const double rs = rr[s];
        ws += wij;
        for (int a = 0; a < k; ++a) {
          const double wxa = wij * xs[a];
          b[a] += wxa * rs;
          double* Ma = M.data() + static_cast<std::size_t>(a) * k;
          for (int c = 0; c <= a; ++c) Ma[c] += wxa * xs[c];
        }
      }
      bool good = (ws > 0.0) && std::isfinite(ws);
      if (good) {
        // normalised moments plus the penalty; Cholesky M = L L' in place
        // (lower triangle, row a at M[a * k + c], c <= a)
        for (int a = 0; a < k; ++a) {
          b[a] /= ws;
          double* Ma = M.data() + static_cast<std::size_t>(a) * k;
          for (int c = 0; c <= a; ++c) Ma[c] /= ws;
          Ma[a] += pp[a];
        }
        for (int a = 0; a < k && good; ++a) {
          double* La = M.data() + static_cast<std::size_t>(a) * k;
          for (int c = 0; c <= a; ++c) {
            const double* Lc = M.data() + static_cast<std::size_t>(c) * k;
            double sum = La[c];
            for (int q = 0; q < c; ++q) sum -= La[q] * Lc[q];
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

      // solve L L' v = rhs for the two right-hand sides b and x_i
      for (int a = 0; a < k; ++a) z[a] = xl[i + static_cast<std::size_t>(a) * n];
      for (int rhs = 0; rhs < 2; ++rhs) {
        std::vector<double>& v = (rhs == 0) ? b : z;
        for (int a = 0; a < k; ++a) {
          const double* La = M.data() + static_cast<std::size_t>(a) * k;
          double sum = v[a];
          for (int q = 0; q < a; ++q) sum -= La[q] * v[q];
          v[a] = sum / La[a];
        }
        for (int a = k - 1; a >= 0; --a) {
          double sum = v[a];
          for (int q = a + 1; q < k; ++q)
            sum -= M[static_cast<std::size_t>(q) * k + a] * v[q];
          v[a] = sum / M[static_cast<std::size_t>(a) * k + a];
        }
      }
      for (int a = 0; a < k; ++a) bo[i + static_cast<std::size_t>(a) * n] = b[a];
      for (int j = 0; j < m; ++j) {
        const double wij = w[i + static_cast<std::size_t>(j) * n];
        if (wij == 0.0) continue;
        const int s = g[i + static_cast<std::size_t>(j) * gl] - 1;
        const double* xs = xt.data() + static_cast<std::size_t>(s) * k;
        double d = 0.0;
        for (int a = 0; a < k; ++a) d += z[a] * xs[a];
        ho[i + static_cast<std::size_t>(j) * n] = wij / ws * d;
      }
    }
  }
  return Rcpp::List::create(Rcpp::Named("beta") = beta,
                            Rcpp::Named("Hn") = Hn,
                            Rcpp::Named("ok") = ok);
}

// ============================================================================
// ridge_ops_cpp — Operators of a ridge step, coefficient by coefficient
// ============================================================================
// With the notation of ridge_step_cpp, the increment of coefficient a at i is
// sum_j A_a(i, j) r_j with A_a(i, j) = (w_ij / ws) [(M_i + D)^{-1} x_j]_a, the
// entry of column indexG(i, j). Returned: A, an n x m x k array (A[i, j, a]),
// and `ok`, FALSE where the penalised system is not positive definite (A left
// at zero there). Used by tdsb_mgwr(get_se = TRUE) to update the
// projection matrices P_k. With pen = 0 the operators are those of the
// unpenalised local regressions (the normalisation of the weights cancels).
Rcpp::List ridge_ops_cpp(const Rcpp::NumericMatrix& Wd,
                         const Rcpp::IntegerMatrix& indexG,
                         const Rcpp::NumericMatrix& Xa,
                         const Rcpp::NumericVector& pen,
                         int nthreads) {
  const int n  = Wd.nrow();
  const int m  = Wd.ncol();
  const int k  = Xa.ncol();
  const int nx = Xa.nrow();
  const int gl = indexG.nrow();
  if (gl != n || indexG.ncol() < m)
    Rcpp::stop("ridge_ops_cpp: indexG must have nrow(Wd) rows and at least ncol(Wd) columns");
  if (pen.size() != k || k < 1)
    Rcpp::stop("ridge_ops_cpp: pen must have ncol(Xa) >= 1 elements");
  const double* w = Wd.begin();
  const int*    g = indexG.begin();
  const double* x = Xa.begin();
  const double* pp = pen.begin();
  for (int j = 0; j < m; ++j)
    for (int i = 0; i < n; ++i) {
      const int idx = g[i + static_cast<std::size_t>(j) * gl];
      if (idx < 1 || idx > nx) Rcpp::stop("ridge_ops_cpp: indexG entries must lie in 1..nrow(Xa)");
    }

  Rcpp::NumericVector A(static_cast<std::size_t>(n) * m * k);
  A.attr("dim") = Rcpp::IntegerVector::create(n, m, k);
  Rcpp::LogicalVector ok(n);
  double* ao = A.begin();
  int* oko = LOGICAL(ok);
  const std::size_t nm = static_cast<std::size_t>(n) * m;

  std::vector<double> xt(static_cast<std::size_t>(nx) * k);
  for (int a = 0; a < k; ++a)
    for (int i = 0; i < nx; ++i)
      xt[static_cast<std::size_t>(i) * k + a] = x[i + static_cast<std::size_t>(a) * nx];

  if (nthreads < 1) nthreads = 1;
#ifdef _OPENMP
#pragma omp parallel num_threads(nthreads)
#endif
  {
    std::vector<double> M(static_cast<std::size_t>(k) * k), z(k);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int i = 0; i < n; ++i) {
      std::fill(M.begin(), M.end(), 0.0);
      double ws = 0.0;
      for (int j = 0; j < m; ++j) {
        const double wij = w[i + static_cast<std::size_t>(j) * n];
        if (wij == 0.0) continue;
        const double* xs = xt.data() + static_cast<std::size_t>(g[i + static_cast<std::size_t>(j) * gl] - 1) * k;
        ws += wij;
        for (int a = 0; a < k; ++a) {
          double* Ma = M.data() + static_cast<std::size_t>(a) * k;
          for (int c = 0; c <= a; ++c) Ma[c] += wij * xs[a] * xs[c];
        }
      }
      bool good = (ws > 0.0) && std::isfinite(ws);
      if (good) {
        for (int a = 0; a < k; ++a) {
          double* Ma = M.data() + static_cast<std::size_t>(a) * k;
          for (int c = 0; c <= a; ++c) Ma[c] /= ws;
          Ma[a] += pp[a];
        }
        for (int a = 0; a < k && good; ++a) {          // Cholesky M = L L'
          double* La = M.data() + static_cast<std::size_t>(a) * k;
          for (int c = 0; c <= a; ++c) {
            const double* Lc = M.data() + static_cast<std::size_t>(c) * k;
            double sum = La[c];
            for (int q = 0; q < c; ++q) sum -= La[q] * Lc[q];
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
      for (int j = 0; j < m; ++j) {
        const double wij = w[i + static_cast<std::size_t>(j) * n];
        if (wij == 0.0) continue;
        const double* xs = xt.data() + static_cast<std::size_t>(g[i + static_cast<std::size_t>(j) * gl] - 1) * k;
        for (int a = 0; a < k; ++a) z[a] = xs[a];
        for (int a = 0; a < k; ++a) {                  // L v = x_j
          const double* La = M.data() + static_cast<std::size_t>(a) * k;
          double sum = z[a];
          for (int q = 0; q < a; ++q) sum -= La[q] * z[q];
          z[a] = sum / La[a];
        }
        for (int a = k - 1; a >= 0; --a) {             // L' u = v
          double sum = z[a];
          for (int q = a + 1; q < k; ++q) sum -= M[static_cast<std::size_t>(q) * k + a] * z[q];
          z[a] = sum / M[static_cast<std::size_t>(a) * k + a];
        }
        const double f = wij / ws;
        for (int a = 0; a < k; ++a)
          ao[i + static_cast<std::size_t>(j) * n + static_cast<std::size_t>(a) * nm] = f * z[a];
      }
    }
  }
  return Rcpp::List::create(Rcpp::Named("A") = A, Rcpp::Named("ok") = ok);
}
