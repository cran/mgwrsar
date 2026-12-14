// ============================================================================
// sparse_step.cpp — Boosting update with a sparse step operator
// ============================================================================
// tdsb_mgwr() updates n x n matrices by
//     out = Base + eta * (H - H S),
// where H is the operator of a step: the hat matrix of the step (Base = S,
// recurrence of the composite smoother) or the operator A_k of coefficient k
// (Base = P_k, projection matrix of beta_k). Row i of H has its non-zero
// entries at the neighbours of i only: val(i, j) is the entry of column
// indexG(i, j) (1-based), j = 1..ncol(val). The product H S then costs
// O(n * nnz(H)) = O(n^2 v) operations with v neighbours per row, instead of
// O(n^3) for a dense product. Entries val(i, j) == 0 are skipped.
// OpenMP is optional (MGWRSAR_OPENMP=1 at build time); without it the loop is
// sequential and `nthreads` is ignored.

#include <Rcpp.h>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

// exported by hand in RcppExports_eigen.cpp (DESCRIPTION: notCompileAttributes)
Rcpp::NumericMatrix sparse_step_update_cpp(const Rcpp::NumericMatrix& Base,
                                           const Rcpp::NumericMatrix& val,
                                           const Rcpp::IntegerMatrix& indexG,
                                           const Rcpp::NumericMatrix& S,
                                           double eta,
                                           int nthreads) {
  const int n = S.nrow();
  const int m = val.ncol();
  if (S.ncol() != n || Base.nrow() != n || Base.ncol() != n)
    Rcpp::stop("sparse_step_update_cpp: Base and S must be n x n");
  if (val.nrow() != n || indexG.nrow() != n || indexG.ncol() < m)
    Rcpp::stop("sparse_step_update_cpp: val and indexG must have n rows, indexG at least ncol(val) columns");

  // compressed rows of H: for row i, entries k in [ptr[i], ptr[i + 1])
  const double* v = val.begin();
  const int*    g = indexG.begin();
  const std::size_t gl = static_cast<std::size_t>(indexG.nrow());
  std::vector<std::size_t> ptr(n + 1, 0);
  for (int i = 0; i < n; ++i) {
    std::size_t c = 0;
    for (int j = 0; j < m; ++j) if (v[i + static_cast<std::size_t>(j) * n] != 0.0) ++c;
    ptr[i + 1] = ptr[i] + c;
  }
  std::vector<int> col(ptr[n]);
  std::vector<double> h(ptr[n]);
  for (int i = 0; i < n; ++i) {
    std::size_t k = ptr[i];
    for (int j = 0; j < m; ++j) {
      const double x = v[i + static_cast<std::size_t>(j) * n];
      if (x == 0.0) continue;
      const int s = g[i + static_cast<std::size_t>(j) * gl] - 1;
      if (s < 0 || s >= n) Rcpp::stop("sparse_step_update_cpp: indexG out of range");
      col[k] = s; h[k] = x; ++k;
    }
  }

  // Row i of H S is sum_k h_k S[col_k, ]: rows of S, contiguous in its
  // transpose. The update is done on the transposes (columns of St and Ot are
  // rows of S and out) so that the inner loop is a contiguous axpy that the
  // compiler vectorises; out is transposed back at the end.
  const std::size_t nn = static_cast<std::size_t>(n);
  const double* sp = S.begin();
  const double* bp = Base.begin();
  std::vector<double> St(nn * nn), Ot(nn * nn);
  const int bs = 64;  // blocked transposes
  for (int ib = 0; ib < n; ib += bs)
    for (int jb = 0; jb < n; jb += bs) {
      const int ie = ib + bs < n ? ib + bs : n, je = jb + bs < n ? jb + bs : n;
      for (int jj = jb; jj < je; ++jj)
        for (int ii = ib; ii < ie; ++ii) {
          St[jj + ii * nn] = sp[ii + jj * nn];
          Ot[jj + ii * nn] = bp[ii + jj * nn];
        }
    }

#ifdef _OPENMP
  int nt = nthreads > 0 ? nthreads : 1;
  #pragma omp parallel for schedule(dynamic, 16) num_threads(nt)
#endif
  for (int i = 0; i < n; ++i) {
    double* dst = Ot.data() + static_cast<std::size_t>(i) * nn;   // row i of out
    for (std::size_t k = ptr[i]; k < ptr[i + 1]; ++k) {
      const double a = eta * h[k];
      const double* src = St.data() + static_cast<std::size_t>(col[k]) * nn;  // row col_k of S
      for (std::size_t c = 0; c < nn; ++c) dst[c] -= a * src[c];
      dst[col[k]] += a;                                            // + eta * H
    }
  }
  (void) nthreads;

  Rcpp::NumericMatrix out(n, n);
  double* o = out.begin();
  for (int ib = 0; ib < n; ib += bs)
    for (int jb = 0; jb < n; jb += bs) {
      const int ie = ib + bs < n ? ib + bs : n, je = jb + bs < n ? jb + bs : n;
      for (int ii = ib; ii < ie; ++ii)
        for (int jj = jb; jj < je; ++jj)
          o[ii + jj * nn] = Ot[jj + ii * nn];
    }
  return out;
}

// Dense n x n matrix of a sparse step operator: entry (i, indexG(i, j)) is
// val(i, j), zero elsewhere (the neighbours of a row are distinct).
Rcpp::NumericMatrix sparse_step_dense_cpp(const Rcpp::NumericMatrix& val,
                                          const Rcpp::IntegerMatrix& indexG) {
  const int n = val.nrow();
  const int m = val.ncol();
  if (indexG.nrow() != n || indexG.ncol() < m)
    Rcpp::stop("sparse_step_dense_cpp: val and indexG must have n rows, indexG at least ncol(val) columns");
  const double* v = val.begin();
  const int*    g = indexG.begin();
  Rcpp::NumericMatrix out(n, n);
  double* o = out.begin();
  const std::size_t nn = static_cast<std::size_t>(n);
  for (int j = 0; j < m; ++j)
    for (int i = 0; i < n; ++i) {
      const int s = g[i + static_cast<std::size_t>(j) * nn] - 1;
      if (s < 0 || s >= n) Rcpp::stop("sparse_step_dense_cpp: indexG out of range");
      o[i + static_cast<std::size_t>(s) * nn] = v[i + static_cast<std::size_t>(j) * nn];
    }
  return out;
}
