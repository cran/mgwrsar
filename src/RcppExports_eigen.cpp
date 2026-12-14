// ============================================================================
// RcppExports_eigen.cpp — Export RcppEigen/Rcpp routines for mgwrsar
// ============================================================================

#include "RcppIncludesEigen.h"
using namespace Rcpp;

// ---------------------------------------------------------------------------
// Prototypes of C++ interfaces (defined in mgwrsar.cpp)
// ---------------------------------------------------------------------------

Rcpp::NumericMatrix Proj_C(const Rcpp::NumericMatrix& HH,
                           const Rcpp::NumericMatrix& XX);

Rcpp::NumericMatrix matprod_C(const Rcpp::NumericMatrix& AA,
                              const Rcpp::NumericMatrix& BB);

Rcpp::S4 Sl_C(double llambda,
              const Rcpp::S4& WW,
              bool iinv,
              bool aapprox);

Rcpp::NumericMatrix INST_C(const Rcpp::NumericMatrix& XX,
                           const Rcpp::S4& WW,
                           bool withlambda,
                           double llambda);

Rcpp::NumericVector PhWY_C(const Rcpp::NumericVector& YY,
                           const Rcpp::NumericMatrix& XX,
                           const Rcpp::S4& WW,
                           const Rcpp::NumericVector& Wi);

Rcpp::List QRcpp2_C(const Rcpp::NumericMatrix& AA,
                    const Rcpp::NumericMatrix& bb,
                    const Rcpp::NumericMatrix& cc);

Rcpp::S4 ApproxiW(const Rcpp::S4& WW,
                  double la,
                  int order);

Rcpp::List mod(const Rcpp::NumericVector& YY,
               const Rcpp::NumericMatrix& XX,
               const Rcpp::S4& WW,
               const Rcpp::NumericMatrix& XZZ,
               const Rcpp::NumericVector& YZZ,
               const Rcpp::NumericVector& Wi,
               const std::string& LocalInst,
               bool ismethodB2SLS,
               bool ismethodMGWRSAR_1_kc_0,
               bool SE_);


Rcpp::List knn_stable_sort(const Rcpp::NumericMatrix& dist,
                           const Rcpp::IntegerMatrix& idx);

// defined in local_var.cpp
Rcpp::NumericMatrix local_var_cpp(const Rcpp::NumericMatrix& Wd,
                                  const Rcpp::IntegerMatrix& indexG,
                                  const Rcpp::NumericMatrix& X,
                                  int nthreads);

// defined in ridge_step.cpp
Rcpp::List ridge_ops_cpp(const Rcpp::NumericMatrix& Wd,
                         const Rcpp::IntegerMatrix& indexG,
                         const Rcpp::NumericMatrix& Xa,
                         const Rcpp::NumericVector& pen,
                         int nthreads);
// defined in sparse_step.cpp
Rcpp::NumericMatrix sparse_step_dense_cpp(const Rcpp::NumericMatrix& val,
                                          const Rcpp::IntegerMatrix& indexG);
// defined in ridge_cand.cpp
Rcpp::List ridge_moments_probe_cpp(const Rcpp::NumericMatrix& Wd,
                                   const Rcpp::IntegerMatrix& indexG,
                                   const Rcpp::NumericMatrix& X,
                                   const Rcpp::NumericVector& r,
                                   const Rcpp::NumericMatrix& RZ,
                                   const Rcpp::NumericMatrix& Z,
                                   int nthreads);
Rcpp::List ridge_step_apply_cpp(const Rcpp::NumericMatrix& Wd,
                                const Rcpp::IntegerMatrix& indexG,
                                const Rcpp::NumericMatrix& Xa,
                                const Rcpp::NumericMatrix& R,
                                const Rcpp::NumericVector& pen,
                                int nthreads);
Rcpp::List ridge_moments_multi_cpp(const Rcpp::NumericMatrix& Wd,
                                   const Rcpp::IntegerMatrix& indexG,
                                   const Rcpp::NumericMatrix& X,
                                   const Rcpp::NumericMatrix& R,
                                   int nthreads);
Rcpp::List ridge_cand_multi_cpp(const Rcpp::NumericMatrix& M,
                                const Rcpp::NumericMatrix& B,
                                const Rcpp::LogicalVector& okm,
                                const Rcpp::NumericMatrix& X,
                                const Rcpp::IntegerVector& idx,
                                const Rcpp::NumericVector& pen,
                                int want_beta,
                                int nthreads);
Rcpp::List ridge_moments_cpp(const Rcpp::NumericMatrix& Wd,
                             const Rcpp::IntegerMatrix& indexG,
                             const Rcpp::NumericMatrix& X,
                             const Rcpp::NumericVector& r,
                             const Rcpp::NumericMatrix& S,
                             int nthreads);
Rcpp::List ridge_cand_cpp(const Rcpp::NumericMatrix& M,
                          const Rcpp::NumericMatrix& b,
                          const Rcpp::NumericMatrix& c,
                          const Rcpp::NumericVector& wself,
                          const Rcpp::LogicalVector& okm,
                          const Rcpp::NumericMatrix& X,
                          const Rcpp::IntegerVector& idx,
                          const Rcpp::NumericVector& pen,
                          int nthreads);
// defined in sparse_step.cpp
Rcpp::NumericMatrix sparse_step_update_cpp(const Rcpp::NumericMatrix& Base,
                                           const Rcpp::NumericMatrix& val,
                                           const Rcpp::IntegerMatrix& indexG,
                                           const Rcpp::NumericMatrix& S,
                                           double eta,
                                           int nthreads);
// defined in ridge_step.cpp
Rcpp::List ridge_step_cpp(const Rcpp::NumericMatrix& Wd,
                          const Rcpp::IntegerMatrix& indexG,
                          const Rcpp::NumericMatrix& Xa,
                          const Rcpp::NumericMatrix& Xi,
                          const Rcpp::NumericVector& r,
                          const Rcpp::NumericVector& pen,
                          int nthreads);

Rcpp::List compute_DS_DT_cpp(
    const Rcpp::NumericMatrix& coords,
    const Rcpp::NumericVector& Time,
    const Rcpp::IntegerMatrix& indexG,
    bool cyclic,
    double cycling
);

// ---------------------------------------------------------------------------
// C Wrappers (SEXP) corresponding to .Call() calls generated by RcppExports.R
// ---------------------------------------------------------------------------

extern "C" {

  // Proj_C
  RcppExport SEXP _mgwrsar_Proj_C(SEXP HHSEXP, SEXP XXSEXP) {
    BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type HH(HHSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type XX(XXSEXP);
    rcpp_result_gen = Rcpp::wrap(Proj_C(HH, XX));
    return rcpp_result_gen;
    END_RCPP
  }

  // matprod_C
  RcppExport SEXP _mgwrsar_matprod_C(SEXP AASEXP, SEXP BBSEXP) {
    BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type AA(AASEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type BB(BBSEXP);
    rcpp_result_gen = Rcpp::wrap(matprod_C(AA, BB));
    return rcpp_result_gen;
    END_RCPP
  }

  // Sl_C
  RcppExport SEXP _mgwrsar_Sl_C(SEXP llambdaSEXP, SEXP WWSEXP,
                                SEXP iinvSEXP, SEXP aapproxSEXP) {
    BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;
    Rcpp::traits::input_parameter< double >::type llambda(llambdaSEXP);
    Rcpp::traits::input_parameter< const Rcpp::S4& >::type WW(WWSEXP);
    Rcpp::traits::input_parameter< bool >::type iinv(iinvSEXP);
    Rcpp::traits::input_parameter< bool >::type aapprox(aapproxSEXP);
    rcpp_result_gen = Rcpp::wrap(Sl_C(llambda, WW, iinv, aapprox));
    return rcpp_result_gen;
    END_RCPP
  }

  // INST_C
  RcppExport SEXP _mgwrsar_INST_C(SEXP XXSEXP, SEXP WWSEXP,
                                  SEXP withlambdaSEXP, SEXP llambdaSEXP) {
    BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type XX(XXSEXP);
    Rcpp::traits::input_parameter< const Rcpp::S4& >::type WW(WWSEXP);
    Rcpp::traits::input_parameter< bool >::type withlambda(withlambdaSEXP);
    Rcpp::traits::input_parameter< double >::type llambda(llambdaSEXP);
    rcpp_result_gen = Rcpp::wrap(
      INST_C(XX, WW, withlambda, llambda)
    );
    return rcpp_result_gen;
    END_RCPP
  }

  // PhWY_C
  RcppExport SEXP _mgwrsar_PhWY_C(SEXP YYSEXP, SEXP XXSEXP,
                                  SEXP WWSEXP, SEXP WiSEXP) {
    BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;
    Rcpp::traits::input_parameter< const Rcpp::NumericVector& >::type YY(YYSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type XX(XXSEXP);
    Rcpp::traits::input_parameter< const Rcpp::S4& >::type WW(WWSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericVector& >::type Wi(WiSEXP);
    rcpp_result_gen = Rcpp::wrap(
      PhWY_C(YY, XX, WW, Wi)
    );
    return rcpp_result_gen;
    END_RCPP
  }

  // QRcpp2_C
  RcppExport SEXP _mgwrsar_QRcpp2_C(SEXP AASEXP, SEXP bbSEXP, SEXP ccSEXP) {
    BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type AA(AASEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type bb(bbSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type cc(ccSEXP);
    rcpp_result_gen = Rcpp::wrap(
      QRcpp2_C(AA, bb, cc)
    );
    return rcpp_result_gen;
    END_RCPP
  }

  // ApproxiW
  RcppExport SEXP _mgwrsar_ApproxiW(SEXP WWSEXP, SEXP laSEXP, SEXP orderSEXP) {
    BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;
    Rcpp::traits::input_parameter< const Rcpp::S4& >::type WW(WWSEXP);
    Rcpp::traits::input_parameter< double >::type la(laSEXP);
    Rcpp::traits::input_parameter< int >::type order(orderSEXP);
    rcpp_result_gen = Rcpp::wrap(
      ApproxiW(WW, la, order)
    );
    return rcpp_result_gen;
    END_RCPP
  }

  // mod
  RcppExport SEXP _mgwrsar_mod(SEXP YYSEXP, SEXP XXSEXP, SEXP WWSEXP,
                               SEXP XZZSEXP, SEXP YZZSEXP, SEXP WiSEXP,
                               SEXP LocalInstSEXP,
                               SEXP ismethodB2SLSSEXP,
                               SEXP ismethodMGWRSAR_1_kc_0SEXP,
                               SEXP SE_SEXP) {
    BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;
    Rcpp::traits::input_parameter< const Rcpp::NumericVector& >::type YY(YYSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type XX(XXSEXP);
    Rcpp::traits::input_parameter< const Rcpp::S4& >::type WW(WWSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type XZZ(XZZSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericVector& >::type YZZ(YZZSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericVector& >::type Wi(WiSEXP);
    Rcpp::traits::input_parameter< const std::string& >::type LocalInst(LocalInstSEXP);
    Rcpp::traits::input_parameter< bool >::type ismethodB2SLS(ismethodB2SLSSEXP);
    Rcpp::traits::input_parameter< bool >::type ismethodMGWRSAR_1_kc_0(ismethodMGWRSAR_1_kc_0SEXP);
    Rcpp::traits::input_parameter< bool >::type SE_(SE_SEXP);
    rcpp_result_gen = Rcpp::wrap(
      mod(YY, XX, WW, XZZ, YZZ, Wi,
          LocalInst, ismethodB2SLS, ismethodMGWRSAR_1_kc_0, SE_)
    );
    return rcpp_result_gen;
    END_RCPP
  }


  // knn_stable_sort
  RcppExport SEXP _mgwrsar_knn_stable_sort(SEXP distSEXP,
                                           SEXP idxSEXP) {
    BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type dist(distSEXP);
    Rcpp::traits::input_parameter< const Rcpp::IntegerMatrix& >::type idx(idxSEXP);
    rcpp_result_gen = Rcpp::wrap(
      knn_stable_sort(dist, idx)
    );
    return rcpp_result_gen;
    END_RCPP
  }

  // compute_DS_DT_cpp
  RcppExport SEXP _mgwrsar_compute_DS_DT_cpp(SEXP coordsSEXP,
                                             SEXP TimeSEXP,
                                             SEXP indexGSEXP,
                                             SEXP cyclicSEXP,
                                             SEXP cyclingSEXP) {
    BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;

    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type coords(coordsSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericVector& >::type Time(TimeSEXP);
    Rcpp::traits::input_parameter< const Rcpp::IntegerMatrix& >::type indexG(indexGSEXP);
    Rcpp::traits::input_parameter< bool >::type cyclic(cyclicSEXP);
    Rcpp::traits::input_parameter< double >::type cycling(cyclingSEXP);

    rcpp_result_gen = Rcpp::wrap(
      compute_DS_DT_cpp(coords, Time, indexG, cyclic, cycling)
    );

    return rcpp_result_gen;
    END_RCPP
  }

  // local_var_cpp
  RcppExport SEXP _mgwrsar_local_var_cpp(SEXP WdSEXP,
                                         SEXP indexGSEXP,
                                         SEXP XSEXP,
                                         SEXP nthreadsSEXP) {
    BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;

    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type Wd(WdSEXP);
    Rcpp::traits::input_parameter< const Rcpp::IntegerMatrix& >::type indexG(indexGSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type X(XSEXP);
    Rcpp::traits::input_parameter< int >::type nthreads(nthreadsSEXP);

    rcpp_result_gen = Rcpp::wrap(
      local_var_cpp(Wd, indexG, X, nthreads)
    );

    return rcpp_result_gen;
    END_RCPP
  }

  // ridge_ops_cpp
  RcppExport SEXP _mgwrsar_ridge_ops_cpp(SEXP WdSEXP,
                                         SEXP indexGSEXP,
                                         SEXP XaSEXP,
                                         SEXP penSEXP,
                                         SEXP nthreadsSEXP) {
    BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;

    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type Wd(WdSEXP);
    Rcpp::traits::input_parameter< const Rcpp::IntegerMatrix& >::type indexG(indexGSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type Xa(XaSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericVector& >::type pen(penSEXP);
    Rcpp::traits::input_parameter< int >::type nthreads(nthreadsSEXP);

    rcpp_result_gen = Rcpp::wrap(
      ridge_ops_cpp(Wd, indexG, Xa, pen, nthreads)
    );

    return rcpp_result_gen;
    END_RCPP
  }

  // sparse_step_update_cpp
  RcppExport SEXP _mgwrsar_sparse_step_update_cpp(SEXP BaseSEXP,
                                                  SEXP valSEXP,
                                                  SEXP indexGSEXP,
                                                  SEXP SSEXP,
                                                  SEXP etaSEXP,
                                                  SEXP nthreadsSEXP) {
    BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;

    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type Base(BaseSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type val(valSEXP);
    Rcpp::traits::input_parameter< const Rcpp::IntegerMatrix& >::type indexG(indexGSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type S(SSEXP);
    Rcpp::traits::input_parameter< double >::type eta(etaSEXP);
    Rcpp::traits::input_parameter< int >::type nthreads(nthreadsSEXP);

    rcpp_result_gen = Rcpp::wrap(
      sparse_step_update_cpp(Base, val, indexG, S, eta, nthreads)
    );

    return rcpp_result_gen;
    END_RCPP
  }

  // ridge_step_cpp
  RcppExport SEXP _mgwrsar_ridge_step_cpp(SEXP WdSEXP,
                                          SEXP indexGSEXP,
                                          SEXP XaSEXP,
                                          SEXP XiSEXP,
                                          SEXP rSEXP,
                                          SEXP penSEXP,
                                          SEXP nthreadsSEXP) {
    BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;

    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type Wd(WdSEXP);
    Rcpp::traits::input_parameter< const Rcpp::IntegerMatrix& >::type indexG(indexGSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type Xa(XaSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type Xi(XiSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericVector& >::type r(rSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericVector& >::type pen(penSEXP);
    Rcpp::traits::input_parameter< int >::type nthreads(nthreadsSEXP);

    rcpp_result_gen = Rcpp::wrap(
      ridge_step_cpp(Wd, indexG, Xa, Xi, r, pen, nthreads)
    );

    return rcpp_result_gen;
    END_RCPP
  }

  // sparse_step_dense_cpp
  RcppExport SEXP _mgwrsar_sparse_step_dense_cpp(SEXP valSEXP,
                                                 SEXP indexGSEXP) {
    BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;

    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type val(valSEXP);
    Rcpp::traits::input_parameter< const Rcpp::IntegerMatrix& >::type indexG(indexGSEXP);

    rcpp_result_gen = Rcpp::wrap(
      sparse_step_dense_cpp(val, indexG)
    );

    return rcpp_result_gen;
    END_RCPP
  }

  // ridge_moments_probe_cpp
  RcppExport SEXP _mgwrsar_ridge_moments_probe_cpp(SEXP WdSEXP,
                                                   SEXP indexGSEXP,
                                                   SEXP XSEXP,
                                                   SEXP rSEXP,
                                                   SEXP RZSEXP,
                                                   SEXP ZSEXP,
                                                   SEXP nthreadsSEXP) {
    BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;

    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type Wd(WdSEXP);
    Rcpp::traits::input_parameter< const Rcpp::IntegerMatrix& >::type indexG(indexGSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type X(XSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericVector& >::type r(rSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type RZ(RZSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type Z(ZSEXP);
    Rcpp::traits::input_parameter< int >::type nthreads(nthreadsSEXP);

    rcpp_result_gen = Rcpp::wrap(
      ridge_moments_probe_cpp(Wd, indexG, X, r, RZ, Z, nthreads)
    );

    return rcpp_result_gen;
    END_RCPP
  }

  // ridge_step_apply_cpp
  RcppExport SEXP _mgwrsar_ridge_step_apply_cpp(SEXP WdSEXP,
                                                SEXP indexGSEXP,
                                                SEXP XaSEXP,
                                                SEXP RSEXP,
                                                SEXP penSEXP,
                                                SEXP nthreadsSEXP) {
    BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;

    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type Wd(WdSEXP);
    Rcpp::traits::input_parameter< const Rcpp::IntegerMatrix& >::type indexG(indexGSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type Xa(XaSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type R(RSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericVector& >::type pen(penSEXP);
    Rcpp::traits::input_parameter< int >::type nthreads(nthreadsSEXP);

    rcpp_result_gen = Rcpp::wrap(
      ridge_step_apply_cpp(Wd, indexG, Xa, R, pen, nthreads)
    );

    return rcpp_result_gen;
    END_RCPP
  }

  // ridge_moments_multi_cpp
  RcppExport SEXP _mgwrsar_ridge_moments_multi_cpp(SEXP WdSEXP,
                                                   SEXP indexGSEXP,
                                                   SEXP XSEXP,
                                                   SEXP RSEXP,
                                                   SEXP nthreadsSEXP) {
    BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;

    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type Wd(WdSEXP);
    Rcpp::traits::input_parameter< const Rcpp::IntegerMatrix& >::type indexG(indexGSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type X(XSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type R(RSEXP);
    Rcpp::traits::input_parameter< int >::type nthreads(nthreadsSEXP);

    rcpp_result_gen = Rcpp::wrap(
      ridge_moments_multi_cpp(Wd, indexG, X, R, nthreads)
    );

    return rcpp_result_gen;
    END_RCPP
  }

  // ridge_cand_multi_cpp
  RcppExport SEXP _mgwrsar_ridge_cand_multi_cpp(SEXP MSEXP,
                                                SEXP BSEXP,
                                                SEXP okmSEXP,
                                                SEXP XSEXP,
                                                SEXP idxSEXP,
                                                SEXP penSEXP,
                                                SEXP want_betaSEXP,
                                                SEXP nthreadsSEXP) {
    BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;

    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type M(MSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type B(BSEXP);
    Rcpp::traits::input_parameter< const Rcpp::LogicalVector& >::type okm(okmSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type X(XSEXP);
    Rcpp::traits::input_parameter< const Rcpp::IntegerVector& >::type idx(idxSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericVector& >::type pen(penSEXP);
    Rcpp::traits::input_parameter< int >::type want_beta(want_betaSEXP);
    Rcpp::traits::input_parameter< int >::type nthreads(nthreadsSEXP);

    rcpp_result_gen = Rcpp::wrap(
      ridge_cand_multi_cpp(M, B, okm, X, idx, pen, want_beta, nthreads)
    );

    return rcpp_result_gen;
    END_RCPP
  }

  // ridge_moments_cpp
  RcppExport SEXP _mgwrsar_ridge_moments_cpp(SEXP WdSEXP,
                                             SEXP indexGSEXP,
                                             SEXP XSEXP,
                                             SEXP rSEXP,
                                             SEXP SSEXP,
                                             SEXP nthreadsSEXP) {
    BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;

    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type Wd(WdSEXP);
    Rcpp::traits::input_parameter< const Rcpp::IntegerMatrix& >::type indexG(indexGSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type X(XSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericVector& >::type r(rSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type S(SSEXP);
    Rcpp::traits::input_parameter< int >::type nthreads(nthreadsSEXP);

    rcpp_result_gen = Rcpp::wrap(
      ridge_moments_cpp(Wd, indexG, X, r, S, nthreads)
    );

    return rcpp_result_gen;
    END_RCPP
  }

  // ridge_cand_cpp
  RcppExport SEXP _mgwrsar_ridge_cand_cpp(SEXP MSEXP,
                                          SEXP bSEXP,
                                          SEXP cSEXP,
                                          SEXP wselfSEXP,
                                          SEXP okmSEXP,
                                          SEXP XSEXP,
                                          SEXP idxSEXP,
                                          SEXP penSEXP,
                                          SEXP nthreadsSEXP) {
    BEGIN_RCPP
    Rcpp::RObject rcpp_result_gen;
    Rcpp::RNGScope rcpp_rngScope_gen;

    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type M(MSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type b(bSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type c(cSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericVector& >::type wself(wselfSEXP);
    Rcpp::traits::input_parameter< const Rcpp::LogicalVector& >::type okm(okmSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericMatrix& >::type X(XSEXP);
    Rcpp::traits::input_parameter< const Rcpp::IntegerVector& >::type idx(idxSEXP);
    Rcpp::traits::input_parameter< const Rcpp::NumericVector& >::type pen(penSEXP);
    Rcpp::traits::input_parameter< int >::type nthreads(nthreadsSEXP);

    rcpp_result_gen = Rcpp::wrap(
      ridge_cand_cpp(M, b, c, wself, okm, X, idx, pen, nthreads)
    );

    return rcpp_result_gen;
    END_RCPP
  }

} // extern "C"
