NEWS/ChangeLog
-----------------------------
# mgwrsar 1.5.1 (2026-12-11)

Released on CRAN.

## New features

- **Top-down scale boosting: `tdsb_mgwr()`.** Multiscale GWR without backfitting. The residual is fitted by a multivariate GWR whose common bandwidth decreases along a grid, and an AICc test decides at each bandwidth which coefficients keep being refined, so that each coefficient stops at its own scale. Purely spatial model, all coefficients varying, adaptive or fixed kernel. The options are in `control_tds`:
  - Descent. The grid has `nns = 20` bandwidths and the descent is repeated `ncycles = 2` times, each cycle restarting from the largest bandwidth. `boost_order` sets the learning rate from a target order of the smoother (default: order 6; `Inf` gives the learning rate 1). Slot `H` holds, for each coefficient, the smallest bandwidth at which it was updated, slot `HM` the weight of the change brought to each coefficient at each bandwidth, and `attr(m@HM, "boost_order")` the order and rate used. On 20 real data sets (out-of-sample errors over the splits of the accompanying article) the accuracy is the same with 20, 30 or 60 bandwidths (geometric mean of the RMSE ratios to 30: 0.999 and 1.002) for about 0.7 and 1.95 times the computing time of 30; on the simulated multiscale design the error of the coefficients is about 1 % higher with 20 than with 30.
  - Ridge learner, `ridge = lambda` (default 0.2; 0 gives the unpenalised local regressions of the GWR engine). Each step fits the residual by local ridge regressions, `(X'W_iX + lambda D)^{-1} X'W_i e`, with normalised weights and `D` the global variances of the covariates (zero for the intercept); the increment is shrunk, hence towards the state reached at the larger bandwidths. It protects the joint local regressions against covariates that are collinear or nearly constant within a neighbourhood, where the unpenalised step lets coefficients compensate each other (out-of-sample errors dominated by a few locations on real data); on designs with independent covariates the estimates are almost unchanged. Hat matrix, trace, AICc and local stopping remain exact.
  - Kernels. Adaptive (default) or fixed (`control = list(adaptive = FALSE)`), gaussian included. With a fixed kernel the grid is built in numbers of neighbours and converted into distances as in `TDS_MGWR()` (quantile v / (n - 1) of the distances between locations); compact kernels are truncated exactly at the bandwidth, the gaussian kernel keeps every neighbour unless `trunc_gauss = c` truncates at c times the bandwidth. The returned `H`, `V` and local bandwidths are then distances (nominal numbers of neighbours in `attr(H, "nominal")`).
  - Standard errors, `get_se = TRUE` (off by default): exact local standard errors. The coefficient-specific projection matrices `P_k` (`beta_k = P_k y`) are updated along the descent, `P_k <- P_k + eta M_k A_k (I - S)`, `A_k` being the operator of the step for coefficient `k` and `M_k` its local freezing mask; slot `sev` holds `sigma * sqrt(rowSums(P_k^2))` with `sigma^2 = RSS / (n - tr(S))`, and `attr(m@sev, "check")` the exactness checks (`sum_k diag(x_k) P_k = S`, `P_k y = beta_k`). K more n x n matrices in memory; the estimates are unchanged.
  - Exact computation and speed. The operator of each step is kept sparse (its non-zero entries are at the neighbours of each location): the traces and diagonals of the candidate states cost O(n v), and the products of the hat-matrix recurrence use a native sparse routine for the steps with at most `sparse_ratio * n` neighbours, a dense BLAS product above (default 0.03 when R is linked to an optimised BLAS, 0.25 otherwise). With the ridge learner the candidate fits of a bandwidth read their criterion from local cross-products computed once for all the coefficients, and only the retained fit is computed in full (`fast_cand = FALSE` restores the full fits). With `ncore > 1` the native routines run on `ncore` threads (package built with `MGWRSAR_OPENMP=1`) and the dense products on the threads of the BLAS; with `ridge = 0` the candidate fits run in forked processes (unix). `threads` ("auto", default) leaves the threads off when R is linked to Apple Accelerate, whose dense product does not gain from them (`TRUE` or `FALSE` force the choice). None of these options changes the results beyond rounding. Measured at n = 4000 with two cycles: 19 s on one thread (Apple Accelerate), 43 s on 8 threads (OpenBLAS, Xeon E5-2637 v3).
  - Large samples. Probe mode, `probes` (default: used from `probe_n = 10000` observations when the options allow it; `FALSE` never, `TRUE` or a number of probes always, 30 by default): the n x n hat matrix is not formed, the residuals of random sign vectors follow the boosting and give an estimate of the trace of the hat matrix, hence of the criterion (Hutchinson's estimator). A step costs O(n v K) per probe and the memory O(n) per probe. The results are close to the exact ones, not identical, and reproducible for a given `probe_seed`; `Shat` and `TS` are empty. With `get_se` the standard errors are estimated by replaying the retained path on `probes_se = 200` probes (relative error about 5 % at each location, whatever n). It requires the ridge learner, no `blocksize`, no local freezing, and `global_crit` "aicc" or "gcv". At n = 4000 (two cycles, one thread, Apple Accelerate): 6.2 s with 30 probes against 18.5 s exact, 20.2 s against 60.5 s with standard errors; on six real data sets of 4000 observations (3 splits, 2 probe seeds) the out-of-sample RMSE is 1.003 times that of the exact computation and the fit is 1.9 (K = 14) to 2.8 (K = 4) times faster. Alternatively, `blocksize` applies the hat-matrix recurrence to the diagonal blocks of a quadtree partition (approximate trace and AICc).
  - Further options, off by default. `local_freeze = f`, local freezing during the descent: at each step, for each active coefficient and each location, the increment is applied only if it lowers the localized AICc over the `f * n` nearest neighbours; a location refused at one bandwidth is offered the increment again at the next one. The step stays linear and the hat matrix exact; it requires the ridge learner, and the smallest bandwidth at which each coefficient was updated, location by location, is in `attr(m@HM, "local_freeze")$H_local`. `global_crit` ("aicc", default, "loocv" or "gcv": leave-one-out error and generalized cross-validation from the exact diagonal or trace of the boosting operator), `freeze_crit` ("aicc", default, or "loocv", for the local freezing) and `freeze_cycles` (cycles in which the local freezing applies).
- **`tdsb_gwr()`, now exported:** top-down scale boosting of a GWR with a single spatially varying coefficient (one covariate without intercept, or the intercept alone). Called directly, it builds its grid of bandwidths (`control_tds$nns`, `control_tds$minv`; numbers of neighbours for an adaptive kernel, converted into median distances for a fixed kernel, as in `TDS_MGWR()`), its working residual and a syntactic name for the intercept; its use as the second stage of `Model = 'atds_mgwr'` is unchanged. `control_tds$boost_order` (off by default) sets the learning rate of the descent from a target order `p` of the smoother, `eta = 1 - rho^p`, where `rho` is the mean ratio of two successive bandwidths of the grid: with `eta < 1` the bias left at low frequencies decays as the power `p` of the frequency, whatever the number of bandwidths. A vector of orders runs one descent per order and returns the smallest AICc; slot `V` then carries the attributes `order`, `eta` and `order_AICc`.
- **Names.** `tdsb_mgwr()` and `tdsb_gwr()` are the new names of `atds_mgwr_fb()` and `atds_gwr()`, for top-down scale boosting: `tdsb_mgwr()` no longer starts from the `tds_mgwr` solution and involves no backfitting, and `tdsb_gwr()` is its counterpart for a single coefficient. The former names are kept as aliases, so that existing scripts run unchanged. The slot `Model` of the fitted objects is now `'tdsb_gwr'` (formerly `'atds_gwr'`) and `TDS_MGWR(Model = 'tdsb_gwr')` is the documented value; `Model = 'atds_gwr'` is still accepted and mapped to the new name, and `predict()` and `summary()` treat objects carrying the former name as before. `'atds_mgwr'`, the two-stage estimator with backfitting, is unchanged.
- **Defaults of `tdsb_mgwr()` during development.** Results obtained with earlier development snapshots are recovered with `control_tds$ridge = 0` (snapshots without the ridge learner), `control_tds$nns = 30` (former grid) and `control_tds$boost_order = Inf` (learning rate 1 of the first implementation).
- **Documentation.** New vignette *Multiscale GWR by top-down scale boosting with tdsb_mgwr()* (estimation, prediction, global stop and local freezing, main options), hosted online like the other long vignettes, and `citation("mgwrsar")` now lists Geniaux and Martinez (2026).
- **`predict()` for the multiscale models** (`tds_mgwr`, `atds_mgwr`, `tds_mgtwr`, `tdsb_gwr()`, `tdsb_mgwr()`): the default is now `method_pred = 'model'`, each coefficient being extrapolated with the kernel of the model at its own bandwidth (slot `H`). The former default was redirected to `'tWtp_model'`, which fails on these models, so that a call without `method_pred` ended in an error.
- **Dependencies.** `mapview` is no longer imported: it was not used, and it accounted for about half of the loading time of the package. The vignette on the speed of `tdsb_mgwr()` is now precomputed (its source is `vignettes/Speeding-up-multiscale-GWR-by-boosting.Rmd.orig`), so that building it does not refit the models.

## Bug fixes

- Subset of target points (`control$TP` different from `1:n`) in `MGWRSAR()` and `search_bandwidths()`. Nothing changes when all locations are target points. With target points the local coefficients are estimated at the target points and interpolated at the other locations, and the criteria of that fit were wrong:
  - trace of the smoother: the leverages of the global OLS fit were added to the trace summed over the target points and the total was then multiplied by `n / length(TP)` (since 1.1). `@tS`, `@edf`, `@AIC`, `@AICc` and `@BIC` now use the trace of the smoother actually fitted: the part of the target points plus, for the other locations, the trace of the rows `x_j' sum_i w_ji A_i` of the interpolated coefficients (`A_i` the local solver of target point `i`). It is computed for every model of `MGWRSAR()`, with the convention each engine already has with all locations (smoother of the local part for the mixed models and the SAR variants); `@AICctp` uses the residuals and the trace of the target points alone. The former values penalised too much, the more so with few target points, and `search_bandwidths()` selected bandwidths too large.
  - `Model = "GWR_glm"` (binomial): the trace was zero with target points, so `@AICc` carried no penalty and the smallest bandwidth was always selected. The local likelihood fits now return the terms needed for the trace above.
  - hat matrix (`get_s = TRUE`): the rows of the locations that are not target points did not reproduce their fitted values. They are now the rows of the interpolated coefficients (GWR, mixed models and SAR variants; local part for the mixed models).
  - criterion `"CV"`: the score averaged the residuals of all observations, which are leave-one-out at the target points only (elsewhere the coefficients are interpolated from fits that contain the observation), and selected bandwidths far too small. With target points `"CV"` is now the leave-one-out RMSE over the target points (the same as `"CVtp"`), as is the slot `@CV`.
  - grid of `search_bandwidths()` (`n_rounds > 0`): its upper end, evaluated as the global model, failed with target points and was scored `NA`. `MGWRSAR(Model = "OLS")` now accepts target points.
  - mixed models (`"MGWR"` and the mixed SAR variants) stopped with an index error; they now return the constant coefficients estimated from the target points and the local coefficients interpolated at the other locations.
- `search_bandwidths()`, grid (`n_rounds > 0`) with `criterion = "CV"` or `"CVtp"`: the grid scored in-sample fits (the leave-one-out mode was only set in the golden search), so the smallest bandwidth of the grid was always selected, with or without target points. The grid now uses leave-one-out fits, the global model at its upper end is scored by its leave-one-out residuals `e_i / (1 - h_i)`, and the refined bandwidth is compared with the grid on the same score.
- Tests: `tests/testthat/test-tp_criteria_oracle.R` compares these criteria and the hat matrix with references computed by hand (explicit smoother matrix, sensitivities of the fitted values, leave-one-out by weighted least squares).

# mgwrsar 1.4.4 (2026-10-28)

Released on CRAN.

## Bug fixes

- Local standard errors (`@sev`) of `MGWRSAR()` (GWR, mixed GWR, SAR variants) and of `TDS_MGWR()` without `get_AIC` now use the variance of the local smoother with a local residual variance. They ignored the effective local sample size of the normalised kernel weights, and the fixed part of the residual in mixed models, so that they were too small (2.8 to 4.5 times on a 2,667-observation `tds_mgtwr` fit). t-values, p-values and significance maps change. Affected: all previous versions. Coefficients, fitted values, hat matrices, AICc and the standard errors of `TDS_MGWR(get_AIC = TRUE)` are unchanged.
- `predict(method_pred = "TP")` now uses the control of the training call (kernel type, adaptive bandwidth, `W`), and for a mixed model (`Model = "MGWR"`) keeps the fixed coefficients and re-estimates the varying ones on the partial residual. Affected: 1.3.1 to 1.4.3, where the defaults were used instead, and every earlier version for mixed models.
- New tests compare every prediction mode and the local standard errors with references computed by hand.

# mgwrsar 1.4.3 (2026-10-27)

Not released on CRAN.

## Changed behaviour

- `TDS_MGWR()` returns the terminal sweep of the backfitting, as MGWR backfitting does, instead of the sweep with the smallest in-sample RMSE (1.3.1 to 1.4.2). `control_tds$retained_state = "best"` restores the former behaviour.
- `TDS_MGWR()`: after the search, the coefficients are refitted at fixed bandwidths until convergence (`control_tds$polish`, default 3 sweeps; 0 disables it).
- `TDS_MGWR()`: the safeguard against saturated candidate fits is a unitless ratio of residual variances (`control_tds$saturation_ratio`, default `exp(-2)`), with counts in the new slot `saturation`. Up to 1.4.2 it depended on the unit of the response and on `get_AIC`.
- `TDS_MGWR()`: the importance-driven update order uses the standard deviation of `beta_k x_k` and no longer depends on the units or the level of the covariates (up to 1.4.2 it did). The path of the descent may change.
- `predict()` for `tds_mgwr` / `tds_mgtwr`: a target with very small prediction weights no longer gets a non-finite prediction, and a target without any positive weight takes the coefficient of its nearest training point, with a warning.
- New levers of `control_tds`: `ordering = "random"`, besides `"cyclic"` and the default `"Importance"`; `importance_order` (default `"decreasing"`); `update_last` (default `NULL`, no covariate forced last).

# mgwrsar 1.4.2 (2026-10-06)

Not released on CRAN.

## Bug fixes

- `TDS_MGWR()` with pinned bandwidths, an adaptive kernel and `NN < n`: a coefficient pinned at the global value is fitted as a global component, as `predict()` assumes. Affected: 1.4.1.
- `TDS_MGWR(control = list(SE = TRUE))`: `@sev` and `@edf_k` are those of the returned sweep, not of the last one. Affected: 1.4.1 (relative errors up to about 18%).
- `search_bandwidths()` no longer discards the true minimum of a grid round, which could return a worse local minimum. Affected: 1.4.1. The AICc of a saturated binomial GWR is now `Inf`.

# mgwrsar 1.4.1 (2026-10-01)

Released on CRAN.

## New features

- New `gtwr_HWB2010()`: the GTWR of Huang, Wu and Barry (2010) with its `(h_ST, tau)` parameterisation, and converters `bw_hwb2gdt()`, `bw_gdt2hwb()` and `as_gtwr()`.
- `summary()` gains `fdr_method = "spatial_BY"`, a Benjamini-Yekutieli correction calibrated on the bandwidth.
- New `control_tds` levers: per-coefficient and per-axis pinned bandwidths (`H`, `Ht`, now working for `Type = 'GDT'`), a grid in distances (`V_dist`), a floor of the spatial grid for panel data (`panel_floor`) and `TRUEBETA` for simulations.

## Performance

- Native engines for GWR, mixed GWR and MGWR, native kernel weights, a session cache of weight matrices and truncated compact kernels: `TDS_MGWR()` is about 4 to 5 times faster than in 1.3.2 and `search_bandwidths()` about 1.5 to 2 times, with unchanged results.
- SMUT is no longer imported; dense products use Eigen or the BLAS of R (`options(mgwrsar.matprod = )`).

## Bug fixes and robustness

- The AICc is `Inf` for a saturated fit, which previous versions rewarded with a penalty of the wrong sign.
- Local systems are solved by a column-pivoted QR: nearly singular designs, constant or collinear predictors and isolated points no longer give non-finite coefficients or leverages outside [0, 1].
- `TDS_MGWR()`: after a sweep that raises the RMSE the descent continues from that sweep; 1.3.2 restarted from an inconsistent state that froze the descent.
- The random number generator of the session is restored on exit by `MGWRSAR()`, `search_bandwidths()`, `TDS_MGWR()` and the other functions that draw internally. Affected: previous versions.
- `search_bandwidths()` no longer closes every connection of the session, and its golden-section refinement can no longer loop forever.
- Explicit errors replace index or dimension errors for invalid inputs (unknown model, kernel or criterion, missing values, invalid bandwidths, `W` or `fixed_vars`).
- `fitted()` is exported for `mgwrsar` objects; vignettes and `citation()` render correctly; new adversarial test campaign.

# mgwrsar 1.3.2 (2026-03-02)

Released on CRAN.

## TDS algorithms

- Introducing `tds_mgtwr` model for Multiscale GTWR with additive or multiplicative (cyclic or acyclic) spatio-temporal kernels.
- Importance-driven update schedule that prioritizes covariates according to their current scale-normalized contribution to the fitted signal.
- Fixed several edge cases in `TDS_MGWR()`.

## Control-parameter safety

- Added stronger guards on neighborhood and search controls.
- `NN` is now capped to `n` in both `MGWRSAR()` and `TDS_MGWR()` to avoid invalid k-NN requests.
- In `TDS_MGWR()`, `control_tds$nns` is now capped to `min(round(n/8), round(maxit/2))`; if a user-provided value is too large, it is truncated with a warning.

## Parallel search reliability

- Improved stability of parallel bandwidth-search workflows (foreach-based execution), with safer fallback behavior.

## Testing and maintenance

- Added/extended tests for MGTWR/TDS-related scenarios.

# mgwrsar 1.3.1 (2026-01-21)

Released on CRAN.

## Major performance improvements

- Complete rewrite of the local fitting engine using RcppArmadillo (pivotal QR + banded optimizations).
  This substantially accelerates GWR, mixed-GWR and MGWR estimations, with average speed-ups of ×4 and memory usage reduced by 30–50%.

## New bandwidth selection engine

- New function search_bandwidth(), a unified wrapper for 1D (space) and 2D (space and time) bandwidth optimisation.
  It supports multi-round grid refinement, integrates golden-section search, and relies on forking for parallel evaluation.

## Visualisation

- New interactive plot methods based on plotly, allowing dynamic exploration of local coefficients, bandwidth paths, and model diagnostics.

## TDS algorithms

- Significant improvements to tds_mgwr and tds_mgtwr models:
- smoother and more stable AICc-based decisions during bandwidth boosting,
- refined sequential optimisation for spatial and spatio-temporal kernels,
- improved handling of edge cases and isolated observations,
- new internal diagnostics for convergence monitoring.

## Improved handling of isolated points

- Better detection and fallback to OLS for observations receiving zero weight under non-adaptive kernels—avoiding silent numerical instabilities.

## Parallelisation robustness

- More reliable parallel execution:
- cleanup on interruptions,
- fallback to sequential execution when requested.

## Predictive methods

- More stable predict_mgwrsar() logic with safer handling of model@mycall$control, avoiding previous errors when called immediately after bandwidth optimisation.

## Improved numerical stability

- Several fixes related to:
- QR pivoting in local regressions,
- normalization of kernel weights,
- avoidance of underflow in Gaussian kernels for very small bandwidths.

## Cross-platform build stability

- Fixes ensuring compatibility on macOS ARM, Linux (GCC ≥12), and Windows Rtools; better BLAS thread control (OPENBLAS, MKL, VECLIB).

## Reproducibility across platforms

- Adoption of the L’Ecuyer–CMRG random number generator with inversion-based normal deviates, ensuring bitwise-stable stochastic behaviour across all platforms and parallel backends.

# mgwrsar 1.2 (2025-06-24)

Not released on CRAN.

* Introducing tds_mgtwr model allowing to estimate spatio-temporal multiscale GWR (MGTWR)
* Introducing golden_search_2d_bandwidth for automatic bandwidth selection with spatio-temporal GWR (GTWR)

# mgwrsar 1.1 (2024-12-24)

Released on CRAN.
* Introducing top-down scale/multiscale GWR (tds_mgwr), adaptive top-down scale/multiscale GWR (atds_mgwr) and regular multiscale GWR (multiscale_gwr)
* Introducing generalized GWR for binomial (bionomial and quasibinomial families).
* Introducing GAM/GWR with gradient descent boosting.
* Improving kernels for spatio-temporal GWR to introduce seasonnality (GDT)
* Removing unused experimental General kernel Product functions (GDX,GDC)
* Correcting a bug for MGWRSAR_x_x_x models with spatial autocorrelation when SE=TRUE.
* Correcting a bug for GWR model with a single explanatory variable when doMC=TRUE.
* Correcting a bug for formula without explicit names of variable (like "~.").
* Correcting a bug in GWR with parallel computation (split error in gwr_beta)

# mgwrsar 1.0.5 (2023-11-16)

Released on CRAN.
* Removing dependency to qlcMatrix
* Introducing experimental multiscale GWR Model
* Introducing experimental GWR with glm family
* Introducing experimental GWR with glmboost Model
* Adding the ability to calculate the trace of S without calculating the standard deviation matrix (control$get_ts parameter)
* bandwidths_mgwrsar subroutines improved
* AICc criteria added for bandwidth search
* Removing the remove_local_outlier method
* Rename all variables "coord" to "coords"
* Rename the coordinates in the data example to c('x','y')

# mgwrsar 1.0.4 (2023-03-01)

Released on CRAN.
* Improved kernel_matW function by reintroducing possibility of island with no neighbours for non adaptie kernel
* Introduced an experimental version of a backfitting algorithm for the estimation of the Multiscale GWR with a selection of the bandiwth of each variable by cross validation (LOOCV). The predict_mgwrsar function allows to make predictions from a model of the 'multiscale_gwr' class.

# mgwrsar 1.0.3 (2020-11-18)

Not released on CRAN.
* Fixed a bug for plot_mgwrsar
* Fixed a bug for computing SE and edf when system is computationally singular
* Fixed a bug for the function plot_mgwrsar coming from the way of naming the columns of the coordinates matrix returned in the MGWRSAR function.
* Added a warning for cases where isgcv=TRUE and SE=TRUE when calling the MGWRSAR function.
* Improvement of plot_effects function to plot also effect of spatially non-varying parameters
* Improvement of plot_mgwrsar function to allow control of leaflet tile and number of quantile in legend.
* WARNING:  function to predict with target points using TP options have to be checked for model with spatial autocorrelation.

# mgwrsar 1.0.2 (2020-06-01)

Not released on CRAN.

* Fixed a bug in the kernel_matW function when there are duplicted spatal coordinates: duplicated coordinates are jittered with a warning if this is the case.

# mgwrsar 1.0.1 (2020-05-04)

Not released on CRAN.

* All models of mgwrsar package based on local linear regression can now be estimated using a target points set. Several functions that allows to choose an optimal set of target points to obtain a faster approximation of GWR coefficients has been added.

* Predictions on new data can now be done using the jacknife estimation method instead of spatial extrapolation of local coefficients from a preliminarily estimated model. Only the optimal value of the bandwidth modeled from the initial data is then used. In the function 'predict_mgwrsar', if the parameter method_pred = 'TP' (default), the prediction is done by recalculating a MGWRSAR model with the new data as target points keeping the bandwidth at the optimal value chosen with the training data, otherwise if method_pred= ('tWtp_model', 'model', 'shepard') then a matrix is used for the spatial extrapolation of the estimated coefficients, and prediction are done using these extrapolated coefficients (as in the previous version of mgwrsar package).

* 'KNN' function is deprecated and replaced by 'kernel_matW' function that allows to build spatial weight matrix and interaction matrix based on General Kernel Product. In kernel_matW function it's possible to specify the maximum number of neighbors to consider in gaussian kernel (rough gaussian kernel) to increase speed and sparsity of weights matrix.

* Fast computation of local OLS coefficients in the previous version of mgwrsar package (0.1) uses non pivotal computation that may provides undesirable results in presence of strong colinearity. The RCCP 'fastlmLLT_C' function has been replaced by R native lm.fit function in this realease.

* A new ploting function has been added: plot_effect is a function that plots the effect of a variable X_k with spatially varying coefficient, i.e X_k * Beta_k(u_i,v_i) for comparing the magnitude of effects of between variables

# mgwrsar 0.1 (2018-05-11)

Released on CRAN.
* First release.

