#' Multiscale GWR by top-down scale boosting (experimental)
#'
#' Estimates a multiscale GWR without backfitting. Starting from the OLS fit,
#' the current residual is fitted at each step by a multivariate GWR whose
#' common bandwidth decreases along a grid. At each bandwidth, an AICc test
#' decides, one coefficient at a time, whether a coefficient keeps being
#' refined (active) or stops at its current scale (stabilized); a stabilized
#' coefficient may become active again at a finer bandwidth. Entries are
#' tested first, then exits against the fit of the resulting active set;
#' several entries (or exits) are applied together only if their joint fit
#' also lowers the AICc, otherwise only the best one is applied. When no
#' coefficient is active at a bandwidth, nothing is updated and the descent
#' goes on with the next one. The whole grid is explored unless
#' \code{control_tds$early_stop} is set. The descent is repeated
#' (\code{control_tds$ncycles}, default 2): a coefficient of intermediate
#' scale is met by the first descent while the finer coefficients are still
#' unresolved, and the second descent meets it again on a cleaner residual.
#' The step
#' with the smallest AICc is returned.
#'
#' The hat matrix of the boosting follows the recurrence
#' \code{S <- S + H - H \%*\% S}, where \code{H} is the hat matrix of the GWR
#' fitted on the residual. With \code{control_tds$blocksize}, the recurrence is
#' applied to the diagonal blocks of a quadtree partition of the locations
#' only; the trace, the AICc and the returned hat matrix are then
#' approximations.
#'
#' Local freezing (\code{control_tds$local_freeze = f}, experimental). At
#' each step, for each active coefficient \code{k} and each location
#' \code{i}, the increment is applied only if it lowers the localized AICc
#' at \code{i}: with bisquare window weights \code{w_ij} over the
#' \code{f * n} nearest neighbours of \code{i}, \code{N_i = sum_j w_ij},
#' \code{rss_i = sum_j w_ij e_j^2} and \code{p_i = sum_j w_ij s_jj}
#' (\code{e}, \code{s_jj}: residuals and diagonal of the hat matrix with and
#' without the increment of \code{k}), the criterion is
#' \code{log(rss_i / N_i) + (N_i + p_i) / (N_i - p_i - 2)}, a localized
#' version of the goodness of fit criteria of Loader (1999, chapter 11). A
#' location refused at one step is offered the increment again at the next
#' one. The step remains linear in the residual, so that the hat matrix of the
#' returned model is exact.
#'
#' This first version is restricted to a purely spatial model, all
#' coefficients varying, with an adaptive (nearest-neighbour) kernel or a
#' fixed one. The interface may change.
#'
#' \code{atds_mgwr_fb()} is the former name of \code{tdsb_mgwr()} and is kept
#' as an alias.
#'
#' @aliases atds_mgwr_fb
#' @usage tdsb_mgwr(formula, data, coords, kernels = "bisq",
#' fixed_vars = NULL, control_tds = list(nns = 20),
#' control = list(adaptive = TRUE, verbose = FALSE))
#'
#' atds_mgwr_fb(formula, data, coords, kernels = "bisq",
#' fixed_vars = NULL, control_tds = list(nns = 20),
#' control = list(adaptive = TRUE, verbose = FALSE))
#' @param formula a formula.
#' @param data a data frame.
#' @param coords a matrix or data frame with the two spatial coordinates.
#' @param kernels the spatial kernel: "bisq", "triangle", "tcub", "epane" or
#' "gauss".
#' @param fixed_vars must be NULL: spatially constant coefficients are not
#' supported yet.
#' @param control_tds a list with \code{nns} (number of bandwidths of the
#' grid, default 20; out-of-sample accuracy on real data is unchanged with
#' 30 or 60, at about 1.4 and 2.7 times the computing time), \code{V} (optional user grid, in numbers of neighbours),
#' \code{minv} (floor of the grid, default the number of coefficients plus
#' one, 2 for a Gaussian kernel), \code{tol} (minimal relative AICc gain,
#' default 1e-4), \code{early_stop} (number of consecutive bandwidths without
#' AICc gain tolerated before stopping; default \code{Inf}, the whole grid is
#' explored), \code{blocksize} (NULL for the exact
#' hat matrix, otherwise the target block size of the quadtree partition),
#' \code{ncore} (default 1; with more cores and the ridge learner, the native
#' routines of a step run on \code{ncore} threads when the package is built
#' with OpenMP, and the dense products follow the threads of the BLAS; with
#' \code{ridge = 0}, on unix systems, the candidate fits of a bandwidth are
#' run by forked processes; same results in both cases), \code{threads}
#' (\code{"auto"}, the default: the threads of \code{ncore} are used unless R
#' is linked to Apple Accelerate, whose dense product does not get faster with
#' more threads, so that the ridge learner then runs on one core; \code{TRUE}
#' or \code{FALSE} force the choice),
#' \code{ncycles} (number of cycles of descent, default 2: each cycle
#' restarts from the largest bandwidth, from the best state reached so far,
#' and the cycles stop as soon as one brings no AICc gain),
#' \code{update_rule} ("always", the default: the step of each bandwidth is
#' applied even when it raises the AICc; "improve": it is applied only if it
#' lowers the AICc of the current state),
#' \code{block_seed} (seed of the partition, default 1), \code{TRUEBETA}
#' (optional matrix of true coefficients, to trace the RMSE along the path),
#' \code{boost_order} (default 6; \code{Inf}: learning rate 1, the algorithm
#' of version 1.5.1; a
#' positive number \code{p}: learning rate \code{eta = 1 - rho^p} deduced from
#' the target order \code{p} of the smoother, \code{rho} being the mean ratio
#' of two successive bandwidths of the grid to the power 1/2, as in
#' \code{\link{tdsb_gwr}}; a vector: one run per order, the smallest AICc is
#' returned; the order and rate used are in \code{attr(m@HM, "boost_order")}),
#' \code{ridge} (penalty \code{lambda} of the ridge learner, default 0.2;
#' 0: unpenalised local regressions fitted by the GWR engine, as in version
#' 1.5.1. The local regression of each step is
#' \code{(X'W_iX + lambda D)^{-1} X'W_i e}, with weights normalised to sum to
#' one and \code{D} the diagonal matrix of the global variances of the
#' covariates, zero for the intercept: a direction of the covariates whose
#' local variance is \code{lambda} times its global variance has its
#' increment halved. Since each step fits the current residual, the shrinkage
#' is towards the state reached at the larger bandwidths, not towards zero.
#' It protects the joint local regressions against covariates that are
#' collinear, or nearly constant, within a neighbourhood; with independent
#' covariates it leaves the estimates almost unchanged. The step stays linear:
#' hat matrix, trace, AICc and local stopping are exact),
#' \code{local_freeze} (NULL, the default; a fraction \code{f} in (0, 1]:
#' local freezing during the descent, experimental. At each step, for each
#' active coefficient and each location, the increment is applied only if it
#' lowers the localized AICc computed over the \code{f * n} nearest
#' neighbours; a location refused at one bandwidth is offered the increment
#' again at the next one. The step stays linear and the hat matrix exact.
#' Requires the ridge learner; the smallest bandwidth at which each
#' coefficient was updated, location by location, and the shares of locations
#' refused at each step are in \code{attr(m@HM, "local_freeze")}; see
#' Details), \code{freeze_crit} ("aicc", the default, or "loocv": localized
#' criterion of the local freezing, localized AICc or localized leave-one-out
#' error \eqn{\sum_j w_{ij} (e_j / (1 - S_{jj}))^2 / \sum_j w_{ij}};
#' experimental), \code{freeze_cycles} (cycles in which the local freezing
#' applies; NULL, the default, for every cycle; experimental),
#' \code{global_crit} ("aicc", the default, "loocv" or "gcv": criterion of the
#' entries, exits and stopping step of the descent, AICc, leave-one-out error
#' \eqn{\sum_i (e_i / (1 - S_{ii}))^2 / n} or generalized cross-validation
#' \eqn{n \sum_i e_i^2 / (n - tr(S))^2}, computed from the exact diagonal or
#' trace of the boosting operator; the slot \code{AICc} then holds this
#' criterion; experimental), \code{get_se} (FALSE, the default; TRUE: the
#' coefficient-specific projection matrices \eqn{P_k}, with
#' \eqn{\hat\beta_k = P_k y}, are updated along the descent,
#' \eqn{P_k \leftarrow P_k + \eta M_k A_k (I - S)} with \eqn{A_k} the operator
#' of the step for coefficient k and \eqn{M_k} its local freezing mask, and the
#' slot \code{sev} holds the local standard errors
#' \eqn{\hat\sigma (\sum_j P_{k,ij}^2)^{1/2}},
#' \eqn{\hat\sigma^2 = RSS / (n - tr(S))}; K matrices n x n more in memory;
#' requires the exact hat matrix, not \code{blocksize}), \code{sparse_ratio}
#' (the products by the operator of a step with at most
#' \code{sparse_ratio * n} neighbours per row, which update the hat matrix and
#' the \eqn{P_k}, use a sparse native routine in \eqn{O(n^2 v)}; above, a
#' dense product; same results. Default 0.03 when R is linked to an optimised
#' BLAS, which then does the dense products, and 0.25 otherwise, where the
#' slower dense product of the package is used),
#' \code{fast_cand} (\code{TRUE}, the default: with the ridge learner, the
#' exact hat matrix and one core, the criterion of the candidate fits of a
#' bandwidth is read from local cross-products computed once for all the
#' coefficients, and only the retained fit is computed in full; same results
#' up to rounding; \code{FALSE} fits every candidate in full),
#' \code{probes} (probe mode for large samples; \code{NULL}, the default:
#' used from \code{probe_n} = 10000 observations when the options allow it;
#' \code{FALSE}: never; \code{TRUE} or a number of probes, default 30: always.
#' The n x n hat matrix is not formed: the boosting carries the residuals of
#' random sign vectors, from which the trace of the hat matrix, hence the
#' criterion, is estimated (Hutchinson's estimator); a step then costs
#' \eqn{O(n v K)} per probe and the memory is \eqn{O(n)} per probe. The
#' results are estimates, close to but not identical to the exact ones,
#' reproducible for a given \code{probe_seed} (default 1; the state of the
#' random generator of the caller is restored); the slots \code{Shat} and
#' \code{TS} are empty. With \code{get_se}, the standard errors are estimated
#' by replaying the retained path on \code{probes_se} = 200 probes, with a
#' relative error of about \eqn{1 / \sqrt{2\, probes\_se}} (5 percent) at
#' each location, whatever n. Requires the ridge learner, no
#' \code{blocksize}, no local freezing and \code{global_crit} "aicc" or
#' "gcv").
#' @param control a list of control arguments passed to \code{MGWRSAR}:
#' \code{adaptive = TRUE} (default; bandwidths are numbers of neighbours) or
#' \code{adaptive = FALSE} (fixed kernel: the grid is built in numbers of
#' neighbours and converted to distances as in \code{TDS_MGWR}, the step of
#' nominal scale v using the quantile v / (n - 1) of the distances between
#' locations; a gaussian kernel keeps every neighbour unless
#' \code{control_tds$trunc_gauss = c} truncates at c times the bandwidth; the
#' returned \code{H}, \code{V} and local bandwidths are then distances).
#' @return An object of class \code{mgwrsar}. Slot \code{H} holds the finest
#' bandwidth at which each coefficient was updated in the returned model, all
#' cycles together. Slot \code{HM} is a matrix with one row per coefficient
#' and one column per bandwidth of the grid (decreasing): the mean square of
#' the change brought to \code{x_k * beta_k} at that bandwidth, summed over
#' the cycles and restricted to the steps that belong to the returned model
#' (0 when the coefficient was not updated). Its attributes: \code{by_cycle},
#' the same weights for every explored step, as an array coefficients x
#' bandwidths x cycles; \code{retained}, for each cycle, the number of
#' leading bandwidths that belong to the returned model;
#' \code{guard_rejections}, the joint entries and exits refused by the AICc
#' guards; \code{skipped_bandwidths}, the bandwidths at which no coefficient
#' was updated; \code{refused_steps}, the steps refused by
#' \code{update_rule = "improve"}. \code{Shat}, \code{tS} and \code{AICc}
#' are the hat matrix, its trace and the criterion at the retained step.
#' @seealso TDS_MGWR, MGWRSAR
#' @examples
#' \donttest{
#' library(mgwrsar)
#' simu <- simu_multiscale(300, myseed = 1)
#' m <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata,
#'                coords = simu$coords, control_tds = list(nns = 15))
#' m@H
#' }
tdsb_mgwr <- function(formula, data, coords, kernels = "bisq",
                      fixed_vars = NULL, control_tds = list(nns = 20),
                      control = list(adaptive = TRUE, verbose = FALSE)) {
  start <- proc.time()
  if (length(fixed_vars) > 0)
    stop("tdsb_mgwr: `fixed_vars` is not supported yet.", call. = FALSE)
  if (is.null(control$adaptive)) control$adaptive <- TRUE
  adaptive <- isTRUE(control$adaptive[1])
  if (!is.null(control$Type) && control$Type != "GD")
    stop("tdsb_mgwr: only a purely spatial model (Type = 'GD') is supported.", call. = FALSE)
  control$adaptive <- control$adaptive[1]
  control$Type <- "GD"
  control$isgcv <- FALSE
  verbose <- isTRUE(control$verbose) || isTRUE(control_tds$verbose)
  control$verbose <- FALSE
  kernels <- kernels[1]
  coords <- as.matrix(coords)

  ## design matrix; the working data frame holds its columns under their names
  mf <- model.frame(formula, data)
  X <- model.matrix(attr(mf, "terms"), mf)
  Y <- as.numeric(model.response(mf))
  n <- nrow(X)
  if (n != nrow(data))
    stop("tdsb_mgwr: missing values in the model variables.", call. = FALSE)
  colnames(X)[colnames(X) == "(Intercept)"] <- "Intercept"
  varying <- colnames(X)
  if (!identical(varying, make.names(varying, unique = TRUE)))
    stop("tdsb_mgwr: the columns of the design matrix must have syntactic names; ",
         "create transformed or factor terms in `data` first.", call. = FALSE)
  K <- length(varying)
  dataw <- as.data.frame(X)

  ## control_tds defaults
  nns <- if (is.null(control_tds$nns)) 20 else control_tds$nns
  tol <- if (is.null(control_tds$tol)) 1e-4 else control_tds$tol
  # no early stopping by default: a plateau separates the scales of the
  # coefficients, and a patience counted in bandwidths depends on the grid
  max_stall <- if (is.null(control_tds$early_stop)) Inf else control_tds$early_stop
  minv <- if (is.null(control_tds$minv)) (if (kernels == "gauss") 2 else K + 1) else control_tds$minv
  TRUEBETA <- control_tds$TRUEBETA
  ncore <- if (is.null(control_tds$ncore)) 1L else as.integer(control_tds$ncore)
  if (is.na(ncore) || ncore < 1L) stop("control_tds$ncore must be a positive integer.", call. = FALSE)
  use_fork <- ncore > 1L && .Platform$OS.type == "unix"
  ncycles <- if (is.null(control_tds$ncycles)) 2L else as.integer(control_tds$ncycles)
  if (is.na(ncycles) || ncycles < 1L) stop("control_tds$ncycles must be a positive integer.", call. = FALSE)
  update_rule <- if (is.null(control_tds$update_rule)) "always" else control_tds$update_rule
  if (!update_rule %in% c("always", "improve"))
    stop("control_tds$update_rule must be \"always\" or \"improve\".", call. = FALSE)
  ## local freezing during the descent (control_tds$local_freeze = f, experimental)
  local_freeze <- control_tds$local_freeze
  ## window of the localized criterion proportional to the bandwidth of the
  ## step (experimental): control_tds$freeze_rel = c gives c * v neighbours at
  ## bandwidth v, at least control_tds$freeze_min (default 200), the whole
  ## sample beyond n; local_freeze is then not used
  freeze_rel <- control_tds$freeze_rel
  if (!is.null(freeze_rel) && (!is.numeric(freeze_rel) || length(freeze_rel) != 1L || is.na(freeze_rel) || freeze_rel <= 0))
    stop("control_tds$freeze_rel must be NULL or a positive number.", call. = FALSE)
  freeze_min <- if (is.null(control_tds$freeze_min)) 200L else as.integer(control_tds$freeze_min)
  if (!is.null(freeze_rel)) local_freeze <- NULL
  do_freeze <- !is.null(local_freeze) || !is.null(freeze_rel)
  ## rule of the local freezing: "increment" (default: the increment of k is
  ## applied alone, the others unchanged) or "refit" (experimental, see the
  ## step); freeze_entry: local entries of the coefficients at rest
  freeze_rule <- if (is.null(control_tds$freeze_rule)) "increment" else control_tds$freeze_rule
  if (!freeze_rule %in% c("increment", "refit")) stop("control_tds$freeze_rule must be \"increment\" or \"refit\".", call. = FALSE)
  freeze_entry <- isTRUE(control_tds$freeze_entry)
  freeze_entry_min <- if (is.null(control_tds$freeze_entry_min)) 0.05 else control_tds$freeze_entry_min
  if (!is.null(local_freeze) && (!is.numeric(local_freeze) || length(local_freeze) != 1L || is.na(local_freeze) ||
                    local_freeze <= 0 || local_freeze > 1))
    stop("control_tds$local_freeze must be NULL or a fraction in (0, 1].", call. = FALSE)
  do_track <- do_freeze
  ## cycles in which local freezing applies (default: every cycle); in the
  ## other cycles the steps are global, the diagonal of S is still tracked
  freeze_cycles <- control_tds$freeze_cycles
  if (is.null(freeze_cycles)) freeze_cycles <- seq_len(1000L)
  freeze_crit <- if (is.null(control_tds$freeze_crit)) "aicc" else control_tds$freeze_crit   # experimental
  if (!freeze_crit %in% c("aicc", "loocv")) stop("control_tds$freeze_crit must be \"aicc\" or \"loocv\".", call. = FALSE)
  ## global criterion of the descent (experimental): "aicc" (default),
  ## "loocv" (mean squared leave-one-out residual, from the diagonal of the
  ## boosting operator) or "gcv" (generalized cross-validation, from its trace)
  global_crit <- if (is.null(control_tds$global_crit)) "aicc" else control_tds$global_crit
  if (!global_crit %in% c("aicc", "loocv", "gcv")) stop("control_tds$global_crit must be \"aicc\", \"loocv\" or \"gcv\".", call. = FALSE)
  ## ridge learner: penalty of the local regressions of each step
  ridge <- if (is.null(control_tds$ridge)) 0.2 else control_tds$ridge
  if (!is.numeric(ridge) || length(ridge) != 1L || is.na(ridge) || ridge < 0)
    stop("control_tds$ridge must be a non-negative number.", call. = FALSE)
  ## several cores: threads in the native routines of the ridge learner (the
  ## candidates of a bandwidth then cost little, no fork), forked candidate
  ## fits with the GWR engine (ridge = 0)
  ## control_tds$threads: "auto" (default) uses the threads unless R is linked
  ## to Apple Accelerate, whose dense product does not gain from them; TRUE
  ## and FALSE force the choice. Without threads the ridge learner runs on one
  ## core (no fork either: the candidates cost little).
  threads <- if (is.null(control_tds$threads)) "auto" else control_tds$threads
  if (!(identical(threads, "auto") || isTRUE(threads) || isFALSE(threads)))
    stop("control_tds$threads must be 'auto', TRUE or FALSE.", call. = FALSE)
  if (identical(threads, "auto")) threads <- !.mgwrsar_blas_is_accelerate()
  nth <- 1L
  if (ridge > 0 && ncore > 1L) {
    use_fork <- FALSE
    if (threads) {
      nth <- ncore
      .mgwrsar_set_native_threads(nth)
      on.exit(.mgwrsar_set_native_threads(1L), add = TRUE)
    }
  }
  ## learning rate driven by the target order of the smoother (see tdsb_gwr)
  orders <- control_tds[["boost_order"]]
  if (is.null(orders)) orders <- 6
  if (!is.numeric(orders) || anyNA(orders) || any(orders <= 0))
    stop("control_tds$boost_order must be NULL or positive numbers (Inf for a learning rate of 1).", call. = FALSE)
  if (length(orders) > 1L) {
    ## one run per candidate order; the smallest global AICc is returned
    fits <- lapply(orders, function(p) {
      ct <- control_tds; ct[["boost_order"]] <- p
      tdsb_mgwr(formula = formula, data = data, coords = coords, kernels = kernels,
                fixed_vars = fixed_vars, control_tds = ct, control = control)
    })
    aic <- vapply(fits, function(z) as.numeric(z@AICc), numeric(1))
    best_fit <- fits[[which.min(aic)]]
    bo <- attr(best_fit@HM, "boost_order")
    attr(best_fit@HM, "boost_order") <- list(order = orders[which.min(aic)], eta = if (is.null(bo)) 1 else bo$eta,
                                             order_AICc = stats::setNames(aic, orders))
    return(best_fit)
  }
  V <- control_tds$V
  if (is.null(V)) {
    alpha <- exp(log(minv / n) / (nns + 1))
    V <- round(n * alpha^(1:(nns + 1)))
  } else if (!is.numeric(V) || anyNA(V)) {
    stop("control_tds$V must be a numeric vector without NA", call. = FALSE)
  }
  V <- sort(unique(V), decreasing = TRUE)
  V <- V[V > minv & V < n - 2]
  if (length(V) == 0) stop("tdsb_mgwr: empty bandwidth grid.", call. = FALSE)
  eta <- 1
  if (is.finite(orders) && length(V) > 1L)
    eta <- 1 - (exp(-abs(mean(diff(log(V)))))^(1 / min(2L, NCOL(coords))))^orders

  ## neighbours and distances are prepared once and shared by all the fits of
  ## the path: each call of the engine otherwise searches the neighbours again.
  ## A fit at bandwidth v receives their first v + 2 columns, cut once per
  ## bandwidth (.mgwrsar_cols), so that the candidate fits of a bandwidth also
  ## share their kernel weights (session cache keyed by the distance matrix).
  ## Same results as a search at each call.
  G <- prep_d(coords = coords, NN = n, TP = seq_len(n), kernels = kernels, Type = "GD")
  ## kernel of a step. The grid V is a grid of numbers of neighbours. With a
  ## fixed kernel (control$adaptive = FALSE) the step of nominal scale v uses
  ## the distance h(v) built as in TDS_MGWR: the quantile v / (n - 1) of the
  ## distances between distinct locations. The neighbours kept are those that
  ## can carry a non-zero weight: within h for a compact kernel (exact), all
  ## of them for a gaussian kernel, or those within c h when
  ## control_tds$trunc_gauss = c (relative weight exp(-c^2 / 2) beyond).
  Dsrt <- G$dists[["dist_s"]]
  if (!adaptive) {
    ds_vec <- as.numeric(Dsrt); ds_vec <- ds_vec[is.finite(ds_vec) & ds_vec > 1e-12]
    max_dist <- max(ds_vec)
    hq <- stats::quantile(ds_vec, probs = pmin(pmax(V / (n - 1), 0), 1), names = FALSE, type = 7)
    rm(ds_vec)
  }
  hfix <- function(v) { if (v >= n) return(max_dist); i <- match(v, V); if (is.na(i)) stop("tdsb_mgwr: bandwidth off the grid.", call. = FALSE); hq[i] }
  trunc_gauss <- control_tds$trunc_gauss
  kstep <- local({
    memo <- list()
    function(vk) {
      key <- as.character(vk)
      if (is.null(memo[[key]])) {
        memo[[key]] <<- if (adaptive) list(H = vk, NN = min(vk + 2L, n)) else {
          h <- hfix(vk)
          nn <- if (kernels != "gauss") .mgwrsar_ncols_within(Dsrt, h)
                else if (is.numeric(trunc_gauss) && length(trunc_gauss) == 1L && trunc_gauss > 0) .mgwrsar_ncols_within(Dsrt, trunc_gauss * h)
                else n
          list(H = h, NN = min(n, nn)) }
      }
      memo[[key]]
    }
  })
  wstep <- function(vk) {
    k <- kstep(vk)
    prep_w(H = k$H, kernels = kernels, Type = "GD", adaptive = adaptive,
           dists = list(dist_s = .mgwrsar_cols(G$dists[["dist_s"]], k$NN)),
           indexG = .mgwrsar_cols(G$indexG, k$NN))
  }

  ## blocks of the hat matrix (a single block: exact recurrence)
  blocks <- list(seq_len(n))
  if (!is.null(control_tds$blocksize) && control_tds$blocksize < n) {
    # the quadtree draws its split points: fixed seed, caller's RNG state restored
    has_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    if (has_seed) old_seed <- get(".Random.seed", envir = globalenv())
    on.exit(if (has_seed) assign(".Random.seed", old_seed, envir = globalenv())
            else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
              rm(".Random.seed", envir = globalenv()), add = TRUE)
    set.seed(if (is.null(control_tds$block_seed)) 1L else control_tds$block_seed)
    TP <- quadTP(coords, control_tds$blocksize)
    blocks <- split(seq_len(nrow(TP)), TP$id)
    stopifnot(length(unlist(blocks)) == n)
  }
  exact <- length(blocks) == 1L
  get_se <- isTRUE(control_tds$get_se)
  ## default threshold between the sparse and the dense update of the hat
  ## matrix: the dense product is that of the BLAS when it is optimised, and
  ## the slower Eigen product of the package otherwise, which the sparse
  ## routine beats up to far more neighbours (measured, whole fits, n = 1000
  ## to 4000: flat between 0.02 and 0.05 with Apple Accelerate; with the Eigen
  ## product 62 s at 0.15 to 0.35 against 78 s at 0.05 and 96 s at 0.02, n = 4000)
  sparse_ratio <- if (is.null(control_tds$sparse_ratio)) (if (.mgwrsar_matprod_uses_blas()) 0.03 else 0.25) else control_tds$sparse_ratio
  if (get_se && !exact)
    stop("tdsb_mgwr: control_tds$get_se requires the exact hat matrix (no blocksize).", call. = FALSE)

  ## Probe mode (large samples): the n x n hat matrix is not formed. The
  ## boosting carries, next to the residual of the response, the residuals
  ## (I - S) z of a few random sign vectors z (probes): the trace of S is
  ## estimated by K + mean_z z'(S - S_0) z (Hutchinson's estimator, S_0 the OLS
  ## hat matrix of trace K), and the trace reached by a candidate step H by
  ## adding eta mean_z z'H(I - S)z, read from the fitted values of the step on
  ## the probe residuals. Cost of a step O(n v K probes) instead of a product
  ## of n x n matrices, memory O(n probes). The criterion is an estimate and
  ## the hat matrix is not returned. control_tds$probes: NULL (default: probe
  ## mode from control_tds$probe_n = 10000 observations when the options
  ## allow it), FALSE (never), TRUE or the number of probes (default 30).
  ## With get_se, the standard errors are estimated by replaying the retained
  ## path on control_tds$probes_se probes (default 200): the variance of
  ## beta_k at i is sigma^2 mean_z (P_k z)_i^2, relative error of a standard
  ## error about 1 / sqrt(2 probes_se) whatever n.
  probes <- control_tds$probes
  probe_n <- if (is.null(control_tds$probe_n)) 10000 else control_tds$probe_n
  nprobe <- if (is.numeric(probes)) as.integer(probes) else 30L
  nprobe_se <- if (is.null(control_tds$probes_se)) 200L else as.integer(control_tds$probes_se)
  if (is.na(nprobe) || nprobe < 1L || is.na(nprobe_se) || nprobe_se < 1L)
    stop("control_tds$probes and control_tds$probes_se must be positive numbers of probes.", call. = FALSE)
  probe_ok <- ridge > 0 && exact && !do_freeze && global_crit != "loocv" && is.null(control_tds$kshape) &&
    is.null(control_tds$trace_ww) && !isTRUE(control_tds$ident)
  probe <- if (isFALSE(probes)) FALSE else if (is.null(probes)) (n >= probe_n && probe_ok) else TRUE
  if (probe && !probe_ok)
    stop("tdsb_mgwr: the probe mode requires the ridge learner, no blocksize, no local freezing, global_crit 'aicc' or 'gcv', no kshape, trace_ww or ident.", call. = FALSE)
  if (probe && verbose) cat("\nprobe mode:", nprobe, "probes, hat matrix not formed")
  ## random signs with a fixed seed (control_tds$probe_seed), caller's RNG state restored
  probe_signs <- function(m, seed) {
    has <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    if (has) old <- get(".Random.seed", envir = globalenv())
    on.exit(if (has) assign(".Random.seed", old, envir = globalenv())
            else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv()))
    set.seed(seed)
    matrix(sample(c(-1, 1), n * m, replace = TRUE), n, m)
  }
  probe_seed <- if (is.null(control_tds$probe_seed)) 1L else control_tds$probe_seed
  if (do_freeze && (!exact || ridge <= 0))
    stop("tdsb_mgwr: control_tds$local_freeze requires the exact hat matrix and the ridge learner (ridge > 0).", call. = FALSE)

  ## Sparse step operators: a step operator H (hat matrix of the step, or the
  ## operator A_k of one coefficient) has its non-zero entries of row i at the
  ## neighbours of i. It is kept as list(val, ig): val[i, j] is the entry of
  ## column ig[i, j]. The products H S then cost O(n^2 v) (src/sparse_step.cpp)
  ## instead of O(n^3), and the trace and diagonal of the recurrence O(n v).
  sp_dense <- function(H) {
    if (!is.null(H$dense)) return(H$dense)
    .Call("_mgwrsar_sparse_step_dense_cpp", H$val, H$ig, PACKAGE = "mgwrsar")
  }
  ## an operator with $val = NULL is only held dense ($dense): wide steps of
  ## the GWR engine, which returns its hat matrix dense
  sp_diag <- function(H) if (is.null(H$val)) diag(H$dense) else rowSums(H$val * (H$ig == seq_len(n)))
  ## diagonal of H S: (H S)[i, i] = sum_j H[i, ig[i, j]] S[ig[i, j], i]
  sp_hsd <- function(H, S) {
    if (is.null(H$val)) return(rowSums(H$dense * t(S)))
    rowSums(H$val * matrix(S[cbind(as.vector(H$ig), rep(seq_len(n), ncol(H$ig)))], n))
  }
  ## Base + eta (H - H S): sparse product for the fine steps, dense (BLAS)
  ## product above sparse_ratio * n neighbours, where an optimised BLAS is
  ## faster than the O(n^2 v) loop (see the default of sparse_ratio below); the result is the same up to rounding.
  sp_update <- function(Base, H, S, eta) {
    if (!is.null(H$val) && ncol(H$val) <= sparse_ratio * n)
      return(.Call("_mgwrsar_sparse_step_update_cpp", Base, H$val, H$ig, S, as.numeric(eta), nth, PACKAGE = "mgwrsar"))
    Hd <- sp_dense(H)
    ## the routines of the package called in between set the BLAS to one thread
    if (nth > 1L) .mgwrsar_set_native_threads(nth)
    Base + eta * (Hd - .mgwrsar_matprod(Hd, S))
  }
  ## one boosting step of the composite operator: S + eta (H - H S)
  boost_step <- function(S, H, eta) {
    if (exact) return(sp_update(S, H, S, eta))
    Sb <- boost_S(S, sp_dense(H))
    if (eta == 1) Sb else S + eta * (Sb - S)
  }

  ## boosting recurrence S + H - H S, on the diagonal blocks when approximated
  boost_S <- function(S, H) {
    if (exact) return(S + H - .mgwrsar_matprod(H, S))
    St <- matrix(0, n, n)
    for (idx in blocks) {
      Hi <- H[idx, idx, drop = FALSE]; Si <- S[idx, idx, drop = FALSE]
      St[idx, idx] <- Si + Hi - .mgwrsar_matprod(Hi, Si)
    }
    St
  }
  ## diagonal of the boosting operator S + H - H S after a step
  boost_diag <- function(S, H) {
    if (is.list(H)) { if (exact) return(diag(S) + sp_diag(H) - sp_hsd(H, S)) else H <- sp_dense(H) }
    d <- numeric(n)
    for (idx in (if (exact) list(seq_len(n)) else blocks)) {
      Hi <- H[idx, idx, drop = FALSE]; Si <- S[idx, idx, drop = FALSE]
      d[idx] <- diag(Si) + diag(Hi) - rowSums(Hi * t(Si))
    }
    d
  }
  gcrit <- function(e, tS, dS = NULL) {
    if (global_crit == "aicc") return(aicc_f(e, tS))
    if (global_crit == "gcv") return(if (tS < n) n * sum(e^2) / (n - tS)^2 else Inf)
    if (any(dS >= 1)) return(Inf)
    mean((e / (1 - dS))^2)
  }
  boost_trace <- function(S, H) {
    if (is.list(H)) { if (exact) return(sum(diag(S)) + sum(sp_diag(H)) - sum(sp_hsd(H, S))) else H <- sp_dense(H) }
    if (exact) return(sum(diag(S)) + sum(diag(H)) - sum(H * t(S)))
    tS <- 0
    for (idx in blocks) {
      Hi <- H[idx, idx, drop = FALSE]; Si <- S[idx, idx, drop = FALSE]
      tS <- tS + sum(diag(Si)) + sum(diag(Hi)) - sum(Hi * t(Si))
    }
    tS
  }

  ## starting point: OLS
  XtXiXt <- solve(crossprod(X), t(X))
  beta0 <- as.numeric(XtXiXt %*% Y)
  BETA <- matrix(beta0, nrow = n, ncol = K, byrow = TRUE, dimnames = list(NULL, varying))
  S <- if (probe) NULL else .mgwrsar_matprod(X, XtXiXt)
  if (probe) {
    Z <- probe_signs(nprobe, probe_seed)
    RZ0 <- Z - X %*% (XtXiXt %*% Z)   # (I - S_0) z
    RZ <- RZ0
    PSTEPS <- list()                  # applied steps, for the replay of the standard errors
  }
  ## trace and diagonal of the current composite smoother
  trS <- function() if (probe) K + sum(Z * (RZ0 - RZ)) / nprobe else sum(diag(S))
  dgS <- function() if (probe) NULL else diag(S)
  if (!exact) {
    S0 <- matrix(0, n, n)
    for (idx in blocks) S0[idx, idx] <- S[idx, idx]
    S <- S0
  }
  dataw$e0 <- Y - as.numeric(X %*% beta0)

  ## coefficient-specific projection matrices (control_tds$get_se):
  ## beta_k = P_k y; OLS start: every row of P_k is the row k of (X'X)^-1 X'
  if (get_se && !probe) Pk <- stats::setNames(lapply(seq_len(K), function(k) matrix(XtXiXt[k, ], n, n, byrow = TRUE)), varying)

  ## n small systems M_i z = b_i solved together (Gaussian elimination
  ## without pivoting: the M_i are symmetric positive definite)
  solve_batch <- function(M, B) {
    ka <- dim(M)[2]
    bad <- logical(dim(M)[1])
    for (p in seq_len(ka)) {
      piv <- M[, p, p]
      nok <- !is.finite(piv) | piv <= 0
      if (any(nok)) { bad <- bad | nok; piv[nok] <- 1; M[nok, p, p] <- 1 }
      for (q in seq_len(ka)[-seq_len(p)]) {
        f <- M[, q, p] / piv
        M[, q, ] <- M[, q, ] - f * M[, p, ]
        B[, q, ] <- B[, q, ] - f * B[, p, ]
      }
    }
    for (p in rev(seq_len(ka))) {
      for (q in seq_len(ka)[-seq_len(p)]) B[, p, ] <- B[, p, ] - M[, p, q] * B[, q, ]
      B[, p, ] <- B[, p, ] / M[, p, p]
    }
    attr(B, "bad") <- bad
    B
  }
  ## local freezing: the diagonal of the fit operator is tracked coefficient by
  ## coefficient. With beta_k = B_k y and a step A_k (beta_k increment
  ## A_k e), B_k <- B_k + A_k (I - S), so that
  ##   x_ik B_k[i, i] <- x_ik (B_k[i, i] + A_k[i, i] - sum_j A_k[i, j] S[j, i]).
  ## The two terms are obtained from the kernel weights of the step (those of
  ## the engine) and checked against the diagonal of its hat matrix.
  if (do_track) {
    Dmat <- as.matrix(stats::dist(coords))
    Dsort <- t(apply(Dmat, 1, sort))
    DGk <- X * t(XtXiXt)
    dimnames(DGk) <- list(NULL, varying)
    if (do_freeze) {
      fwin <- function(nwf) if (nwf >= n - 1L) matrix(1, n, n) else { u <- Dmat / Dsort[, nwf + 1L]; (u < 1) * (1 - u^2)^2 }
      Wf <- fwin(if (is.null(freeze_rel)) round(local_freeze * n) else n)
      Nf <- rowSums(Wf)
      ## window proportional to the bandwidth of the step: rebuilt at each step
      set_window <- function(vk) if (!is.null(freeze_rel)) { Wf <<- fwin(max(round(freeze_rel * vk), freeze_min)); Nf <<- rowSums(Wf) }
      ## localized AICc at every location for a residual e and a diagonal p
      ## of the fit operator (window of local_freeze * n neighbours)
      lcrit <- function(e, p) {
        if (freeze_crit == "loocv") {
          ## localized leave-one-out error: sum_j w_ij (e_j / (1 - s_jj))^2 / N_i
          ## a leverage of 1 gets a huge finite penalty (0 * Inf would give NaN)
          q <- ifelse(p < 1, (e / (1 - p))^2, 1e300)
          return(as.vector(Wf %*% q) / Nf)
        }
        pp <- as.vector(Wf %*% p); den <- Nf - pp - 2
        as.vector(log(as.vector(Wf %*% e^2) / Nf)) + ifelse(den > 0, (Nf + pp) / den, Inf)
      }
      FREEZE_LOG <- list()
    }
    ## one location by pivoted QR of the weighted design, as the engine does:
    ## the coefficients it drops in a rank-deficient neighbourhood get no step
    solve_one <- function(Xj, wj, self, sj) {
      q <- qr(Xj * sqrt(wj))
      A <- qr.coef(q, diag(sqrt(wj), length(wj)))
      A[is.na(A)] <- 0
      cbind(A[, self], as.numeric(A %*% sj))
    }
    ## With M_i = X' W_i X over the neighbours of i, the row i of the operator
    ## of the active coefficients is A_i = M_i^{-1} X' W_i, so that
    ##   A_i[, i]              = M_i^{-1} (w_ii x_i)
    ##   sum_j A_i[, j] S[j, i] = M_i^{-1} sum_j w_ij x_j S[j, i]:
    ## two right-hand sides per location, from the weights of the engine
    ## (n x NN, neighbour order, served by the session cache).
    step_diag <- function(act, vk, S, dH) {
      st <- wstep(vk)
      Wd <- st$Wd; ig <- st$indexG
      ka <- length(act)
      Xa <- X[, act, drop = FALSE]
      wself <- rowSums(Wd * (ig == seq_len(n)))
      Sg <- matrix(S[cbind(as.vector(ig), rep(seq_len(n), ncol(ig)))], n)
      WX <- lapply(seq_len(ka), function(a) Wd * Xa[ig, a])
      M <- array(0, c(n, ka, ka)); B <- array(0, c(n, ka, 2L))
      if (ridge > 0) { rs <- rowSums(Wd); Wd <- Wd / rs; wself <- wself / rs; WX <- lapply(WX, function(w) w / rs) }
      pen <- if (ridge > 0) ridge_pen(act) else numeric(ka)
      for (a in seq_len(ka)) {
        for (b in a:ka) M[, a, b] <- M[, b, a] <- rowSums(WX[[a]] * Xa[ig, b])
        M[, a, a] <- M[, a, a] + pen[a]
        B[, a, 1L] <- wself * Xa[, a]
        B[, a, 2L] <- rowSums(WX[[a]] * Sg)
      }
      Z <- solve_batch(M, B)
      Z1 <- matrix(Z[, , 1L], n, ka); Z2 <- matrix(Z[, , 2L], n, ka)
      ## ill-conditioned neighbourhoods: the normal equations are not accurate
      ## enough (or singular); those locations are redone one by one
      redo <- if (ridge > 0) integer(0) else which(attr(Z, "bad") | !is.finite(rowSums(Z1 + Z2)) | abs(dH - rowSums(Xa * Z1)) > 1e-8)
      for (i in redo) {
        j <- which(Wd[i, ] > 0)
        z <- solve_one(Xa[ig[i, j], , drop = FALSE], Wd[i, j], match(i, ig[i, j]), Sg[i, j])
        Z1[i, ] <- z[, 1L]; Z2[i, ] <- z[, 2L]
      }
      inc <- Xa * (Z1 - Z2)
      dimnames(inc) <- list(NULL, act)
      dH <- dH - rowSums(Xa * Z1)
      if (max(abs(dH)) > 1e-6)
        stop("tdsb_mgwr: local_freeze: the local operators do not reproduce the hat matrix of the step (",
             signif(max(abs(dH)), 3), ").", call. = FALSE)
      inc
    }
  }

  ## operators of a step for the active coefficients (control_tds$get_se):
  ## row i of A_k is the row k of (X_a' W_i X_a + pen)^{-1} X_a' W_i over the
  ## neighbours of i (row-normalised weights with the ridge learner, as in the
  ## native step); returned sparse, list(ig, val), one val per coefficient.
  step_ops <- function(act, vk) {
    st <- wstep(vk)
    Wd <- as.matrix(st$Wd); ig <- st$indexG; storage.mode(ig) <- "integer"
    Xa <- X[, act, drop = FALSE]
    ka <- length(act)
    pen <- if (ridge > 0) ridge_pen(act) else numeric(ka)
    ## native: A[i, j, a] = (w_ij / sum_j w_ij) [(M_i + D)^{-1} x_j]_a
    z <- .Call("_mgwrsar_ridge_ops_cpp", Wd, ig, Xa, as.numeric(pen), nth, PACKAGE = "mgwrsar")
    Z <- z$A
    ## locations whose (unpenalised) system is singular: pivoted QR, as the
    ## engine does (the coefficients it drops get no step)
    for (i in which(!z$ok)) {
      j <- which(Wd[i, ] > 0)
      Xj <- Xa[ig[i, j], , drop = FALSE]
      q <- qr(Xj * sqrt(Wd[i, j]))
      A <- qr.coef(q, diag(sqrt(Wd[i, j]), length(j))); A[is.na(A)] <- 0
      Z[i, , ] <- 0; Z[i, j, ] <- t(A)
    }
    ig <- ig[, seq_len(ncol(Wd)), drop = FALSE]
    list(ig = ig, val = stats::setNames(lapply(seq_len(ka), function(a) matrix(Z[, , a], nrow(Wd))), act))
  }

  ## Ridge learner (control_tds$ridge = lambda, default 0.2). The local
  ## regression of a step becomes (X' W_i X + lambda D)^{-1} X' W_i e, with
  ## row-normalised weights and D the diagonal matrix of the global variances
  ## of the covariates (zero for the intercept): a direction whose local
  ## variance is lambda times the global variance has its increment halved.
  ## The increment being fitted on the residual, the shrinkage is towards the
  ## state reached at the larger bandwidths, not towards zero. The step stays
  ## linear in the residual: hat matrix, trace and criteria as before.
  ## Computed natively (src/ridge_step.cpp) from the kernel weights of the
  ## engine; the fitted object of one engine call is kept as a template.
  ridge_pen <- function(vars) { pen <- ridge * var_glob[vars]; pen[vars == "Intercept"] <- 0; pen }
  ridge_tmpl <- NULL
  fit_ridge <- function(vars, vk, Xi = NULL) {
    if (is.null(ridge_tmpl)) {
      controlv <- control
      k1 <- kstep(V[1])
      controlv$NN <- k1$NN
      controlv$get_s <- TRUE
      controlv$indexG <- .mgwrsar_cols(G$indexG, k1$NN)
      controlv$dists <- list(dist_s = .mgwrsar_cols(G$dists[["dist_s"]], k1$NN))
      ridge_tmpl <<- MGWRSAR(formula = as.formula(paste0("e0 ~ -1 + ", paste0(varying, collapse = " + "))),
                             data = dataw, coords = coords, fixed_vars = NULL, kernels = kernels,
                             H = k1$H, Model = "GWR", control = controlv)
    }
    if (!is.null(kshape)) return(fit_shape(vars, vk))
    st <- wstep(vk)
    ig <- st$indexG; storage.mode(ig) <- "integer"
    Xa <- X[, vars, drop = FALSE]
    z <- .Call("_mgwrsar_ridge_step_cpp", as.matrix(st$Wd), ig, Xa, if (is.null(Xi)) Xa else Xi,
               as.numeric(dataw$e0), as.numeric(ridge_pen(vars)), nth, PACKAGE = "mgwrsar")
    if (!all(z$ok))
      stop("tdsb_mgwr: ridge: singular local regression at bandwidth ", vk, ".", call. = FALSE)
    beta <- z$beta; dimnames(beta) <- list(NULL, vars)
    fit <- rowSums(X[, vars, drop = FALSE] * beta)
    m <- ridge_tmpl
    m@Betav <- beta
    ## the hat matrix of the step is kept sparse (attribute "Hs")
    m@Shat <- matrix(0, 0, 0)
    attr(m, "Hs") <- list(val = z$Hn, ig = ig[, seq_len(ncol(z$Hn)), drop = FALSE])
    m@fit <- fit
    m@residuals <- dataw$e0 - fit
    m
  }

  ## Elliptical kernels by coefficient, step and location (experimental,
  ## control_tds$kshape = list(th, rho), arrays n x K x length(V): long axis and
  ## axis ratio of the kernel of each location for coefficient k at bandwidth
  ## V[i]; d_ij^2 = p1^2 / rho + p2^2 * rho, p1 along th). Coefficient k of the
  ## step is component k of the joint ridge regression fitted with the weights
  ## of coefficient k: with rho = 1 everywhere this is the plain step. The step
  ## is linear given the shapes and its hat matrix exact (held dense).
  kshape <- control_tds$kshape
  if (!is.null(kshape)) {
    if (!exact || ridge <= 0 || do_freeze || get_se || !adaptive || use_fork)
      stop("tdsb_mgwr: kshape requires the exact hat matrix, the ridge learner, an adaptive kernel, one core, no local freezing and no get_se.", call. = FALSE)
    if (!all(dim(kshape$th) == c(n, K, length(V))) || !all(dim(kshape$rho) == c(n, K, length(V))))
      stop("tdsb_mgwr: kshape$th and kshape$rho must be arrays n x K x length(V).", call. = FALSE)
    ks_dx <- outer(coords[, 1], coords[, 1], function(p, q) q - p); ks_dy <- outer(coords[, 2], coords[, 2], function(p, q) q - p)
    ks_memo <- new.env()
  }
  wshape <- function(k, vk) {
    iv <- match(vk, V); kk <- match(k, varying); rho <- kshape$rho[, kk, iv]
    if (all(rho == 1)) { st <- wstep(vk); ig <- st$indexG; storage.mode(ig) <- "integer"; return(list(Wd = as.matrix(st$Wd), ig = ig, key = "iso")) }
    key <- paste(kk, iv)
    if (is.null(ks_memo[[key]])) {
      th <- kshape$th[, kk, iv]; NN <- kstep(vk)$NN
      D <- sqrt((cos(th) * ks_dx + sin(th) * ks_dy)^2 / rho + (-sin(th) * ks_dx + cos(th) * ks_dy)^2 * rho)
      ig <- t(apply(D, 1, function(d) order(d)[seq_len(NN)])); storage.mode(ig) <- "integer"
      ds <- matrix(D[cbind(rep(seq_len(n), NN), as.vector(ig))], n); u <- ds / ds[, NN]
      ks_memo[[key]] <- list(Wd = (u < 1) * (1 - u^2)^2, ig = ig, key = key)
    }
    ks_memo[[key]]
  }
  fit_shape <- function(vars, vk) {
    Xa <- X[, vars, drop = FALSE]; pen <- as.numeric(ridge_pen(vars))
    beta <- matrix(0, n, length(vars), dimnames = list(NULL, vars)); Hd <- matrix(0, n, n); ops <- list()
    for (k in vars) {
      w <- wshape(k, vk)
      if (is.null(ops[[w$key]])) {
        z <- .Call("_mgwrsar_ridge_ops_cpp", w$Wd, w$ig, Xa, pen, nth, PACKAGE = "mgwrsar")
        if (!all(z$ok)) stop("tdsb_mgwr: kshape: singular local regression at bandwidth ", vk, ".", call. = FALSE)
        ops[[w$key]] <- z$A
      }
      Ak <- matrix(ops[[w$key]][, , match(k, vars)], n)
      beta[, k] <- rowSums(Ak * matrix(dataw$e0[w$ig], n))
      ix <- cbind(rep(seq_len(n), ncol(Ak)), as.vector(w$ig))
      Hd[ix] <- Hd[ix] + as.vector(X[, k] * Ak)
    }
    fit <- rowSums(Xa * beta)
    m <- ridge_tmpl
    m@Betav <- beta
    m@Shat <- matrix(0, 0, 0)
    attr(m, "Hs") <- list(val = NULL, ig = NULL, dense = Hd)
    m@fit <- fit
    m@residuals <- dataw$e0 - fit
    m
  }

  fit_gwr <- function(vars, vk) {
    if (ridge > 0) m <- fit_ridge(vars, vk) else {
    controlv <- control
    kk <- kstep(vk)
    controlv$NN <- kk$NN
    controlv$get_s <- TRUE
    controlv$indexG <- .mgwrsar_cols(G$indexG, kk$NN)
    controlv$dists <- list(dist_s = .mgwrsar_cols(G$dists[["dist_s"]], kk$NN))
    f <- as.formula(paste0("e0 ~ -1 + ", paste0(vars, collapse = " + ")))
    m <- MGWRSAR(formula = f, data = dataw, coords = coords, fixed_vars = NULL,
                 kernels = kernels, H = kk$H, Model = "GWR", control = controlv)
    igk <- controlv$indexG; storage.mode(igk) <- "integer"
    ## the engine returns the dense hat matrix: kept for the dense products
    attr(m, "Hs") <- if (ncol(igk) > sparse_ratio * n) list(val = NULL, ig = igk, dense = m@Shat) else
      list(val = matrix(m@Shat[cbind(rep(seq_len(n), ncol(igk)), as.vector(igk))], n), ig = igk)
    m@Shat <- matrix(0, 0, 0)
    }
    dS <- if (global_crit == "loocv") boost_diag(S, attr(m, "Hs"))
    tS <- if (is.null(dS)) boost_trace(S, attr(m, "Hs")) else sum(dS)
    if (eta == 1) return(list(model = m, tS = tS, AICc = gcrit(residuals(m), tS, dS)))
    ## damped step: residual and trace of the state reached with a fraction eta
    d0 <- diag(S); tr0 <- sum(d0)
    tS <- tr0 + eta * (tS - tr0)
    if (!is.null(dS)) dS <- d0 + eta * (dS - d0)
    list(model = m, tS = tS, AICc = gcrit(dataw$e0 - eta * (dataw$e0 - residuals(m)), tS, dS))
  }

  ## Candidate fits read from shared moments (ridge learner, exact hat matrix,
  ## one core). The candidates of a bandwidth are ridge steps on subsets of
  ## the coefficients, fitted on the same residual with the same weights: the
  ## local cross-products of the subset are sub-blocks of those of all the
  ## coefficients, computed once per bandwidth and state (src/ridge_cand.cpp).
  ## A candidate fitted this way carries its criterion and its trace, not its
  ## hat matrix ($model = NULL); the retained one is refitted by fit_gwr().
  ## Same criterion as fit_gwr() up to rounding.
  fast_cand <- FALSE   # set before the cycles, once the options are read
  state_id <- 0L
  mom <- NULL
  moments <- function(vk) {
    if (is.null(mom) || mom$id != state_id || mom$vk != vk) {
      st <- wstep(vk)
      ig <- st$indexG; storage.mode(ig) <- "integer"
      z <- .Call("_mgwrsar_ridge_moments_cpp", as.matrix(st$Wd), ig, X, as.numeric(dataw$e0), S, nth, PACKAGE = "mgwrsar")
      z$id <- state_id; z$vk <- vk
      mom <<- z
    }
    mom
  }
  fit_light <- function(vars, vk) {
    z <- moments(vk)
    r <- .Call("_mgwrsar_ridge_cand_cpp", z$M, z$b, z$c, z$wself, z$ok, X, match(vars, varying),
               as.numeric(ridge_pen(vars)), nth, PACKAGE = "mgwrsar")
    if (!all(r$ok)) return(fit_gwr(vars, vk))
    d0 <- diag(S)
    dS <- d0 + eta * (r$dH - r$dHS)
    list(model = NULL, tS = sum(d0) + eta * (sum(r$dH) - sum(r$dHS)),
         AICc = gcrit(dataw$e0 - eta * r$fit, sum(d0) + eta * (sum(r$dH) - sum(r$dHS)), dS))
  }
  ## probe mode: moments of the residual of the response (first column) and of
  ## the probe residuals, shared by the candidates of a bandwidth
  pmom <- NULL
  pmoments <- function(vk) {
    if (is.null(pmom) || pmom$id != state_id || pmom$vk != vk) {
      st <- wstep(vk)
      ig <- st$indexG; storage.mode(ig) <- "integer"
      Wd <- as.matrix(st$Wd)
      ## c_i = sum_j w_ij x_j C(j, i) with C = RZ Z' / probes, the probe
      ## estimate of I - S: the candidates are then read as in the exact mode
      z <- .Call("_mgwrsar_ridge_moments_probe_cpp", Wd, ig, X, as.numeric(dataw$e0), RZ, Z, nth, PACKAGE = "mgwrsar")
      z$id <- state_id; z$vk <- vk; z$Wd <- Wd; z$ig <- ig
      pmom <<- z
    }
    pmom
  }
  ## retained step: increments of the coefficients and fitted values of the
  ## step on the residuals of the probes (hat rows applied, not stored)
  probe_fit <- function(vars, vk) {
    z <- pmoments(vk)
    r <- .Call("_mgwrsar_ridge_step_apply_cpp", z$Wd, z$ig, X[, vars, drop = FALSE], cbind(as.numeric(dataw$e0), RZ),
               as.numeric(ridge_pen(vars)), nth, PACKAGE = "mgwrsar")
    if (!all(r$ok)) stop("tdsb_mgwr: ridge: singular local regression at bandwidth ", vk, ".", call. = FALSE)
    r
  }
  fit_probe <- function(vars, vk) {
    z <- pmoments(vk)
    r <- .Call("_mgwrsar_ridge_cand_cpp", z$M, z$b, z$c, z$wself, z$ok, X, match(vars, varying),
               as.numeric(ridge_pen(vars)), nth, PACKAGE = "mgwrsar")
    if (!all(r$ok)) stop("tdsb_mgwr: ridge: singular local regression at bandwidth ", vk, ".", call. = FALSE)
    tS1 <- trS() + eta * sum(r$dHS)
    list(model = NULL, tS = tS1, AICc = gcrit(dataw$e0 - eta * r$fit, tS1, NULL))
  }
  fit_cand <- function(vars, vk) if (probe) fit_probe(vars, vk) else if (fast_cand) fit_light(vars, vk) else fit_gwr(vars, vk)

  ## fits of several candidate sets at one bandwidth. With several cores
  ## (unix only), forked processes return the criterion and the trace of each
  ## candidate, not its hat matrix, while this process fits `master`; a
  ## candidate that is retained is refitted here. Results are those of the
  ## sequential computation.
  eval_batch <- function(sets, vk, master = NULL) {
    ns <- length(sets); out <- vector("list", ns); mres <- NULL
    # this process fits `master` and, when there are fewer forked processes
    # than candidates, its share of the candidates, so that the loads are even
    own <- integer(0)
    if (use_fork && ns > 0) {
      share <- ceiling((ns + !is.null(master)) / ncore)
      own <- seq_len(min(ns, max(0L, share - !is.null(master))))
      if (ncore - 1L >= ns) own <- integer(0)
    }
    rest <- setdiff(seq_len(ns), own)
    nw <- min(length(rest), ncore - 1L)
    jobs <- list(); grp <- list()
    if (use_fork && nw >= 1) {
      grp <- unname(split(rest, rep_len(seq_len(nw), length(rest))))
      jobs <- lapply(grp, function(ix) parallel::mcparallel(
        lapply(sets[ix], function(v) { z <- fit_gwr(v, vk); list(model = NULL, tS = z$tS, AICc = z$AICc) }),
        mc.set.seed = FALSE, silent = TRUE))
    }
    if (!is.null(master)) mres <- fit_gwr(master, vk)
    for (j in own) out[[j]] <- fit_cand(sets[[j]], vk)
    if (length(jobs) > 0) {
      got <- parallel::mccollect(jobs)
      for (g in seq_along(grp)) {
        r <- got[[g]]
        if (is.list(r) && length(r) == length(grp[[g]]) && !inherits(r, "try-error")) out[grp[[g]]] <- r
      }
    }
    for (j in which(vapply(out, is.null, logical(1)))) out[[j]] <- fit_cand(sets[[j]], vk)
    list(res = out, master = mres)
  }

  ## weight of the change brought to each coefficient (rows) at each
  ## bandwidth (columns) in each cycle: mean square of the increment of
  ## x_k * beta_k
  nV <- length(V)
  HMc <- array(0, dim = c(K, nV, ncycles), dimnames = list(varying, V, paste0("cycle", seq_len(ncycles))))
  retained <- integer(ncycles)
  HOPT <- stats::setNames(rep(n, K), varying)
  HBETA <- list(BETA)
  path <- matrix(NA_real_, nrow = nV * ncycles, ncol = 5,
                 dimnames = list(NULL, c("cycle", "v", "AICc", "tS", "SSR")))
  HRMSE <- NULL
  if (!is.null(TRUEBETA)) {
    TRUEBETA <- as.matrix(TRUEBETA)
    HRMSE <- matrix(NA_real_, nrow = nV * ncycles + 1, ncol = K + 1,
                    dimnames = list(NULL, c(paste0("RMSE_", varying), "meanRMSE")))
    HRMSE[1, 1:K] <- sqrt(colMeans((TRUEBETA - BETA)^2))
    HRMSE[1, K + 1] <- mean(HRMSE[1, 1:K])
  }

  ## the OLS fit is the reference to beat
  path0 <- c(0, n, gcrit(dataw$e0, K, dgS()), K, sum(dataw$e0^2))
  best <- list(AICc = gcrit(dataw$e0, K, dgS()), BETA = BETA, S = S, tS = K, H = HOPT, r = 0L)
  if (do_track) best$DGk <- DGk
  if (get_se && !probe) best$Pk <- Pk
  if (probe) best$RZ <- RZ
  last_model <- NULL
  guards <- c(entry = 0L, exit = 0L)
  skipped <- 0L
  var_glob <- apply(X, 2, stats::var)
  refused <- 0L
  ## Record of the "with / without" fits of each coefficient at each bandwidth
  ## (control_tds$trace_ww = f, the window of the localized AICc as a fraction
  ## of n; experimental, one core, exact hat matrix). Nothing is changed in the
  ## path. For an active coefficient the fit "with" is the reference and the fit
  ## "without" its exit candidate; for a coefficient at rest the fit "with" is
  ## its entry candidate and the fit "without" the reference. Recorded, for the
  ## states reached after the damped step: the two criteria; R1, R2, R3 = RSS
  ## with k, without k (the others refitted), without k (the others unchanged);
  ## the share of locations where the localized AICc prefers "with" and the
  ## correlation of the localized gain with its mean over the 10 nearest
  ## neighbours; with TRUEBETA, the share of locations where the increment of k
  ## brings beta_k closer to the truth, and the agreement of the localized and
  ## of the global decision with it. Returned in attr(HM, "with_without"); the
  ## localized gains (one column per record) in attr(HM, "ww_gain") when
  ## control_tds$trace_ww_maps is TRUE.
  ## Identification index as a coefficient-specific learning rate
  ## (control_tds$ident = TRUE, experimental; ident_pow, default 1). For each
  ## coefficient k of the step, with R1 the RSS after the damped step, R2 the
  ## RSS after the step fitted without k (the others refitted) and R3 the RSS
  ## after the step with the increment of k removed (the others unchanged), the
  ## index min(1, max(0, (R2 - R1) / (R3 - R1)))^ident_pow multiplies the
  ## increment of k: 1 when the other coefficients cannot take over the
  ## correction of k, 0 when they take it over entirely. The fits without k are
  ## the exit candidates of the step (refitted when the active set changed).
  ## The step stays linear given the indices and its hat matrix exact; the
  ## indices are in attr(HM, "ident").
  ident_on <- isTRUE(control_tds$ident)
  ident_pow <- if (is.null(control_tds$ident_pow)) 1 else control_tds$ident_pow
  ident_crit <- if (is.null(control_tds$ident_crit)) "rss" else control_tds$ident_crit
  IDENT_LOG <- list()
  if (ident_on && (!exact || use_fork || ridge <= 0 || do_freeze || get_se || !is.null(control_tds$kshape)))
    stop("tdsb_mgwr: ident requires the exact hat matrix, one core, the ridge learner, no local freezing, no get_se, no kshape.", call. = FALSE)
  trace_ww <- control_tds$trace_ww
  if (isTRUE(trace_ww)) trace_ww <- 0.4
  WW <- list(); WWG <- list()
  if (!is.null(trace_ww)) {
    if (!exact || use_fork) stop("tdsb_mgwr: trace_ww requires the exact hat matrix and one core.", call. = FALSE)
    ww_D <- as.matrix(stats::dist(coords)); ww_o <- t(apply(ww_D, 1, order)); nwf_ww <- round(trace_ww * n)
    ww_W <- if (nwf_ww >= n - 1L) matrix(1, n, n) else { u <- ww_D / ww_D[cbind(seq_len(n), ww_o[, nwf_ww + 1L])]; (u < 1) * (1 - u^2)^2 }
    ww_N <- rowSums(ww_W); ww_nb <- ww_o[, 2:11]; rm(ww_D, ww_o)
    ww_lc <- function(e, p) { pp <- as.vector(ww_W %*% p); den <- ww_N - pp - 2
      as.vector(log(as.vector(ww_W %*% e^2) / ww_N)) + ifelse(den > 0, (ww_N + pp) / den, Inf) }
  }
  ww_rec <- function(k, fw, fo, status) {
    gm <- function(f) if (is.null(f$model)) list(fit = rep(0, n), dg = diag(S), bk = rep(0, n)) else {
      m <- f$model; d0 <- diag(S)
      list(fit = dataw$e0 - residuals(m), dg = d0 + eta * (boost_diag(S, attr(m, "Hs")) - d0),
           bk = if (k %in% colnames(m@Betav)) m@Betav[, k] else rep(0, n)) }
    a <- gm(fw); b <- gm(fo); e0 <- dataw$e0
    ew <- e0 - eta * a$fit; eo <- e0 - eta * b$fit; e3 <- e0 - eta * (a$fit - X[, k] * a$bk)
    g <- ww_lc(eo, b$dg) - ww_lc(ew, a$dg); g[!is.finite(g)] <- NA
    rec <- data.frame(cycle = cy, step = i, v = vk, coef = k, status = status, nactive = length(active), aicc_w = fw$AICc, aicc_o = fo$AICc,
                      R1 = sum(ew^2), R2 = sum(eo^2), R3 = sum(e3^2), share_w = mean(g > 0, na.rm = TRUE),
                      coherence = suppressWarnings(stats::cor(g, rowMeans(matrix(g[ww_nb], n), na.rm = TRUE), use = "complete.obs")),
                      oracle_share = NA_real_, acc_local = NA_real_, acc_global = NA_real_)
    if (!is.null(TRUEBETA)) { kk <- match(k, varying)
      orc <- abs(BETA[, kk] + eta * a$bk - TRUEBETA[, kk]) < abs(BETA[, kk] - TRUEBETA[, kk])
      rec$oracle_share <- mean(orc); rec$acc_local <- mean((g > 0) == orc, na.rm = TRUE); rec$acc_global <- mean((fw$AICc < fo$AICc) == orc) }
    WW[[length(WW) + 1L]] <<- rec
    if (isTRUE(control_tds$trace_ww_maps)) WWG[[length(WWG) + 1L]] <<- g
  }

  ## light candidates: not when the models of the candidates are used
  ## (trace_ww, ident, freeze_rule = "refit") or with forked candidates
  fast_cand <- ridge > 0 && exact && !use_fork && is.null(kshape) && is.null(trace_ww) && !ident_on &&
    !(do_freeze && freeze_rule == "refit") && !isFALSE(control_tds$fast_cand)

  ## cycles of top-down descent: each cycle restarts from the largest
  ## bandwidth with every coefficient active, from the best state reached so
  ## far. A coefficient of intermediate scale is met by the first descent
  ## while the finer coefficients are still unresolved; the next cycle meets
  ## it again on a cleaner residual.
  for (cy in seq_len(ncycles)) {
    BETA <- best$BETA; S <- best$S; HOPT <- best$H
    if (do_track) DGk <- best$DGk
    if (get_se && !probe) Pk <- best$Pk
    if (probe) RZ <- best$RZ
    if (do_freeze) {
      HFZ <- if (is.null(best$HFZ)) matrix(n, n, K, dimnames = list(NULL, varying)) else best$HFZ
    }
    dataw$e0 <- Y - rowSums(BETA * X)
    state_id <- state_id + 1L
    active <- varying
    stabilized <- character(0)
    stall <- 0L
    if (verbose) cat("\n--- cycle", cy)

    for (i in seq_along(V)) {
      vk <- V[i]
      ex_set <- NULL; ex_fit <- NULL
      ## candidate sets of this bandwidth. Entries: a stabilized coefficient
      ## added to the active set. Exits: an active coefficient dropped.
      entry_sets <- lapply(stabilized, function(k) intersect(varying, c(active, k)))
      exit_sets <- if (length(active) > 1) lapply(active, function(k) setdiff(active, k)) else list()

      ## reference: GWR on the active set, or the current state when every
      ## coefficient is stabilized (no update at this bandwidth). With several
      ## cores, the entry candidates and the exit candidates of the current
      ## active set are fitted by forked processes while this process fits
      ## the reference.
      state_ref <- function() {
        tS0 <- trS()
        list(model = NULL, tS = tS0, AICc = gcrit(dataw$e0, tS0, dgS()))
      }
      spec <- NULL
      if (use_fork) {
        bt <- eval_batch(c(entry_sets, exit_sets), vk, master = if (length(active) > 0) active)
        ref <- if (length(active) > 0) bt$master else state_ref()
        cand_in <- bt$res[seq_along(entry_sets)]
        spec <- bt$res[length(entry_sets) + seq_along(exit_sets)]
      } else {
        ref <- if (length(active) > 0) fit_cand(active, vk) else state_ref()
        cand_in <- lapply(entry_sets, fit_cand, vk = vk)
        if (!is.null(trace_ww)) for (j in seq_along(entry_sets)) ww_rec(stabilized[j], cand_in[[j]], ref, "rest")
      }
      if (verbose) cat("\n v =", vk, " active:", paste(active, collapse = " "),
                       " AICc =", ref$AICc, " tS =", ref$tS)

      ## entries: a stabilized coefficient becomes active again if adding it
      ## lowers the AICc of the reference. Several entries accepted one by one
      ## are kept together only if the joint fit also beats the reference;
      ## otherwise only the best single entry is kept (entry guard).
      entered <- FALSE
      if (length(stabilized) > 0) {
        aic <- vapply(cand_in, function(z) z$AICc, numeric(1))
        ok <- which(is.finite(aic) & aic < ref$AICc)
        if (length(ok) > 1) {
          joint <- fit_cand(intersect(varying, c(active, stabilized[ok])), vk)
          if (is.finite(joint$AICc) && joint$AICc < ref$AICc) {
            active <- intersect(varying, c(active, stabilized[ok])); ref <- joint
          } else {
            guards["entry"] <- guards["entry"] + 1L
            ok <- ok[which.min(aic[ok])]
          }
        }
        if (length(ok) == 1) {
          active <- entry_sets[[ok]]; ref <- cand_in[[ok]]
        }
        entered <- length(ok) > 0
        stabilized <- setdiff(varying, active)
      }

      ## exits: an active coefficient is stabilized if dropping it lowers the
      ## AICc of the reference fitted on the same active set (after the
      ## entries). Several exits are applied together only if the joint fit
      ## also beats the reference; otherwise only the best single exit is
      ## applied (exit guard). If every active coefficient exits, nothing is
      ## updated at this bandwidth.
      if (length(active) > 1) {
        if (entered || is.null(spec)) {
          exit_sets <- lapply(active, function(k) setdiff(active, k))
          # the reference of the new active set is refitted here when it came
          # from a forked candidate (criterion only, no hat matrix)
          bt <- eval_batch(exit_sets, vk, master = if (is.null(ref$model) && !fast_cand && !probe) active)
          if (!is.null(bt$master)) ref <- bt$master
          cand <- bt$res
        } else cand <- spec
        aic <- vapply(cand, function(z) z$AICc, numeric(1))
        if (!is.null(trace_ww)) for (j in seq_along(active)) ww_rec(active[j], ref, cand[[j]], "active")
        ex_set <- active; ex_fit <- cand
        ok <- which(is.finite(aic) & aic < ref$AICc)
        if (length(ok) == length(active)) {
          active <- character(0)
        } else {
          if (length(ok) > 1) {
            joint <- fit_cand(active[-ok], vk)
            if (is.finite(joint$AICc) && joint$AICc < ref$AICc) {
              active <- active[-ok]; ref <- joint
            } else {
              guards["exit"] <- guards["exit"] + 1L
              ok <- ok[which.min(aic[ok])]
            }
          }
          if (length(ok) == 1) {
            active <- exit_sets[[ok]]; ref <- cand[[ok]]
          }
        }
        stabilized <- setdiff(varying, active)
      }
      ## the retained fit needs its hat matrix: refitted when it came from a
      ## forked candidate
      ## forked candidate; a light candidate already has its criterion and
      ## its trace, only its step is computed
      if (length(active) > 0 && is.null(ref$model) && !probe) {
        if (fast_cand) ref$model <- fit_ridge(active, vk) else ref <- fit_gwr(active, vk)
      }

      ## no active coefficient at this bandwidth: no update, one step without
      ## gain; the next bandwidth starts with the entry tests
      if (length(active) == 0) {
        skipped <- skipped + 1L
        stall <- stall + 1L
        if (stall > max_stall) break
        next
      }

      ## optional rule: the step is applied only if it lowers the AICc of the
      ## current state (the AICc of the candidate fit is the AICc after update)
      if (update_rule == "improve" && !(ref$AICc < gcrit(dataw$e0, trS(), dgS()))) {
        refused <- refused + 1L
        stall <- stall + 1L
        if (stall > max_stall) break
        next
      }

      ## boosting update
      if (probe) {
        ## probe mode: increments of the coefficients from the moments of the
        ## bandwidth, residuals of the probes updated, trace re-estimated
        ps <- probe_fit(active, vk)
        dB <- ps$beta; colnames(dB) <- active
        RZ <- RZ - eta * ps$fit[, -1L, drop = FALSE]
        tS <- trS()
        PSTEPS[[length(PSTEPS) + 1L]] <- list(cy = cy, i = i, vk = vk, act = active)
      } else {
      m <- ref$model
      last_model <- m
      if (do_track && !(cy %in% freeze_cycles)) {
        ## global step in a cycle without local freezing: diagonal of S tracked
        act <- colnames(m@Betav)
        DGk[, act] <- DGk[, act] + eta * step_diag(act, vk, S, sp_diag(attr(m, "Hs")))
      } else if (do_freeze) {
        ## local freezing: for each active coefficient and each location, the
        ## increment of the step is applied only if it lowers the localized
        ## AICc at that location (the other coefficients left unchanged).
        ## A location refused at one step is offered the increment again at
        ## the next one (a definitive freeze, tried, stops the coefficients of
        ## fine scale at the plateau of the local criterion between scales).
        ## The step remains linear:
        ## the hat matrix of the masked step is computed with the masked rows
        ## of the design on its left side.
        act <- colnames(m@Betav)
        set_window(vk)
        dg0 <- rowSums(DGk)
        if (freeze_rule == "refit") {
          ## decision from the two joint fits of the step (experimental): the
          ## increment of coefficient k is applied at a location if the
          ## localized AICc of the state reached with the fit of the active
          ## set is below that of the state reached with the fit without k,
          ## the other coefficients refitted (its exit candidate; no step when
          ## k is alone). With freeze_entry, a coefficient at rest enters at
          ## the locations where the fit that includes it has the smaller
          ## localized AICc, if they are at least freeze_entry_min of the sample.
          lst <- function(mo) if (is.null(mo)) lcrit(dataw$e0, dg0) else
            lcrit(dataw$e0 - eta * (dataw$e0 - residuals(mo)), dg0 + eta * (boost_diag(S, attr(mo, "Hs")) - diag(S)))
          Lw <- lst(m)
          fo <- if (length(act) == 1L) list(NULL) else if (identical(ex_set, act)) lapply(ex_fit, `[[`, "model") else
            lapply(act, function(k) fit_gwr(setdiff(act, k), vk)$model)
          mask <- matrix(TRUE, n, length(act), dimnames = list(NULL, act))
          for (j in seq_along(act)) { cmp <- Lw < lst(fo[[j]]); mask[, j] <- !is.na(cmp) & cmp }
          if (freeze_entry && length(act) < K) {
            ent <- NULL
            for (k in setdiff(varying, act)) {
              cmp <- lst(fit_gwr(intersect(varying, c(act, k)), vk)$model) < Lw; cmp <- !is.na(cmp) & cmp
              if (mean(cmp) >= freeze_entry_min) ent <- cbind(ent, matrix(cmp, dimnames = list(NULL, k)))
            }
            if (!is.null(ent)) {
              act <- intersect(varying, c(act, colnames(ent)))
              m <- fit_ridge(act, vk)
              mask <- cbind(mask, ent)[, act, drop = FALSE]
            }
          }
          inc <- step_diag(act, vk, S, sp_diag(attr(m, "Hs")))
        } else {
        inc <- step_diag(act, vk, S, sp_diag(attr(m, "Hs")))
        c0 <- lcrit(dataw$e0, dg0)
        mask <- matrix(TRUE, n, length(act), dimnames = list(NULL, act))
        for (k in act) {
          cmp <- lcrit(dataw$e0 - eta * X[, k] * m@Betav[, k], dg0 + eta * inc[, k]) < c0
          mask[, k] <- !is.na(cmp) & cmp
        }
        }
        fl <- c(cycle = cy, bandwidth = vk, stats::setNames(rep(NA_real_, K), varying))
        fl[act] <- 1 - colMeans(mask)
        FREEZE_LOG[[length(FREEZE_LOG) + 1L]] <- fl
        mm <- fit_ridge(act, vk, Xi = X[, act, drop = FALSE] * mask)
        attr(m, "Hs") <- attr(mm, "Hs")
        m@Betav <- m@Betav * mask
        DGk[, act] <- DGk[, act] + eta * inc * mask
        ## smallest bandwidth at which each coefficient was updated, location by location
        HFZ[, act] <- ifelse(mask, pmin(HFZ[, act], vk), HFZ[, act])
      }
      if (ident_on) {
        act <- colnames(m@Betav); wk <- stats::setNames(rep(1, length(act)), act)
        if (length(act) > 1L) {
          fo <- if (identical(ex_set, act)) ex_fit else lapply(act, function(k) fit_gwr(setdiff(act, k), vk))
          ## ident_crit = "loocv": leave-one-out sums in place of the RSS (leverages
          ## after the damped step; those of the fit with k for R3, an approximation)
          d0i <- diag(S); lev <- function(mo) d0i + eta * (boost_diag(S, attr(mo, "Hs")) - d0i)
          rs <- if (ident_crit == "loocv") function(e, d) sum(ifelse(d < 1, (e / (1 - d))^2, 1e300)) else function(e, d) sum(e^2)
          fitw <- dataw$e0 - residuals(m); dw <- if (ident_crit == "loocv") lev(m) else NULL; R1 <- rs(dataw$e0 - eta * fitw, dw)
          for (j in seq_along(act)) {
            R2 <- rs(dataw$e0 - eta * (dataw$e0 - residuals(fo[[j]]$model)), if (ident_crit == "loocv") lev(fo[[j]]$model))
            R3 <- rs(dataw$e0 - eta * (fitw - X[, act[j]] * m@Betav[, act[j]]), dw)
            if (R3 > R1) wk[j] <- min(1, max(0, (R2 - R1) / (R3 - R1)))^ident_pow
          }
        }
        il <- c(cycle = cy, bandwidth = vk, stats::setNames(rep(NA_real_, K), varying)); il[act] <- wk
        IDENT_LOG[[length(IDENT_LOG) + 1L]] <- il
        if (any(wk < 1)) {
          mm <- fit_ridge(act, vk, Xi = sweep(X[, act, drop = FALSE], 2, wk, "*"))
          attr(m, "Hs") <- attr(mm, "Hs")
          m@Betav <- sweep(m@Betav, 2, wk, "*")
        }
      }
      if (get_se) {
        ## P_k <- P_k + eta M_k A_k (I - S), with the state S before the step
        ops <- step_ops(colnames(m@Betav), vk)
        for (k in names(ops$val)) {
          Ak <- list(val = ops$val[[k]], ig = ops$ig)
          if (do_freeze && cy %in% freeze_cycles) Ak$val <- Ak$val * mask[, k]
          Pk[[k]] <- sp_update(Pk[[k]], Ak, S, eta)
        }
      }
      S <- boost_step(S, attr(m, "Hs"), eta)
      tS <- sum(diag(S))
      dB <- m@Betav
      }
      BETA_old <- BETA
      BETA[, colnames(dB)] <- BETA[, colnames(dB)] + (if (eta == 1) dB else eta * dB)
      HMc[, i, cy] <- colMeans((X * (BETA - BETA_old))^2)
      dataw$e0 <- Y - rowSums(BETA * X)
      state_id <- state_id + 1L
      AICc <- gcrit(dataw$e0, tS, dgS())
      HOPT[active] <- pmin(HOPT[active], vk)
      r <- (cy - 1L) * nV + i
      path[r, ] <- c(cy, vk, AICc, tS, sum(dataw$e0^2))
      HBETA[[r + 1]] <- BETA
      if (!is.null(HRMSE)) {
        HRMSE[r + 1, 1:K] <- sqrt(colMeans((TRUEBETA - BETA)^2))
        HRMSE[r + 1, K + 1] <- mean(HRMSE[r + 1, 1:K])
      }
      if (verbose) cat("\n   updated: AICc =", AICc, " tS =", tS)

      stall <- stall + 1L
      if (is.finite(AICc) && (best$AICc - AICc) / abs(best$AICc) >= tol) {
        best <- list(AICc = AICc, BETA = BETA, S = S, tS = tS, H = HOPT, r = r)
        if (do_track) best$DGk <- DGk
        if (get_se && !probe) best$Pk <- Pk
        if (probe) best$RZ <- RZ
        if (do_freeze) best$HFZ <- HFZ
        retained[cy] <- i
        stall <- 0L
      }
      if (stall > max_stall) break
    }
    ## a cycle without gain ends the cycles
    if (retained[cy] == 0L) break
  }

  ## cumulated weights of the steps that belong to the returned model
  HM <- matrix(0, nrow = K, ncol = nV, dimnames = list(varying, V))
  for (cy in seq_len(ncycles)) if (retained[cy] > 0L)
    HM[, seq_len(retained[cy])] <- HM[, seq_len(retained[cy]), drop = FALSE] +
      HMc[, seq_len(retained[cy]), cy, drop = TRUE]

  ## returned model: state of the best step
  if (probe) {
    ## template of the returned object: a GWR fit at the smallest bandwidth, without its hat matrix
    controlv <- control; kk <- kstep(V[nV])
    controlv$NN <- kk$NN; controlv$get_s <- FALSE
    controlv$indexG <- .mgwrsar_cols(G$indexG, kk$NN)
    controlv$dists <- list(dist_s = .mgwrsar_cols(G$dists[["dist_s"]], kk$NN))
    last_model <- MGWRSAR(formula = as.formula(paste0("e0 ~ -1 + ", paste0(varying, collapse = " + "))),
                          data = dataw, coords = coords, fixed_vars = NULL, kernels = kernels,
                          H = kk$H, Model = "GWR", control = controlv)
  }
  if (is.null(last_model)) last_model <- fit_gwr(varying, V[1])$model
  out <- last_model
  out@Model <- "tdsb_gwr"
  out@fixed_vars <- character(0)
  out@Betav <- best$BETA
  ## bandwidths returned as numbers of neighbours (adaptive kernel) or as
  ## distances (fixed kernel; nominal numbers of neighbours in attr "nominal")
  hout <- function(v) if (adaptive) v else { h <- vapply(v, hfix, numeric(1)); attributes(h) <- attributes(v); h }
  out@H <- hout(best$H)
  if (!adaptive) attr(out@H, "nominal") <- best$H
  out@AICc <- best$AICc
  out@fit <- rowSums(best$BETA * X)
  out@residuals <- Y - out@fit
  out@RMSE <- sqrt(mean(out@residuals^2))
  out@V <- hout(c(n, V))
  out@X <- X
  out@Y <- Y
  out@HBETA <- HBETA
  attr(HM, "retained") <- retained
  attr(HM, "by_cycle") <- HMc
  attr(HM, "guard_rejections") <- guards
  attr(HM, "skipped_bandwidths") <- skipped
  if (do_freeze)
    attr(HM, "local_freeze") <- list(window = if (is.null(freeze_rel)) local_freeze else c(rel = freeze_rel, min = freeze_min),
                                     H_local = if (is.null(best$HFZ)) NULL else hout(best$HFZ),
                                     share_refused = if (length(FREEZE_LOG)) do.call(rbind, FREEZE_LOG) else NULL)
  attr(HM, "refused_steps") <- refused
  if (length(IDENT_LOG)) attr(HM, "ident") <- do.call(rbind, IDENT_LOG)
  if (length(WW)) { attr(HM, "with_without") <- do.call(rbind, WW); if (length(WWG)) attr(HM, "ww_gain") <- do.call(cbind, WWG) }
  if (is.finite(orders)) attr(HM, "boost_order") <- list(order = orders, eta = eta)
  out@HM <- HM
  out@Shat <- if (probe) matrix(0, 0, 0) else best$S
  out@TS <- if (probe) numeric(0) else diag(best$S)
  out@tS <- best$tS
  out@edf <- n - best$tS
  if (probe) attr(HM, "probes") <- c(trace = nprobe, se = if (get_se) nprobe_se else NA, seed = probe_seed)
  if (probe) out@HM <- HM
  if (get_se && probe) {
    ## standard errors by probes: the retained path is replayed on probes_se
    ## sign vectors z; P_k z starts from the OLS coefficients of z and
    ## receives eta times the local coefficients of each step fitted on the
    ## residual of z; var(beta_k(i)) = sigma^2 mean_z (P_k z)_i^2
    sigma2 <- sum(out@residuals^2) / (n - best$tS)
    Zs <- probe_signs(nprobe_se, probe_seed + 1L)
    b0 <- XtXiXt %*% Zs
    PB <- array(rep(t(b0), each = n), c(n, nprobe_se, K), dimnames = list(NULL, NULL, varying))
    RZs <- Zs - X %*% b0
    keep <- vapply(PSTEPS, function(p) p$i <= retained[p$cy], logical(1))
    for (p in PSTEPS[keep]) {
      st <- wstep(p$vk); ig <- st$indexG; storage.mode(ig) <- "integer"
      z <- .Call("_mgwrsar_ridge_moments_multi_cpp", as.matrix(st$Wd), ig, X, RZs, nth, PACKAGE = "mgwrsar")
      r <- .Call("_mgwrsar_ridge_cand_multi_cpp", z$M, z$B, z$ok, X, match(p$act, varying),
                 as.numeric(ridge_pen(p$act)), 2L, nth, PACKAGE = "mgwrsar")
      for (a in seq_along(p$act))
        PB[, , p$act[a]] <- PB[, , p$act[a]] + eta * r$beta[, (a - 1L) * nprobe_se + seq_len(nprobe_se), drop = FALSE]
      RZs <- RZs - eta * r$fit
    }
    out@sev <- vapply(varying, function(k) sqrt(sigma2 * rowMeans(PB[, , k]^2)), numeric(n))
    colnames(out@sev) <- varying
    attr(out@sev, "probes") <- nprobe_se
    ## trace of the returned model re-estimated on these probes, which took no
    ## part in the choices of the path: a check of the trace used in the
    ## descent, whose probes also drove the selection of the candidates
    attr(out@sev, "trace_check") <- K + sum(Zs * (Zs - X %*% b0 - RZs)) / nprobe_se
  } else if (get_se) {
    sigma2 <- sum(out@residuals^2) / (n - best$tS)
    out@sev <- vapply(varying, function(k) sqrt(sigma2 * rowSums(best$Pk[[k]]^2)), numeric(n))
    if (n == 1L) out@sev <- matrix(out@sev, nrow = 1L)
    colnames(out@sev) <- varying
    ## exactness checks: sum_k diag(x_k) P_k = S and P_k y = beta_k
    attr(out@sev, "check") <- c(
      hat = max(abs(Reduce(`+`, lapply(varying, function(k) X[, k] * best$Pk[[k]])) - best$S)),
      beta = max(abs(vapply(varying, function(k) as.numeric(best$Pk[[k]] %*% Y), numeric(n)) - best$BETA)))
  }

  if (!is.null(HRMSE)) {
    keep <- !is.na(HRMSE[, 1])
    out@HRMSE <- cbind(HRMSE[keep, , drop = FALSE],
                       rbind(path0, path)[keep, , drop = FALSE])
  }
  out@ctime <- as.numeric((proc.time() - start)[3])
  out
}

# Former name of tdsb_mgwr(), kept as an alias (documented with tdsb_mgwr).
atds_mgwr_fb <- tdsb_mgwr
