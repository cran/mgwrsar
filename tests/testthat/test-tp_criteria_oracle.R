# Oracle tests of the selection criteria with a subset of target points
# (control$TP != 1:n). Every quantity is compared with a reference computed by
# hand on a small synthetic sample (dense kernel weights, weighted least
# squares, explicit smoother matrix), not with a stored hash.
#
# With target points the local coefficients are estimated at the target points
# and interpolated elsewhere. Before 1.5.1 the criteria of that fit were wrong:
# the trace mixed leverages of the global OLS fit with the local ones and was
# then multiplied by n / length(TP) (AICc, AICctp, edf, AIC, BIC); the 'CV'
# criterion averaged residuals that are not leave-one-out outside the target
# points; the grid of search_bandwidths() lost its upper end (score NA) and, for
# a cross-validation criterion, scored in-sample fits; mixed models stopped
# with an index error.

library(testthat)
library(mgwrsar)

tpo_n <- 150L; tpo_m <- 40L
set.seed(7301)
tpo_co <- cbind(x = runif(tpo_n), y = runif(tpo_n))
tpo_dat <- data.frame(X1 = rnorm(tpo_n), X2 = rnorm(tpo_n))
tpo_b0 <- 2 * sin(2 * pi * tpo_co[, 1]); tpo_b1 <- 1 + 2 * (tpo_co[, 1] + tpo_co[, 2]); tpo_b2 <- 3 * tpo_co[, 2]
tpo_dat$Y <- tpo_b0 + tpo_b1 * tpo_dat$X1 + tpo_b2 * tpo_dat$X2 + rnorm(tpo_n, sd = 0.5)
tpo_dat$Ym <- tpo_b0 + tpo_b1 * tpo_dat$X1 + 1.5 * tpo_dat$X2 + rnorm(tpo_n, sd = 0.5)     # X2 with a constant coefficient
tpo_X <- cbind(1, tpo_dat$X1, tpo_dat$X2); tpo_Y <- tpo_dat$Y
tpo_TP <- sort(sample(tpo_n, tpo_m)); tpo_not <- setdiff(seq_len(tpo_n), tpo_TP)
tpo_D <- as.matrix(dist(tpo_co))
tpo_f <- Y ~ X1 + X2
tpo_q <- function(e) suppressWarnings(suppressMessages(e))
tpo_aicc <- function(e, ts) { k <- length(e); k * log(sum(e^2) / k) + k * log(2 * pi) + k * (k + ts) / (k - 1 - ts) }
# Gaussian weights of the observations around location i; adaptive bandwidth =
# distance to the H-th nearest observation (the location itself included)
tpo_w <- function(i, H, adaptive, loo = FALSE) {
  d <- tpo_D[i, ]; h <- if (adaptive) sort(d)[H] else H
  w <- exp(-0.5 * (d / h)^2); if (loo) w[i] <- 0; w
}
# local solver A_i = (X'W_iX)^{-1} X'W_i (p x n)
tpo_A <- function(i, H, adaptive, loo = FALSE, X = tpo_X) { w <- tpo_w(i, H, adaptive, loo); XtW <- t(X * w); solve(XtW %*% X, XtW) }
# smoother of the fit with target points: rows x_i'A_i at the target points,
# x_j' sum_i wt_ji A_i elsewhere, wt = row-standardised transpose of the
# row-standardised kernel weights of the target points
tpo_smoother <- function(TP, H, adaptive, X = tpo_X) {
  A <- lapply(TP, function(i) tpo_A(i, H, adaptive, X = X))
  K <- t(sapply(TP, function(i) { w <- tpo_w(i, H, adaptive); w / sum(w) }))
  S <- matrix(0, tpo_n, tpo_n)
  for (z in seq_along(TP)) S[TP[z], ] <- X[TP[z], ] %*% A[[z]]
  Wt <- t(K[, -TP]); Wt <- Wt / rowSums(Wt); notTP <- setdiff(seq_len(tpo_n), TP)
  for (r in seq_along(notTP)) S[notTP[r], ] <- X[notTP[r], ] %*% Reduce(`+`, Map(function(a, w) a * w, A, Wt[r, ]))
  S
}
# trace of the fitted smoother without any formula: the fit is linear in the
# response, so S_jj is the change of the j-th fitted value when y_j moves by 1
tpo_trace_by_perturbation <- function(fit_fun) {
  f0 <- fit_fun(tpo_Y)
  sum(vapply(seq_len(tpo_n), function(j) { y <- tpo_Y; y[j] <- y[j] + 1; fit_fun(y)[j] - f0[j] }, numeric(1)))
}

test_that("TP = 1:n given explicitly changes nothing", {
  a <- tpo_q(MGWRSAR(tpo_f, tpo_dat, tpo_co, NULL, "gauss", 20, "GWR", list(adaptive = TRUE)))
  b <- tpo_q(MGWRSAR(tpo_f, tpo_dat, tpo_co, NULL, "gauss", 20, "GWR", list(adaptive = TRUE, TP = seq_len(tpo_n))))
  expect_identical(c(a@AICc, a@AICctp, a@tS, a@edf, a@AIC, a@BIC), c(b@AICc, b@AICctp, b@tS, b@edf, b@AIC, b@BIC))
  expect_equal(a@AICc, a@AICctp, tolerance = 1e-12)
})

test_that("GWR with target points, gaussian kernel: traces, AICc and AICctp match the explicit smoother", {
  for (cfg in list(list(ad = TRUE, H = 20), list(ad = FALSE, H = 0.15))) {
    m <- tpo_q(MGWRSAR(tpo_f, tpo_dat, tpo_co, NULL, "gauss", cfg$H, "GWR", list(adaptive = cfg$ad, TP = tpo_TP)))
    S <- tpo_smoother(tpo_TP, cfg$H, cfg$ad)
    e <- as.numeric(tpo_Y - S %*% tpo_Y)
    expect_equal(m@fit, as.numeric(S %*% tpo_Y), tolerance = 1e-8)            # the smoother is the one of the fit
    expect_equal(m@residuals, e, tolerance = 1e-8)
    expect_equal(m@tS, sum(diag(S)), tolerance = 1e-8)                        # trace of the fitted smoother
    expect_equal(m@edf, tpo_n - sum(diag(S)), tolerance = 1e-8)
    expect_equal(m@AICc, tpo_aicc(e, sum(diag(S))), tolerance = 1e-8)         # n residuals, full trace
    expect_equal(m@AICctp, tpo_aicc(e[tpo_TP], sum(diag(S)[tpo_TP])), tolerance = 1e-8)   # target points only
    expect_equal(m@RMSEtp, sqrt(mean(e[tpo_TP]^2)), tolerance = 1e-8)
    # the trace is below that of the GWR with all locations and above the part of the target points
    full <- tpo_q(MGWRSAR(tpo_f, tpo_dat, tpo_co, NULL, "gauss", cfg$H, "GWR", list(adaptive = cfg$ad)))
    expect_lt(m@tS, full@tS)
    expect_gt(m@tS, sum(diag(S)[tpo_TP]))
  }
})

test_that("GWR with target points: the trace equals the sum of the sensitivities of the fitted values (compact kernel, truncated kernel, space-time)", {
  set.seed(7302); tt <- runif(tpo_n, 0, 10)
  cases <- list(
    bisq_shepard = list(k = "bisq", H = 40, ctl = list(adaptive = TRUE), coords = tpo_co),
    gauss_NN     = list(k = "gauss", H = 20, ctl = list(adaptive = TRUE, NN = 80), coords = tpo_co),
    gdt          = list(k = c("gauss", "gauss"), H = c(40, 4), ctl = list(adaptive = c(TRUE, FALSE), Type = "GDT", Z = tt), coords = tpo_co))
  for (cs in cases) {
    fit_fun <- function(y) { d <- tpo_dat; d$Y <- y
      tpo_q(MGWRSAR(tpo_f, d, cs$coords, NULL, cs$k, cs$H, "GWR", c(cs$ctl, list(TP = tpo_TP))))@fit }
    m <- tpo_q(MGWRSAR(tpo_f, tpo_dat, cs$coords, NULL, cs$k, cs$H, "GWR", c(cs$ctl, list(TP = tpo_TP))))
    expect_equal(m@tS, tpo_trace_by_perturbation(fit_fun), tolerance = 1e-6)
  }
})

test_that("leave-one-out with target points: the CV score is the leave-one-out RMSE at the target points", {
  H <- 20
  m <- tpo_q(MGWRSAR(tpo_f, tpo_dat, tpo_co, NULL, "gauss", H, "GWR", list(adaptive = TRUE, TP = tpo_TP, isgcv = TRUE)))
  eloo <- vapply(tpo_TP, function(i) tpo_Y[i] - sum(tpo_X[i, ] * (tpo_A(i, H, TRUE, loo = TRUE) %*% tpo_Y)), numeric(1))
  expect_equal(m@residuals[tpo_TP], eloo, tolerance = 1e-8)
  expect_equal(m@CV, sqrt(mean(eloo^2)), tolerance = 1e-8)
  expect_equal(m@RMSEtp, sqrt(mean(eloo^2)), tolerance = 1e-8)
})

test_that("search_bandwidths, grid: cross-validation scores are leave-one-out, with and without target points, and no score is lost", {
  loo_rmse <- function(H, idx) sqrt(mean(vapply(idx, function(i) tpo_Y[i] - sum(tpo_X[i, ] * (tpo_A(i, H, TRUE, loo = TRUE) %*% tpo_Y)), numeric(1))^2))
  lmf <- lm(tpo_f, tpo_dat); e_ols <- residuals(lmf) / (1 - hatvalues(lmf))      # leave-one-out residuals of the global model
  for (TP in list(NULL, tpo_TP)) {
    idx <- if (is.null(TP)) seq_len(tpo_n) else TP
    r <- tpo_q(search_bandwidths(tpo_f, tpo_dat, tpo_co, kernels = "gauss", Model = "GWR",
                                 control = c(list(adaptive = TRUE, criterion = "CV"), if (!is.null(TP)) list(TP = TP)),
                                 hs_range = c(8, 120), n_seq = 6, n_rounds = 1, refine = FALSE))
    g <- r$results[[1]]
    expect_false(anyNA(g$score))
    top <- which.max(g$h_s)
    expect_equal(g$score[-top], vapply(g$h_s[-top], loo_rmse, numeric(1), idx = idx), tolerance = 1e-8)
    expect_equal(g$score[top], sqrt(mean(e_ols[idx]^2)), tolerance = 1e-8)      # upper end of the grid: global model
    expect_equal(r$best$h_s, g$h_s[which.min(g$score)])
  }
})

test_that("search_bandwidths, grid with target points and AICc: the upper end (global model) is scored", {
  r <- tpo_q(search_bandwidths(tpo_f, tpo_dat, tpo_co, kernels = "gauss", Model = "GWR",
                               control = list(adaptive = TRUE, criterion = "AICc", TP = tpo_TP),
                               hs_range = c(8, 120), n_seq = 6, n_rounds = 1, refine = FALSE))
  g <- r$results[[1]]
  expect_false(anyNA(g$score))
  expect_equal(g$score[which.max(g$h_s)], tpo_aicc(residuals(lm(tpo_f, tpo_dat)), 3), tolerance = 1e-8)
  S <- tpo_smoother(tpo_TP, g$h_s[2], TRUE); e <- as.numeric(tpo_Y - S %*% tpo_Y)
  expect_equal(g$score[2], tpo_aicc(e, sum(diag(S))), tolerance = 1e-8)
})

test_that("mixed GWR with target points: constant coefficients from the target points, local ones on the partial residual", {
  H <- 25; Ym <- tpo_dat$Ym; Xv <- tpo_X[, 1:2]; xc <- tpo_dat$X2
  m <- tpo_q(MGWRSAR(Ym ~ X1 + X2, tpo_dat, tpo_co, fixed_vars = "X2", kernels = "gauss", H = H, Model = "MGWR",
                     control = list(adaptive = TRUE, TP = tpo_TP)))
  A <- lapply(tpo_TP, function(i) tpo_A(i, H, TRUE, X = Xv))
  # partialling-out at the target points, then OLS on these length(TP) rows
  sy <- vapply(seq_along(tpo_TP), function(z) sum(Xv[tpo_TP[z], ] * (A[[z]] %*% Ym)), numeric(1))
  sx <- vapply(seq_along(tpo_TP), function(z) sum(Xv[tpo_TP[z], ] * (A[[z]] %*% xc)), numeric(1))
  bc <- sum((xc[tpo_TP] - sx) * (Ym[tpo_TP] - sy)) / sum((xc[tpo_TP] - sx)^2)
  Bv <- t(sapply(A, function(a) a %*% (Ym - bc * xc)))
  expect_equal(as.numeric(m@Betac), bc, tolerance = 1e-6)
  expect_equal(dim(m@Betav), c(tpo_n, 2L))
  expect_equal(unname(m@Betav[tpo_TP, ]), unname(Bv), tolerance = 1e-6)
  expect_true(all(is.finite(m@Betav)))
  expect_true(is.finite(m@AICc) && is.finite(m@AICctp))
  # trace and hat matrix: those of the smoother of the varying part (the
  # convention of the mixed engine), interpolated outside the target points
  Sv <- tpo_smoother(tpo_TP, H, TRUE, X = Xv)
  expect_equal(m@tS, sum(diag(Sv)), tolerance = 1e-6)
  ms <- tpo_q(MGWRSAR(Ym ~ X1 + X2, tpo_dat, tpo_co, fixed_vars = "X2", kernels = "gauss", H = H, Model = "MGWR",
                      control = list(adaptive = TRUE, TP = tpo_TP, get_s = TRUE)))
  expect_equal(unname(ms@Shat), Sv, tolerance = 1e-6)
  expect_equal(as.numeric(ms@Shat %*% (Ym - bc * xc)), rowSums(Xv * ms@Betav), tolerance = 1e-6)
})

test_that("hat matrix with target points (get_s): its rows reproduce the fitted values at every location", {
  m <- tpo_q(MGWRSAR(tpo_f, tpo_dat, tpo_co, NULL, "gauss", 20, "GWR", list(adaptive = TRUE, TP = tpo_TP, get_s = TRUE)))
  expect_equal(unname(m@Shat), tpo_smoother(tpo_TP, 20, TRUE), tolerance = 1e-8)
  # compact kernel (Shepard interpolation of the coefficients), no explicit formula used
  b <- tpo_q(MGWRSAR(tpo_f, tpo_dat, tpo_co, NULL, "bisq", 40, "GWR", list(adaptive = TRUE, TP = tpo_TP, get_s = TRUE)))
  expect_equal(as.numeric(b@Shat %*% tpo_Y), b@fit, tolerance = 1e-8)
  expect_equal(sum(diag(b@Shat)), b@tS, tolerance = 1e-8)
})

test_that("binomial GWR with target points: the trace is not zero and the AICc is penalised", {
  set.seed(7303)
  d <- tpo_dat; d$Yb <- rbinom(tpo_n, 1, plogis(0.5 * (tpo_b0 + tpo_b1 * d$X1 + tpo_b2 * d$X2)))
  fit <- function(TP = NULL) tpo_q(MGWRSAR(Yb ~ X1 + X2, d, tpo_co, NULL, "gauss", 40, "GWR_glm",
                                           c(list(adaptive = TRUE, family = binomial()), if (!is.null(TP)) list(TP = TP))))
  full <- fit(); m <- fit(tpo_TP)
  expect_gt(m@tS, 3)                              # more than a global model
  expect_lt(m@tS, full@tS)                        # fewer local fits than with all locations
  expect_gt(m@AICc, -2 * m@loglik + 2 * 3)
})
