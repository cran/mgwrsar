test_that("tdsb_mgwr: the returned hat matrix reproduces the fit", {
  simu <- simu_multiscale(300, myseed = 3)
  set.seed(11); rng <- .Random.seed
  m <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords,
                    kernels = "bisq", control_tds = list(nns = 12))
  expect_s4_class(m, "mgwrsar")
  # S y = fit pins the order of the boosting recurrence S + H - H S
  expect_lt(max(abs(m@Shat %*% m@Y - m@fit)), 1e-8)
  expect_equal(m@tS, sum(diag(m@Shat)))
  expect_equal(m@AICc, aicc_f(m@residuals, m@tS))
  expect_equal(m@residuals, m@Y - rowSums(m@Betav * m@X))
  # the retained step is at least as good as the OLS fit
  e_ols <- residuals(lm(Y ~ X1 + X2 + X3, simu$mydata))
  expect_lte(m@AICc, aicc_f(e_ols, 4))
  expect_named(m@H, c("Intercept", "X1", "X2", "X3"))
  expect_true(all(m@H <= 300))
  expect_identical(rng, .Random.seed)
})

test_that("tdsb_mgwr: block approximation runs and leaves the RNG untouched", {
  simu <- simu_multiscale(300, myseed = 3)
  set.seed(11); rng <- .Random.seed
  m  <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords,
                     control_tds = list(nns = 12))
  mb <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords,
                     control_tds = list(nns = 12, blocksize = 50))
  mb2 <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords,
                      control_tds = list(nns = 12, blocksize = 50))
  expect_identical(rng, .Random.seed)
  expect_identical(mb@Betav, mb2@Betav)          # deterministic partition
  expect_equal(mb@tS, sum(diag(mb@Shat)))
  expect_true(is.finite(mb@AICc))
  # a block size above n is the exact computation
  mn <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords,
                     control_tds = list(nns = 12, blocksize = 1000))
  expect_identical(mn@Betav, m@Betav)
})

test_that("tdsb_mgwr: unsupported settings are refused", {
  simu <- simu_multiscale(100, myseed = 1)
  expect_error(tdsb_mgwr(Y ~ X1, simu$mydata, simu$coords, fixed_vars = "X1"), "fixed_vars")
  expect_error(tdsb_mgwr(Y ~ X1, simu$mydata, simu$coords, control = list(Type = "GDT")), "spatial")
})

test_that("tdsb_mgwr: every accepted step lowers the AICc of its reference set", {
  simu <- simu_multiscale(300, myseed = 3)
  m <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords,
                    control_tds = list(nns = 12))
  g <- attr(m@HM, "guard_rejections")
  expect_named(g, c("entry", "exit"))
  expect_true(all(g >= 0))
  # HM: weight of the change per coefficient (rows) and bandwidth (columns)
  expect_identical(dim(m@HM), c(4L, length(m@V) - 1L))
  expect_identical(rownames(m@HM), c("Intercept", "X1", "X2", "X3"))
  expect_identical(as.numeric(colnames(m@HM)), m@V[-1])
  expect_true(all(m@HM >= 0))
  r <- attr(m@HM, "retained"); nV <- length(m@V) - 1L
  expect_length(r, 2L)
  # the finest bandwidth with a positive cumulated weight is H
  h <- apply(m@HM > 0, 1, function(z) if (any(z)) min(m@V[-1][which(z)]) else 300)
  expect_equal(unname(h), unname(m@H))
  # HM cumulates the retained steps of the cycles
  bc <- attr(m@HM, "by_cycle"); cum <- m@HM * 0
  for (cy in seq_along(r)) if (r[cy] > 0)
    cum[, seq_len(r[cy])] <- cum[, seq_len(r[cy])] + bc[, seq_len(r[cy]), cy]
  expect_equal(cum, m@HM, ignore_attr = TRUE)
  # the last retained step holds the returned coefficients
  last <- max(which(r > 0)); expect_equal(m@HBETA[[(last - 1L) * nV + r[last] + 1L]], m@Betav)
})

test_that("tdsb_mgwr: a bandwidth where every coefficient exits does not end the descent", {
  # n = 600, seed 1: all active coefficients exit at the 7th bandwidth; the
  # descent must go on and reach the fine scales of X2 and X3
  simu <- simu_multiscale(600, myseed = 1, config_snr = 0.9)
  m <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords,
                    kernels = "bisq", control_tds = list(nns = 30))
  expect_gt(attr(m@HM, "skipped_bandwidths"), 0)
  expect_lt(min(m@H), 100)
  expect_lt(max(abs(m@Shat %*% m@Y - m@fit)), 1e-8)
})

test_that("tdsb_mgwr: the default explores the whole grid across a plateau", {
  # n = 600, seed 3: the AICc stalls over three bandwidths between the scale
  # of X1 and the scales of X2 and X3; a patience of 2 stops there. The plateau
  # is that of the learning rate 1 with unpenalised steps (it disappears with
  # the default order 6, and with the default ridge learner).
  simu <- simu_multiscale(600, myseed = 3, config_snr = 0.9)
  m  <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords,
                     kernels = "bisq", control_tds = list(nns = 30, boost_order = Inf, ridge = 0))
  m2 <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords,
                     kernels = "bisq", control_tds = list(nns = 30, boost_order = Inf, ridge = 0, early_stop = 2))
  expect_lt(m@AICc, m2@AICc - 100)
  expect_lt(min(m@H), 100)
  expect_gt(min(m2@H), 100)
})

test_that("tdsb_mgwr: a second cycle never raises the AICc and keeps the hat matrix exact", {
  simu <- simu_multiscale(600, myseed = 2, config_snr = 0.9)
  m1 <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords,
                     kernels = "bisq", control_tds = list(nns = 20, ncycles = 1))
  m2 <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords,
                     kernels = "bisq", control_tds = list(nns = 20))
  expect_lte(m2@AICc, m1@AICc)
  expect_true(all(m2@H <= m1@H))
  expect_lt(max(abs(m2@Shat %*% m2@Y - m2@fit)), 1e-8)
  expect_equal(m2@tS, sum(diag(m2@Shat)))
  expect_error(tdsb_mgwr(Y ~ X1, simu$mydata, simu$coords, control_tds = list(ncycles = 0)), "ncycles")
})

test_that("tdsb_mgwr: forked candidate fits give the sequential model", {
  skip_on_os("windows")
  simu <- simu_multiscale(400, myseed = 2, config_snr = 0.9)
  set.seed(5); rng <- .Random.seed
  m1 <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords,
                     kernels = "bisq", control_tds = list(nns = 15))
  m2 <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords,
                     kernels = "bisq", control_tds = list(nns = 15, ncore = 2))
  expect_identical(rng, .Random.seed)
  expect_equal(m2@Betav, m1@Betav, tolerance = 1e-10)
  expect_equal(m2@AICc, m1@AICc, tolerance = 1e-10)
  expect_identical(m2@H, m1@H)
  expect_equal(m2@HM, m1@HM, tolerance = 1e-10)
  for (th in list(TRUE, FALSE)) {
    m3 <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords,
                       kernels = "bisq", control_tds = list(nns = 15, ncore = 2, threads = th))
    expect_equal(m3@Betav, m1@Betav, tolerance = 1e-10)
    expect_equal(m3@AICc, m1@AICc, tolerance = 1e-10)
  }
  expect_error(tdsb_mgwr(Y ~ X1, simu$mydata, simu$coords, control_tds = list(threads = "yes")), "threads")
  ## GWR engine (ridge = 0): forked candidates; ridge learner above: threads
  g1 <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords,
                     kernels = "bisq", control_tds = list(nns = 15, ridge = 0))
  g2 <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords,
                     kernels = "bisq", control_tds = list(nns = 15, ridge = 0, ncore = 2))
  expect_identical(rng, .Random.seed)
  expect_equal(g2@Betav, g1@Betav, tolerance = 1e-10)
  expect_equal(g2@AICc, g1@AICc, tolerance = 1e-10)
  expect_lt(max(abs(m2@Shat %*% m2@Y - m2@fit)), 1e-8)
  expect_error(tdsb_mgwr(Y ~ X1, simu$mydata, simu$coords, control_tds = list(ncore = 0)), "ncore")
})

test_that("tdsb_mgwr: local freezing works with every kernel and checks its inputs", {
  simu <- simu_multiscale(200, myseed = 5)
  set.seed(11); rng <- .Random.seed
  for (k in c("gauss", "triangle", "tcub", "epane")) {
    m <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords, kernels = k,
                      control_tds = list(nns = 8, local_freeze = 0.5))
    expect_true(is.finite(m@AICc))
    expect_lt(max(abs(m@Shat %*% m@Y - m@fit)), 1e-8)
  }
  expect_identical(rng, .Random.seed)
  expect_error(tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords,
                            control_tds = list(nns = 8, local_freeze = 0.5, blocksize = 50)), "exact hat matrix")
})

test_that("tdsb_mgwr: boost_order sets the learning rate from the grid", {
  simu <- simu_multiscale(300, myseed = 3)
  ctl <- list(nns = 12)
  m0 <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords, control_tds = ctl)
  mI <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords, control_tds = c(ctl, list(boost_order = Inf)))
  # Inf: learning rate 1, the algorithm of version 1.5.1, no attribute
  expect_null(attr(mI@HM, "boost_order"))
  m <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords, control_tds = c(ctl, list(boost_order = 6)))
  # NULL: order 6, the default
  expect_identical(m0@Betav, m@Betav)
  expect_identical(m0@Shat, m@Shat)
  expect_equal(attr(m0@HM, "boost_order")$order, 6)
  bo <- attr(m@HM, "boost_order")
  V <- as.numeric(m@V)[-1]
  expect_equal(bo$eta, 1 - (exp(-abs(mean(diff(log(V)))))^(1 / 2))^6)
  expect_true(bo$eta > 0 && bo$eta < 1)
  # the damped recurrence S + eta (H - H S) still reproduces the fit
  expect_lt(max(abs(m@Shat %*% m@Y - m@fit)), 1e-8)
  expect_equal(m@tS, sum(diag(m@Shat)))
  expect_equal(m@AICc, aicc_f(m@residuals, m@tS))
  # a vector of orders returns the run of smallest global AICc
  ms <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords, control_tds = c(ctl, list(boost_order = c(6, Inf))))
  aic <- c(m@AICc, mI@AICc)
  expect_equal(unname(attr(ms@HM, "boost_order")$order_AICc), aic)
  expect_equal(ms@AICc, min(aic))
  expect_error(tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords,
                            control_tds = c(ctl, list(boost_order = 0))), "boost_order")
})

test_that("tdsb_mgwr: local freezing with re-offer keeps the hat matrix exact", {
  simu <- simu_multiscale(300, myseed = 3)
  m0 <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords, control_tds = list(nns = 12))
  m <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords, control_tds = list(nns = 12, local_freeze = 0.4))
  expect_lt(max(abs(m@Shat %*% m@Y - m@fit)), 1e-8)
  expect_equal(sum(diag(m@Shat)), m@tS, tolerance = 1e-8)
  lf <- attr(m@HM, "local_freeze")
  expect_identical(dim(lf$H_local), c(300L, 4L))
  expect_true(all(lf$H_local %in% m@V))
  sh <- lf$share_refused[, -(1:2), drop = FALSE]
  expect_true(all(is.na(sh) | (sh >= 0 & sh <= 1)))
  expect_true(any(sh > 0, na.rm = TRUE))                  # some increments were refused
  expect_false(identical(m@Betav, m0@Betav))
  expect_null(attr(m0@HM, "local_freeze"))
  expect_error(tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords,
                            control_tds = list(nns = 12, local_freeze = 0.4, ridge = 0)), "ridge")
  expect_error(tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords,
                            control_tds = list(nns = 12, local_freeze = 2)), "local_freeze")
})

test_that("tdsb_mgwr: leave-one-out and GCV criteria, freezing by cycle", {
  simu <- simu_multiscale(300, myseed = 3)
  fit <- function(...) tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords,
                                    control_tds = c(list(nns = 12), list(...)))
  for (g in c("loocv", "gcv")) {
    m <- fit(global_crit = g)
    expect_lt(max(abs(m@Shat %*% m@Y - m@fit)), 1e-8)
    S <- m@Shat; e <- m@residuals; n <- length(e)
    crit <- if (g == "loocv") mean((e / (1 - diag(S)))^2) else n * sum(e^2) / (n - sum(diag(S)))^2
    expect_equal(m@AICc, crit, tolerance = 1e-8)        # the slot holds the chosen criterion
  }
  m <- fit(global_crit = "loocv", local_freeze = 0.4, freeze_crit = "loocv")
  expect_lt(max(abs(m@Shat %*% m@Y - m@fit)), 1e-8)
  ## freezing in the second cycle only: no refusal logged in the first cycle
  m2 <- fit(local_freeze = 0.4, freeze_cycles = 2)
  expect_lt(max(abs(m2@Shat %*% m2@Y - m2@fit)), 1e-8)
  expect_true(all(attr(m2@HM, "local_freeze")$share_refused[, "cycle"] == 2))
  expect_error(fit(global_crit = "bic"), "global_crit")
  expect_error(fit(local_freeze = 0.4, freeze_crit = "bic"), "freeze_crit")
})

test_that("predict: 'model' is the default of the multiscale models", {
  simu <- simu_multiscale(300, myseed = 3)
  d <- simu$mydata; co <- as.matrix(simu$coords)
  te <- seq_len(nrow(d)) %% 10 == 0
  m <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = d[!te, ], coords = co[!te, ], control_tds = list(nns = 12))
  p0 <- predict(m, newdata = d[te, ], newdata_coords = co[te, ])
  expect_identical(p0, predict(m, newdata = d[te, ], newdata_coords = co[te, ], method_pred = "model"))
  expect_true(all(is.finite(as.numeric(p0))))
  tds <- suppressMessages(TDS_MGWR(formula = Y ~ X1 + X2 + X3, Model = "tds_mgwr", data = d[!te, ], coords = co[!te, ],
                                   kernels = "bisq", control_tds = list(nns = 12, verbose = FALSE),
                                   control = list(adaptive = TRUE, verbose = FALSE)))
  q0 <- predict(tds, newdata = d[te, ], newdata_coords = co[te, ])
  expect_identical(q0, predict(tds, newdata = d[te, ], newdata_coords = co[te, ], method_pred = "model"))
  expect_true(all(is.finite(as.numeric(q0))))
})

test_that("tdsb_mgwr: ridge learner", {
  simu <- simu_multiscale(300, myseed = 3)
  d <- simu$mydata
  ctl <- list(nns = 12)
  m <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = d, coords = simu$coords, control_tds = ctl)
  m2 <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = d, coords = simu$coords, control_tds = c(ctl, list(ridge = 0.2)))
  expect_identical(m@Betav, m2@Betav)                      # 0.2 is the default
  # the hat matrix stays exact
  expect_lt(max(abs(m@Shat %*% m@Y - m@fit)), 1e-8)
  expect_equal(sum(diag(m@Shat)), m@tS, tolerance = 1e-8)
  # a vanishing penalty gives the unpenalised steps of the engine
  m0 <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = d, coords = simu$coords, control_tds = c(ctl, list(ridge = 0)))
  me <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = d, coords = simu$coords, control_tds = c(ctl, list(ridge = 1e-10)))
  expect_lt(max(abs(m0@Betav - me@Betav)), 1e-6)
  expect_lt(max(abs(m0@Shat - me@Shat)), 1e-6)
  # with local freezing
  mf <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = d, coords = simu$coords, control_tds = c(ctl, list(local_freeze = 0.4)))
  expect_lt(max(abs(mf@Shat %*% mf@Y - mf@fit)), 1e-8)
  expect_error(tdsb_mgwr(Y ~ X1 + X2 + X3, data = d, coords = simu$coords,
                            control_tds = c(ctl, list(ridge = -1))), "ridge")
})

test_that("tdsb_mgwr: the ridge learner tames a collinear pair", {
  simu <- simu_multiscale(300, myseed = 3)
  d <- simu$mydata
  set.seed(11); d$X4 <- d$X1 + rnorm(nrow(d), sd = 0.05)
  m0 <- tdsb_mgwr(Y ~ X1 + X2 + X3 + X4, data = d, coords = simu$coords, control_tds = list(nns = 12, ridge = 0))
  mr <- tdsb_mgwr(Y ~ X1 + X2 + X3 + X4, data = d, coords = simu$coords, control_tds = list(nns = 12))
  expect_lt(max(abs(mr@Betav[, c("X1", "X4")])), 0.75 * max(abs(m0@Betav[, c("X1", "X4")])))
  expect_lt(max(abs(mr@Shat %*% mr@Y - mr@fit)), 1e-8)
})

test_that("ridge_step_cpp agrees with the direct formula", {
  set.seed(5); n <- 60; k <- 3; m <- 20
  X <- cbind(1, matrix(rnorm(n * (k - 1)), n)); r <- rnorm(n)
  co <- matrix(runif(2 * n), n); D <- as.matrix(dist(co))
  ig <- t(apply(D, 1, order))[, 1:m]; storage.mode(ig) <- "integer"
  Wd <- t(sapply(1:n, function(i) (1 - (D[i, ig[i, ]] / (D[i, ig[i, m]] * 1.001))^2)^2))
  pen <- c(0, 0.2, 0.2)
  z <- .Call("_mgwrsar_ridge_step_cpp", Wd, ig, X, X, r, pen, 1L, PACKAGE = "mgwrsar")
  expect_true(all(z$ok))
  for (i in c(1, 17, 60)) {
    w <- Wd[i, ] / sum(Wd[i, ]); Xi <- X[ig[i, ], ]
    A <- solve(crossprod(Xi * sqrt(w)) + diag(pen), t(Xi * w))
    expect_equal(z$beta[i, ], as.vector(A %*% r[ig[i, ]]), tolerance = 1e-10)
    expect_equal(z$Hn[i, ], as.vector(X[i, ] %*% A), tolerance = 1e-10)
  }
  expect_error(.Call("_mgwrsar_ridge_step_cpp", Wd, ig, X, X, r, pen[1:2], 1L, PACKAGE = "mgwrsar"), "pen")
  # masked rows on the left side: hat matrix of a step not applied to some coefficients at i
  mask <- matrix(rbinom(n * k, 1, 0.6), n, k)
  zm <- .Call("_mgwrsar_ridge_step_cpp", Wd, ig, X, X * mask, r, pen, 1L, PACKAGE = "mgwrsar")
  expect_identical(zm$beta, z$beta)
  for (i in c(2, 30)) {
    w <- Wd[i, ] / sum(Wd[i, ]); Xi <- X[ig[i, ], ]
    A <- solve(crossprod(Xi * sqrt(w)) + diag(pen), t(Xi * w))
    expect_equal(zm$Hn[i, ], as.vector((X[i, ] * mask[i, ]) %*% A), tolerance = 1e-10)
  }
})

test_that("tdsb_mgwr: fixed kernel keeps the hat matrix exact and returns distances", {
  simu <- simu_multiscale(300, myseed = 3)
  fit <- function(...) tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords,
                                    control_tds = c(list(nns = 12), list(...)), control = list(adaptive = FALSE))
  m <- fit()
  expect_lt(max(abs(m@Shat %*% m@Y - m@fit)), 1e-8)
  expect_false(is.null(attr(m@H, "nominal")))
  expect_true(all(m@H < max(dist(simu$coords)) * 2 + 1e-8))
  mf <- fit(local_freeze = 0.4)
  expect_lt(max(abs(mf@Shat %*% mf@Y - mf@fit)), 1e-8)
  expect_true(all(attr(mf@HM, "local_freeze")$H_local %in% mf@V))
  p <- predict(mf, newdata = simu$mydata[1:10, ], newdata_coords = simu$coords[1:10, ])
  expect_true(all(is.finite(p)))
  mg <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords, kernels = "gauss",
                     control_tds = list(nns = 12), control = list(adaptive = FALSE))
  expect_lt(max(abs(mg@Shat %*% mg@Y - mg@fit)), 1e-8)
  mt <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords, kernels = "gauss",
                     control_tds = list(nns = 12, trunc_gauss = 8), control = list(adaptive = FALSE))
  expect_equal(mt@Betav, mg@Betav, tolerance = 1e-6)
  ## the fixed grid is the one of TDS_MGWR: quantiles of the pairwise distances
  dv <- as.numeric(dist(simu$coords))
  n <- 300; alpha <- exp(log(5 / n) / 13); V <- round(n * alpha^(1:13)); V <- sort(unique(V[V > 5 & V < n - 2]), decreasing = TRUE)
  expect_equal(as.numeric(m@V[-1]), as.numeric(quantile(c(dv, dv), V / (n - 1), type = 7)))
})

test_that("tdsb_mgwr: get_se gives exact projection matrices and leaves the fit unchanged", {
  simu <- simu_multiscale(250, myseed = 2)
  fit <- function(...) tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords,
                                    control_tds = c(list(nns = 12), list(...)))
  for (args in list(list(), list(local_freeze = 0.4), list(ridge = 0))) {
    m0 <- do.call(fit, args)
    m <- do.call(fit, c(args, list(get_se = TRUE)))
    expect_equal(m@Betav, m0@Betav)
    expect_equal(dim(m@sev), dim(m@Betav))
    expect_true(all(is.finite(m@sev) & m@sev > 0))
    ## sum_k diag(x_k) P_k = S and P_k y = beta_k
    expect_lt(max(attr(m@sev, "check")), 1e-8)
  }
  expect_error(fit(get_se = TRUE, blocksize = 100), "exact hat matrix")
})

test_that("sparse step update agrees with the dense formula and does not change the fit", {
  set.seed(7); n <- 120; v <- 9
  S <- matrix(rnorm(n * n), n); B <- matrix(rnorm(n * n), n)
  ig <- t(vapply(seq_len(n), function(i) sample(n, v), integer(v))); storage.mode(ig) <- "integer"
  val <- matrix(runif(n * v), n); val[sample(length(val), 50)] <- 0
  H <- matrix(0, n, n); H[cbind(rep(seq_len(n), v), as.vector(ig))] <- as.vector(val)
  out <- .Call("_mgwrsar_sparse_step_update_cpp", B, val, ig, S, 0.6, 1L, PACKAGE = "mgwrsar")
  expect_equal(out, B + 0.6 * (H - H %*% S), tolerance = 1e-12)
  simu <- simu_multiscale(250, myseed = 5)
  fit <- function(r, ...) tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords,
                                       control_tds = list(nns = 12, sparse_ratio = r, ...))
  for (args in list(list(), list(local_freeze = 0.4, get_se = TRUE))) {
    md <- do.call(fit, c(list(r = 0), args)); ms <- do.call(fit, c(list(r = 1), args))
    expect_equal(ms@Betav, md@Betav, tolerance = 1e-10)
    expect_equal(ms@Shat, md@Shat, tolerance = 1e-10)
    expect_equal(ms@AICc, md@AICc, tolerance = 1e-10)
    if (length(md@sev)) expect_equal(ms@sev, md@sev, tolerance = 1e-10)
  }
})

test_that("light candidates: moments reproduce the full fit and do not change the path", {
  ## criterion terms of a candidate against the full ridge step on the same subset
  set.seed(11); n <- 150; v <- 25
  co <- cbind(runif(n), runif(n)); D <- as.matrix(dist(co))
  ig <- t(apply(D, 1, function(d) order(d)[seq_len(v)])); storage.mode(ig) <- "integer"
  ds <- matrix(D[cbind(rep(seq_len(n), v), as.vector(ig))], n); u <- ds / ds[, v]; Wd <- (u < 1) * (1 - u^2)^2
  X <- cbind(1, matrix(rnorm(3 * n), n)); r <- rnorm(n); S <- matrix(rnorm(n * n), n) / n
  pen <- c(0, 0.2, 0.2, 0.2)
  z <- .Call("_mgwrsar_ridge_moments_cpp", Wd, ig, X, r, S, 1L, PACKAGE = "mgwrsar")
  for (idx in list(1:4, c(1L, 3L), c(2L, 3L, 4L), 4L)) {
    cd <- .Call("_mgwrsar_ridge_cand_cpp", z$M, z$b, z$c, z$wself, z$ok, X, idx, pen[idx], 1L, PACKAGE = "mgwrsar")
    Xa <- X[, idx, drop = FALSE]
    full <- .Call("_mgwrsar_ridge_step_cpp", Wd, ig, Xa, Xa, r, pen[idx], 1L, PACKAGE = "mgwrsar")
    H <- matrix(0, n, n); H[cbind(rep(seq_len(n), v), as.vector(ig))] <- as.vector(full$Hn)
    expect_true(all(cd$ok))
    expect_equal(cd$fit, rowSums(Xa * full$beta), tolerance = 1e-10)
    expect_equal(cd$dH, diag(H), tolerance = 1e-10)
    expect_equal(cd$dHS, diag(H %*% S), tolerance = 1e-10)
  }
  simu <- simu_multiscale(250, myseed = 5)
  fit <- function(...) tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords,
                                    control_tds = list(nns = 12, ...))
  for (args in list(list(), list(local_freeze = 0.4, get_se = TRUE), list(boost_order = Inf, ncycles = 3),
                    list(global_crit = "loocv"))) {
    ml <- do.call(fit, args); mf <- do.call(fit, c(args, list(fast_cand = FALSE)))
    expect_equal(ml@Betav, mf@Betav, tolerance = 1e-10)
    expect_equal(ml@AICc, mf@AICc, tolerance = 1e-10)
    expect_equal(ml@tS, mf@tS, tolerance = 1e-10)
  }
})

test_that("probe mode: natives, trace estimate, standard errors, options", {
  ## several right-hand sides against the single right-hand side routines
  set.seed(12); n <- 150; v <- 25
  co <- cbind(runif(n), runif(n)); D <- as.matrix(dist(co))
  ig <- t(apply(D, 1, function(d) order(d)[seq_len(v)])); storage.mode(ig) <- "integer"
  ds <- matrix(D[cbind(rep(seq_len(n), v), as.vector(ig))], n); u <- ds / ds[, v]; Wd <- (u < 1) * (1 - u^2)^2
  X <- cbind(1, matrix(rnorm(3 * n), n)); R <- matrix(rnorm(n * 5), n)
  pen <- c(0, 0.2, 0.2, 0.2)
  zm <- .Call("_mgwrsar_ridge_moments_multi_cpp", Wd, ig, X, R, 1L, PACKAGE = "mgwrsar")
  for (idx in list(1:4, c(1L, 3L), 4L)) {
    cm <- .Call("_mgwrsar_ridge_cand_multi_cpp", zm$M, zm$B, zm$ok, X, idx, pen[idx], 2L, 1L, PACKAGE = "mgwrsar")
    c1 <- .Call("_mgwrsar_ridge_cand_multi_cpp", zm$M, zm$B, zm$ok, X, idx, pen[idx], 1L, 1L, PACKAGE = "mgwrsar")
    expect_equal(dim(cm$beta), c(n, length(idx) * 5L))
    expect_equal(c1$beta, cm$beta[, (seq_along(idx) - 1L) * 5L + 1L, drop = FALSE], tolerance = 1e-12)
    for (q in 1:5) {
      Xa <- X[, idx, drop = FALSE]
      full <- .Call("_mgwrsar_ridge_step_cpp", Wd, ig, Xa, Xa, R[, q], pen[idx], 1L, PACKAGE = "mgwrsar")
      expect_equal(cm$fit[, q], rowSums(Xa * full$beta), tolerance = 1e-10)
      expect_equal(cm$beta[, (seq_along(idx) - 1L) * 5L + q, drop = FALSE], unname(full$beta), tolerance = 1e-10)
    }
  }
  ## cheap form: moments with C = RZ Z' / probes in place of S, and hat rows applied without being stored
  Zp <- matrix(sample(c(-1, 1), n * 6, replace = TRUE), n); RZ <- matrix(rnorm(n * 6), n); r0 <- rnorm(n)
  zp <- .Call("_mgwrsar_ridge_moments_probe_cpp", Wd, ig, X, r0, RZ, Zp, 1L, PACKAGE = "mgwrsar")
  z0 <- .Call("_mgwrsar_ridge_moments_cpp", Wd, ig, X, r0, RZ %*% t(Zp) / 6, 1L, PACKAGE = "mgwrsar")
  for (nm in c("M", "b", "c", "wself")) expect_equal(zp[[nm]], z0[[nm]], tolerance = 1e-10)
  for (idx in list(1:4, c(2L, 4L))) {
    Xa <- X[, idx, drop = FALSE]; Rm <- cbind(r0, RZ)
    ap <- .Call("_mgwrsar_ridge_step_apply_cpp", Wd, ig, Xa, Rm, pen[idx], 1L, PACKAGE = "mgwrsar")
    expect_true(all(ap$ok))
    for (q in 1:7) {
      full <- .Call("_mgwrsar_ridge_step_cpp", Wd, ig, Xa, Xa, Rm[, q], pen[idx], 1L, PACKAGE = "mgwrsar")
      expect_equal(ap$fit[, q], rowSums(Xa * full$beta), tolerance = 1e-10)
      if (q == 1) expect_equal(ap$beta, unname(full$beta), tolerance = 1e-10)
    }
    ## trace of H (I - S) estimated on the probes: candidate form against the direct form
    cd <- .Call("_mgwrsar_ridge_cand_cpp", zp$M, zp$b, zp$c, zp$wself, zp$ok, X, idx, pen[idx], 1L, PACKAGE = "mgwrsar")
    expect_equal(sum(cd$dHS), sum(Zp * ap$fit[, -1]) / 6, tolerance = 1e-10)
    expect_equal(cd$fit, ap$fit[, 1], tolerance = 1e-10)
  }
  simu <- simu_multiscale(250, myseed = 5)
  fit <- function(...) tdsb_mgwr(Y ~ X1 + X2 + X3, data = simu$mydata, coords = simu$coords,
                                    control_tds = list(nns = 12, ...))
  me <- fit(get_se = TRUE)
  expect_equal(dim(me@Shat), c(250L, 250L))                 # exact below probe_n
  expect_null(attr(me@HM, "probes"))
  ## many probes: the estimates approach the exact criterion
  set.seed(3); rng <- .Random.seed
  mp <- fit(probes = 3000, get_se = TRUE, probes_se = 400)
  expect_identical(rng, .Random.seed)
  expect_equal(dim(mp@Shat), c(0L, 0L))
  expect_equal(mp@tS, me@tS, tolerance = 0.03)
  expect_equal(mp@AICc, me@AICc, tolerance = 0.01)
  expect_equal(dim(mp@sev), dim(me@sev))
  expect_true(all(is.finite(mp@sev)) && all(mp@sev > 0))
  expect_lt(abs(log(median(mp@sev / me@sev))), 0.1)
  ## reproducible, seed-dependent, automatic from probe_n
  m1 <- fit(probes = 20); m2 <- fit(probes = 20); m3 <- fit(probes = 20, probe_seed = 7)
  expect_identical(m1@Betav, m2@Betav); expect_identical(m1@tS, m2@tS)
  expect_false(isTRUE(all.equal(m1@tS, m3@tS)))
  ma <- fit(probe_n = 100)
  expect_equal(unname(attr(ma@HM, "probes")["trace"]), 30)
  expect_equal(dim(ma@Shat), c(0L, 0L))
  ## options that need the hat matrix: automatic mode falls back, forced mode refuses
  mf <- fit(probe_n = 100, local_freeze = 0.4)
  expect_equal(dim(mf@Shat), c(250L, 250L))
  expect_error(fit(probes = TRUE, local_freeze = 0.4), "probe mode")
  expect_error(fit(probes = 0), "probes")
})

test_that("tdsb_mgwr: the former name atds_mgwr_fb is an alias", {
  expect_identical(atds_mgwr_fb, tdsb_mgwr)
})
