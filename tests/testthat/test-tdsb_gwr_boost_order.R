# control_tds$boost_order of tdsb_gwr(): learning rate driven by the target
# order of the smoother, eta = 1 - rho^p (rho: mean ratio of two successive
# bandwidths, to the power 1/2 for an adaptive kernel in the plane).
make_case <- function(n = 300) {
  simu <- simu_multiscale(n, myseed = 4)
  d <- simu$mydata
  set.seed(7); d$y1 <- d$Beta3 * d$X2 + rnorm(n, sd = 0.5)
  d$e0 <- residuals(lm(y1 ~ -1 + X2, d))
  a <- exp(log(5 / n) / 16); V <- unique(round(n * a^(1:16))); V <- V[V > 5 & V < n - 2]
  list(d = d, coords = simu$coords, V = V)
}
fit_case <- function(z, ...) tdsb_gwr(y1 ~ -1 + X2, z$d, z$coords, kernels = "bisq",
                                     control_tds = list(V = z$V, ...),
                                     control = list(adaptive = TRUE, verbose = FALSE, isgcv = FALSE, Type = "GD"))

test_that("tdsb_gwr: boost_order = Inf or NULL is the original algorithm", {
  z <- make_case()
  m0 <- fit_case(z); m1 <- fit_case(z, boost_order = Inf)
  expect_identical(m0@Betav, m1@Betav)
  expect_identical(m0@Shat, m1@Shat)
  expect_identical(m0@V, m1@V)
  expect_null(attr(m0@V, "order"))
})

test_that("tdsb_gwr: a finite order sets the learning rate from the grid", {
  z <- make_case()
  m <- fit_case(z, boost_order = 4)
  rho <- exp(-abs(mean(diff(log(z$V)))))^(1 / 2)
  expect_equal(attr(m@V, "order"), 4)
  expect_equal(attr(m@V, "eta"), 1 - rho^4)
  expect_true(attr(m@V, "eta") > 0 && attr(m@V, "eta") < 1)
  # the returned hat matrix is the one of the damped recurrence S + eta (H - H S)
  expect_lt(max(abs(m@Shat %*% m@Y - m@fit)), 1e-8)
  expect_equal(m@tS, sum(diag(m@Shat)))
  expect_equal(m@AICc, aicc_f(m@residuals, m@tS))
  expect_false(isTRUE(all.equal(m@Betav, fit_case(z)@Betav)))
  expect_error(fit_case(z, boost_order = -1), "boost_order")
})

test_that("tdsb_gwr: a vector of orders returns the fit of smallest AICc", {
  z <- make_case()
  ords <- c(2, 4, Inf)
  ms <- fit_case(z, boost_order = ords)
  single <- lapply(ords, function(p) fit_case(z, boost_order = p))
  aic <- vapply(single, function(m) m@AICc, numeric(1))
  expect_equal(unname(attr(ms@V, "order_AICc")), aic)
  expect_equal(attr(ms@V, "order"), ords[which.min(aic)])
  expect_equal(ms@AICc, min(aic))
  expect_equal(ms@Betav, single[[which.min(aic)]]@Betav)
})
