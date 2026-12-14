# tdsb_gwr() called directly (public entry point): the grid, the working
# residual and the intercept are set up by the function.
test_that("tdsb_gwr: direct call with one varying coefficient", {
  simu <- simu_multiscale(300, myseed = 4); d <- simu$mydata
  set.seed(7); d$y1 <- d$Beta3 * d$X2 + rnorm(300, sd = 0.5)
  m <- tdsb_gwr(y1 ~ X2 - 1, data = d, coords = simu$coords, kernels = "bisq", control_tds = list(nns = 15))
  expect_s4_class(m, "mgwrsar")
  expect_equal(dim(m@Betav), c(300L, 1L))
  expect_lt(max(abs(m@Shat %*% m@Y - m@fit)), 1e-8)
  expect_equal(m@AICc, aicc_f(m@residuals, m@tS))
  # better than a constant coefficient
  expect_lt(m@AICc, aicc_f(residuals(lm(y1 ~ X2 - 1, d)), 1))
  # same result as the call with the grid and the working residual supplied
  a <- exp(log(2 / 300) / 16); V <- sort(unique(round(300 * a^(1:16))), decreasing = TRUE); V <- V[V > 2 & V < 298]
  d2 <- d; d2$e0 <- residuals(lm(y1 ~ X2 - 1, d))
  m2 <- tdsb_gwr(y1 ~ X2 - 1, data = d2, coords = simu$coords, kernels = "bisq", control_tds = list(V = V),
                 control = list(adaptive = TRUE, verbose = FALSE, isgcv = FALSE, Type = "GD"))
  expect_equal(m@Betav, m2@Betav)
  # learning rate from a target order, through the public call
  m6 <- tdsb_gwr(y1 ~ X2 - 1, data = d, coords = simu$coords, kernels = "bisq",
                 control_tds = list(nns = 15, boost_order = 6))
  expect_equal(attr(m6@V, "order"), 6)
  expect_true(attr(m6@V, "eta") < 1)
})

test_that("tdsb_gwr: direct call with the intercept alone, and input checks", {
  simu <- simu_multiscale(300, myseed = 4); d <- simu$mydata
  set.seed(8); d$y0 <- d$Beta3 + rnorm(300, sd = 0.5)
  m <- tdsb_gwr(y0 ~ 1, data = d, coords = simu$coords, kernels = "bisq", control_tds = list(nns = 15))
  expect_equal(colnames(m@Betav), "Intercept")
  expect_lt(max(abs(m@Shat %*% m@Y - m@fit)), 1e-8)
  expect_lt(sqrt(mean((m@Betav[, 1] - d$Beta3)^2)), sd(d$Beta3))
})

test_that("tdsb_gwr: direct call with a fixed (distance) kernel builds its grid from nns", {
  simu <- simu_multiscale(300, myseed = 4); d <- simu$mydata
  set.seed(7); d$y1 <- d$Beta3 * d$X2 + rnorm(300, sd = 0.5)
  for (k in c("bisq", "gauss")) {
    m <- tdsb_gwr(y1 ~ X2 - 1, data = d, coords = simu$coords, kernels = k,
                  control_tds = list(nns = 12), control = list(adaptive = FALSE))
    V <- as.numeric(m@V)[-1]
    # a decreasing grid of distances, within the extent of the locations
    expect_true(all(diff(V) < 0))
    expect_true(max(V) <= max(dist(simu$coords)) && min(V) > 0)
    expect_lt(max(abs(m@Shat %*% m@Y - m@fit)), 1e-8)
    expect_equal(m@AICc, aicc_f(m@residuals, m@tS))
  }
  # the learning rate is then read on the ratio of the distances
  m6 <- tdsb_gwr(y1 ~ X2 - 1, data = d, coords = simu$coords, kernels = "bisq",
                 control_tds = list(nns = 12, boost_order = 6), control = list(adaptive = FALSE))
  V <- as.numeric(m6@V)[-1]
  expect_equal(attr(m6@V, "eta"), 1 - exp(-abs(mean(diff(log(V)))))^6)
})

test_that("tdsb_gwr: the former name atds_gwr is an alias", {
  expect_identical(atds_gwr, tdsb_gwr)
})

test_that("tdsb_gwr: model name 'tdsb_gwr', the former name 'atds_gwr' still accepted", {
  simu <- simu_multiscale(300, myseed = 4); d <- simu$mydata; co <- simu$coords
  set.seed(7); d$y1 <- d$Beta3 * d$X2 + rnorm(300, sd = 0.5)
  te <- seq_len(300) > 250
  m <- tdsb_gwr(y1 ~ X2 - 1, data = d[!te, ], coords = co[!te, ], kernels = "bisq", control_tds = list(nns = 15))
  expect_identical(m@Model, "tdsb_gwr")
  expect_identical(.mgwrsar_model_name("atds_gwr"), "tdsb_gwr")
  expect_identical(.mgwrsar_model_name("tds_mgwr"), "tds_mgwr")
  # an object fitted before the renaming carries the former name
  m_old <- m; m_old@Model <- "atds_gwr"
  expect_identical(predict(m_old, newdata = d[te, ], newdata_coords = co[te, ]),
                   predict(m, newdata = d[te, ], newdata_coords = co[te, ]))
  # same summary, up to the model name it prints
  relabel <- function(x) gsub("atds_gwr", "tdsb_gwr", x, ignore.case = TRUE)
  expect_identical(relabel(tolower(capture.output(summary(m_old)))),
                   tolower(capture.output(summary(m))))
  mb <- tdsb_mgwr(Y ~ X1 + X2 + X3, data = d[!te, ], coords = co[!te, ], control_tds = list(nns = 10))
  expect_identical(mb@Model, "tdsb_gwr")
})
