test_that("holdouts refit from the prefix and recover the known placebo", {
  d <- store_panel()
  a <- store_fit(d, se = "none")
  b <- trop_backtest(a, horizon = 2L, gaps = c(0, 1, 99))
  expect_equal(b$start, rep(c(9, 15), 3))
  expect_equal(b$n_donors[1:2], c(18, 12))
  expect_equal(b$placebo[1:4], rep(0, 4), tolerance = 1e-6)
  expect_equal(b$scored[1:4], rep(12L, 4))
  expect_equal(b$status[5:6], rep("error", 2))
  expect_true(all(is.na(b$placebo[5:6])))
  d$orders[d$month >= 9] <- 1e4
  alt <- store_fit(d, se = "none")
  expect_equal(trop_backtest(alt, 2, c(0, 1, 99))[c(1, 3), ], b[c(1, 3), ])
  expect_error(trop_backtest(a, 0), "horizon")
  expect_error(trop_backtest(a, gaps = c(-1, 2)), "gaps")
})

test_that("each fold retunes without future inputs for local and global fits", {
  p <- small_panel()
  X <- outer(1:14, 1:10)
  for (m in c("global", "local")) {
    run <- function(Y, W, X) {
      suppressWarnings(trop_matrix(Y, W, X = X, covariate_method = "residualize",
                                    demean = TRUE, method = m, n_placebo = 3L,
                                    grid = trop_grid(c(0, .1), .2, c(.5, Inf)),
                                    cv_cells = 6L, seed = 2L, se = "none", control = small_control()))
    }
    fit <- run(p$Y, p$W, X)
    previous <- get0(".Random.seed", envir = globalenv(), inherits = FALSE)
    b <- trop_backtest(fit, horizon = 2L, seed = 2L)
    expect_identical(get0(".Random.seed", envir = globalenv(), inherits = FALSE), previous)
    expect_equal(b$tuning, "retuned")
    expect_equal(b$scored, 10L)
    expect_false(b$status == "error", info = b$detail)
    W <- p$W[, 1:7]
    W[rowSums(p$W) > 0, 6:7] <- 1L
    check <- run(p$Y[, 1:7], W, X[, 1:7])
    expect_equal(b$placebo, check$estimate)
    expect_equal(b$rmse, sqrt(mean(check$tau^2, na.rm = TRUE)))
    expect_equal(c(b$lambda_time, b$lambda_unit, b$lambda_nn), unname(check$lambda))
  }
})

test_that("donor omissions use the original target and retain unsupported refits", {
  f <- store_fit(se = "none")
  x <- trop_explain(f, "unit", c(0, 1), TRUE)
  z <- trop_influence(x, c(13, 17))
  expect_equal(sort(z$row), c(13, 17))
  expect_equal(z$change, c(0, 0), tolerance = 1e-6)
  expect_equal(z$estimate, c(-1, -1), tolerance = 1e-6)
  expect_equal(z$supported, c(24, 24))
  expect_error(trop_influence(x, 1), "never-treated")
  expect_error(trop_influence(x, 99), "never-treated")
  expect_error(trop_influence(x, c(13, 13)), "distinct")
  p <- small_panel(n_units = 7)
  g <- trop_matrix(p$Y, p$W, method = "global", lambda = c(0, 0, Inf),
                   se = "none", control = small_control())
  bad <- trop_influence(g)
  expect_true(all(bad$status == "error"))
  expect_true(all(is.na(bad$change)))
  expect_error(trop_explain(g, "cell"), "local")
})

test_that("errors, reversals and missing holdouts are visible", {
  p <- small_panel()
  w <- p$W
  w[rowSums(w) > 0, 10] <- 0
  fit <- function(y, w) suppressWarnings(trop_matrix(y, w, lambda = c(0, 0, Inf),
                                                       se = "none", control = small_control()))
  expect_error(trop_backtest(fit(p$Y, w)), "one adoption")
  p$Y[which(rowSums(p$W) > 0)[1], 7] <- NA
  b <- trop_backtest(fit(p$Y, p$W), 2)
  expect_equal(b$observed, 9)
  expect_equal(b$status, "warning")
  expect_match(b$detail, "Incomplete")
})
