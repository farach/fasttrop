test_that("counterfactuals retain original units, cell order and the target", {
  p <- small_panel(seed = 17)
  d <- p$data
  d$y <- d$y + 50
  d$keep <- d$time != 9
  d$x <- sin(d$unit * d$time)
  d$time <- as.Date("2025-01-01") + d$time
  d$y[which(d$d == 1)[1]] <- NA
  fit <- trop(d[nrow(d):1, ], "y", "d", "unit", "time", target = "keep",
              lambda = c(0.1, 0.2, 1), covariates = "x", covariate_method = "residualize",
              se = "none", demean = TRUE, control = small_control())
  cells <- trop_counterfactual(fit)
  expect_identical(cells[1:3], as.data.frame(fit))
  expect_s3_class(cells$time, "Date")
  truth <- d[d$d == 1 & d$keep & is.finite(d$y), ]
  expect_equal(cells$observed, truth$y[order(truth$unit, truth$time)])
  expect_equal(cells$observed - cells$counterfactual, cells$tau)
  change <- trop_relative(fit)
  expect_equal(change$n_cells, nrow(truth))
  expect_equal(change$estimate, fit$estimate / mean(cells$counterfactual))
  expect_length(change$draws, 0L)
  expect_true(is.na(change$std.error))
  expect_error(trop_relative(fit, conf_level = NA_real_), "conf_level")
  expect_error(trop_relative(fit, ci = "bad"), "arg")
  fit$observed <- NULL
  expect_error(trop_counterfactual(fit), "0.5.0")
  expect_error(trop_relative(NULL), "0.5.0")
})

test_that("relative draws match independent fits of resampled panels", {
  p <- small_panel(seed = 12)
  Y <- 30 + p$Y
  rows <- trop_boot_rows(p$W, 5, seed = 5)
  for (method in c("local", "global")) {
    run <- function(y, w, ...) {
      trop_matrix(y, w, method = method, lambda = c(0.3, 0.2, 1), demean = TRUE,
                  control = small_control(time_center = "midpoint"), ...)
    }
    fit <- run(Y, p$W, boot_rows = rows)
    expected <- apply(rows, 1, function(idx) {
      y <- Y[idx, ]
      f <- run(y, p$W[idx, ], se = "none")
      f$estimate / mean((y - f$tau)[is.finite(f$tau)])
    })
    r <- trop_relative(fit, conf_level = 0.9, ci = "percentile")
    expect_equal(r$draws, expected, tolerance = 1e-10)
    expect_equal(r$std.error, stats::sd(expected))
    expect_equal(c(r$conf.low, r$conf.high), unname(stats::quantile(expected, c(.05, .95))))
    r <- trop_relative(fit)
    expect_equal(r$conf.high, r$estimate + stats::qnorm(.975) * stats::sd(expected))
    expect_equal(r$n_draws, 5L)
  }
})

test_that("draw means omit cells that lose control support", {
  Y <- matrix(1:48, 8, 6) + 100
  W <- matrix(0L, 8, 6)
  W[1:5, 5:6] <- 1L
  Y[6:7, 6] <- NA_real_
  rows <- rbind(1:8, c(1:5, 6, 7, 7))
  for (method in c("local", "global")) {
    fit <- suppressWarnings(trop_matrix(Y, W, method = method, lambda = c(0, 0, Inf),
                                        boot_rows = rows, control = small_control()))
    expect_equal(fit$boot$observed, c(mean(Y[1:5, 5:6]), mean(Y[1:5, 5])))
    expect_equal(fit$boot$diagnostics$n_used, c(10L, 5L))
  }
})

test_that("undefined ratios are explicit and do not shift draw positions", {
  p <- small_panel()
  fit <- trop_matrix(p$W, p$W, lambda = c(0, 0, Inf), se = "none", control = small_control())
  expect_error(trop_relative(fit), "zero")
  fit$observed[] <- 20
  fit$boot <- list(draws = c(1, 2, 3), observed = c(20, 2, 21))
  expect_warning(r <- trop_relative(fit), "omitted")
  expect_equal(r$draws, c(1 / 19, NA, 3 / 18))
  expect_equal(r$n_draws, 2L)
  fit$boot$observed <- c(20, 1, 21)
  expect_warning(trop_relative(fit), "changes sign")
})
