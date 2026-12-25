test_that("automatic thresholding agrees with direct SVD on tall and wide panels", {
  for (dims in list(c(18, 9), c(9, 18), c(10, 10))) {
    p <- small_panel(seed = 57, n_units = dims[1], n_periods = dims[2])
    p$Y[1, 1] <- NA_real_
    for (method in c("local", "global")) {
      run <- function(svd, threads = 1L) {
        trop_matrix(p$Y, p$W, lambda = c(.1, .5, .5), method = method,
                    n_boot = 4, seed = 123, control = trop_control(svd = svd, threads = threads))
      }
      full <- run("full")
      auto <- run("auto")
      expect_equal(auto$tau, full$tau, tolerance = 1e-8)
      expect_equal(auto$boot$draws, full$boot$draws, tolerance = 1e-8)
      expect_identical(auto$boot$draws, run("auto", 2L)$boot$draws)
    }
  }
})

test_that("thresholding handles tiny penalties and repeated singular values", {
  Y <- diag(10) - 0.1
  w <- matrix(1, 10, 10)
  for (solver in c("prox", "block")) {
    for (penalty in c(1e-9, 0.5, 2, 10)) {
      fit <- trop_fit_weighted(Y, w, penalty, small_control(solver = solver))
      expect_equal(fit$L, Y * max(1 - penalty / 2, 0), tolerance = 1e-8)
    }
  }
  expect_error(trop_control(svd = "invalid"), "arg")
  expect_error(trop_control(threads = Inf), "positive integer")
})

test_that("midpoint centers the weights on a single treated period", {
  p <- small_panel(seed = 31, n_treated = 1, n_post = 1)
  run <- function(method, ...) {
    trop_matrix(p$Y, p$W, method = method, lambda = c(.4, .2, .5), se = "none",
                control = tight_control(...))
  }
  expect_equal(run("global", time_center = "midpoint")$estimate, run("local")$estimate,
               tolerance = 1e-8)
  expect_identical(run("global", time_center = "python")$estimate, run("global")$estimate)
  expect_gt(abs(run("global")$estimate - run("local")$estimate), 1e-4)
  expect_error(trop_control(time_center = "invalid"), "arg")
})

test_that("global tuning uses the selected time center", {
  p <- small_panel(seed = 22)
  grid <- trop_grid(time = 0.4, unit = 0.2, nn = 1)
  cv <- function(center) {
    suppressWarnings(trop_matrix(p$Y, p$W, method = "global", grid = grid,
                                 n_placebo = 4, se = "none", seed = 12,
                                 control = small_control(time_center = center)))$cv$score
  }
  expect_gt(abs(cv("midpoint") - cv("python")), 1e-5)
})
