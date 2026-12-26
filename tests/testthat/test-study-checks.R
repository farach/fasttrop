test_that("checks find coding and timing problems without fitting", {
  d <- store_panel()
  check <- function(x) trop_check(x, "orders", "treated", "store", "month")
  expect_equal(check(rbind(d, d[1, ]))$severity, "error")
  expect_equal(check(d)$value[check(d)$code == "target_cells"], 60)
  global <- trop_check(d, "orders", "treated", "store", "month", method = "global")
  expect_equal(global$severity[global$code == "global_design"], "error")
  d$treated[d$month == 16] <- 1L
  expect_true("unsupported_cells" %in% check(d)$code)
  d$treated[d$store == 1 & d$month == 11] <- 0
  expect_true("reversals" %in% check(d)$code)
  d$orders[1] <- NA_real_
  expect_true("missing_outcomes" %in% check(d)$code)
  d$treated[] <- 0
  expect_true("error" %in% check(d)$severity)
})

test_that("diagnostics show composition, sign reversal and solver problems", {
  f <- store_fit(se = "none")
  a <- trop_diagnose(f)
  expect_equal(a$value[a$code == "composition"], 6)
  expect_equal(a$severity[a$code == "unit_weighted"], "warning")
  expect_equal(a$value[a$code == "unit_weighted"], -1, tolerance = 1e-6)
  f$cv <- list(boundary = "edge", n_nonconverged = 1, n_failed = 0,
               n_nonconverged_chosen = 1, n_failed_chosen = 0)
  f$n_failed <- 1L
  expect_true(all(c("failed", "cv_boundary", "cv_fit", "cv_selected") %in% trop_diagnose(f)$code))
  expect_error(trop_diagnose(list()), "fasttrop")
})

test_that("sensitivity distinguishes refits from changes in population", {
  f <- store_fit(se = "none")
  z <- trop_sensitivity(f, omit = 1, cohorts = 9, anticipation = 1)
  expect_equal(z$estimate, c(2, -1, 4, 2, 88/52, -6, 2), tolerance = 1e-5)
  expect_equal(z$n_cells, c(60, 60, 48, 60, 52, 12, 60))
  expect_false(any(z$status == "error"))
  expect_equal(trop_sensitivity(f, window = 0:1)$estimate[1], -1, tolerance = 1e-6)
  expect_error(trop_sensitivity(f, omit = 99), "Unknown")
  expect_error(trop_sensitivity(f, lambdas = list(1:3)), "named")
  expect_equal(trop_sensitivity(f, window = c(0, 9))$status[3], "error")
  d <- store_panel()
  d$x <- sin(d$store * d$month)
  d$orders <- d$orders + d$x
  z <- trop_sensitivity(store_fit(d, covariates = "x", se = "none", demean = TRUE))
  expect_equal(z$estimate[z$scenario == "No covariates"],
               store_fit(d, se = "none", demean = TRUE)$estimate)
})
