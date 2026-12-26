test_that("balancing fixes the changing population before grouping", {
  f <- store_fit(se = "none")
  raw <- trop_effects(f)
  expect_equal(raw$estimate, c(-1, -1, rep(4, 6)), tolerance = 1e-6)
  ev <- trop_effects(f, window = c(0, 7), balance = TRUE)
  counts <- trop_cells(f, window = c(0, 7), balance = TRUE)
  expect_equal(ev$n_units, rep(6, 8))
  expect_equal(counts$n_cells, ev$n_cells)
  expect_equal(attr(counts, "totals")[["incomplete"]], 12)
  expect_equal(ev$estimate, rep(4, 8), tolerance = 1e-6)
  expect_error(trop_effects(f, balance = TRUE), "integer")
  expect_error(trop_effects(f, window = c(0, 8), balance = TRUE), "No positive")
  d <- store_panel()
  d$orders[d$store == 1 & d$month == 11] <- NA
  g <- store_fit(d, se = "none")
  expect_equal(trop_cells(g, window = c(0, 7), balance = TRUE)$n_units, rep(5L, 8))
})

test_that("weighted relative draws reproduce explicit refits with repeated rows", {
  d <- store_panel()
  d$x <- sin(d$store * d$month)
  d$orders <- d$orders + d$x
  rows <- rbind(1:24, c(1:5, 1, 7:11, 7, 13:24), c(2:12, 12, 13:24))
  f <- store_fit(d, boot_rows = rows, covariates = "x", covariate_method = "residualize",
                 demean = TRUE)
  u <- seq_len(24)
  v <- trop_relative(f, by = "overall", weights = "unit", unit_weights = u)
  expect_equal(trop_relative(f, weights = "unit")$estimate, -1 / mean(
    tapply(trop_counterfactual(f)$counterfactual, trop_counterfactual(f)$unit, mean)),
    tolerance = 1e-6)
  manual <- apply(rows, 1, function(i) {
    x <- d[as.vector(outer(i, 24 * 0:15, "+")), ]
    x$store <- rep(1:24, 16)
    z <- trop_counterfactual(store_fit(x, se = "none", covariates = "x",
                                       covariate_method = "residualize", demean = TRUE))
    effect <- tapply(z$tau, z$unit, mean)
    base <- tapply(z$counterfactual, z$unit, mean)
    w <- u[i[as.integer(names(effect))]]
    sum(w * effect) / sum(w * base)
  })
  expect_equal(as.numeric(attr(v, "draws")), unname(manual), tolerance = 1e-7)
  expect_equal(v$std.error, stats::sd(manual))
  expect_equal(trop_relative(f, by = "overall")$estimate, trop_relative(f)$estimate)
  ck <- tempfile()
  on.exit(unlink(ck))
  run <- function() trop_effects(f, list(ev = "event_time", att = "overall"),
                                 window = 0:1, balance = TRUE, scale = "relative", checkpoint = ck)
  a <- run()
  expect_equal(attr(a$ev, "draws"), attr(run()$ev, "draws"))
  expect_equal(a$att$n_cells, 24L)
  expect_error(trop_effects(f, list(ev = "event_time", att = "overall"),
                            window = 0:1, balance = TRUE, checkpoint = ck), "checkpoint")
})

test_that("relative groups use only estimable cells of each draw", {
  Y <- outer(1:8, 1:6, "+")
  W <- matrix(0L, 8, 6)
  W[1:5, 5:6] <- 1L
  Y <- Y + W
  Y[7:8, 6] <- NA
  rows <- rbind(1:8, c(1:5, 7, 7, 8))
  f <- suppressWarnings(trop_matrix(Y, W, lambda = c(0, 0, Inf), boot_rows = rows,
                                     control = trop_control(threads = 1)))
  v <- suppressWarnings(trop_relative(f, by = "overall"))
  expect_equal(as.numeric(attr(v, "draws")), c(1 / 8.5, 1 / 8), tolerance = 1e-5)
  z <- suppressWarnings(trop_matrix(W, W, lambda = c(0, 0, Inf), se = "none"))
  expect_error(trop_relative(z, by = "overall"), "undefined")
})
