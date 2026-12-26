test_that("residualized draws recompute fixed effects before weighting", {
  set.seed(4802)
  N <- 14L
  TT <- 10L
  X <- matrix(rnorm(N * TT), N)
  W <- matrix(0L, N, TT)
  W[1:6, 8:10] <- 1L
  Y <- 20 + X + matrix(rnorm(N * TT), N) + W
  rows <- rbind(c(1, 1, 3:6, 7, 7, 9:14), c(1:5, 4, 8:14, 8))
  for (method in c("local", "global")) {
    run <- function(i, draws = NULL) {
      trop_matrix(Y[i, ], W[i, ], X = X[i, ], method = method,
                  lambda = c(.2, .5, 1), control = tight_control(),
                  covariate_method = "residualize", boot_rows = draws,
                  se = if (is.null(draws)) "none" else "bootstrap")
    }
    f <- run(seq_len(N), rows)
    manual <- apply(rows, 1L, function(i) run(i)$estimate)
    expect_equal(f$boot$draws, manual, tolerance = 1e-7)
    if (method == "local") {
      rel <- trop_relative(f, by = "event_time")
      ref <- t(apply(rows, 1L, function(i) {
        z <- trop_counterfactual(run(i))
        as.numeric(tapply(z$tau, z$time, sum) / tapply(z$counterfactual, z$time, sum))
      }))
      expect_equal(unname(attr(rel, "draws")), ref, tolerance = 1e-7)
    }
  }
})
