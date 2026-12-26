# Independent arithmetic check of the example against the installed package.
library(fasttrop)
stopifnot(as.character(packageVersion("fasttrop")) == read.dcf("DESCRIPTION")[1, "Version"])
source("tests/testthat/helper-stores.R")
panel <- store_panel()
for (B in c(40, 1000)) {
  f <- trop(panel, "orders", "treated", "store", "month",
            target = "target", event_time = "event_time", lambda = c(.1, .1, 1),
            control = trop_control(threads = 2, tol = 1e-10, max_iter = 1000),
            n_boot = B, seed = 26)
  z <- trop_effects(f)
  early <- rowSums(f$boot$rows <= 6)
  # All 12 resampled treated stores appear at months 0 and 1. The remaining
  # months have an estimate only when at least one early adopter is sampled.
  exact <- 10 * early / 12 - 6
  usable <- exact[early > 0]
  width <- unname(quantile(abs(usable - mean(usable)), .95))
  got <- z$band.high[1:2] - z$estimate[1:2]
  stopifnot(attr(z, "n_complete") == length(usable),
            max(abs(attr(z, "draws")[, 1] - exact)) < 1e-6,
            max(abs(got - width)) < 1e-6, all(is.na(z$band.low[3:8])),
            all(z$inference[3:8] == "degenerate"))
  cat(B, "draws,", length(usable), "complete, exact and fitted half-widths", width, got, "\n")
}
