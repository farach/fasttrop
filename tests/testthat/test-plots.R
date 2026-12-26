test_that("the five figures build with correct samples and scales", {
  skip_if_not_installed("ggplot2")
  f <- store_fit(n_boot = 12, seed = 20)
  for (type in c("event_study", "coverage", "adoption", "counterfactual", "sensitivity")) {
    p <- plot(f, type = type)
    expect_true(inherits(p, "ggplot"))
    expect_gt(length(ggplot2::ggplot_build(p)$data), 0)
    if (type == "adoption") expect_equal(nrow(p$data), 24 * 16)
    if (type == "coverage") expect_equal(p$data$n_units, c(12, 12, rep(6, 6)))
    if (type == "counterfactual") expect_equal(nrow(p$data), 16)
  }
  r <- trop_relative(f, by = "event_time")
  expect_match(plot(r)$labels$y, "fraction")
  expect_match(plot(f, n_boot = 0)$labels$caption, "Point estimates")
  expect_equal(plot(f, type = "coverage", window = 0:1, balance = TRUE)$data$n_units, c(12, 12))
})
