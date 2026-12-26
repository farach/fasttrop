test_that("the report replays long data with the same target, timing and draws", {
  panel <- store_panel()
  f <- store_fit(panel, n_boot = 9, seed = 117)
  r <- trop_report(f, sensitivity = trop_sensitivity(f))
  expect_s3_class(r, "trop_report")
  expect_equal(r$schema_version, 1L)
  expect_equal(r$inference$usable, 9)
  expect_equal(r$settings$seed, 117)
  expect_equal(r$sample$treated, 60L)
  expect_output(print(r), "Reproduce the fit")
  replay <- suppressWarnings(eval(parse(text = r$reproduce)))
  expect_equal(replay$estimate, f$estimate)
  expect_identical(replay$boot$rows, f$boot$rows)
  expect_equal(replay$boot$draws, f$boot$draws)
  expect_identical(replay$panel$event, f$panel$event)
  expect_error(trop_export(f, "report.csv"), "json")
  expect_error(trop_report(f, sensitivity = 0), "trop_sensitivity")
  file <- tempfile(fileext = ".qmd")
  on.exit(unlink(file))
  trop_export(r, file)
  txt <- readLines(file)
  expect_true("  enabled: false" %in% txt)
  expect_true("## Sensitivity" %in% txt)
  expect_true("## Event coverage" %in% txt)
  expect_true(any(grepl("| check | value | evidence | action |", txt, fixed = TRUE)))
  expect_false(any(grepl("{{", report_cell("{{< include source >}}"), fixed = TRUE)))
})

test_that("matrix settings and random tuning survive replay", {
  p <- small_panel()
  Y <- p$Y
  W <- p$W
  for (method in c("local", "global")) {
    f <- suppressWarnings(trop_matrix(Y, W, method = method, n_placebo = 3,
                                      grid = trop_grid(time = c(0, .2), unit = .1, nn = c(.5, Inf)),
                                      cv_cells = 4L, n_boot = 3L, seed = 39L,
                                      control = small_control()))
    r <- trop_report(f)
    replay <- suppressWarnings(eval(parse(text = r$reproduce)))
    expect_equal(replay$lambda, f$lambda)
    expect_equal(replay$boot$draws, f$boot$draws)
    if (method == "global") {
      expect_null(r$coverage)
      expect_error(trop_sensitivity(f, anticipation = 1), "local")
      expect_equal(nrow(trop_sensitivity(f)), 2L)
    }
  }
})

test_that("JSON exports tables and omits the raw observations", {
  skip_if_not_installed("jsonlite")
  f <- store_fit(se = "none")
  file <- tempfile(fileext = ".json")
  on.exit(unlink(file))
  trop_report(f, file = file)
  x <- jsonlite::read_json(file, simplifyVector = TRUE)
  expect_identical(x$parameters$nn, "Inf")
  expect_equal(x$estimate$estimate, f$estimate)
  expect_equal(x$coverage$n_units, c(12, 12, rep(6, 6)))
  expect_false(any(names(x) %in% c("panel", "tau", "observed", "boot")))
  expect_true("composition" %in% x$diagnostics$code)
  expect_true(is.na(x$estimate$std.error))
})

test_that("table generics respect the fitted interval and group labels", {
  f <- store_fit(n_boot = 8L, seed = 100L)
  e <- trop_effects(f)
  expect_equal(generics::tidy(f, conf.int = TRUE)$conf.low, f$conf.low)
  expect_equal(generics::glance(f)$n_cells, 60L)
  expect_equal(generics::tidy(e)$term, as.character(0:7))
  expect_equal(generics::glance(e)$n_groups, 8L)
  expect_error(generics::tidy(f, conf.int = TRUE, conf.level = .8), "level")
  skip_if_not_installed("broom")
  expect_equal(broom::tidy(f)$estimate, f$estimate)
  expect_equal(broom::glance(f)$method, "local")
})
