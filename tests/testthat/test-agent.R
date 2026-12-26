test_that("offline guide runs with the installed package and exposes its skill", {
  lines <- strsplit(trop_agent_guide(), "\n", fixed = TRUE)[[1]]
  i <- which(lines == "```r")
  j <- which(lines == "```")
  expect_length(i, 1L)
  expect_length(j, 1L)
  expect_match(trop_agent_guide(skill = TRUE), "name: fasttrop")
  env <- new.env()
  invisible(utils::capture.output(eval(parse(text = lines[(i + 1L):(j - 1L)]), env)))
  expect_equal(env$report$schema_version, 1L)
  expect_equal(env$event$n_units, rep(8L, 4))
  expect_equal(env$pct$n_draws, 20L)
  expect_false(any(env$scenarios$status == "error"))
})
