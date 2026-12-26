# Run from the repository root against the installed candidate. Do not install
# from GitHub while checking a local build.
library(fasttrop)
stopifnot(as.character(packageVersion("fasttrop")) == read.dcf("DESCRIPTION")[1, "Version"])
lines <- readLines("README.md")
starts <- which(lines == "```r")
ends <- which(lines == "```")
ran <- 0L
for (i in starts) {
  code <- lines[seq.int(i + 1L, min(ends[ends > i]) - 1L)]
  if (any(grepl("^remotes::install_github", code))) next
  message("Running README.md line ", i + 1L)
  eval(parse(text = code), envir = globalenv())
  ran <- ran + 1L
}
stopifnot(ran >= 5L, is.finite(fit$estimate), length(fit$boot$draws) == 200L,
          identical(audit$schema_version, 2L), audit$study$n_cells == 24L,
          is.finite(audit$backtest$placebo), audit$comparison$target[2L] == "different",
          inherits(report, "trop_report"), identical(report$schema_version, 1L),
          isTRUE(all.equal(scenarios$estimate[1L], fit$estimate)),
          !any(scenarios$status == "error"), !any(diagnostics$severity == "error"),
          change$n_draws == 200L, is.finite(change$std.error),
          isTRUE(all.equal(change$estimate,
                           sales_fit$estimate / mean(trop_counterfactual(sales_fit)$counterfactual))),
          length(adjusted$covariates$coef) == 2L, all(is.finite(adjusted$covariates$coef)))
message("Passed ", ran, " README examples with fasttrop ", packageVersion("fasttrop"))
