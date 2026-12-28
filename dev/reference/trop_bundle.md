# Write an offline study bundle

Write the same headline to Markdown, Quarto and JSON alongside an R
recipe and session information. No network connection is used. The
bundle omits raw observations, individual effects, bootstrap rows and
external model objects. The recipe expects the original input objects
(and `models` for external comparisons). Supply custom diagnostics or
sensitivity tables separately. Keep the originals in a secure location.

## Usage

``` r
trop_bundle(x, path)
```

## Arguments

- x:

  A fit,
  [`trop_explain()`](https://farach.github.io/fasttrop/dev/reference/trop_explain.md)
  result,
  [`trop_report()`](https://farach.github.io/fasttrop/dev/reference/trop_report.md)
  or
  [`trop_audit()`](https://farach.github.io/fasttrop/dev/reference/trop_audit.md).

- path:

  New directory under an existing writable parent. Existing directories
  and files are never replaced. Requires jsonlite.

## Value

Character vector of written paths, invisibly. Review labels, column
names, session details and messages before sharing.

## Examples

``` r
if (requireNamespace("jsonlite", quietly = TRUE)) {
  d <- trop_simulate(16, 10, 6, 3, seed = 26)
  f <- trop(d, "y", "d", "unit", "time", lambda = c(0, 0, Inf), se = "none")
  paths <- trop_bundle(trop_audit(f), tempfile())
}
```
