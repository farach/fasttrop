# Prepare a study report and export it for people or software

A fit reports the overall equal-cell effect. A
[`trop_explain()`](https://farach.github.io/fasttrop/dev/reference/trop_explain.md)
result reports the chosen population, weights and interval. It records
sample restrictions, support, tuning, inference, warnings and code to
rerun the fit. Supply the original data as `panel` (or the original
matrices and any optional inputs named in the code). Custom bootstrap
rows must be supplied separately. Randomized runs without a seed may
differ. Keep the input data and the fitted R object for full
reproducibility. Review column names, scenario labels and diagnostics
before sharing. The export omits the raw panel, individual effects and
bootstrap rows.

## Usage

``` r
trop_report(
  fit,
  diagnostics = trop_diagnose(fit),
  sensitivity = NULL,
  file = NULL
)

# S3 method for class 'trop_report'
print(x, ...)

trop_export(x, file)
```

## Arguments

- fit:

  A fit from fasttrop 0.6.0 or later or a
  [`trop_explain()`](https://farach.github.io/fasttrop/dev/reference/trop_explain.md)
  result.

- diagnostics:

  A table from
  [`trop_diagnose()`](https://farach.github.io/fasttrop/dev/reference/trop_check.md)
  for this fit.

- sensitivity:

  Optional table from
  [`trop_sensitivity()`](https://farach.github.io/fasttrop/dev/reference/trop_sensitivity.md)
  for this fit.

- file:

  Optional output path ending in `.json`, `.md` or `.qmd`. JSON requires
  jsonlite. Quarto can render the self-contained text of a QMD report
  without executing the reproduction code.

- x:

  A report, audit, explanation or fit to export.

- ...:

  Unused.

## Value

`trop_report()` returns a printable list. `trop_export()` writes the
file and returns its path invisibly. JSON schema 1 uses arrays of
records for tables, null for missing values and strings for infinite
penalties. Schema 2 adds selected targets or an audit. The estimate is
in outcome units. See
[`trop_bundle()`](https://farach.github.io/fasttrop/dev/reference/trop_bundle.md)
for multiple files.

## Examples

``` r
panel <- trop_simulate(16, 10, 6, 3, seed = 11)
fit <- trop(panel, "y", "d", "unit", "time", lambda = c(.2, .5, 1), se = "none")
report <- trop_report(fit, sensitivity = trop_sensitivity(fit))
report$estimate
#>   term estimate std.error conf.low conf.high
#> 1  ATT 1.140493        NA       NA        NA
trop_export(report, tempfile(fileext = ".md"))
```
