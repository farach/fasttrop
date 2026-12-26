# Review a study and its optional refits

Run the diagnostics for a fit or a selected target. Expensive checks are
opt-in. The same object supplies the reference for all comparisons. The
backtest always checks the original adoption cohorts. It never
conditions on which units had successful post-treatment estimates.

## Usage

``` r
trop_audit(
  fit,
  horizon = NULL,
  gaps = 0L,
  seed = 1L,
  donors = FALSE,
  models = list(),
  term = NULL
)
```

## Arguments

- fit:

  A fasttrop fit or
  [`trop_explain()`](https://farach.github.io/fasttrop/reference/trop_explain.md)
  result.

- horizon:

  Set a positive horizon to run
  [`trop_backtest()`](https://farach.github.io/fasttrop/reference/trop_backtest.md).

- gaps:

  Nonnegative integer distances from the end of the holdout to the first
  marked treatment. Zero means immediately before treatment.

- seed:

  Seed for tuning in each fold. The default is reproducible.

- donors:

  Set to TRUE for all never-treated units, or supply unit labels to
  [`trop_influence()`](https://farach.github.io/fasttrop/reference/trop_influence.md).
  FALSE skips donor refits. The report keeps panel row positions instead
  of donor labels.

- models:

  Optional named list of models for
  [`trop_compare()`](https://farach.github.io/fasttrop/reference/trop_compare.md).

- term:

  Exact coefficient name for fixest. Required for multiple coefficients.
  Supply a named character vector for multiple models.

## Value

A schema 2
[`trop_report()`](https://farach.github.io/fasttrop/reference/trop_report.md)
with a `review` field and optional `backtest`, `influence` and
`comparison` tables. Stop on `"stop"`, inspect warnings on `"review"`,
and check assumptions even on `"no_flags"`. This is a review of
diagnostics, not a test of causality. The report includes model labels,
column names and warning text. Review before sharing.

## Examples

``` r
d <- trop_simulate(16, 10, 6, 3, seed = 26)
f <- trop(d, "y", "d", "unit", "time", lambda = c(0, 0, Inf), se = "none")
a <- trop_audit(trop_explain(f, "unit"), horizon = 2)
a$review
#> [1] "no_flags"
a$backtest
#>   start gap first last n_units n_donors planned observed scored   placebo
#> 1     8   0     6    7       6       10      12       12     12 0.2181422
#>       rmse tuning lambda_time lambda_unit lambda_nn status detail
#> 1 1.425899  fixed           0           0       Inf     ok       
```
