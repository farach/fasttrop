# Review a study and its optional refits

Run the diagnostics for a fit or a selected target. Local bootstrap fits
replay grouped draws by default to check event-time uncertainty. The
warning for fewer than 200 usable draws is a screening heuristic. More
draws do not guarantee valid inference. Check the design and repeat with
different seeds. The same object supplies the reference for all
comparisons. The backtest always checks the original adoption cohorts.
It never conditions on which units had successful post-treatment
estimates.

## Usage

``` r
trop_audit(
  fit,
  horizon = NULL,
  gaps = 0L,
  seed = 1L,
  donors = FALSE,
  models = list(),
  term = NULL,
  check_events = TRUE
)
```

## Arguments

- fit:

  A fasttrop fit or
  [`trop_explain()`](https://farach.github.io/fasttrop/dev/reference/trop_explain.md)
  result.

- horizon:

  Set a positive horizon to run
  [`trop_backtest()`](https://farach.github.io/fasttrop/dev/reference/trop_backtest.md).

- gaps:

  Nonnegative integer distances from the end of the holdout to the first
  marked treatment. Zero means immediately before treatment.

- seed:

  Seed for tuning in each fold. The default is reproducible.

- donors:

  Set to TRUE for all never-treated units, or supply unit labels to
  [`trop_influence()`](https://farach.github.io/fasttrop/dev/reference/trop_influence.md).
  FALSE skips donor refits. The report keeps panel row positions instead
  of donor labels.

- models:

  Optional named list of models for
  [`trop_compare()`](https://farach.github.io/fasttrop/dev/reference/trop_compare.md).

- term:

  Exact coefficient name for fixest. Required for multiple coefficients.
  Supply a named character vector for multiple models.

- check_events:

  Set FALSE to skip replaying event-time draws.

## Value

A schema 2
[`trop_report()`](https://farach.github.io/fasttrop/dev/reference/trop_report.md)
with a `review` field and optional `event_inference`, `backtest`,
`influence` and `comparison` tables. The event table excludes unit
labels and bootstrap samples. Stop on `"stop"`, inspect warnings on
`"review"`, and check assumptions even on `"no_flags"`. This is a review
of diagnostics, not a test of causality. The report includes model
labels, column names and warning text. Review before sharing.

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
