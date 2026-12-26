# Backtest predictions on the eventual adopters

For each observed treatment start, simulate an earlier adoption by that
cohort. Hold out a contiguous untreated block. Drop all later periods
and units already exposed by the end of that block. Use contemporaneous
untreated outcomes of the remaining comparison units. This measures
historical prediction error, not the validity of causal identification.

## Usage

``` r
trop_backtest(fit, horizon = 1L, gaps = 0L, seed = 1L)
```

## Arguments

- fit:

  A fasttrop fit with one adoption per unit. The check uses all eventual
  adopters by start in the treatment matrix, independently of the
  post-treatment target filter. Include anticipation in that matrix.

- horizon:

  Positive number of consecutive periods to hold out.

- gaps:

  Nonnegative integer distances from the end of the holdout to the first
  marked treatment. Zero means immediately before treatment.

- seed:

  Seed for tuning in each fold. The default is reproducible.

## Value

One row per start and gap, including panel column positions, planned,
observed and scored cells, the mean signed placebo, root mean squared
cell error, tuning parameters, status and details. Unsupported folds
remain in the output with missing scores.

## Details

Fixed penalties stay fixed. Choose these independently of future
outcomes. If the fit used cross-validation, each fold tunes again on its
own untreated data, including recomputing an automatic grid. Standard
errors are not computed. Gaps may give overlapping folds. Inspect
missing outcomes, coverage and warnings before interpreting a placebo.
Do not subtract it from the treatment effect.

## Examples

``` r
d <- trop_simulate(16, 10, 6, 3, seed = 26)
f <- trop(d, "y", "d", "unit", "time", lambda = c(0, 0, Inf), se = "none")
trop_backtest(f, horizon = 2, gaps = 0:1)
#>   start gap first last n_units n_donors planned observed scored    placebo
#> 1     8   0     6    7       6       10      12       12     12  0.2181422
#> 2     8   1     5    6       6       10      12       12     12 -1.2107074
#>       rmse tuning lambda_time lambda_unit lambda_nn status detail
#> 1 1.425899  fixed           0           0       Inf     ok       
#> 2 1.857952  fixed           0           0       Inf     ok       
```
