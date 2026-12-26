# Compare study populations and model specifications

Compare point estimates, holding penalties fixed unless a scenario
changes them. The first row is the reference for `difference`. Changes
in the sample or weights change the question. Model rows refit the
estimator. Warnings and errors stay in the result, including changes in
numerical support. These are descriptive comparisons, without tests or
confidence intervals.

## Usage

``` r
trop_sensitivity(
  fit,
  window = NULL,
  lambdas = list(`TWFE imputation` = c(0, 0, Inf)),
  covariates = TRUE,
  omit = NULL,
  cohorts = NULL,
  anticipation = NULL
)
```

## Arguments

- fit:

  A fasttrop fit. Refit with 0.6.0 for the original inputs.

- window:

  Optional local event window for every row. The balanced comparison
  uses this window or the full observed event range.

- lambdas:

  Named list of alternative penalty vectors. By default include the
  two-way fixed effects imputation limit. Use
  [`list()`](https://rdrr.io/r/base/list.html) for none.

- covariates:

  If true, also omit the covariates when present.

- omit:

  Optional vector of unit labels to omit one at a time in separate
  refits. Without labels use row numbers.

- cohorts:

  Optional start period labels to omit one cohort at a time. Requires
  one start per unit. Uses the event times recorded in the fit.

- anticipation:

  Additional periods to withhold before the first marked treatment. Each
  positive integer gives a separate local refit for an absorbing design.
  The original target and event labels stay fixed.

## Value

A `trop_sensitivity` data frame with scenario, kind, estimate,
difference, numbers of units and cells, status and detail. Check the
status before comparing results. Global fits support model and omission
refits but do not support event windows or anticipation.

## Examples

``` r
d <- trop_simulate(15, 10, 5, 3, seed = 1)
f <- trop(d, "y", "d", "unit", "time", lambda = c(.2, .5, 1), se = "none")
trop_sensitivity(f, window = c(0, 1), anticipation = 1)
#>               scenario       kind  estimate  difference n_units n_cells status
#> 1          Equal cells  reference 0.7782392  0.00000000       5      10     ok
#> 2          Equal units  weighting 0.7782392  0.00000000       5      10     ok
#> 3      Balanced window population 0.7782392  0.00000000       5      10     ok
#> 4      TWFE imputation      model 0.9106050  0.13236583       5      10     ok
#> 5 Extra lead periods 1     timing 0.7595493 -0.01868987       5      10     ok
#>   detail
#> 1       
#> 2       
#> 3       
#> 4       
#> 5       
```
