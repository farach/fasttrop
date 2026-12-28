# Check a panel before fitting and diagnose a fitted study

`trop_check()` examines the design without fitting an outcome model.
`trop_diagnose()` adds support, weighting, tuning and bootstrap checks.
Treat errors as reasons to stop and warnings as questions to
investigate. A clean check cannot establish identification or rule out
anticipation. The design screen checks row and period coverage. The
fitted model also checks whether the untreated observations connect each
target unit to its period. The block-design theorem assumes fixed
weights.

## Usage

``` r
trop_check(
  data,
  outcome,
  treatment,
  unit,
  time,
  target = NULL,
  event_time = NULL,
  covariates = NULL,
  method = c("local", "global"),
  strata = NULL
)

trop_diagnose(fit)
```

## Arguments

- data:

  A data frame in long format with one row for each unit and period.

- outcome, treatment, unit, time:

  Column names as strings. The treatment must be 0 or 1. Outcomes can be
  `NA`. The fits do not use these cells.

- target:

  An optional name of a column with `TRUE` and `FALSE` (or 1 and 0) for
  each row of `data`. A treated cell with `TRUE` is in the estimate.
  Refer to the section Target cells.
  [`trop_matrix()`](https://farach.github.io/fasttrop/dev/reference/trop_matrix.md)
  takes a logical or 0/1 matrix with the dimensions of `W`.

- event_time:

  An optional name of a numeric column with the event time of each row.
  Each treated row with an outcome must have a value. Refer to the
  section Event times.
  [`trop_matrix()`](https://farach.github.io/fasttrop/dev/reference/trop_matrix.md)
  takes a numeric matrix with the dimensions of `W`.

- covariates:

  Optional names of numeric covariate columns. Refer to the section
  Covariates.

- method:

  Use `"local"` or `"global"`. Refer to the section Methods.

- strata:

  An optional name of a column with the stratum of each unit. The value
  must be the same for all rows of a unit.
  [`trop_matrix()`](https://farach.github.io/fasttrop/dev/reference/trop_matrix.md)
  takes a vector with one value for each unit. Refer to the section
  Inference.

- fit:

  A fasttrop fit.

## Value

A data frame with stable `code`, `severity` (info, warning or error),
numeric `value`, `evidence` and suggested `action`. Counts refer to the
input panel or the fit named by each row. A malformed panel returns an
error row. No rows contain unit identifiers for valid inputs.

## Examples

``` r
d <- trop_simulate(16, 10, 6, 3, seed = 42)
trop_check(d, "y", "d", "unit", "time")
#>            code severity value
#> 1        design     info     1
#> 2  target_cells     info    18
#> 3 treated_units     info     6
#> 4  anticipation     info     0
#>                                                                       evidence
#> 1                                  block design. Value counts distinct starts.
#> 2                                 Treated cells with an outcome in the target.
#> 3                                          Units contributing target outcomes.
#> 4 Marked treated cells before event time zero. Timing needs external evidence.
#>                                                                                  action
#> 1                 The triple robustness proof covers a block design with fixed weights.
#> 2                                                      Confirm the intended population.
#> 3                                    Unit bootstrap inference needs many treated units.
#> 4 Use trop_rollout() to keep anticipated exposure out of controls and specify a target.
f <- trop(d, "y", "d", "unit", "time", lambda = c(.2, .5, 1), se = "none")
trop_diagnose(f)
#>              code severity     value
#> 1          design     info  1.000000
#> 2    target_cells     info 18.000000
#> 3   treated_units     info  6.000000
#> 4    anticipation     info  0.000000
#> 5   unit_weighted     info  1.459137
#> 6 estimated_cells     info 18.000000
#> 7    no_bootstrap     info  0.000000
#>                                                                       evidence
#> 1                                  block design. Value counts distinct starts.
#> 2                                 Treated cells with an outcome in the target.
#> 3                                          Units contributing target outcomes.
#> 4 Marked treated cells before event time zero. Timing needs external evidence.
#> 5                       Equal-unit estimate. Equal-cell estimate is 1.4591367.
#> 6                                         Treated cells with finite estimates.
#> 7                                                         Point estimate only.
#>                                                                                  action
#> 1                 The triple robustness proof covers a block design with fixed weights.
#> 2                                                      Confirm the intended population.
#> 3                                    Unit bootstrap inference needs many treated units.
#> 4 Use trop_rollout() to keep anticipated exposure out of controls and specify a target.
#> 5                         Choose the population and weights from the research question.
#> 6                                                        Compare with the target count.
#> 7                                              Do not report uncertainty from this fit.
```
