# Measure the influence of never-treated comparison units

Omit one donor at a time, holding the original penalties, treated
observations and weights fixed. No bootstrap is run. Losing support for
any selected cell makes the change unavailable. These are descriptive
refits, not jackknife standard errors.

## Usage

``` r
trop_influence(fit, donors = NULL)
```

## Arguments

- fit:

  A fasttrop fit or a
  [`trop_explain()`](https://farach.github.io/fasttrop/dev/reference/trop_explain.md)
  result.

- donors:

  Optional vector of never-treated unit labels. Without labels use row
  numbers. The default checks all never-treated units.

## Value

A data frame ordered by absolute change. `row` is the original panel row
and `donor` is its label. `supported` counts selected cells with a
finite estimate after omission. Inspect `status` and `detail`.

## Examples

``` r
d <- trop_simulate(16, 10, 6, 3, seed = 26)
f <- trop(d, "y", "d", "unit", "time", lambda = c(0, 0, Inf), se = "none")
trop_influence(f)
#>    row donor reference  estimate       change selected supported status detail
#> 1   16    16 0.5307266 0.4632293 -0.067497318       18        18     ok       
#> 2    2     2 0.5307266 0.5856829  0.054956314       18        18     ok       
#> 3   12    12 0.5307266 0.4776461 -0.053080526       18        18     ok       
#> 4    3     3 0.5307266 0.5828220  0.052095435       18        18     ok       
#> 5   11    11 0.5307266 0.5696242  0.038897570       18        18     ok       
#> 6    8     8 0.5307266 0.4962045 -0.034522086       18        18     ok       
#> 7    1     1 0.5307266 0.5477601  0.017033525       18        18     ok       
#> 8    5     5 0.5307266 0.5403919  0.009665271       18        18     ok       
#> 9    4     4 0.5307266 0.5215313 -0.009195310       18        18     ok       
#> 10  15    15 0.5307266 0.5223737 -0.008352857       18        18     ok       
```
