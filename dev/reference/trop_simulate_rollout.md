# Simulate a staggered store rollout with changing treatment effects

Three equally sized cohorts adopt in months 13, 16 and 19 of a two-year
panel. An equal number of stores never adopt. Untreated monthly sales
include store effects, a trend, annual seasonality and serially
correlated noise. Effects vary across stores and cohorts and rise over
the first six months of exposure. Use the known effects to check the
composition of an event study. This simulation is illustrative.

## Usage

``` r
trop_simulate_rollout(size = 6L, seed = NULL)
```

## Arguments

- size:

  Number of stores in each adoption cohort. There are three times this
  many never-treated stores.

- seed:

  An optional seed. The function does not change the state of the random
  number generator in the R session.

## Value

A data frame with `store`, `month`, `start`, the columns from
[`trop_rollout()`](https://farach.github.io/fasttrop/dev/reference/trop_rollout.md),
observed `sales`, untreated `y0` and true `effect`.

## Examples

``` r
d <- trop_simulate_rollout(seed = 26)
# Stores stop gaining after period 5. The mix changes at 6 and 9.
x <- subset(d, treated == 1 & event_time %in% c(5, 6, 9))
with(x, tapply(effect, event_time, length))
#>  5  6  9 
#> 18 12  6 
with(x, tapply(effect, event_time, mean))
#>        5        6        9 
#> 2.464402 3.731505 4.654646 
with(subset(x, start == 13), tapply(effect, event_time, mean))
#>        5        6        9 
#> 4.654646 4.654646 4.654646 
```
