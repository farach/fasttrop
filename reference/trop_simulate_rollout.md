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
[`trop_rollout()`](https://farach.github.io/fasttrop/reference/trop_rollout.md),
observed `sales`, untreated `y0` and true `effect`.

## Examples

``` r
d <- trop_simulate_rollout(seed = 26)
with(subset(d, treated == 1), tapply(effect, event_time, mean))
#>           0           1           2           3           4           5 
#> -0.03559763  0.46440237  0.96440237  1.46440237  1.96440237  2.46440237 
#>           6           7           8           9          10          11 
#>  3.73150501  3.73150501  3.73150501  4.65464568  4.65464568  4.65464568 
```
