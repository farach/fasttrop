# Outcomes without treatment and relative effects

`trop_counterfactual()` subtracts each estimated effect from the
observed outcome. `trop_relative()` divides the ATT by the mean of these
estimated outcomes without treatment. Multiply the result by 100 for a
percentage. Both functions use the original outcome units, even with
`demean = TRUE` or residualized covariates. Neither function fits the
model again.

## Usage

``` r
trop_counterfactual(fit)

trop_relative(fit, conf_level = fit$conf.level, ci = fit$ci_type)
```

## Arguments

- fit:

  A [`trop()`](https://farach.github.io/fasttrop/reference/trop.md) or
  [`trop_matrix()`](https://farach.github.io/fasttrop/reference/trop_matrix.md)
  fit from fasttrop 0.5.0 or later.

- conf_level:

  Confidence level. Defaults to the level of the fit.

- ci:

  Either `"normal"` or `"percentile"`. Defaults to the interval type of
  the fit.

## Value

`trop_counterfactual()` returns a data frame with `unit`, `time`, `tau`,
`observed`, and `counterfactual` in the order of `as.data.frame(fit)`.
`trop_relative()` returns a list with the relative `estimate`,
`std.error`, `conf.low`, `conf.high`, `conf.level`, `ci_type`,
`observed_mean`, `counterfactual_mean`, `n_cells`, `n_draws` (usable
draws), and relative `draws` in their original order. Without a
bootstrap the draws are empty. With fewer than two usable draws the
standard error and interval are missing.

## Details

Only treated cells with an estimated effect contribute. The relative
estimate is a ratio of means. Averaging individual percentage changes
generally gives a different answer. A percentage change is meaningful
only on a scale with a meaningful zero and a baseline well away from
zero.

Each bootstrap draw uses its own ATT and the mean observed outcome over
exactly the same cells, including repeated units. The denominator is
undefined for inference if it is zero or within the square root of
machine precision of zero relative to the larger of the observed mean
and the ATT. The function stops for an undefined point estimate and
warns about omitted draws or a change of sign in the denominator. In
these cases, prefer the ATT in outcome units. The usual bootstrap
intervals for a ratio can be unreliable near zero.

## Examples

``` r
panel <- trop_simulate(14, 10, 5, 3, seed = 1)
panel$sales <- 100 + panel$y
fit <- trop(panel, "sales", "d", "unit", "time",
            lambda = c(time = 0.2, unit = 0.5, nn = 1), n_boot = 20, seed = 2)
head(trop_counterfactual(fit))
#>   unit time       tau observed counterfactual
#> 1    1    8 2.6332325 105.3709      102.73768
#> 2    1    9 2.1469142 104.2052      102.05833
#> 3    1   10 0.9674739 100.7370       99.76951
#> 4    3    8 0.6493962 101.5936      100.94423
#> 5    3    9 2.5048926 102.0038       99.49891
#> 6    3   10 0.9635037 101.4547      100.49121
change <- trop_relative(fit, ci = "percentile")
100 * change$estimate
#> [1] 0.8528583
```
