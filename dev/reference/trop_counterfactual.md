# Outcomes without treatment and relative effects

`trop_counterfactual()` subtracts each estimated effect from the
observed outcome. `trop_relative()` divides the ATT by the mean of these
estimated outcomes without treatment. Multiply the result by 100 for a
percentage. Both functions use the original outcome units, even with
`demean = TRUE` or residualized covariates. The unweighted overall
result reuses existing draws.

## Usage

``` r
trop_counterfactual(fit)

trop_relative(
  fit,
  conf_level = fit$conf.level,
  ci = fit$ci_type,
  by = NULL,
  weights = c("cell", "unit"),
  unit_weights = NULL,
  window = NULL,
  balance = FALSE,
  anticipation = 0L
)
```

## Arguments

- fit:

  A [`trop()`](https://farach.github.io/fasttrop/dev/reference/trop.md)
  or
  [`trop_matrix()`](https://farach.github.io/fasttrop/dev/reference/trop_matrix.md)
  fit from fasttrop 0.5.0 or later.

- conf_level:

  Confidence level. Defaults to the level of the fit.

- ci:

  Either `"normal"` or `"percentile"`. Defaults to the interval type of
  the fit.

- by:

  Leave `NULL` for the original overall list. A group name such as
  `"overall"`, `"event_time"` or `"cohort"`, a weight or a window
  requests a local
  [`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
  table on the relative scale. The table includes both means. This path
  refits the bootstrap using the fit's draw rows.

- weights:

  Use `"cell"` or `"unit"`. Refer to the section Weights.

- unit_weights:

  An optional numeric vector with one weight of 0 or more for each unit.
  A named vector must have a value for each unit name of the fit. A
  vector without names must be in the order of the rows of the panel.

- window:

  An optional vector with 2 event times. The function uses cells with an
  event time from `window[1]` to `window[2]`.

- balance:

  With `TRUE`, supply a finite integer `window`. Keep only units with an
  estimated effect at every event time in that window. Applies to one
  adoption per unit. This fixes the eligible units before resampling. A
  draw may still lose support, so inspect its diagnostics.

- anticipation:

  The number of treated periods at the start of each run that come
  before the true start. Refer to the section Anticipation. The default
  0 uses the first treated period as the start.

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

If the bootstrap variation is indistinguishable from numerical noise,
the relative interval is missing. See
[`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md).

## Examples

``` r
# Small bootstrap for demonstration only. Check stability in a study.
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
