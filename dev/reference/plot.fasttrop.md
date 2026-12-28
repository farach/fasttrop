# Plot a TROP fit, a group table or a sensitivity comparison

These methods return editable ggplot2 figures. Event studies show point
estimates with a simultaneous band when available, or pointwise
intervals when no band can be calculated. A point without a bar has no
interval of the displayed kind. Check the group's inference status and
limits in
[`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md).
A coverage plot counts contributing units. Equal counts can hide changes
in which units contribute. A counterfactual plot averages over the same
treated cells in each calendar period. Its composition can change.
Adoption displays the treatment flag even when the outcome is missing.
Check exclusions with
[`trop_cells()`](https://farach.github.io/fasttrop/dev/reference/trop_cells.md).

## Usage

``` r
# S3 method for class 'fasttrop'
plot(
  x,
  type = c("event_study", "counterfactual", "adoption", "coverage", "sensitivity",
    "rollout"),
  ...
)

# S3 method for class 'trop_effects'
plot(x, ...)

# S3 method for class 'trop_sensitivity'
plot(x, ...)
```

## Arguments

- x:

  A fasttrop fit, a
  [`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
  table or a
  [`trop_sensitivity()`](https://farach.github.io/fasttrop/dev/reference/trop_sensitivity.md)
  table.

- type:

  Figure to produce. The default is an event study for a local fit and
  observed versus untreated outcomes for a global fit.

- ...:

  For event studies, arguments to
  [`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md),
  for example `window`, `balance` or `n_boot = 0` for a quick plot.
  Otherwise arguments to
  [`trop_cells()`](https://farach.github.io/fasttrop/dev/reference/trop_cells.md)
  for coverage or
  [`trop_sensitivity()`](https://farach.github.io/fasttrop/dev/reference/trop_sensitivity.md)
  for sensitivity. For a rollout, supply an optional finite integer
  `window` (default range of estimated event times). Use `plot(table)`
  to reuse an existing table without refitting.
  [`ggplot2::autoplot()`](https://ggplot2.tidyverse.org/reference/autoplot.html)
  uses the same defaults as
  [`plot()`](https://rdrr.io/r/graphics/plot.default.html) for fasttrop
  fits and
  [`trop_explain()`](https://farach.github.io/fasttrop/dev/reference/trop_explain.md)
  results, including when cfcompare is loaded.

## Value

A ggplot object. Requires the suggested package ggplot2.

## Details

For a single adoption per unit, `type = "rollout"` aligns cohort
averages, the equal-cell average, the average for units observed
throughout the window, and contributing unit counts. It shows point
estimates only. Choose a shorter window if no unit covers the entire
range. Estimates without a contributing cell are shown as a dash.

## Examples

``` r
if (requireNamespace("ggplot2", quietly = TRUE)) {
  # True effects flatten after period 5. The sample shrinks at 6 and 9.
  d <- trop_simulate_rollout(size = 3, seed = 26)
  # The staggered-design warning is expected. The block proof does
  # not cover this example.
  fit <- trop(d, "sales", "treated", "store", "month",
              event_time = "event_time", lambda = c(.1, .5, 1),
              se = "none", control = trop_control(threads = 1))
  # Compare all available stores with the same three early adopters.
  print(plot(fit, type = "rollout", window = c(4, 10)))
}
#> Warning: Theorem 5.1 of the paper (triple robustness) has a proof only for a block design. This design is staggered.
```
