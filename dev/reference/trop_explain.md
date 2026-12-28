# Explain a change in the treatment effect

Choose the question before inspecting the estimates. Starting from the
original local fit, first restrict the event window and eligible units,
then change how the remaining cells count. The changes are descriptive,
depend on this order and do not have separate confidence intervals. The
headline reuses stored bootstrap rows for the selected target.

## Usage

``` r
trop_explain(fit, weights, window = NULL, balance = FALSE)

# S3 method for class 'trop_explanation'
print(x, ...)

# S3 method for class 'trop_explanation'
plot(x, ...)
```

## Arguments

- fit:

  A local fasttrop fit.

- weights:

  Choose explicitly between `"cell"` (each treated observation) and
  `"unit"` (each unit contributes the same total weight).

- window:

  An optional vector with 2 event times. The function uses cells with an
  event time from `window[1]` to `window[2]`.

- balance:

  With `TRUE`, supply a finite integer `window`. Keep only units with an
  estimated effect at every event time in that window. Applies to one
  adoption per unit. This fixes the eligible units before resampling. A
  draw may still lose support, so inspect its diagnostics.

- x:

  A result of `trop_explain()`.

- ...:

  Reserved for methods.

## Value

A `trop_explanation` with the selected `estimate` table, descriptive
`steps`, sample `counts`, `coverage`, `target` and original `fit`. It
contains private data. Pass it directly to
[`trop_report()`](https://farach.github.io/fasttrop/dev/reference/trop_report.md),
[`trop_audit()`](https://farach.github.io/fasttrop/dev/reference/trop_audit.md),
[`trop_compare()`](https://farach.github.io/fasttrop/dev/reference/trop_compare.md)
or
[`trop_influence()`](https://farach.github.io/fasttrop/dev/reference/trop_influence.md).
Plotting needs ggplot2.

## Examples

``` r
d <- trop_simulate(18, 12, 6, 4, seed = 26)
f <- trop(d, "y", "d", "unit", "time", lambda = c(0, 0, Inf), se = "none")
study <- trop_explain(f, "unit", window = c(0, 1), balance = TRUE)
study$steps
#>             step n_units n_cells  estimate     change
#> 1 Original cells       6      24 0.4245549         NA
#> 2 Selected cells       6      12 0.1511941 -0.2733608
#> 3    Equal units       6      12 0.1511941  0.0000000
trop_report(study)$estimate
#>          term  estimate std.error conf.low conf.high
#> 1 Equal units 0.1511941        NA       NA        NA
```
