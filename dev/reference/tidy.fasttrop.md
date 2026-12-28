# Extract estimates and fit information for tables

Use [`broom::tidy()`](https://generics.r-lib.org/reference/tidy.html)
for the overall effect or a table of grouped effects, and
[`broom::glance()`](https://generics.r-lib.org/reference/glance.html)
for study information. The methods use the generics package and work
with modelsummary. Confidence intervals use the bootstrap settings of
the input. No p-values are inferred.

## Usage

``` r
# S3 method for class 'fasttrop'
tidy(x, conf.int = FALSE, conf.level = x$conf.level, ...)

# S3 method for class 'trop_effects'
tidy(x, conf.int = FALSE, conf.level = attr(x, "conf.level"), ...)

# S3 method for class 'fasttrop'
glance(x, ...)

# S3 method for class 'trop_effects'
glance(x, ...)
```

## Arguments

- x:

  A fasttrop fit or a
  [`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
  table.

- conf.int:

  Include pointwise intervals.

- conf.level:

  Must match the level used for the fit or table.

- ...:

  Additional arguments from the generic, unused.

## Value

A data frame with one row per effect or one row for the study.

## Examples

``` r
d <- trop_simulate(16, 10, 6, 3, seed = 42)
f <- trop(d, "y", "d", "unit", "time", lambda = c(.2, .5, 1), se = "none")
generics::tidy(f)
#>   term estimate std.error
#> 1  ATT 1.459137        NA
generics::glance(f)
#>   method design n_units n_periods n_treated_units n_cells n_draws n_failed
#> 1  local  block      16        10               6      18       0        0
#>   n_nonconverged
#> 1              0
```
