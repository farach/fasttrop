# Compare fitted effects and check their treated observations

Combine results without refitting. Only a match on unit and period
labels, normalized target weights, outcome name and treated outcomes
earns `"matched"`. This checks the target, not identification, controls,
treatment coding, tuning or inference. Verify the panel and meaning of
identifiers yourself. Coefficients from other estimators need not be
ATTs.

## Usage

``` r
trop_compare(fit, ..., term = NULL)
```

## Arguments

- fit:

  A fasttrop fit or
  [`trop_explain()`](https://farach.github.io/fasttrop/dev/reference/trop_explain.md)
  result as reference.

- ...:

  Additional fitted objects, optionally named. Supports fasttrop,
  cfcompare TROP or a single row from `bind_att()`, a did aggregate from
  `aggte()`, a fixest model, a fect fit or a synthdid estimate.

- term:

  Exact coefficient name for fixest. Required for multiple coefficients.
  Supply a named character vector for multiple models.

## Value

A data frame with source estimates and available uncertainty, target
status, explanation and descriptive difference from the reference.
Differences are withheld for unknown or different targets.

## Details

No optional package is attached. Use `did::aggte()` to select an
aggregation explicitly. A fixest coefficient uses its stored table. The
fect adapter reads the overall ATT. The synthdid adapter reports the
point estimate without launching a resampling job. Missing fields remain
missing. Scalar summaries without a cell map are unverified. With
cfcompare installed, `cfcompare::bind_att(fit, other)` also accepts
fasttrop fits and explanations. That table alone cannot check targets.
[`cfcompare::counterfactual_matrix()`](https://takuma1102.github.io/cfcompare/reference/counterfactual_matrix.html)
returns the selected treated predictions only, with missing values
elsewhere. It never imputes predictions for comparison cells or refits
the model.

## Examples

``` r
d <- trop_simulate(16, 10, 6, 3, seed = 42)
f <- trop(d, "y", "d", "unit", "time", lambda = c(.2, .5, 1), se = "none")
trop_compare(f, short = trop_explain(f, "unit", c(0, 1)))
#>       model   engine      effect estimate std.error conf.low conf.high outcome
#> 1 Reference fasttrop  TROP local 1.459137        NA       NA        NA       y
#> 2     short fasttrop Equal units 1.510037        NA       NA        NA       y
#>   n_units n_cells    target                               reason difference
#> 1       6      18 reference Original target for this comparison.          0
#> 2       6      12 different     Treated units or periods differ.         NA
```
