# Effects by group and many tests

Key points

- [`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
  gives the mean effect of a group of treated cells. A group can be all
  cells with the same event time. The event time is the number of
  periods since the treatment started.
- A pointwise interval addresses one group. A simultaneous band
  addresses the groups with usable band limits together.
- The argument `target` keeps some treated cells out of the estimate.
  Use it when the treatment is not complete in those cells.
- Use
  [`trop_boot_rows()`](https://farach.github.io/fasttrop/dev/reference/trop_boot_rows.md)
  to draw the same units for all tests. Use
  [`trop_stepdown()`](https://farach.github.io/fasttrop/dev/reference/trop_stepdown.md)
  to adjust the p-values.
- This article uses practice data. The data have a known effect.
- For a full study, read [Plan, run, and examine a large
  study](https://farach.github.io/fasttrop/dev/articles/large-studies.md).
  It shows start dates, counts of cells, weights, checkpoints,
  diagnostics, and contrasts.

## A practice panel

The panel has 40 units and 20 periods. Twelve units get the treatment.
The treated units do not all start treatment in the same period. This is
a staggered design. The true effect is 1 in each treated cell.

``` r

library(fasttrop)
panel <- trop_simulate(n_units = 40, n_periods = 20, n_treated = 12, n_post = 6,
                       design = "staggered", seed = 1)
head(panel)
#>   unit time          y d         y0
#> 1    1    1 -6.1527503 0 -6.1527503
#> 2    2    1  0.7192570 0  0.7192570
#> 3    3    1 -2.4826655 0 -2.4826655
#> 4    4    1  0.8258706 0  0.8258706
#> 5    5    1  1.6852900 0  1.6852900
#> 6    6    1 -0.5593446 0 -0.5593446
```

The paper proves the triple robustness property only for a block design.
Thus,
[`trop()`](https://farach.github.io/fasttrop/dev/reference/trop.md)
gives a warning message for a staggered design. This article hides that
message. Read the article [What TROP can and cannot
do](https://farach.github.io/fasttrop/dev/articles/limits.md) before you
use a staggered design.

To keep the build fast, the fit uses fixed tuning parameters. The event
study uses 1,000 unit bootstrap draws. Check the number of complete
draws and repeat with another seed before drawing conclusions.

``` r

lambda <- c(time = 0.2, unit = 0.5, nn = 0.5)
fit <- trop(panel, outcome = "y", treatment = "d", unit = "unit", time = "time",
            lambda = lambda, n_boot = 1000, seed = 1)
fit
#> Triply Robust Panel (TROP) estimate
#>   Method: local | Design: staggered | Units: 40 | Periods: 20 | Treated cells: 37
#>   ATT: 1.266  (SE 0.218, 95% CI 0.8389 to 1.694)
#>   lambda: time = 0.2, unit = 0.5, nn = 0.5
```

## The effect for each event time

The function
[`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
starts from a fit. The argument `by` selects the groups. The choices are
`"event_time"`, `"cohort"`, `"time"`, `"unit"`, and `"overall"`. You can
also give a matrix with one group number for each cell.

``` r

ev <- trop_effects(fit, by = "event_time")
ev
#> TROP effects by event time
#>   Weights: each cell has the same weight.
#>  event_time estimate n_cells n_units std.error conf.low conf.high inference
#>           0   1.2331      12      12    0.3927   0.4634     2.003        ok
#>           1   1.5221       8       8    0.3610   0.8146     2.230        ok
#>           2   1.2890       7       7    0.3192   0.6635     1.915        ok
#>           3   0.8586       6       6    0.2045   0.4577     1.259        ok
#>           4   1.4251       4       4    0.5835   0.2815     2.569        ok
#>  band.low band.high n_draws
#>    0.2072     2.259    1000
#>    0.5788     2.465    1000
#>    0.4676     2.110    1000
#>    0.3288     1.388    1000
#>   -0.1154     2.966     992
#> Bootstrap: 1000 draws. The band is simultaneous (sup-t) for eligible rows at the 95% level. It uses the 992 draws with a value for all rows.
#> The intervals use all the draws with a value for each row. Thus, the band and the intervals use different draws.
```

The estimate of a group is the mean of the effects of its cells. The
column `n_cells` gives the number of cells, and `n_units` gives the
number of units. The column `n_draws` gives the number of draws with a
value for the group. The function uses the bootstrap draws of the fit.
Thus, the draws of all groups come from the same resamples of units.
This is necessary for the band.

### Only four units remain by period 4

The true effect is one in every period. The last estimate is especially
uncertain because only four of the original twelve units contribute. The
numbers below each period count the units that still contribute.

![The sample falls from 12 units to 4. In period 4 the pointwise
interval excludes zero while the simultaneous interval crosses zero. All
five simultaneous intervals include the true effect of
one.](event-studies_files/figure-html/effects-fig-1.png)

Each dot estimates the effect in one period. Thick strokes give
pointwise 95% intervals. Thin capped strokes show the simultaneous 95%
limits. The dashed line marks the true effect of one.

For period 4 alone, the 95% interval runs from 0.28 to 2.57. For a claim
across all five periods, use the simultaneous limits. They run from
-0.12 to 2.97 in period 4 and include zero. The data leave room for a
positive effect there, but the joint comparison cannot rule out zero.

The sup-t band uses the largest absolute standardized deviation across
eligible periods in each complete draw. Here 992 of 1,000 draws have
estimates for all five periods. The pointwise intervals use each
period’s available draws. A missing band limit means that simultaneous
inference is unavailable for that row. This can happen with too few
complete draws, a single group, or negligible variation. The [rollout
example](https://farach.github.io/fasttrop/dev/articles/study-workflow.md)
shows why that matters.

## Keep cells out of the estimate

Sometimes the treatment is not complete in some treated cells. For
example, a rollout can start in a period but reach all units only some
periods later. The argument `target` keeps such cells out of the
estimate.

Give `target` as a column of the data with the values `TRUE` and
`FALSE`. A treated cell with `FALSE` stays in the panel, but the fit
does not use its outcome. Untreated cells can still supply data for the
fit. In the next fit, the cells in the last 2 periods are outside of the
target.

``` r

panel$in_target <- panel$time <= 18
fit_t <- trop(panel, outcome = "y", treatment = "d", unit = "unit", time = "time",
              lambda = lambda, target = "in_target", se = "none")
c(all_cells = coef(fit), target_only = coef(fit_t))
#>   all_cells.ATT target_only.ATT 
#>       1.2662039       0.8723111
c(treated_cells = fit_t$n_treated_cells, outside_target = fit_t$n_excluded_cells)
#>  treated_cells outside_target 
#>             17             20
```

The two estimates can be different. The second estimate does not use the
treated outcomes in the last 2 periods. The result `n_excluded_cells`
counts the treated cells that are not in the estimate. The printed fit
shows the same number.

Choose the target before you examine the outcomes. Record which treated
cells it includes and why they answer your question.

## Adjust the p-values of many tests

The remaining examples use 100 draws to illustrate the mechanics. The
resulting p-values have limited precision.

A test for one event time is not enough when you test many event times
or many outcomes. With many tests, one of them can be significant by
chance.
[`trop_stepdown()`](https://farach.github.io/fasttrop/dev/reference/trop_stepdown.md)
uses the method of Romano and Wolf (2005). It controls the probability
of one or more false rejections.

The method must have the joint bootstrap distribution of all estimates.
Thus, all estimates must use the same resampled units. To do this, make
the rows once with
[`trop_boot_rows()`](https://farach.github.io/fasttrop/dev/reference/trop_boot_rows.md).
Use the same units in the same order for each fit. Then give the rows to
each fit.

The example has two outcomes. The first outcome is `y`. Its true effect
is 1. The second outcome is `y0`, the outcome without the treatment. Its
true effect is 0.

``` r

W <- tapply(panel$d, list(panel$unit, panel$time), sum)
rows <- trop_boot_rows(W, n_boot = 100, seed = 2)

fit_y <- trop(panel, "y", "d", "unit", "time", lambda = lambda, boot_rows = rows)
fit_0 <- trop(panel, "y0", "d", "unit", "time", lambda = lambda, boot_rows = rows)

res <- trop_stepdown(list(effect = fit_y, no_effect = fit_0))
res
#> Romano-Wolf stepdown p-values
#>       name estimate std.error     t    p_raw    p_adj
#>     effect   1.2662    0.2643 4.792 0.009901 0.009901
#>  no_effect   0.2662    0.2643 1.007 0.277228 0.277228
#> Draws: 100 of 100 have a value for all estimates. The p-values use these draws.
```

The column `p_raw` is the p-value of one test. The column `p_adj` is the
adjusted p-value. An adjusted p-value is never smaller than the raw
p-value.

You can also give
[`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
objects, for example to test each event time. Each draw of the objects
must use the same units. Give the same `boot_rows` to each fit. If the
objects have unit names, the function compares the units of each draw,
and it gives an error if they are different.

``` r

ev_0 <- trop_effects(fit_0, by = "event_time")
trop_stepdown(ev_0)
#> Warning: 2 of 100 draws do not have a value for all estimates. The stepdown
#> uses the other 98 draws.
#> Romano-Wolf stepdown p-values
#>  name estimate std.error       t  p_raw  p_adj
#>     0   0.2331    0.4446  0.5244 0.6061 0.8889
#>     1   0.5221    0.3670  1.4225 0.1818 0.4545
#>     2   0.2890    0.3154  0.9165 0.2424 0.7374
#>     3  -0.1414    0.2302 -0.6141 0.4343 0.8889
#>     4   0.4251    0.6535  0.6504 0.4949 0.8889
#> Draws: 98 of 100 have a value for all estimates. The p-values use these draws.
```

With `strata`,
[`trop_boot_rows()`](https://farach.github.io/fasttrop/dev/reference/trop_boot_rows.md)
resamples the units inside groups that you define, for example the waves
of a rollout. Each draw keeps the number of treated units and the number
of untreated units in each group. The argument `resample = "controls"`
keeps the treated units fixed and resamples only the untreated units.

With the cohort of each unit as `strata`, each draw has the same number
of units of each cohort as the data. Give the units that are never
treated their own stratum. A group can still have no value in a draw if
the untreated units of the draw do not identify its cells. A cohort with
few units has little variation in such draws.

## Anticipation and many sets of groups

If units change before the start of the treatment, set the anticipation
periods to `W = 1`. Then remove them from `target`. Thus, the fit does
not use them as controls and does not include them in the estimate.
[`trop_rollout()`](https://farach.github.io/fasttrop/dev/reference/trop_rollout.md)
makes these columns and the event time of each row from the start dates.

Give the event times to
[`trop()`](https://farach.github.io/fasttrop/dev/reference/trop.md) with
`event_time`. Then
[`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
and
[`trop_cells()`](https://farach.github.io/fasttrop/dev/reference/trop_cells.md)
use them. Event time 0 is the true start, and the anticipation periods
get negative event times. Without `event_time`, give the number of
anticipation periods to
[`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
with `anticipation`. This method works only if the panel has a row for
the first treated period of each run. Refer to [Plan, run, and examine a
large
study](https://farach.github.io/fasttrop/dev/articles/large-studies.md).

A named list in `by` gives one result for each element from one set of
draws. Give the list to
[`trop_stepdown()`](https://farach.github.io/fasttrop/dev/reference/trop_stepdown.md)
to adjust all the tests together. Use
[`trop_cells()`](https://farach.github.io/fasttrop/dev/reference/trop_cells.md)
to count the cells of each group before you calculate the bootstrap.

``` r

sets <- trop_effects(fit_0, by = list(event = "event_time", cohort = "cohort"))
names(sets)
#> [1] "event"  "cohort"
nrow(trop_stepdown(sets))
#> Warning: 69 of 100 draws do not have a value for all estimates. The stepdown
#> uses the other 31 draws.
#> [1] 10
```

## Record the version

Keep `fit$package` and `fit$lambda` with your results. For a fit that
uses cross-validation, see [Choose a tuning
grid](https://farach.github.io/fasttrop/dev/articles/tuning-grid.md).

``` r

fit$package
#> $version
#> [1] "0.7.2"
#> 
#> $sha
#> [1] NA
```

Limits

- As in
  [`trop()`](https://farach.github.io/fasttrop/dev/reference/trop.md),
  the bootstrap keeps the tuning parameters fixed. It does not include
  the variation that comes from the selection of the tuning parameters.
- Each call to
  [`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
  calculates the local estimator again for each draw. The C code runs
  the draws in parallel with `threads`. To make many sets of groups from
  one set of draws, give a named list to `by`.
- The sup-t band and the stepdown p-values are accurate only with many
  draws. Use at least several hundred.
- [`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
  is for the local method. The global method has no effects for each
  cell.
- `target` is for the local method.

## References

Romano, J. P., and Wolf, M. (2005). Stepwise multiple testing as
formalized data snooping. *Econometrica*, 73(4), 1237-1282.
