# Get started with fasttrop

This vignette shows a first analysis with fasttrop. You make a practice
panel, you calculate the TROP estimate, and you read the result. The
article “TROP in plain words” on the [package
website](https://farach.github.io/fasttrop/) explains the ideas of the
method.

## The data

fasttrop uses panel data in long format. Each row is one unit in one
period. The data must have four columns:

- the outcome
- the treatment indicator, with the values 0 and 1
- the unit identifier
- the period identifier

The function
[`trop_simulate()`](https://farach.github.io/fasttrop/reference/trop_simulate.md)
makes a practice panel with a known effect. In this panel, 5 of 20 units
get the treatment in the last 3 of 12 periods. The true effect is 1 for
each treated cell.

``` r

library(fasttrop)
panel <- trop_simulate(n_units = 20, n_periods = 12, n_treated = 5, n_post = 3,
                       effect = 1, seed = 1)
head(panel)
#>   unit time          y d         y0
#> 1    1    1 -0.5496887 0 -0.5496887
#> 2    2    1 -0.5309372 0 -0.5309372
#> 3    3    1 -1.1621093 0 -1.1621093
#> 4    4    1  2.5570765 0  2.5570765
#> 5    5    1 -0.1638954 0 -0.1638954
#> 6    6    1 -1.1801013 0 -1.1801013
```

The column `y` is the outcome, and the column `d` is the treatment
indicator. The column `y0` is the outcome without the treatment. Real
data does not have this column. The practice panel has it, so you can
compare the estimate with the truth.

## A first estimate

To calculate the estimate, give
[`trop()`](https://farach.github.io/fasttrop/reference/trop.md) the data
and the names of the four columns. In this first fit, you set the tuning
parameters. This makes the fit fast.

``` r

fit <- trop(panel, outcome = "y", treatment = "d", unit = "unit", time = "time",
            lambda = c(time = 0.2, unit = 0.5, nn = 0.5), n_boot = 100, seed = 1)
fit
#> Triply Robust Panel (TROP) estimate
#>   Method: local | Design: block | Units: 20 | Periods: 12 | Treated cells: 15
#>   ATT: 1.119  (SE 0.2199, 95% CI 0.6879 to 1.55)
#>   lambda: time = 0.2, unit = 0.5, nn = 0.5
```

After the title, the output has three lines:

1.  The method, the design of the panel, the size of the panel, and the
    number of treated cells.
2.  The average treatment effect on the treated (ATT), with the
    bootstrap standard error (SE) and the 95% confidence interval.
3.  The tuning parameters.

The true ATT of this panel is 1. The interval contains this value.

## Parts of the result

Use these functions to get parts of the result:

``` r

coef(fit)
#>      ATT 
#> 1.118779
confint(fit)
#>         2.5 %   97.5 %
#> ATT 0.6878718 1.549686
head(as.data.frame(fit))
#>   unit time        tau
#> 1    7   10  2.0694817
#> 2    7   11  3.3467710
#> 3    7   12  0.1396825
#> 4   11   10  0.7607983
#> 5   11   11  1.9304028
#> 6   11   12 -0.3167042
```

The function
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) gives the
effect for each treated cell. The ATT is the mean of these effects.

## What would have happened without treatment?

[`trop_counterfactual()`](https://farach.github.io/fasttrop/reference/trop_counterfactual.md)
shows the outcomes with and without treatment for the cells that
contributed to the ATT. With practice data we can compare the
predictions with the known untreated outcomes in `y0`.

``` r

cells <- trop_counterfactual(fit)
check <- merge(cells, panel[c("unit", "time", "y0")], by = c("unit", "time"))
head(check)
#>   unit time        tau  observed counterfactual         y0
#> 1   11   10  0.7607983 2.1654225      1.4046242  1.1654225
#> 2   11   11  1.9304028 4.4754332      2.5450304  3.4754332
#> 3   11   12 -0.3167042 1.6341687      1.9508728  0.6341687
#> 4   15   10  0.4966135 0.2157115     -0.2809020 -0.7842885
#> 5   15   11  0.9909996 0.2186618     -0.7723377 -0.7813382
#> 6   15   12  0.7678441 0.3736184     -0.3942257 -0.6263816
mean(check$counterfactual - check$y0)
#> [1] -0.1187789
```

For a percentage change, use an outcome with a meaningful zero. Suppose
`y` records the difference between weekly sales and a baseline of 100
dollars. The next fit uses sales in dollars and the same tuning
parameters.

``` r

panel$sales <- 100 + panel$y
sales_fit <- trop(panel, "sales", "d", "unit", "time", lambda = fit$lambda,
                  n_boot = 100, seed = 1)
change <- trop_relative(sales_fit, ci = "percentile")
change$counterfactual_mean
#> [1] 100.8069
100 * c(estimate = change$estimate, lower = change$conf.low, upper = change$conf.high)
#>  estimate     lower     upper 
#> 1.1098234 0.7204772 1.5890114
```

The percentage is 100 times the ATT divided by mean predicted sales
without treatment. Each draw uses its own mean. If that mean is close to
zero or changes sign across draws, use the ATT in dollars. Both
functions read the saved fit, so you can change `conf_level` in
[`trop_relative()`](https://farach.github.io/fasttrop/reference/trop_counterfactual.md)
without running the bootstrap again.

## Let the data select the tuning parameters

TROP has three tuning parameters:

- `time` sets how fast the time weights decrease with the distance from
  the treated period. With 0, all periods get the same weight.
- `unit` sets how fast the unit weights decrease when the outcome
  history of a unit is different from the treated unit. With 0, all
  units get the same weight.
- `nn` is the penalty on the low-rank term. A larger value gives a
  simpler low-rank term. With `Inf`, the model has no low-rank term.

If you do not set `lambda`, cross-validation selects the tuning
parameters from the grid of
[`trop_grid()`](https://farach.github.io/fasttrop/reference/trop_grid.md).
To make this example fast, the cross-validation uses a sample of 60
untreated cells.

``` r

fit_cv <- trop(panel, outcome = "y", treatment = "d", unit = "unit", time = "time",
               cv_cells = 60, n_boot = 100, seed = 1)
summary(fit_cv)
#> Triply Robust Panel (TROP) estimate
#>   Method: local | Design: block | Units: 20 | Periods: 12 | Treated cells: 15
#>   ATT: 1.142  (SE 0.2267, 95% CI 0.6978 to 1.587)
#>   lambda: time = 0.1, unit = 0.5, nn = 1
#>   Tuning: loocv, score 18.79, 34 grid evaluations
#>   Tuning score: uses 60 of 60 cells
#>   Bootstrap: 100 draws (stratified), 0 without an estimate, normal interval
#>   Bootstrap fits: all converged, and no fit failed
#>   Treated units: 5 | Skipped cells: 0 | Non-converged fits: 0 | Failed fits: 0
#>   Time: 1.077 s in total, 1.068 s in the C code (4 threads)
#>   C time by step: tuning 0.685 s, estimate 0.005 s, bootstrap 0.378 s
#>   fasttrop 0.7.1
```

The function [`summary()`](https://rdrr.io/r/base/summary.html) also
gives the result of the tuning, the bootstrap, and the time of the
calculation. With `cv_cells = NULL`, the default, the cross-validation
uses all untreated cells, as in the paper. This takes more time, but it
uses all the data.

## The local method and the global method

The default method is the local method of the paper. It calculates a
separate fit for each treated cell. The global method is the method of
the Python package from the authors. It calculates one fit for all
treated cells. You can use the global method only for a block design. In
a block design, all treated units start the treatment in the same period
and stay treated.

``` r

fit_global <- trop(panel, outcome = "y", treatment = "d", unit = "unit",
                   time = "time", method = "global",
                   lambda = c(time = 0.2, unit = 0.5, nn = 0.5), n_boot = 100,
                   seed = 1)
coef(fit_global)
#>      ATT 
#> 1.156408
```

## Standard errors and intervals

A unit bootstrap gives the standard error. Each draw takes a sample of
units with replacement and calculates the estimate again. fasttrop keeps
the tuning parameters fixed in each draw. The argument `n_boot` sets the
number of draws. The default is 200 draws.

The default interval is a normal interval. To get a percentile interval,
set `ci = "percentile"`. The bootstrap is correct only with many treated
units. For a panel with fewer than five treated units, fasttrop gives a
warning message.

## Threads and seeds

fasttrop runs its model fits in C, and it can use more than one thread.
The function
[`trop_threads()`](https://farach.github.io/fasttrop/reference/trop_threads.md)
gives the default number of threads. To set the number of threads, use
[`trop_control()`](https://farach.github.io/fasttrop/reference/trop_control.md):

``` r

fit <- trop(panel, outcome = "y", treatment = "d", unit = "unit", time = "time",
            control = trop_control(threads = 4))
```

The number of threads does not change the results. With the same `seed`,
a fit gives the same result each time. The `seed` argument does not
change the random number generator of your R session.

## Check who contributes

Before fitting a study, check the treatment history and the availability
of untreated outcomes. After fitting, compare the equal-cell estimate
with the equal-unit estimate and inspect how many units contribute at
each event time. Warnings need interpretation even when the fit
finishes.

``` r

trop_check(panel, "y", "d", "unit", "time")
#>            code severity value
#> 1        design     info     1
#> 2  target_cells     info    15
#> 3 treated_units     info     5
#> 4  anticipation     info     0
#>                                                                       evidence
#> 1                                  block design. Value counts distinct starts.
#> 2                                 Treated cells with an outcome in the target.
#> 3                                          Units contributing target outcomes.
#> 4 Marked treated cells before event time zero. Timing needs external evidence.
#>                                                                                  action
#> 1                 The triple robustness proof covers a block design with fixed weights.
#> 2                                                      Confirm the intended population.
#> 3                                    Unit bootstrap inference needs many treated units.
#> 4 Use trop_rollout() to keep anticipated exposure out of controls and specify a target.
trop_diagnose(fit)
#>              code severity      value
#> 1          design     info   1.000000
#> 2    target_cells     info  15.000000
#> 3   treated_units     info   5.000000
#> 4    anticipation     info   0.000000
#> 5   unit_weighted     info   1.118779
#> 6 estimated_cells     info  15.000000
#> 7    usable_draws     info 100.000000
#> 8       few_draws  warning 100.000000
#>                                                                       evidence
#> 1                                  block design. Value counts distinct starts.
#> 2                                 Treated cells with an outcome in the target.
#> 3                                          Units contributing target outcomes.
#> 4 Marked treated cells before event time zero. Timing needs external evidence.
#> 5                       Equal-unit estimate. Equal-cell estimate is 1.1187789.
#> 6                                         Treated cells with finite estimates.
#> 7                                                     Usable draws out of 100.
#> 8                 Fewer than 200 usable draws. Tail estimates may be unstable.
#>                                                                                  action
#> 1                 The triple robustness proof covers a block design with fixed weights.
#> 2                                                      Confirm the intended population.
#> 3                                    Unit bootstrap inference needs many treated units.
#> 4 Use trop_rollout() to keep anticipated exposure out of controls and specify a target.
#> 5                         Choose the population and weights from the research question.
#> 6                                                        Compare with the target count.
#> 7                           Check the number and composition of draws before inference.
#> 8                                     Increase n_boot and check stability across seeds.
trop_cells(fit)
#> TROP cells by event time
#>   Weights: each cell has the same weight.
#>  event_time n_units n_cells n_excluded n_skipped share
#>           0       5       5          0         0 0.333
#>           1       5       5          0         0 0.333
#>           2       5       5          0         0 0.333
#> Cells in the estimate: 15. The column share is the weight of each group in the overall estimate.
generics::tidy(fit, conf.int = TRUE)
#>   term estimate std.error  conf.low conf.high
#> 1  ATT 1.118779 0.2198546 0.6878718  1.549686
```

Use `trop_report(fit)` for a study summary with reproduction code.
[`trop_export()`](https://farach.github.io/fasttrop/reference/trop_report.md)
writes Markdown, Quarto or JSON. The offline guide
[`trop_agent_guide()`](https://farach.github.io/fasttrop/reference/trop_agent_guide.md)
explains the fields and provides a runnable example.

## Next steps

- The article “How to read your results” explains each part of the
  output and each warning message.
- The article “What TROP can and cannot do” gives the limits of the
  method.
- The help page
  [`?trop`](https://farach.github.io/fasttrop/reference/trop.md) gives
  all arguments.
