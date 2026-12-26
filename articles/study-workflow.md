# Who counts in a rollout?

A chain introduces a policy in twelve stores. Six use it for eight
months and six use it for two. Another twelve stores never adopt. Should
every month count equally or should every store count equally? Decide
which question matters before looking at the estimates.

## Make a panel with a known answer

Here the policy adds four monthly orders in every early store. It costs
six orders each month in every late store. The effect stays constant
within each store. Without the policy, orders follow a store effect and
a common time trend. We leave out random noise to make the arithmetic
easy to check.

``` r

panel <- expand.grid(store = 1:24, month = 1:16)
starts <- c(rep(9L, 6), rep(15L, 6), rep(NA_integer_, 12))
panel$start <- starts[panel$store]
panel <- cbind(panel, trop_rollout(panel$store, panel$month, panel$start))
panel$orders <- 100 + panel$store + panel$month +
  panel$treated * ifelse(panel$store <= 6, 4, -6)
check <- trop_check(panel, "orders", "treated", "store", "month",
                    target = "target", event_time = "event_time")
check[, c("code", "severity", "value")]
#>            code severity value
#> 1        design  warning     2
#> 2  target_cells     info    60
#> 3 treated_units     info    12
#> 4  anticipation     info     0
stopifnot(!any(check$severity == "error"))
```

The design is staggered, so the paper’s block-design guarantee does not
apply. We know the effects because we made the data. The fixed penalties
and small bootstrap below are for demonstration. For a real study,
examine timing, covariates and support, choose a tuning strategy and
plan inference before looking at effects.

``` r

fit <- fasttrop::trop(
  panel, "orders", "treated", "store", "month",
  target = "target", event_time = "event_time",
  lambda = c(time = 0.1, unit = 0.1, nn = 1),
  control = trop_control(threads = 1, tol = 1e-10, max_iter = 1000),
  n_boot = 40, seed = 26
)
#> Warning: Theorem 5.1 of the paper (triple robustness) has a proof only for a
#> block design. This design is staggered.
diagnostics <- trop_diagnose(fit)
diagnostics[diagnostics$severity != "info", c("code", "evidence")]
#>            code                                                     evidence
#> 1        design              staggered design. Value counts distinct starts.
#> 5   composition              Units missing at least one observed event time.
#> 6 unit_weighted               Equal-unit estimate. Equal-cell estimate is 2.
#> 9     few_draws Fewer than 200 usable draws. Tail estimates may be unstable.
```

``` r

plot(fit, type = "adoption")
```

![Six stores adopt in month nine and six in month fifteen. Twelve remain
untreated.](study-workflow_files/figure-html/adoption-1.png)

## The average changes sign

Each early store contributes four times as many months as a late store.
The first estimate gives the early adopters 48 of the 60 store-months.
The second gives the early adopters six of twelve stores.

``` r

cells <- trop_effects(fit, "overall", n_boot = 0)
stores <- trop_effects(fit, "overall", n_boot = 0, weights = "unit")
per_month <- trop_relative(fit)
per_store <- trop_relative(fit, weights = "unit")
data.frame(
  question = c("Average store-month", "Average store"),
  orders = c(cells$estimate, stores$estimate),
  percent = 100 * c(per_month$estimate, per_store$estimate)
)
#>              question orders    percent
#> 1 Average store-month      2  1.6977929
#> 2       Average store     -1 -0.8298755
```

Weighting by store-month gives two additional orders. Weighting by store
gives one fewer order. The same weights go into each percentage’s
denominator. Orders have a meaningful zero. A percentage would be hard
to interpret for a centered score or an untreated mean near zero.

## The average rises because six stores leave the sample

Period 0 is the month of adoption. In periods 0 and 1, averaging six
effects of +4 with six of -6 gives -1. Starting in period 2, the data
end for the late adopters. The remaining stores still gain four orders
each. **No store improves with time in this example.** A dash means we
have no follow-up for that cohort.

``` r

plot(fit, type = "rollout", window = c(0, 7))
```

![At periods zero and one, twelve stores average a loss of one order.
Six remain from period two. Those six gain four orders in every observed
month.](study-workflow_files/figure-html/store-event-1.png)

Only early stores contribute after the second month. Compare the same
stores through all eight months by requesting event times 0 through 7.
The balanced sample describes early adopters alone. A shorter window of
0 through 1 retains both groups.

``` r

trop_cells(fit, window = c(0, 7), balance = TRUE)
#> TROP cells by event time
#>   Only units with the full event window.
#>   Window: event times 0 to 7.
#>   The event times come from `event_time` of the fit.
#>   Weights: each cell has the same weight.
#>  event_time n_units n_cells n_excluded n_skipped share
#>           0       6       6          0         0 0.125
#>           1       6       6          0         0 0.125
#>           2       6       6          0         0 0.125
#>           3       6       6          0         0 0.125
#>           4       6       6          0         0 0.125
#>           5       6       6          0         0 0.125
#>           6       6       6          0         0 0.125
#>           7       6       6          0         0 0.125
#> Cells in the estimate: 48. The column share is the weight of each group in the overall estimate.
#> Treated cells that are not in the estimate: 12 outside the balanced sample.
balanced <- trop_effects(fit, window = c(0, 7), balance = TRUE, n_boot = 0)
balanced
#> TROP effects by event time
#>   Only units with the full event window.
#>   Window: event times 0 to 7.
#>   The event times come from `event_time` of the fit.
#>   Weights: each cell has the same weight.
#>  event_time estimate n_cells n_units
#>           0        4       6       6
#>           1        4       6       6
#>           2        4       6       6
#>           3        4       6       6
#>           4        4       6       6
#>           5        4       6       6
#>           6        4       6       6
#>           7        4       6       6
stopifnot(abs(cells$estimate - 2) < 1e-5, abs(stores$estimate + 1) < 1e-5,
          all(abs(balanced$estimate - 4) < 1e-5))
```

The data have no random noise. Changing the mix of stores in a bootstrap
draw changes the first two averages. In later months the remaining
stores all have the same effect. Dividing by a standard error close to
machine precision can magnify rounding noise and distort the band for
other months. Since version 0.7.1, these rows keep their point estimates
and drop out of the simultaneous maximum. Missing limits should never be
read as evidence of perfect precision.

``` r

review <- trop_audit(fit)
review$event_inference[, c("event_time", "n_units", "estimate", "inference")]
#>   event_time n_units estimate  inference
#> 1          0      12       -1         ok
#> 2          1      12       -1         ok
#> 3          2       6        4 degenerate
#> 4          3       6        4 degenerate
#> 5          4       6        4 degenerate
#> 6          5       6        4 degenerate
#> 7          6       6        4 degenerate
#> 8          7       6        4 degenerate
review$diagnostics[review$diagnostics$severity == "warning", c("code", "evidence")]
#>                code
#> 1            design
#> 5       composition
#> 6     unit_weighted
#> 9         few_draws
#> 10 event_degenerate
#> 11       event_band
#>                                                        evidence
#> 1               staggered design. Value counts distinct starts.
#> 5               Units missing at least one observed event time.
#> 6                Equal-unit estimate. Equal-cell estimate is 2.
#> 9  Fewer than 200 usable draws. Tail estimates may be unstable.
#> 10              Periods with no resolvable bootstrap variation.
#> 11          Complete draws. Bands available for 2 of 8 periods.
```

The 40 draws here illustrate diagnostics. For a study, use enough draws
to check stability and justify the resampling scheme. A larger bootstrap
cannot supply the missing months of late follow-up.

## When the effect really does grow

Now simulate monthly sales at 36 stores for two years. Sales include
annual seasonality, a trend and shocks that persist across months.
Eighteen stores never adopt. Three cohorts of six adopt in months 13, 16
and 19. Each participating store starts with its own effect. That effect
rises by 0.5 sales units per month through period 5, then stays flat.
The pooled average can still move when the next cohort drops out.

``` r

sales <- trop_simulate_rollout(seed = 26)
seasonal <- fasttrop::trop(
  sales, "sales", "treated", "store", "month",
  target = "target", event_time = "event_time",
  lambda = c(.1, .1, 1), se = "none",
  control = trop_control(threads = 1, max_iter = 2000)
)
#> Warning: Theorem 5.1 of the paper (triple robustness) has a proof only for a
#> block design. This design is staggered.
plot(seasonal, type = "rollout")
```

![The pooled and fixed-sample paths differ. The number of stores falls
from eighteen to twelve to
six.](study-workflow_files/figure-html/seasonal-1.png)

Because we simulated the outcomes, we can check the estimates against
the true effects on the same six early adopters. The noise means the
estimates will fluctuate even after the true effect stops growing.

``` r

fixed <- trop_effects(seasonal, window = c(0, 11), balance = TRUE)
early <- subset(sales, treated == 1 & start == 13)
truth <- with(early, tapply(effect, event_time, mean))
stopifnot(all(fixed$n_units == 6), all(abs(diff(truth)[6:11]) < 1e-8))
data.frame(period = fixed$event_time, true_effect = round(as.numeric(truth), 2),
           estimate = round(fixed$estimate, 2))
#>    period true_effect estimate
#> 1       0        2.15     2.37
#> 2       1        2.65     3.07
#> 3       2        3.15     4.42
#> 4       3        3.65     5.41
#> 5       4        4.15     5.31
#> 6       5        4.65     5.23
#> 7       6        4.65     5.39
#> 8       7        4.65     4.16
#> 9       8        4.65     6.94
#> 10      9        4.65     6.42
#> 11     10        4.65     3.97
#> 12     11        4.65     4.95
```

For examples using observations from actual studies, see the
[public-data
comparisons](https://farach.github.io/fasttrop/articles/empirical.md).

## Compare assumptions and report

The anticipation scenario prevents the previous month from serving as an
untreated comparison. The cohort omission refits without early adopters.
Neither changes the original fit. A staggered-design warning in a refit
remains in its detail column.

``` r

scenarios <- trop_sensitivity(fit, cohorts = 9, anticipation = 1)
scenarios[, c("scenario", "estimate", "n_units", "status")]
#>               scenario estimate n_units  status
#> 1          Equal cells        2      12      ok
#> 2          Equal units       -1      12      ok
#> 3      Balanced window        4       6      ok
#> 4      TWFE imputation        2      12 warning
#> 5        Omit cohort 9       -6       6      ok
#> 6 Extra lead periods 1        2      12 warning
plot(scenarios)
```

![Balanced estimates reflect early adopters. Removing early adopters
leaves a loss of six
orders.](study-workflow_files/figure-html/compare-stores-1.png)

``` r

generics::tidy(fit, conf.int = TRUE)
#>   term estimate std.error   conf.low conf.high
#> 1  ATT        2 0.9997546 0.04051693  3.959483
generics::glance(fit)
#>   method    design n_units n_periods n_treated_units n_cells n_draws n_failed
#> 1  local staggered      24        16              12      60      40        0
#>   n_nonconverged
#> 1              0
report <- trop_report(fit, diagnostics, scenarios)
report$limitations
#> [1] "The ATT gives equal weight to each treated cell with an estimate."                      
#> [2] "Checks cannot establish causal identification. Review timing and untreated comparisons."
#> [3] "The block-design guarantee does not cover this design."                                 
#> [4] "The bootstrap holds selected penalties fixed and needs many treated units."             
#> [5] "Scenario differences are descriptive. Changing weights or samples changes the question."
trop_export(report, tempfile(fileext = ".qmd"))
if (requireNamespace("jsonlite", quietly = TRUE)) {
  trop_export(report, tempfile(fileext = ".json"))
}
```

Choose an output path to keep the report and render the QMD with Quarto.
Its R recipe assumes the original data are available as `panel`. Passing
the fit directly gives the original equal-cell estimate. A window
supplied to the sensitivity analysis applies to its rows alone.

## Report the average store

Suppose the decision concerns the average store. Set the weights once.
The first two rows below use the same 60 store-months. The final row
changes only the weights. fasttrop applies the new rule in each
bootstrap draw so that the interval describes the same question as the
point estimate.

``` r

study <- trop_explain(fit, weights = "unit")
study$steps
#>             step n_units n_cells estimate change
#> 1 Original cells      12      60        2     NA
#> 2 Selected cells      12      60        2      0
#> 3    Equal units      12      60       -1     -3
plot(study)
```

![The estimate stays at two orders when the sample is unchanged, then
drops to minus one with equal weight per
store.](study-workflow_files/figure-html/chosen-target-1.png)

``` r

stopifnot(abs(trop_report(study)$estimate$estimate + 1) < 1e-5)
```

If the question concerns the first two months, use
`trop_explain(fit, "unit", window = c(0, 1), balance = TRUE)`. All 12
adopters remain. Requiring eight months leaves only the six early
stores. This changes the population before we give the stores equal
weight.

## Look for an effect before adoption

Hide the last two untreated months for each cohort. When testing the
early stores, keep data through month eight. For the late stores, keep
data through month fourteen and drop the six stores already treated.
Both cohorts should have placebo effects near zero in these noiseless
data. A real study may have missing outcomes and uneven prediction
errors.

``` r

folds <- trop_backtest(fit, horizon = 2)
folds[, c("start", "first", "last", "n_donors", "scored", "placebo", "rmse", "status")]
#>   start first last n_donors scored      placebo         rmse status
#> 1     9     7    8       18     12 4.699944e-14 9.132631e-14     ok
#> 2    15    13   14       12     12 6.742755e-14 9.505619e-14     ok
stopifnot(all(abs(folds$placebo) < 1e-5))
```

This example fixes penalties in advance. With cross-validation the model
retunes on the data available to each fold. The first marked treatment
defines the boundary, so mark anticipated exposure in advance. These
errors can reveal a problem. They cannot establish the causal
assumptions.

## Check donors and compare estimates

Each refit below drops one of the 12 never-treated stores. It keeps the
original penalties and the weights on the same treated observations. The
audit omits the store labels. Use `trop_influence(study)` locally to
identify a donor by name. If a cell loses support the change is
unavailable.

``` r

models <- list(store_month = fit)
audit <- trop_audit(study, horizon = 2, donors = TRUE, models = models)
audit$review
#> [1] "review"
head(audit$influence)
#>   row reference estimate       change selected supported  status
#> 1  15        -1       -1 2.353673e-14       60        60 warning
#> 2  13        -1       -1 1.909584e-14       60        60 warning
#> 3  16        -1       -1 1.865175e-14       60        60 warning
#> 4  18        -1       -1 1.865175e-14       60        60 warning
#> 5  14        -1       -1 1.809664e-14       60        60 warning
#> 6  17        -1       -1 1.776357e-14       60        60 warning
#>                                                                                                        detail
#> 1 Theorem 5.1 of the paper (triple robustness) has a proof only for a block design. This design is staggered.
#> 2 Theorem 5.1 of the paper (triple robustness) has a proof only for a block design. This design is staggered.
#> 3 Theorem 5.1 of the paper (triple robustness) has a proof only for a block design. This design is staggered.
#> 4 Theorem 5.1 of the paper (triple robustness) has a proof only for a block design. This design is staggered.
#> 5 Theorem 5.1 of the paper (triple robustness) has a proof only for a block design. This design is staggered.
#> 6 Theorem 5.1 of the paper (triple robustness) has a proof only for a block design. This design is staggered.
audit$comparison[, c("model", "estimate", "target", "reason", "difference")]
#>         model estimate    target                               reason
#> 1   Reference       -1 reference Original target for this comparison.
#> 2 store_month        2 different         Treated cell weights differ.
#>   difference
#> 1          0
#> 2         NA
stopifnot(audit$comparison$target[2] == "different")
if (requireNamespace("jsonlite", quietly = TRUE)) {
  files <- trop_bundle(audit, tempfile())
  basename(files)
}
#> [1] "report.json" "report.md"   "report.qmd"  "reproduce.R" "session.txt"
```

The comparison with the original fit gives two estimates on the same
observations, with different weights. The table withholds a difference
between targets. The earlier steps quantify the effect of changing the
weights deliberately. For an external model, supply the fitted object in
the `models` list. Use `term` for a fixest coefficient.

| Package | Result to supply | What the comparison reads |
|:---|:---|:---|
| cfcompare | TROP fit | Treated cells, observed outcomes and the overall estimate |
| did | Result of `did::aggte()` | The chosen aggregate and its standard error |
| fixest | Fitted model | A named coefficient and its stored standard error |
| fect | Fitted model | Overall ATT and stored uncertainty when available |
| synthdid | Result of `synthdid_estimate()` | Block estimate without starting a new bootstrap |

For a quick table, `cfcompare::bind_att(study, other_fit)` accepts a
selected target directly. For a target check, use
`trop_compare(study, other = other_fit)`. Keep an unknown target
visible. Even identical counts can hide different stores or months. A
match also leaves open how each estimator used the comparison stores.

`cfcompare::counterfactual_matrix(study)` places the estimated untreated
outcomes on the original store-by-month grid. Only treated observations
in the selected estimate have a prediction. Other cells contain `NA`.

The [integration
script](https://github.com/farach/fasttrop/blob/main/tools/check-integrations.R)
fits all five packages to one simulated panel. To rerun an exported
study, supply the original panel, any custom draws and the same list of
models.

For a manuscript, `broom::tidy(fit)` and
`modelsummary::modelsummary(list(fit))` use the same fit. To automate a
study, read `cat(trop_agent_guide())` or open the [agent
guide](https://github.com/farach/fasttrop/blob/main/inst/agents/guide.md).
A diagnostic check can reveal a changed sample. It cannot tell you which
stores the policy decision should represent.
