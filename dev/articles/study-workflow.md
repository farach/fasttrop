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
diagnostics <- trop_diagnose(fit)
diagnostics[diagnostics$severity != "info", c("code", "evidence")]
#>            code                                                     evidence
#> 1        design              staggered design. Value counts distinct starts.
#> 5   composition              Units missing at least one observed event time.
#> 6 unit_weighted               Equal-unit estimate. Equal-cell estimate is 2.
#> 9     few_draws Fewer than 200 usable draws. Tail estimates may be unstable.
```

## The average changes sign

Early adopters supply 48 of 60 store-months. Counting months gives (48 ×
4 − 12 × 6) / 60 = +2 orders. Counting stores gives both cohorts equal
weight, so the average is (4 − 6) / 2 = −1 order.

``` r

cells <- trop_effects(fit, "overall", n_boot = 0)
stores <- trop_effects(fit, "overall", n_boot = 0, weights = "unit")
per_month <- trop_relative(fit)
per_store <- trop_relative(fit, weights = "unit")
```

| Average over | Orders | Untreated mean | Change |
|:-------------|-------:|---------------:|-------:|
| Store-months |     +2 |          117.8 | +1.70% |
| Stores       |     −1 |          120.5 | −0.83% |

The percentage divides the change in orders by the estimated untreated
mean, using the same weights for both. Orders have a meaningful zero. A
percentage would be hard to interpret for a centered score or an
untreated mean near zero.

## The average rises because six stores leave the sample

Period 0 is the month of adoption. In periods 0 and 1, averaging six
effects of +4 with six of -6 gives -1. Starting in period 2, the data
end for the late adopters. The remaining stores still gain four orders
each. **No store improves with time in this example.**

| Periods | Stores | All available | Same six |
|:--------|-------:|--------------:|---------:|
| 0–1     |     12 |            −1 |       +4 |
| 2–7     |      6 |            +4 |       +4 |

The last column follows the same six early stores over all eight months.
All effects are orders per month. A window of 0 through 1 retains both
cohorts. For a longer rollout, `plot(fit, type = "rollout")` shows the
cohorts and changing counts period by period.

``` r

event <- trop_effects(fit, n_boot = 0)
balanced <- trop_effects(fit, window = c(0, 7), balance = TRUE, n_boot = 0)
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
subset(review$event_inference, inference != "ok")$event_time
#> [1] 2 3 4 5 6 7
```

Periods 2 through 7 have no usable interval. The 40 draws here
illustrate diagnostics. For a study, use enough draws to check stability
and justify the resampling scheme. A larger bootstrap cannot supply the
missing months of late follow-up.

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
```

Because we simulated the outcomes, we can check the estimates against
the true effects on the same six early adopters. The noise means the
estimates will fluctuate even after the true effect stops growing.

``` r

fixed <- trop_effects(seasonal, window = c(0, 11), balance = TRUE)
early <- subset(sales, treated == 1 & start == 13)
truth <- with(early, tapply(effect, event_time, mean))
```

### Estimates fluctuate after the true effect levels off

![The true average effect rises by half a unit per month through period
5, then stays at 4.65. The estimates continue to fluctuate from about 4
to 7.](study-workflow_files/figure-html/known-path-1.png)

Monthly sales effects for the same six early adopters. The line shows
the effect built into the simulation. Dots show estimates without
intervals.

At period 8 the estimate reaches 6.94 sales units. The true effect is
still 4.65. Keeping the same stores removes changes in composition. It
leaves sampling noise.

For examples using observations from actual studies, see the
[public-data
comparisons](https://farach.github.io/fasttrop/dev/articles/empirical.md).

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
```

Changing to TWFE imputation or allowing one month of anticipation leaves
the estimate at +2. Dropping the early cohort leaves only the six late
stores and gives −6. Both warning rows flag the limits of the theory for
staggered adoption.

``` r

report <- trop_report(fit, diagnostics, scenarios)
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
stopifnot(nrow(folds) == 2, all(folds$status == "ok"),
          all(abs(folds$placebo) < 1e-8), all(folds$rmse < 1e-8),
          all(folds$scored == 12), all(folds$n_donors == c(18, 12)))
```

Both checks score 12 store-months. The first uses 18 comparison stores
and the second uses 12. Both placebo effects and prediction errors are
smaller than 0.00000001 in absolute value.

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
stopifnot(nrow(audit$influence) == 12,
          all(audit$influence$supported == 60), all(audit$influence$status == "warning"),
          all(grepl("staggered", audit$influence$detail)),
          max(abs(audit$influence$change)) < 1e-8)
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

All 12 omissions retain 60 store-months. The largest absolute change is
below 0.00000001 orders. The refits still carry the staggered-design
warning. Inspect `audit$influence$detail` for its text.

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
