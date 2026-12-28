# Get started with fasttrop

Five stores adopt a policy for the last three weeks of a 12-week study.
Fifteen other stores never adopt. **How much did the policy change
weekly sales in the stores that adopted it?**

We can check the answer because we simulate the data. The policy adds
exactly one dollar to sales in every treated store-week. We’ll see how
close the estimated average comes to that dollar and why the estimates
for individual weeks can be far off.

## Check which observations count

``` r

library(fasttrop)
panel <- trop_simulate(
  n_units = 20, n_periods = 12,
  n_treated = 5, n_post = 3,
  effect = 1, seed = 1
)
panel$sales <- 100 + panel$y
design <- trop_check(
  panel, "sales", "d", "unit", "time"
)
flags <- design[design$severity != "info", ]
if (nrow(flags)) print(flags)
stopifnot(!any(design$severity == "error"))
```

Each row is one store (`unit`) in one week (`time`). The flag `d` is 1
while the policy is in force and 0 otherwise. We defined `y` as sales
relative to a 100-dollar baseline. Adding the baseline back gives us
sales in dollars, with zero meaning no sales. Use the actual sales
amount in your own data.

All five stores adopt in week 10 and stay treated. This is a block
design. The model has 225 untreated observations to learn from and 15
treated observations to predict. A design check can flag missing
support. It cannot tell us whether other changes coincided with
adoption.

## Estimate the average effect

For each treated store-week the local method predicts sales without the
policy. Subtract that prediction from observed sales, then average the
differences. This is the estimated average treatment effect on the
treated (ATT).

``` r

fit <- trop(
  panel, "sales", "d", "unit", "time",
  lambda = c(time = 0.2, unit = 0.5, nn = 0.5),
  n_boot = 1000, seed = 1,
  control = trop_control(threads = 1)
)
round(coef(fit), 2)
#>  ATT 
#> 1.12
```

The estimate is **1.12 dollars per treated store-week**. We chose fixed
tuning parameters to keep the example quick. We’ll look at how to select
them below.

``` r

diagnostics <- trop_diagnose(fit)
issues <- subset(diagnostics, severity != "info")
if (nrow(issues)) print(issues)
stopifnot(!any(issues$severity == "error"))
counts <- as.data.frame(trop_cells(fit))
counts$n_units
#> [1] 5 5 5
```

Period 0 is the week of adoption. The `n_units` column in `counts` shows
5 stores in each week. Here we know they are the same stores because all
five adopted at once and none left. Each contributes three treated
weeks, so weighting stores equally gives the same answer as weighting
store-weeks equally.

In a rollout, early adopters can contribute more weeks. Check which
stores remain before attributing a change to time since adoption.

## Check the predictions against the simulation

In a real study we never observe what sales would have been without the
policy for a treated store-week. Here we have that value in `100 + y0`.
The fit never uses `y0`.

``` r

cells <- trop_counterfactual(fit)
truth <- panel[c("unit", "time", "y0")]
check <- merge(cells, truth, by = c("unit", "time"))
error <- check$counterfactual - (100 + check$y0)
rmse <- sqrt(mean(error^2))
metrics <- c(mean_error = mean(error), RMSE = rmse)
round(metrics, 2)
#> mean_error       RMSE 
#>      -0.12       1.10
```

The model underpredicts untreated sales by 0.12 dollars on average.
Subtracting a prediction that is too low makes the estimated effect too
high by the same amount.

Positive and negative errors can cancel. The root mean squared error
(RMSE) is 1.10 dollars. Individual effect estimates range from -0.99 to
3.35 dollars even though every true effect is one dollar. That spread
comes from prediction error.

## Read uncertainty with the sample size in mind

We have only **five treated stores**. The default bootstrap resamples
whole stores separately within the treated and untreated groups. It
keeps tuning parameters fixed. The package defaults to 200 draws. We
used 1,000 to reduce the random variation from resampling.

``` r

round(confint(fit), 2)
#>     2.5 % 97.5 %
#> ATT  0.66   1.58
```

The 95% normal interval for the average runs from 0.66 to 1.58 dollars.
It includes the simulated effect of one dollar. One example cannot
establish 95% coverage. More draws cannot supply more independent
stores. Treat this small-sample interval as an illustration.

For separate estimates by week, use `trop_effects(fit)`. A pointwise
interval addresses one week. For a claim across weeks, check which weeks
have finite simultaneous limits in `band.low` and `band.high`. A missing
interval leaves uncertainty unresolved.

## Express the change as a percentage

``` r

change <- trop_relative(fit, ci = "percentile")
pct <- 100 * c(estimate = change$estimate,
               lower = change$conf.low, upper = change$conf.high)
round(pct, 2)
#> estimate    lower    upper 
#>     1.11     0.74     1.64
```

Divide the ATT by mean predicted sales without the policy (100.81
dollars). The estimated change is **1.11%**. The 95% percentile interval
uses each draw’s own denominator. The function reuses the saved draws.
Report dollars when the denominator is close to zero or changes sign
across draws.

## Choose tuning parameters for your study

The `time` and `unit` penalties control how quickly weights fall with
time and with differences in sales histories. The `nn` penalty controls
the complexity of the low-rank term. Larger values simplify the model.

Omit `lambda` to select penalties by cross-validation. Here we hold out
60 sampled untreated observations one at a time and skip the bootstrap
to focus on tuning.

``` r

tuned <- trop(
  panel, "sales", "d", "unit", "time",
  cv_cells = 60, se = "none", seed = 1,
  control = trop_control(threads = 1)
)
tuned$lambda
#> time unit   nn 
#>  0.1  0.5  1.0
round(coef(tuned), 2)
#>  ATT 
#> 1.14
```

The tuned estimate is 1.14 dollars. Cross-validation scores predictions
on untreated observations. It cannot check the true treatment effects in
a real study. By default the local search uses all eligible untreated
observations. Check `summary(tuned)` for the tuning score and fit
diagnostics. For uncertainty on a tuned fit, omit `se = "none"` and
choose a bootstrap size for your study.

## Next steps

- Use `as.data.frame(fit)` for the store-weeks with estimated effects.
  Use `generics::tidy(fit, conf.int = TRUE)` for the overall result.
- See [`?trop`](https://farach.github.io/fasttrop/dev/reference/trop.md)
  for assumptions and the global method, which fits one model for a
  block design. See
  [`?trop_control`](https://farach.github.io/fasttrop/dev/reference/trop_control.md)
  for thread settings.
- Read [Who counts in a
  rollout?](https://farach.github.io/fasttrop/articles/study-workflow.html)
  for a case where changing the sample reverses the sign.
- Use `trop_report(fit)` to summarize the fit. For a reproducible
  workflow and export fields, run `cat(trop_agent_guide())`.
