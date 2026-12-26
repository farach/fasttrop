# fasttrop <img src="man/figures/logo.png" align="right" height="139" alt="fasttrop hex logo" />

<!-- badges: start -->
[![R-CMD-check](https://github.com/farach/fasttrop/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/farach/fasttrop/actions/workflows/R-CMD-check.yaml)
<!-- badges: end -->

fasttrop is an R package for the Triply Robust Panel (TROP) estimator of
Athey, Imbens, Qu, and Viviano (2026). The estimator gives the effect of a
binary treatment in panel data. An example is the effect of a new law on the
states that adopt it. The package calculates the average treatment effect on
the treated (ATT), a standard error, and a confidence interval. The model fits
run in C, and they can use more than one thread.

The authors of the method did not write this package.

The [fasttrop website](https://farach.github.io/fasttrop/) explains the method
in plain words. It also shows how to read the results, the limits of the
method, and how we checked the package.

## What TROP does

Panel data has many units in many periods. The units can be states, firms, or
people. A cell is one unit in one period. A treated cell is a cell with the
treatment.

For each treated cell, TROP calculates the outcome of the cell without the
treatment. It uses only the untreated cells for this calculation. The effect
for the cell is the difference between the observed outcome and the calculated
outcome. The ATT is the mean of these effects.

TROP combines three ideas:

- Unit weights give more weight to units with an outcome history that is
  similar to the treated unit.
- Time weights give more weight to periods near the treated period.
- A model finds a small number of patterns that the units share over time. A
  penalty controls how many patterns the model uses.

Cross-validation selects the strength of each idea from the data. Under the
assumptions of the paper, the bias of TROP has a limit. This limit is the
product of three terms: the unit imbalance, the time imbalance, and the bias
of the model. If one term goes to zero and the other terms stay limited, the
limit goes to zero. This is the meaning of "triply robust". The proof is only
for a block design with fixed weights.

## Why fasttrop

A local fit can involve thousands of models. fasttrop runs these fits in
C and distributes independent fits across threads. The global method fits
one model for a block of treated cells. Both methods support covariates,
cross-validation and a unit bootstrap.

Use `trop_counterfactual()` to inspect what the model predicts for treated
cells without treatment. When the outcome has a meaningful zero, you can
also report the effect as a percentage with `trop_relative()`.

When a policy rolls out in stages, an early adopter may contribute eight
months of observations and a late adopter only two. In the
[store example](https://farach.github.io/fasttrop/articles/study-workflow.html),
the policy adds two orders per treated store-month. Giving every store
the same weight changes that to a loss of one order per month. Both
numbers come from a deliberately noiseless simulation. The change
from one fewer order to four more after month two comes entirely from
which stores are still observed.

For a seasonal example with noise and effects that grow within stores,
try `trop_simulate_rollout(seed = 26)`. The [public-data checks](https://farach.github.io/fasttrop/articles/empirical.html)
compare estimates with direct calculations, published tables and
results from fixest, did and synthdid.

## Install the package

Once fasttrop is available on CRAN, use `install.packages("fasttrop")`.

For the development version, install a C compiler (Rtools on Windows)
and the remotes package, then run
`remotes::install_github("farach/fasttrop")`.

## Example

```r
library(fasttrop)
panel <- trop_simulate(n_units = 40, n_periods = 20, n_treated = 8, n_post = 5, seed = 1)

# Select the tuning parameters with leave-one-out cross-validation on 200
# sampled untreated cells. Then calculate 200 bootstrap draws.
fit <- trop(panel, outcome = "y", treatment = "d", unit = "unit", time = "time",
            method = "local", cv_cells = 200, n_boot = 200, seed = 1)
summary(fit)
confint(fit)
head(as.data.frame(fit)) # Cells with an estimated effect
```

For a quicker first run, supply fixed tuning parameters such as
`lambda = c(time = 0.1, unit = 0.5, nn = 1)`. With `cv_cells = NULL`, the
cross-validation uses all untreated cells, as in Eq. 5 of the paper.

### Report a percentage change

Suppose `y` measures how far weekly sales were above or below 100 dollars.
Add that amount back before calculating a percentage. In a real study, use
sales in their original units.

```r
panel$sales <- 100 + panel$y
sales_fit <- trop(panel, "sales", "d", "unit", "time",
                  lambda = fit$lambda, n_boot = 200, seed = 2)
head(trop_counterfactual(sales_fit))
change <- trop_relative(sales_fit, ci = "percentile")
100 * c(estimate = change$estimate, lower = change$conf.low, upper = change$conf.high)
```

The denominator is the estimated mean sales without treatment for the
cells in the ATT. Each bootstrap draw has its own denominator. If that
mean is near zero or changes sign across draws, report the effect in
outcome units.

## Check a study and share results

In a staggered rollout an early adopter can contribute more treated periods.
Compare equal weights for each treated cell with equal weights for each
unit. For a constant sample over time, supply an event window and set
`balance = TRUE`. The [rollout example](https://farach.github.io/fasttrop/articles/study-workflow.html)
shows how changing the sample can reverse the sign.

```r
# Run the design screen before fitting a new study.
design <- trop_check(panel, "y", "d", "unit", "time")
stopifnot(!any(design$severity == "error"))
diagnostics <- trop_diagnose(fit)
scenarios <- trop_sensitivity(fit, window = c(0, 4), anticipation = 1)
trop_cells(fit, window = c(0, 4))
report <- trop_report(fit, diagnostics, scenarios)
trop_export(report, tempfile(fileext = ".qmd"))
if (requireNamespace("jsonlite", quietly = TRUE)) {
  trop_export(report, tempfile(fileext = ".json"))
}
generics::tidy(fit, conf.int = TRUE)
generics::glance(fit)
```

All eight treated units contribute in each of the five periods here.
Use `plot(fit)` for event estimates with uncertainty. This recalculates
grouped draws. Use `plot(event_table)` to reuse a table from `trop_effects()`.
`"rollout"` aligns cohort estimates, the pooled and balanced averages and
contributing unit counts. The other types are `"counterfactual"`, `"adoption"`, `"coverage"` and
`"sensitivity"`. The methods return ggplot2 objects. The tidy and glance
methods work with broom and modelsummary.

### Keep the same question through the report

Suppose each unit should count equally and each needs three periods of
follow-up. Choose this target before examining effects. The selected
interval reuses the original bootstrap samples with the new weights.

```r
study <- trop_explain(fit, weights = "unit", window = c(0, 2), balance = TRUE)
study$steps
audit <- trop_audit(study, horizon = 2, seed = 1, models = list(original = fit))
audit$review
audit$event_inference
audit$backtest
audit$comparison
if (requireNamespace("jsonlite", quietly = TRUE)) {
  files <- trop_bundle(audit, tempfile())
}
```

Local bootstrap audits replay the grouped draws by default. Set
`check_events = FALSE` to skip the extra work. Check `inference` in
`event_inference` before reporting uncertainty. A degenerate group has
no resolvable bootstrap variation. Its point estimate remains visible,
but its interval and tests are unavailable. A simultaneous band applies
only to groups with finite band limits. A warning about fewer than 200
usable draws is a prompt to check stability across seeds and larger runs.

`trop_backtest()` hides the last untreated periods for the eventual
adopters. A large placebo deserves investigation. A small one cannot
establish a causal effect. Set `donors = TRUE` in the audit to run
`trop_influence()` once per never-treated unit. This can be costly.

`trop_compare()` accepts cfcompare TROP fits, did aggregates, fixest
coefficients, fect overall estimates and synthdid estimates. It withholds
differences when the treated observations or weights differ or cannot
be verified. You can also pass fits and selected targets directly to
`cfcompare::bind_att()`. Call `fasttrop::trop()` when both packages are attached.

### Using an agent

Read the [agent guide](https://farach.github.io/fasttrop/llms-full.txt) or run
`cat(fasttrop::trop_agent_guide())`. The [reusable skill](https://github.com/farach/fasttrop/blob/main/inst/agents/fasttrop/SKILL.md)
is bundled in `system.file("agents", "fasttrop", package = "fasttrop")`.
Copy that folder into the agent's skills directory if you want it installed.
The [discovery file](https://farach.github.io/fasttrop/llms.txt) links to
the guide and reference. No API key or remote service is needed.
Reports include a recipe for the original fit.
Keep input data and custom bootstrap draws separately.

## Methods

- The local method (`method = "local"`) is the estimator of Eq. 12 and
  Algorithm 2 of the paper. Each treated cell has its own unit weights, time
  weights, and fit. The leave-one-out criterion of Eq. 4 and Eq. 5 selects the
  tuning parameters. You can use this method for block, staggered, and general
  designs.
- The global method (`method = "global"`) is the block estimator of the
  authors' package `trop`. It calculates one weighted fit for all treated
  cells. Placebo cross-validation on untreated units selects the tuning
  parameters. You can use this method only for a block design. The default
  time weights center half a period after the midpoint of the treated block.
  To center them on the midpoint, set
  `control = trop_control(time_center = "midpoint")`.

In a block design, all treated units start the treatment in the same period
and stay treated. In a staggered design, the start periods are different, but
the treatment does not stop. In a general design, the treatment stops for one
or more units.

A unit bootstrap gives the standard error. The resampling follows Algorithm 3
of the paper. fasttrop keeps the selected tuning parameters fixed in each
draw. The default confidence interval is a normal interval. To get the
percentile interval of the authors' package, set `ci = "percentile"`.

With `lambda = c(time = 0, unit = 0, nn = Inf)`, both methods give the same
result as TWFE imputation. This method fits two-way fixed effects (TWFE) to the
untreated cells only. The tests make sure of this result.

A conventional TWFE regression uses all cells and estimates a single
treatment coefficient. It agrees with TWFE imputation on a complete
block panel without covariates when all treated cells count equally.
The two can differ in a staggered design with heterogeneous effects.

### Covariates

Both methods can use covariates, the term $X_{it}'\phi$ of Eq. 13 in Section
6.2 of the paper. This example adds two simulated covariates to the panel.

```r
set.seed(3)
panel$x1 <- rnorm(nrow(panel))
panel$x2 <- rnorm(nrow(panel))
adjusted <- trop(panel, outcome = "y", treatment = "d", unit = "unit",
                 time = "time", covariates = c("x1", "x2"),
                 lambda = fit$lambda, se = "none")
adjusted$covariates$coef
```

By default (`covariate_method = "joint"`), each weighted fit calculates
$\phi$ together with the other parts of the model. With
`covariate_method = "residualize"`, one TWFE regression on the untreated
cells calculates \(\phi\) first. The global method with covariates is an
extension of fasttrop. The article "Use covariates" on the website gives the
details.

### Effects by group and many tests

For a real study, you often need the effect of each event time, or of each
cohort. The function `trop_effects()` gives these effects. A simultaneous
band covers only groups with finite limits. Check `inference`, `band.low` and
`band.high` before drawing joint conclusions. The function `trop_stepdown()` adjusts the
p-values of many tests. The argument `target` keeps some treated cells out of
the estimate.

```r
trop_effects(fit, by = "event_time")
```

The article "Effects by group and many tests" on the website gives an
example with practice data.

For a large study, `trop_rollout()` makes the treatment, the target, and the
event times from start dates. Give the event times to `trop()` with
`event_time`. `trop_cells()` counts the cells of each group before you see the
results. With `checkpoint`, a long bootstrap of `trop_effects()` can continue
after a stop. Each draw also has counts of the fits that did not converge or
failed. The article "Plan, run, and examine a large study" shows these steps.

## Validation

We compared fasttrop with two reference implementations at fixed commits. The
comparison used four test panels and five sets of tuning parameters. The table
gives the largest absolute difference for each comparison.

| Comparison | Largest difference |
|---|---|
| Local ATT, fasttrop and `diff-diff` | 4.0e-8 |
| Local effect for each cell, fasttrop and `diff-diff` | 1.1e-7 |
| Global ATT, fasttrop and `diff-diff` | 2.1e-8 |
| Global ATT, fasttrop and the authors' package | 2.5e-5 |

On the block panels, the largest ATT difference was about 0.000025
against the authors' implementation. These comparisons do not isolate
which solver settings or implementation choices explain the difference.

The tests also examine the tuning and the bootstrap. For example, the
leave-one-out criterion does not use a cell in its own fit, and the number of
threads does not change the results.

Monte Carlo simulations with a known effect and a block design gave these
results:

- With random selection of the treated units, TROP had a smaller error. The
  root mean square error (RMSE) of TROP was 44% to 62% less than the RMSE of
  TWFE imputation. The coverage of the normal intervals of TROP was from 92.5%
  to 99%.
- When the selection of the treated units used their trend, TWFE imputation
  had a large bias. TROP removed approximately half of this bias with the
  local method and two thirds with the global method. But some bias stayed,
  and the coverage of the intervals was less than 95%.

Monte Carlo simulations with a staggered design gave these results. In this
design, a conventional TWFE regression can give negative weights to some
effects. Hull (2026) compares this regression with two modern estimators in
real studies. Each simulation had 60 units, four cohorts, and 200 panels. The
bias bound in Theorem 5.1 assumes a block design with fixed weights.
These simulations explore a different setting.

- With one effect in all treated cells and parallel trends, the TWFE
  regression, TWFE imputation, and TROP local had small biases. The coverage
  of their normal intervals was from 95.5% to 97.5%.
- With effects that differed between the cohorts and parallel trends, the TWFE
  regression had a bias of -0.36. Its 95% interval never contained the true
  effect. TWFE imputation and TROP local had biases of -0.005 and -0.006. Coverage
  ranged from 96% to 98.5% across their normal and percentile intervals
  in these 200 panels.
- With parallel trends, TROP had no gain over TWFE imputation. The RMSE of TROP
  local was 4% larger.
- With effects that differed between the cohorts and with different trends, the
  bias of TWFE imputation was 1.26. The bias of TROP local was 1.01, and the
  true effect was 1. TROP local had a bias 20% smaller than TWFE imputation,
  but a large bias stayed. The 95% intervals of both methods contained the true
  effect in at most 1 of the 200 panels. The TWFE regression had the smallest
  bias, 0.22. In this result, the errors from its weights and from the trends
  have opposite signs, so they partly cancel.

The folder `inst/validation` has the scripts, the data, and the saved results
of the main checks.

## Historical timings for fasttrop 0.4.0 and 0.5.0

We timed the same two simulated panels with fixed tuning parameters and no
bootstrap. The table shows median milliseconds for five runs after a warm-up
on Windows with R 4.6.1. Each R package received the same long data frame.

| Method | Panel | fasttrop 0.4.0, 1 thread | fasttrop 0.5.0, 1 thread | fasttrop 0.5.0, 4 threads | cfcompare 0.2.2 | cfcompare 0.2.2.9000 |
|---|---|---:|---:|---:|---:|---:|
| Local | 20 x 15 | 49.2 | 25.9 | 13.6 | 36.2 | 34.3 |
| Local | 40 x 20 | 305.6 | 146.2 | 44.4 | 180.9 | 182.9 |
| Global | 20 x 15 | 8.66 | 2.36 | 2.24 | 5.28 | 4.31 |
| Global | 40 x 20 | 12.81 | 4.44 | 4.18 | 8.02 | 7.02 |

[cfcompare](https://github.com/takuma1102/cfcompare) has used a C++ solver
since 0.2.2. We used its `"paper"` convention for local fits and `"python"`
for global fits. The largest absolute difference in ATT between fasttrop
and either build of cfcompare was 0.00000051. The comparison covers these
two panels only. Hardware, solver settings and the size of the panel affect
the times.

The [speed article](https://farach.github.io/fasttrop/articles/speed.html)
also compares the Python implementations. The
[benchmark scripts and results](https://github.com/farach/fasttrop/tree/main/inst/bench)
include the software versions and the time for leave-one-out scoring.

## Limits

- Theorem 5.1 of the paper (triple robustness) has a proof only for a block
  design. For other designs, fasttrop gives a warning message.
- The bootstrap argument assumes a growing number of treated units.
  fasttrop warns below five. Passing this screen cannot establish that
  the sample is large enough for reliable inference.
- The global method works only for a block design.
- `trop_effects()` and `target` work only with the local method. The bootstrap
  of `trop_effects()` keeps the tuning parameters fixed.
- Without `event_time`, `trop_effects()` finds the start of each treatment
  run from the treatment. If the panel has no rows just before a start, the
  event times of that run can be wrong. `trop()` gives a warning message in
  this case.
- With covariates, the weights do not remove a bias from a wrong covariate
  coefficient. The paper does not give one procedure to calculate the
  coefficients, and the global method with covariates is an extension of
  fasttrop. Refer to the section Covariates of `?trop`.
- In our simulations in which the treated units had larger trends, TROP
  reduced the bias, but some bias stayed. With the local method, TROP removed
  approximately half of the bias of TWFE imputation in a block design and 20%
  in a staggered design. These are the results of two simulations, not a
  general limit of the method.
- Outcomes can be `NA`, and the fits do not use these cells. The tests for the
  tuning and for the bootstrap use only a small number of `NA` cells.
- The equations come from arXiv version 3 of the paper. A line-by-line
  comparison with the journal version is not complete.
- Our simulations with a staggered design have 60 units, four cohorts, and one
  tuning grid. The public-data examples check specific estimates and
  samples. They cannot establish which estimator generally performs best.
- We ran the validation scripts and the benchmark scripts only on Windows.
  GitHub Actions runs `R CMD check` on Linux, macOS, and Windows.

## Cite the method and the package

If you use fasttrop, cite the paper. To see the citations for the paper and
the package, run `citation("fasttrop")`.

## References

Athey, S., Imbens, G. W., Qu, Z., and Viviano, D. (2026). Triply Robust Panel
Estimators. *Journal of Applied Econometrics*. doi:10.1002/jae.70061.
arXiv:2508.21536.

Hull, P. (2026). How Different are Different Differences-in-Differences? A
Large-Scale Meta-Analysis. arXiv:2610.39995.

The validation used these reference implementations:

- Python package `trop` from the authors of the paper,
  github.com/zhaonanq/TROP-Estimator (MIT license)
- Python package `diff-diff`, github.com/igerber/diff-diff (MIT license)
- R package `cfcompare` by Takuma Iwasaki, github.com/takuma1102/cfcompare
  (MIT license)

## License

The package uses the MIT license. See [LICENSE.md](https://github.com/farach/fasttrop/blob/main/LICENSE.md).
