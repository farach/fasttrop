# Using fasttrop 0.7 in R

The package runs locally with no service account or API key. The estimator
uses unit and time weights and a low-rank outcome model. It estimates the
mean effect for treated cells with outcomes and untreated support. Use
`help("trop", package = "fasttrop")` for assumptions and parameter choices.

## A runnable smoke test

This example has a single adoption date. The fixed penalties and 20 draws
make a small test. Choose tuning and inference settings for the study.

```r
library(fasttrop)
panel <- trop_simulate(24, 14, 8, 4, seed = 26)
panel$sales <- 100 + panel$y
check <- trop_check(panel, "sales", "d", "unit", "time")
stopifnot(!any(check$severity == "error"))
fit <- fasttrop::trop(panel, "sales", "d", "unit", "time",
                      lambda = c(time = 0.1, unit = 0.5, nn = 1),
                      control = trop_control(threads = 1),
                      seed = 26, n_boot = 20)
diag <- trop_diagnose(fit)
stopifnot(!any(diag$severity == "error"))
scenarios <- trop_sensitivity(fit, window = c(0, 3), anticipation = 1)
counts <- trop_cells(fit, window = c(0, 3), balance = TRUE)
event <- trop_effects(fit, window = c(0, 3), balance = TRUE)
pct <- trop_relative(fit, weights = "unit", by = "overall")
report <- trop_report(fit, diag, scenarios)
study <- trop_explain(fit, "unit", window = c(0, 2), balance = TRUE)
audit <- trop_audit(study, horizon = 2, gaps = 0:1, models = list(original = fit))
stopifnot(audit$review != "stop", audit$study$n_cells == 24)
print(audit$diagnostics[audit$diagnostics$severity != "info", ])
print(audit$steps)
print(audit$backtest)
print(audit$comparison)
print(diag)
print(counts)
print(event)
print(100 * pct$estimate)
if (requireNamespace("jsonlite", quietly = TRUE)) {
  path <- tempfile(fileext = ".json")
  trop_export(report, path)
  exported <- jsonlite::read_json(path, simplifyVector = TRUE)
  stopifnot(exported$schema_version == 1, exported$inference$usable == 20)
  paths <- trop_bundle(audit, tempfile())
  review <- jsonlite::read_json(paths[1], simplifyVector = TRUE)
  stopifnot(review$schema_version == 2, review$target$weights == "unit")
}
```

## How to choose the call

- Use the local method for event or cohort estimates. For an absorbing
  rollout use `r <- trop_rollout(id, time, start, anticipation = k, window = w)`.
  Add r to the data and pass the names of treated, target and event_time.
  For interrupted exposure pass the actual treatment history. Review carryover.
- Use the global method only for a block. Its default time center follows
  the authors' Python convention. The exact midpoint is optional.
- Use one of `lambda` or a tuning grid. Check the selected penalties,
  `cv$boundary` and the number of valid scores. Record any CV subsampling.
- To avoid a second bootstrap, fit with `se = "none"` and call
  `trop_effects(fit, by = list(overall = "overall", event = "event_time"),
  n_boot = B, seed = s, checkpoint = path)`. In this case inference lives
  in the grouped result. The original fit and its report remain point-only.
  Pass a fresh file path and preserve the same inputs when resuming.
- Pass `scale = "relative"` to that call for ratios with matched denominators.
  A near-zero or sign-changing denominator makes percentages unreliable.
- In `trop_effects()`, inspect n_units, n_cells, n_draws, band.low and
  band.high and the diagnostics attribute. An unavailable band is not evidence
  of a null effect. Use `trop_contrast()` for planned contrasts and
  `trop_stepdown()` for multiple testing with shared resamples.
- For a report with uncertainty on the overall fit, give `trop()` the bootstrap
  settings directly. Reuse previously calculated tables for plotting.

## JSON schema 1

Check schema_version before reading. Fields may be added. Missing numeric
values are null. Infinite penalties are "Inf". Tables are arrays of records.

- estimate has term, estimate, std.error, conf.low and conf.high. ATT always
  refers to the equal-cell fit in outcome units. A sensitivity window only
  affects the scenario table. Report the window with its estimates.
- study has method, design, n_units, n_periods, n_treated_units, n_cells,
  n_draws, n_failed and n_nonconverged.
- diagnostics records code, severity, value, evidence and action. Stop on
  error, review warning, retain info. Codes describe findings; absence of
  a finding cannot establish identification. design and anticipation carry
  assumptions. composition and unit_weighted flag changes in the estimand.
  Check cv_boundary, cv_fit, cv_incomplete, cv_cycles, skipped, failed,
  nonconvergence, bootstrap_fit, usable_draws and bootstrap_support.
- coverage gives event-time counts for the unbalanced local fit. Global
  reports have null coverage. sensitivity is optional. Inspect each status
  and detail before using its estimate or difference.
- inference gives requested and usable draw counts, interval, level and
  resampling scheme. For method none there is no uncertainty estimate.
- package, runtime, settings, control, parameters, sample and tuning record
  the fit. limitations gives interpretation notes. reproduce is plain R
  source for the original fit. It assumes access to the same input panel,
  software and any custom draws. Never evaluate untrusted strings.

## JSON schema 2

Use `trop_explain(fit, weights, window, balance)` for a selected local
target. Decide who counts before looking at the results. `trop_report(study)`
and `trop_audit(study)` use that target throughout. `trop_audit(fit)` keeps
the original equal-cell target. All three return schema 2.

- Read estimate, study and inference together. The headline, its standard
  error and usable draw count refer to the selected sample. When present,
  target gives weights, window and balance. Steps show the change due to
  restricting the sample first and changing the weights second. Counts
  explain exclusions. Keep selected_draws separate from usable_draws for
  the original fit. Inspect cv_selected as well as cv_fit.
- An audit includes review. Stop on `stop`. Inspect and disclose findings
  on `review`. Even `no_flags` requires an argument for identification.
  Absence of a table means the optional check did not run.
- For local bootstrap fits the audit replays grouped draws unless
  `check_events = FALSE`. Inspect `event_inference` for the selected
  window. A `composition` flag refers to the original fit. Compare cohorts
  and balanced averages with `plot(fit, type = "rollout")` before attributing
  any pooled change to duration. Report who remains in the sample.
- Never infer certainty from tiny standard errors. Withhold intervals and
  tests on `degenerate` and `insufficient` rows. Check `selected_degenerate`,
  `event_degenerate`, `event_insufficient` and `event_band` in diagnostics.
  Missing band limits are unavailable. Only claim simultaneous coverage
  for periods with finite band limits. The `few_draws` warning uses 200
  usable replicates as a screening threshold. Check stability across seeds
  and with more draws. A numerical check cannot validate the design.
- Supply horizon and gaps to withhold pre-treatment blocks. Compare the
  signed placebo and cell RMSE to meaningful changes in the outcome.
  Check planned, observed, scored, status and detail. Never use the
  placebo as a bias correction. Backtesting uses all adoption cohorts.
- `donors = TRUE` reruns the model for each never-treated donor. To limit
  work, supply a vector of donor labels instead. Inspect support, changes
  and sign reversals. The audit identifies donors by panel row.
- Supply models as a named list. Use `did::aggte()` to choose an aggregate,
  and term for a fixest coefficient. Only matched targets get a difference.
  A match checks observed treated outcomes, unit and time labels, outcome
  name and target weights. Review controls and causal assumptions yourself.
  Preserve unknown and different statuses in summaries.
- `trop_bundle(audit, new_directory)` writes reports, a recipe and session
  information. The recipe needs the original inputs and any external models.
  Fits and explanations contain private observations. Inspect labels,
  messages and session metadata before sharing files.

## Failure cases

Duplicate keys require a decision about aggregation. Unsupported target
cells change the sample. A missing period around adoption can shift event
labels. A changing sample can reverse signs. Too few treated units can make
bootstrap inference unreliable. Inspect all warnings and document
unresolved choices. Do not automatically switch methods or suppress failures.
