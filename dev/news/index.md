# Changelog

## fasttrop 0.7.2

- The introductory vignette follows one simulated store policy from the
  design check to a percentage change. It explains why individual
  estimates can vary even when every store gains the same amount, and
  why 1,000 bootstrap draws cannot make up for having only five treated
  stores.
- The plotting example shows how a rollout changes the sample from nine
  stores to six to three. The help pages clarify which cells contribute
  and which groups have simultaneous confidence limits.
- Corrected rounding in three validation entries and clarified the scope
  of the simulation results, solver comparisons and historical
  benchmarks. Estimation and inference code are unchanged.

## fasttrop 0.7.1

- Fixed a numerical problem in simultaneous bands and stepdown tests.
  Standardizing bootstrap fluctuations near machine precision could
  widen other groups’ bands and change adjusted p-values. Recompute
  grouped inference if a previous result had an effectively constant
  group. Estimates and sample standard deviations remain available.
  Unresolved rows have missing intervals and tests.
- [`trop_audit()`](https://farach.github.io/fasttrop/dev/reference/trop_audit.md)
  reports event-time support and bootstrap diagnostics alongside
  composition warnings. Use `check_events = FALSE` to skip the extra
  grouped bootstrap. The agent guide covers these checks.
- `plot(fit, type = "rollout")` shows cohorts, pooled and balanced
  estimates and unit counts together.
  [`trop_simulate_rollout()`](https://farach.github.io/fasttrop/dev/reference/trop_simulate_rollout.md)
  supplies a seasonal sales panel with serial dependence and
  heterogeneous effects.
- The rollout article separates a composition example from changing
  effects. New public-data checks compare estimates with published
  results, direct calculations and other R packages.

## fasttrop 0.7.0

- [`trop_explain()`](https://farach.github.io/fasttrop/dev/reference/trop_explain.md)
  separates changes in the sample from changes in weighting. Plots,
  reports and exports use the selected estimate and its own interval.
- [`trop_backtest()`](https://farach.github.io/fasttrop/dev/reference/trop_backtest.md)
  holds out untreated periods for each adoption cohort. It repeats
  tuning within the fold when the original fit used cross-validation.
  [`trop_influence()`](https://farach.github.io/fasttrop/dev/reference/trop_influence.md)
  omits never-treated donors one at a time and checks support.
- [`trop_compare()`](https://farach.github.io/fasttrop/dev/reference/trop_compare.md)
  accepts results from cfcompare, did, fixest, fect and synthdid. It
  computes differences only for verified targets.
  [`cfcompare::bind_att()`](https://takuma1102.github.io/cfcompare/reference/bind_att.html)
  accepts fasttrop fits and selected targets.
  [`cfcompare::counterfactual_matrix()`](https://takuma1102.github.io/cfcompare/reference/counterfactual_matrix.html)
  returns predictions for estimated treated cells. S3 methods use the
  fasttrop class to avoid conflicts. Refit objects saved before 0.6.0
  for the new methods.
- [`trop_audit()`](https://farach.github.io/fasttrop/dev/reference/trop_audit.md)
  collects diagnostics and optional refits.
  [`trop_bundle()`](https://farach.github.io/fasttrop/dev/reference/trop_bundle.md)
  writes offline reports, an R recipe and session information. Selected
  reports and audits use schema 2. Ordinary fit reports retain schema 1.
  The bundled agent guide documents both.
- Fits with covariates retain the untransformed covariate array so
  refits can preprocess the subset independently. This increases object
  size. Diagnostics flag tuning failures at the selected penalties
  separately.

## fasttrop 0.6.0

- For residualized covariates, each bootstrap draw now removes unit and
  period effects from the covariates in that draw. Previously the draw
  used centering from the original panel. This can change outcome
  distances and bootstrap intervals. Start a fresh checkpoint.
- [`trop_check()`](https://farach.github.io/fasttrop/dev/reference/trop_check.md)
  screens a panel before estimation.
  [`trop_diagnose()`](https://farach.github.io/fasttrop/dev/reference/trop_check.md)
  flags changes in composition, weighting, numerical support, tuning and
  bootstrap reliability.
- [`trop_cells()`](https://farach.github.io/fasttrop/dev/reference/trop_cells.md)
  and
  [`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
  can restrict a window to units with estimates at every event time.
  Grouped and weighted relative effects use the same cells and weights
  in both means within each bootstrap draw. The original
  `trop_relative(fit)` result is unchanged.
- [`trop_sensitivity()`](https://farach.github.io/fasttrop/dev/reference/trop_sensitivity.md)
  compares weights, balanced samples, alternative penalties, covariates,
  omitted units and cohorts, and anticipation.
- New ggplot2 methods show event studies, counterfactuals, adoption,
  coverage and sensitivity. Tidy and glance methods work with broom and
  modelsummary.
- [`trop_report()`](https://farach.github.io/fasttrop/dev/reference/trop_report.md)
  and
  [`trop_export()`](https://farach.github.io/fasttrop/dev/reference/trop_report.md)
  provide study summaries, replay code and Markdown, Quarto or JSON
  output. Use a new fit for these features and sensitivity refits. The
  package bundles a guide and reusable skill for agents. Read them with
  [`trop_agent_guide()`](https://farach.github.io/fasttrop/dev/reference/trop_agent_guide.md).

## fasttrop 0.5.0

- [`trop_counterfactual()`](https://farach.github.io/fasttrop/dev/reference/trop_counterfactual.md)
  reports the observed outcome, the predicted outcome without treatment
  and the estimated effect for each cell in the ATT. It retains the
  original outcome units after demeaning or covariate adjustment.
- [`trop_relative()`](https://farach.github.io/fasttrop/dev/reference/trop_counterfactual.md)
  expresses the ATT as a fraction of the estimated mean outcome without
  treatment. It reuses the bootstrap and calculates the denominator over
  the cells in each draw. Both new functions require a fit from version
  0.5.0 or later.
- `trop_control(time_center = "midpoint")` centers the global time
  weights on the midpoint of the treated block for tuning, estimation
  and inference. The default, `"python"`, retains the authors’
  half-period offset.
- The default `svd = "auto"` uses a smaller eigenvalue problem when the
  penalty allows it. Use `trop_control(svd = "full")` for the direct
  decomposition used in 0.4.0. Rounding can change close tuning
  decisions. Checkpoints include the choice of decomposition.
- New fits inherit from `fasttrop` and `trop` so they print correctly
  when another package registers a method for `trop`. The package reads
  its installed version once per session.
- The benchmarks now include the C++ solver in cfcompare 0.2.2 and its
  development version. Thanks to Takuma Iwasaki for reporting the update
  in [issue 11](https://github.com/farach/fasttrop/issues/11).

## fasttrop 0.4.0

This version adds tools for long studies. It adds diagnostics for each
bootstrap draw, checkpoints, and weights. It also counts the cells of
the estimate before the bootstrap.

With the default of each new argument, most results are the same as in
version 0.3.0. These results can change:

- The cross-validation can select different tuning parameters when some
  tuning values do not give a score for all cells or all placebo cells.
- The global placebo cross-validation can select different tuning
  parameters when `placebo_size` is more than 1. This also occurs when a
  placebo unit has no outcome in the held-out periods.
- The global estimator does not estimate a cell that the untreated cells
  do not identify. A bootstrap draw of the global estimator uses the
  same treated units as the fit.
- The sup-t band of
  [`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
  uses only the draws with a value for all groups.
- In a
  [`trop()`](https://farach.github.io/fasttrop/dev/reference/trop.md)
  fit, a period without a row does not stop a treatment run. Thus, the
  event times and the cohorts of
  [`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
  can change.

Refer to the sections Changes and Bug fixes.

### Plan the estimand

- The new function
  [`trop_rollout()`](https://farach.github.io/fasttrop/dev/reference/trop_rollout.md)
  makes the treatment, the target, and the event time from the start
  date of each unit. With `anticipation`, it marks the periods before
  the start as treated. These periods are not controls, and by default
  they are not in the target.
- The new argument `event_time` of
  [`trop()`](https://farach.github.io/fasttrop/dev/reference/trop.md)
  and
  [`trop_matrix()`](https://farach.github.io/fasttrop/dev/reference/trop_matrix.md)
  gives the event time of each treated cell. The fit keeps these event
  times. Then
  [`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
  and
  [`trop_cells()`](https://farach.github.io/fasttrop/dev/reference/trop_cells.md)
  use them for the event times, the cohorts, and `window`. Use the
  column `event_time` of
  [`trop_rollout()`](https://farach.github.io/fasttrop/dev/reference/trop_rollout.md).
  This is necessary when the panel has no row for the start of a run, or
  when the anticipation periods start before the panel.
- In a run of treated periods, the event time must increase by 1 from
  one period to the next. Otherwise, the function stops with an error.
- The new function
  [`trop_cells()`](https://farach.github.io/fasttrop/dev/reference/trop_cells.md)
  counts the cells of each group of
  [`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md).
  It counts the cells in the estimate, the cells outside of the target,
  and the cells with no effect. It does not show the effects. Thus, you
  can examine the estimand before you see the results or calculate the
  bootstrap. If no treated cell is in a group, the result has no rows,
  and the print method shows where the treated cells are.
- The new arguments `weights` and `unit_weights` of
  [`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
  set the weight of each cell in a group. With `weights = "unit"`, each
  unit has the same total weight in a group. With `unit_weights`, each
  unit has its own weight. The bootstrap uses the same weights.
- The weights are relative. In each group, the functions divide the
  weights by the largest weight of the units of that group. Thus, the
  estimate of a group does not depend on the weights of other units. In
  a group, the largest positive weight must be less than 1e200 times the
  smallest positive weight. Named weights must agree exactly with the
  unit names of the fit.

### Effects by group

- [`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
  accepts a named list in `by`. It makes all the sets of groups from one
  set of bootstrap draws and returns a named list of `trop_effects`
  objects. Give this list to
  [`trop_stepdown()`](https://farach.github.io/fasttrop/dev/reference/trop_stepdown.md).
  Before, each set of groups needed a new set of draws.
- The new argument `anticipation` of
  [`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
  gives event time 0 to the first period after the anticipation periods.
  The cohort is this period. Use it when you set the anticipation
  periods to `W = 1` and remove them from `target`. The default, 0,
  gives the result of version 0.3.0. If the fit has event times from
  `event_time`, `anticipation` must be 0. The function gives a warning
  when a run starts in the first period, because its anticipation
  periods can be before the panel.
- The bootstrap of
  [`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
  runs in the C code, in parallel with `threads`. Before, it ran in R,
  one draw after another.
- The result of
  [`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
  has the new columns `n_units` and `n_draws`. The column `n_draws` is
  the number of draws with a value for each group. The function gives a
  warning for a group with fewer than 2 draws with a value.
- The new methods [`coef()`](https://rdrr.io/r/stats/coef.html) and
  [`vcov()`](https://rdrr.io/r/stats/vcov.html) work for `trop_effects`
  objects. The new function
  [`trop_contrast()`](https://farach.github.io/fasttrop/dev/reference/trop_contrast.md)
  calculates linear combinations of group estimates from the same draws,
  for example the mean of event times 0 to 3. Each combination uses only
  the estimates with a coefficient that is not 0.
  [`trop_stepdown()`](https://farach.github.io/fasttrop/dev/reference/trop_stepdown.md)
  accepts its result.
- The new function
  [`trop_honest_inputs()`](https://farach.github.io/fasttrop/dev/reference/trop_honest_inputs.md)
  makes the inputs of the ‘HonestDiD’ package from event-time estimates
  with a reference period. Its element `l_vec` gives the weights of the
  event times that the sensitivity analysis examines. By default, this
  is event time 0. Give `l_vec` to ‘HonestDiD’, because the default of
  ‘HonestDiD’ is the first event time after the reference. The function
  does not accept event times with gaps.

### Diagnostics

- Each fit now has `n_failed`, the number of fits that failed. A fit
  fails if the singular value decomposition fails or if the result is
  not finite. Such a cell has no effect, and the function gives a
  warning message. Before, a failed decomposition gave a low-rank term
  of 0 without a message.
- If `dgesdd` fails, the C code now uses the LAPACK routine `dgesvd` for
  the decomposition.
- The bootstrap now counts the fits and the cells of each draw. A fit
  has these counts in `boot$diagnostics`, and a `trop_effects` object
  has them in the attribute `diagnostics`. They give the fits that did
  not converge, the fits that failed, and the cells that the draw cannot
  identify. The column `n_dropped` counts the cells that have an effect
  in the fit, but that the draw cannot identify. The functions give a
  warning message when a draw has such fits or cells.
  [`summary()`](https://rdrr.io/r/base/summary.html) and
  [`print()`](https://rdrr.io/r/base/print.html) show them.
- A draw with no treated cell is not a failed fit. The messages now tell
  the two cases apart. They also tell when a group has no standard
  error.
- The trace of the cross-validation in `cv$trace` now has three counts
  for each grid point. They are the cells with a score (`n_valid`), the
  fits that did not converge, and the fits that failed. The function
  gives a warning message when fits of the cross-validation do not
  converge or fail.
- `fit$timing` now has the time in the C code of each step: the tuning,
  the estimate, and the bootstrap.
  [`summary()`](https://rdrr.io/r/base/summary.html) shows them.

### Long runs

- The new arguments `progress` and `checkpoint` of
  [`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
  show the progress of the bootstrap and save the draws to a file after
  each block. If the calculation stops, the same call continues from the
  file. The results are equal to the results of one run without a stop.
  A fingerprint makes sure that the file is for the same calculation.
- Before the bootstrap starts, the function makes sure that it can write
  to the folder of the file. The test and the save use new temporary
  files with short names. Thus, they do not change other files in the
  folder.
- The file has a hash of the results. The function stops with an error
  if the results in the file do not agree with the hash. It also stops
  if a result cannot be the result of a bootstrap draw.

### Changes

- The cross-validation now compares two tuning values first by the
  number of cells with a score. For the global method, these are the
  placebo cells with an effect. With the same number, the smaller score
  is better. Before, a tuning value with a score for fewer cells
  sometimes won, because its score used fewer cells. The selection
  changes only when the tuning values have scores for different numbers
  of cells.
- In `cv$trace`, the column `n_valid` gives this number of cells. The
  new element `cv$n_cells` gives the number of all such cells.
- If no tuning value has a usable score, the cross-validation now stops
  with an error. Before, it selected the first value of the grid. If the
  chosen values have a score for fewer cells than the criterion has, the
  function gives a warning.
- The sup-t band of
  [`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
  now uses only the draws with a value for all groups, as
  [`trop_stepdown()`](https://farach.github.io/fasttrop/dev/reference/trop_stepdown.md)
  does. The centers and the standard errors of the band also come from
  these draws. Before, a draw with no value for some groups used the
  largest value of the other groups. Thus, the band was sometimes too
  narrow. When all draws have a value for all groups, the band does not
  change.
- The attribute `n_complete` gives the number of draws of the band. If
  fewer than 2 draws have a value for all groups, the band is not
  available, and the print method gives the reason.
- In
  [`trop()`](https://farach.github.io/fasttrop/dev/reference/trop.md), a
  cell without a row now gets a treatment from the rows of its unit. It
  gets 1 if the nearest row before it has 1, and the nearest row after
  it has 1 or does not exist. Otherwise, it gets 0. Thus, a period
  without a row does not stop a treatment run.
- Before, a period without a row in a treatment run gave the design
  “general”, a warning that the treatment stops, and an error with
  `method = "global"`. Also,
  [`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
  started the event times and the cohort again after that period. The
  estimates do not change, because a cell without a row has no outcome.
- With `event_time`, the treated rows after a cell without a row can
  show that their run starts after the cell. Then the cell gets `W = 0`,
  and a new run starts after it. A run that starts before the cell must
  agree with the rows before the cell. Otherwise, the function stops
  with an error.
- If the panel has no rows just before the first treated row of a run,
  the start of the run is not certain. Then
  [`trop()`](https://farach.github.io/fasttrop/dev/reference/trop.md)
  gives a warning. Give `event_time` to get the correct event times.
- [`trop_stepdown()`](https://farach.github.io/fasttrop/dev/reference/trop_stepdown.md)
  now returns an object of class `trop_stepdown`. Its print method shows
  the number of draws that it uses. The function gives a warning message
  when some draws do not have a value for all estimates.
- [`summary()`](https://rdrr.io/r/base/summary.html) now shows the
  number of draws without an estimate. Before, it called these draws
  failed draws. A failed fit is a different count.
- The functions now give an error when the rows of a `trop_effects`
  object do not match its draws. This occurs when you remove rows of the
  object.

### Speed and memory

- The local estimator now keeps the distance sums only for the units
  that are targets of a fit. Before, it kept the sums for all pairs of
  units, in each thread. For a panel with many untreated units, this
  uses much less memory. With `unit = 0`, the estimator keeps no
  distance sums. The estimates and the draws are the same as before.
- A bootstrap draw of the local estimator now uses the memory of its
  thread again. Before, each draw allocated new memory.
- The local estimator calculates time-decay weights once for each fit or
  cross-validation call and shares them across worker threads. It still
  uses direct exponential values to preserve zero weights after
  underflow.

### Bug fixes

- In
  [`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md),
  a treated cell that `target` removes is not in a group. Before, such
  cells made a group with no cells. That group had no estimate, and
  [`trop_stepdown()`](https://farach.github.io/fasttrop/dev/reference/trop_stepdown.md)
  then gave an error.
- The global estimator now finds the treated cells that the untreated
  cells do not identify. An example is a period with no untreated
  outcome. It does not estimate these cells, and it counts them in
  `n_skipped`. Before, it gave a value for such cells without a message.
  This also applies to each bootstrap draw.
- [`trop_stepdown()`](https://farach.github.io/fasttrop/dev/reference/trop_stepdown.md)
  and
  [`trop_contrast()`](https://farach.github.io/fasttrop/dev/reference/trop_contrast.md)
  now make sure that draw b of each object uses the same units. If each
  object has a different name for each unit, they compare the units.
  Before, they compared only the row numbers. Thus, two fits with
  different orders of the units gave wrong joint p-values without a
  message.
- If only some objects have valid unit names, draw b of all objects must
  have the same row numbers, and the functions give a warning. A valid
  name is not `NA`, and each unit has a different name. If no object has
  unit names, the functions compare the row numbers without a warning.
  The order of the objects does not change the result.
- A bootstrap draw of the global estimator now uses the same treated
  units as the fit. A treated unit must have a treated cell with an
  outcome. Before, a unit with `W = 1` but no treated outcome changed
  the weights of each draw, also in version 0.3.0. Thus, a draw with the
  rows of the data gave a different estimate.
- The global placebo cross-validation now uses the placebo sets that it
  draws. Before, with `placebo_size` more than 1, the C code read the
  units of the sets in the wrong order. Then a set sometimes had the
  same unit two times. This also occurred in version 0.3.0.
- In the global placebo cross-validation, a placebo unit is now a
  treated unit only if it has an outcome in the held-out periods. The
  fit on the data uses the same rule. Before, a placebo unit without
  such an outcome changed the weights. This also occurred in version
  0.3.0.
- The mean of very large effects is now finite. The RMSE of the global
  placebo cross-validation is also finite for very large placebo
  effects. Before, the sums were sometimes infinite.

## fasttrop 0.3.0

This version adds tools for real studies with many treated cells, many
groups, and many tests. The default of each new argument gives the same
result as version 0.2.0.

### Effects by group

- The new function
  [`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
  gives the mean effect of groups of treated cells. The argument `by`
  selects the groups: `"event_time"`, `"cohort"`, `"time"`, `"unit"`,
  `"overall"`, or a matrix with one group number for each cell. It
  returns the estimates, the standard errors, the intervals, and a
  simultaneous (sup-t) band for all groups.
- The new methods [`print()`](https://rdrr.io/r/base/print.html) and
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) work
  for the result of
  [`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md).
- [`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
  uses the bootstrap rows of the fit. Thus, the draws of all groups come
  from the same resamples. For the group `"overall"`, the draws are the
  same as the draws of the fit.

### Many tests

- The new function
  [`trop_boot_rows()`](https://farach.github.io/fasttrop/dev/reference/trop_boot_rows.md)
  makes the bootstrap rows once. Give the rows to the argument
  `boot_rows` of
  [`trop()`](https://farach.github.io/fasttrop/dev/reference/trop.md)
  and
  [`trop_matrix()`](https://farach.github.io/fasttrop/dev/reference/trop_matrix.md)
  to use the same resamples for many fits.
- The new function
  [`trop_stepdown()`](https://farach.github.io/fasttrop/dev/reference/trop_stepdown.md)
  adjusts p-values with the stepdown method of Romano and Wolf (2005).
  It accepts fits or the results of
  [`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md).
- The new argument `strata` resamples the units inside groups. The new
  argument `resample = "controls"` of
  [`trop_boot_rows()`](https://farach.github.io/fasttrop/dev/reference/trop_boot_rows.md)
  resamples only the untreated units.

### Target cells

- The new argument `target` of
  [`trop()`](https://farach.github.io/fasttrop/dev/reference/trop.md)
  and
  [`trop_matrix()`](https://farach.github.io/fasttrop/dev/reference/trop_matrix.md)
  keeps treated cells out of the estimate. A cell outside of the target
  stays in the panel, but the estimate does not use it. The fit counts
  these cells in `n_excluded_cells`. A target works with the local
  method only.

### Tuning

- The new function
  [`trop_grid_scaled()`](https://farach.github.io/fasttrop/dev/reference/trop_grid_scaled.md)
  puts the tuning grid on the scale of the outcome. The setting
  `grid = "auto"` in
  [`trop()`](https://farach.github.io/fasttrop/dev/reference/trop.md)
  and
  [`trop_matrix()`](https://farach.github.io/fasttrop/dev/reference/trop_matrix.md)
  uses it with the default grid.
- Cross-validation now gives a warning message when it chooses a value
  at the edge of the grid. The result `cv$boundary` names these values.
- The new argument `demean = TRUE` subtracts the mean of each unit
  before the fit.

### Records

- A fit now stores the version of fasttrop, and the commit for an
  installation from GitHub, in `fit$package`.
  [`summary()`](https://rdrr.io/r/base/summary.html) prints them.
- A fit now stores the panel in `fit$panel` and the bootstrap rows in
  `fit$boot$rows`. A fit from an older version does not have them, so
  [`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
  cannot use such a fit.
- [`print()`](https://rdrr.io/r/base/print.html) shows the number of
  treated cells that are outside of the target.

### Fixes

- Time weights now use direct exponential values, with zero after
  underflow. This corrects the identifiability test for distant cells in
  long panels. The correction applies to local estimation,
  cross-validation, and bootstrap draws.

## fasttrop 0.2.0

### Covariates

- [`trop()`](https://farach.github.io/fasttrop/dev/reference/trop.md)
  has the new argument `covariates`, and
  [`trop_matrix()`](https://farach.github.io/fasttrop/dev/reference/trop_matrix.md)
  has the new argument `X`. They add the term (X\_{it}’) of Eq. 13 in
  Section 6.2 of the paper.
- The new argument `covariate_method` selects how to calculate (). With
  `"joint"` (the default), each weighted fit calculates () together with
  the other parts of the model. With `"residualize"`, one TWFE
  regression on the untreated cells calculates () first.
- The global method can also use covariates. This is an extension of
  fasttrop. Section 6.2 of the paper adds covariates to the local
  method. The Python package from the authors does not have covariates.
- The result has the new element `covariates` with the coefficients, the
  method, and the names of the covariates that the fit used.
- The fixed effects absorb a covariate that does not change in time or
  does not change between units. The function gives a warning message
  for such a covariate.

### Validation

- New tests compare the results with covariates with two references. The
  script `data-raw/oracle_covariates.py` adds the covariate term to the
  code of the authors and also solves the problem with a second method.
- The new script `inst/validation/covariates.R` runs a simulation with a
  known effect and a covariate that is different for the treated units.
- The new scripts in `inst/validation/stata` compare fasttrop with the
  Stata package `trop`. They only call that package.
- The new script `inst/bench/covariate_timings.R` measures the time cost
  of covariates.
- The new article “Use covariates” explains the two procedures and the
  results.

## fasttrop 0.1.0

This is the first version of the package.

### Estimator

- The package calculates the Triply Robust Panel (TROP) estimator of
  Athey, Imbens, Qu, and Viviano (2026).
- The local method (`method = "local"`) is the estimator of the paper
  for each treated cell. The global method (`method = "global"`) is the
  block estimator of the Python package from the authors.
- Leave-one-out cross-validation or placebo cross-validation selects the
  tuning parameters.
- The unit bootstrap of Algorithm 3 gives standard errors. The default
  confidence interval is a normal interval. A percentile interval is
  also available.

### Speed

- The model fits run in C with OpenMP and with the BLAS and LAPACK
  libraries of R. The number of threads does not change the results.
- On Windows, the C code tells Windows not to use power throttling on
  its threads while it runs. Power throttling can make a long
  calculation in an R session slower. To keep the usual Windows policy,
  use `trop_control(throttle = TRUE)`.
- The function
  [`trop_threads()`](https://farach.github.io/fasttrop/dev/reference/trop_threads.md)
  gives at most 2 threads when `R CMD check` sets the environment
  variable `_R_CHECK_LIMIT_CORES_`.

### Documentation

- The package has a website with articles in plain words:
  <https://farach.github.io/fasttrop/>.
- The vignette “Get started with fasttrop” shows a first analysis step
  by step.
- `citation("fasttrop")` gives the references for the paper and the
  package.

### Validation

- The documents use the name “TWFE imputation” for the special case
  `lambda = c(time = 0, unit = 0, nn = Inf)`. This method fits a two-way
  fixed effects model to the untreated cells only. In a staggered
  design, it is different from a conventional TWFE regression.
- Two new tests compare TWFE imputation with a conventional TWFE
  regression. The test suite has 478 expectations.
- The new script `inst/validation/staggered.R` runs simulations with a
  staggered design and a known effect. It compares a conventional TWFE
  regression, TWFE imputation, and the local method of TROP. The folder
  `inst/validation` has the saved results.
- The article “How we checked fasttrop” has the results of the new
  simulations. The article “What TROP can and cannot do” has the limits.
