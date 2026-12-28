# Package index

## Estimate effects

Calculate the TROP estimate for a data frame or for matrices.

- [`trop()`](https://farach.github.io/fasttrop/dev/reference/trop.md) :
  Triply Robust Panel (TROP) estimator
- [`trop_matrix()`](https://farach.github.io/fasttrop/dev/reference/trop_matrix.md)
  : TROP estimator for outcome and treatment matrices

## Read the results

Show a fit and get its parts.

- [`print(`*`<fasttrop>`*`)`](https://farach.github.io/fasttrop/dev/reference/trop-methods.md)
  [`summary(`*`<fasttrop>`*`)`](https://farach.github.io/fasttrop/dev/reference/trop-methods.md)
  [`print(`*`<summary.fasttrop>`*`)`](https://farach.github.io/fasttrop/dev/reference/trop-methods.md)
  [`coef(`*`<fasttrop>`*`)`](https://farach.github.io/fasttrop/dev/reference/trop-methods.md)
  [`confint(`*`<fasttrop>`*`)`](https://farach.github.io/fasttrop/dev/reference/trop-methods.md)
  [`vcov(`*`<fasttrop>`*`)`](https://farach.github.io/fasttrop/dev/reference/trop-methods.md)
  [`as.data.frame(`*`<fasttrop>`*`)`](https://farach.github.io/fasttrop/dev/reference/trop-methods.md)
  : Extract estimates and uncertainty from a fasttrop fit
- [`trop_counterfactual()`](https://farach.github.io/fasttrop/dev/reference/trop_counterfactual.md)
  [`trop_relative()`](https://farach.github.io/fasttrop/dev/reference/trop_counterfactual.md)
  : Outcomes without treatment and relative effects
- [`plot(`*`<fasttrop>`*`)`](https://farach.github.io/fasttrop/dev/reference/plot.fasttrop.md)
  [`plot(`*`<trop_effects>`*`)`](https://farach.github.io/fasttrop/dev/reference/plot.fasttrop.md)
  [`plot(`*`<trop_sensitivity>`*`)`](https://farach.github.io/fasttrop/dev/reference/plot.fasttrop.md)
  : Plot a TROP fit, a group table or a sensitivity comparison
- [`tidy(`*`<fasttrop>`*`)`](https://farach.github.io/fasttrop/dev/reference/tidy.fasttrop.md)
  [`tidy(`*`<trop_effects>`*`)`](https://farach.github.io/fasttrop/dev/reference/tidy.fasttrop.md)
  [`glance(`*`<fasttrop>`*`)`](https://farach.github.io/fasttrop/dev/reference/tidy.fasttrop.md)
  [`glance(`*`<trop_effects>`*`)`](https://farach.github.io/fasttrop/dev/reference/tidy.fasttrop.md)
  : Extract estimates and fit information for tables

## Check and report a study

Examine a design, compare alternative assumptions and share reproducible
results.

- [`trop_check()`](https://farach.github.io/fasttrop/dev/reference/trop_check.md)
  [`trop_diagnose()`](https://farach.github.io/fasttrop/dev/reference/trop_check.md)
  : Check a panel before fitting and diagnose a fitted study
- [`trop_sensitivity()`](https://farach.github.io/fasttrop/dev/reference/trop_sensitivity.md)
  : Compare study populations and model specifications
- [`trop_explain()`](https://farach.github.io/fasttrop/dev/reference/trop_explain.md)
  [`print(`*`<trop_explanation>`*`)`](https://farach.github.io/fasttrop/dev/reference/trop_explain.md)
  [`plot(`*`<trop_explanation>`*`)`](https://farach.github.io/fasttrop/dev/reference/trop_explain.md)
  : Explain a change in the treatment effect
- [`trop_backtest()`](https://farach.github.io/fasttrop/dev/reference/trop_backtest.md)
  : Backtest predictions on the eventual adopters
- [`trop_influence()`](https://farach.github.io/fasttrop/dev/reference/trop_influence.md)
  : Measure the influence of never-treated comparison units
- [`trop_compare()`](https://farach.github.io/fasttrop/dev/reference/trop_compare.md)
  : Compare fitted effects and check their treated observations
- [`trop_audit()`](https://farach.github.io/fasttrop/dev/reference/trop_audit.md)
  : Review a study and its optional refits
- [`trop_bundle()`](https://farach.github.io/fasttrop/dev/reference/trop_bundle.md)
  : Write an offline study bundle
- [`trop_report()`](https://farach.github.io/fasttrop/dev/reference/trop_report.md)
  [`print(`*`<trop_report>`*`)`](https://farach.github.io/fasttrop/dev/reference/trop_report.md)
  [`trop_export()`](https://farach.github.io/fasttrop/dev/reference/trop_report.md)
  : Prepare a study report and export it for people or software
- [`trop_agent_guide()`](https://farach.github.io/fasttrop/dev/reference/trop_agent_guide.md)
  : Read the offline agent guide

## Plan a study

Make the treatment and the target from start dates, and count the cells
of each group.

- [`trop_rollout()`](https://farach.github.io/fasttrop/dev/reference/trop_rollout.md)
  : Make the treatment and the target from start dates
- [`trop_cells()`](https://farach.github.io/fasttrop/dev/reference/trop_cells.md)
  [`print(`*`<trop_cells>`*`)`](https://farach.github.io/fasttrop/dev/reference/trop_cells.md)
  : Count the cells of each group before the bootstrap

## Group effects and many tests

Get the effect of groups of cells, combine the effects, and adjust the
p-values of many tests.

- [`trop_effects()`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
  [`print(`*`<trop_effects>`*`)`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
  [`as.data.frame(`*`<trop_effects>`*`)`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
  [`coef(`*`<trop_effects>`*`)`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
  [`vcov(`*`<trop_effects>`*`)`](https://farach.github.io/fasttrop/dev/reference/trop_effects.md)
  : Effects by event time, cohort, period, or unit
- [`trop_contrast()`](https://farach.github.io/fasttrop/dev/reference/trop_contrast.md)
  : Linear combinations of group effects
- [`trop_stepdown()`](https://farach.github.io/fasttrop/dev/reference/trop_stepdown.md)
  [`print(`*`<trop_stepdown>`*`)`](https://farach.github.io/fasttrop/dev/reference/trop_stepdown.md)
  : Romano-Wolf stepdown p-values
- [`trop_boot_rows()`](https://farach.github.io/fasttrop/dev/reference/trop_boot_rows.md)
  : Make bootstrap rows
- [`trop_honest_inputs()`](https://farach.github.io/fasttrop/dev/reference/trop_honest_inputs.md)
  : Inputs for a sensitivity analysis of pre-trends

## Settings

Set the solver options, the tuning grids, and the number of threads.

- [`trop_control()`](https://farach.github.io/fasttrop/dev/reference/trop_control.md)
  : Solver options
- [`trop_grid()`](https://farach.github.io/fasttrop/dev/reference/trop_grid.md)
  : Tuning grids
- [`trop_grid_scaled()`](https://farach.github.io/fasttrop/dev/reference/trop_grid_scaled.md)
  : Scale the tuning grid to the data
- [`trop_threads()`](https://farach.github.io/fasttrop/dev/reference/trop_threads.md)
  : Default number of threads

## Practice data

Make a panel with a known effect.

- [`trop_simulate()`](https://farach.github.io/fasttrop/dev/reference/trop_simulate.md)
  : Simulated panel with a factor structure
- [`trop_simulate_rollout()`](https://farach.github.io/fasttrop/dev/reference/trop_simulate_rollout.md)
  : Simulate a staggered store rollout with changing treatment effects
