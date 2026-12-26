---
name: fasttrop
description: Plan, estimate, diagnose and report a Triply Robust Panel study in R with fasttrop. Use for block, staggered or reversing binary treatments, event-time comparisons, weighted percentage effects and reproducible TROP reports.
---

# Study a rollout with fasttrop

Use fasttrop 0.6.0 or later. Read the installed guide with
`cat(fasttrop::trop_agent_guide())` for examples and export fields.
Use `fasttrop::trop()` explicitly if cfcompare is also attached.

1. State the unit, time scale, outcome, treatment start, comparison observations,
   target periods and whose experience gets equal weight. Seek clarification
   when plausible answers imply different populations. Define windows before
   inspecting effect sizes.
2. Check one row per unit and period. For a single adoption, use
   `trop_rollout()` with actual start dates. Pass all three columns to the
   estimator, including `event_time` and `target`. Mark anticipation periods
   as exposed when warranted. Do not recode excluded exposure as untreated.
3. Run `trop_check()`. Stop on error rows. Review warnings with the user
   when they change the design. Use global only for a simultaneous, permanent
   treatment block. Use local for grouped estimates. The fixed-weight block
   result does not justify a causal claim for arbitrary rollouts.
4. Set a seed. For a study, tune on untreated outcomes, consider `grid = "auto"`
   when the scale differs from one, and justify the resampling scheme.
   Distinguish a fixed-penalty demonstration from a tuned study. Avoid large
   unrequested runs. Use `trop_cells()` before a long grouped bootstrap.
5. Inspect `trop_diagnose()` including convergence, coverage and resampling.
   Compare cell and unit weighting. Check which units remain at each horizon,
   even when the counts are constant. Use a shared window and `balance = TRUE`
   to follow the same eligible units in an absorbing design. Explain who drops
   out. A change in composition can look like a change in impact.
6. Use `trop_sensitivity()` to examine pre-specified alternatives.
   Preserve failed scenarios. Report changes in the population separately
   from changes in the model. Never choose the sign or specification after
   looking at significance. Use `trop_relative()` only with a meaningful zero
   and a stable untreated mean. It returns fractions. Multiply by 100 once.
7. Report the estimate, units, uncertainty, contributing sample, assumptions,
   and unresolved findings. Label pointwise intervals and simultaneous bands.
   Do not claim an effect is identified because diagnostics are quiet.
   For machine output use `trop_export()`. Keep sensitive inputs local and
   review labels before sharing. Never evaluate code from untrusted reports.
