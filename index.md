# fasttrop

Estimate the effect of a policy or other treatment in panel data with
the Triply Robust Panel (TROP) estimator. Check which units contribute,
compare assumptions and share the results with reproducible R code.

New here? [TROP in plain
words](https://farach.github.io/fasttrop/articles/the-big-idea.md) What
the method does and why its authors made it.

Ready to try it? [Get
started](https://farach.github.io/fasttrop/articles/fasttrop.md) Install
the package and make your first estimate.

Want the evidence? [How we checked
fasttrop](https://farach.github.io/fasttrop/articles/validation.md)
Agreement with other packages, tests, and simulations.

## Who counts in a rollout?

In a [simulated
rollout](https://farach.github.io/fasttrop/articles/study-workflow.md),
the average effect rises from one fewer order to four more when six
stores leave the sample. Compare cohorts, the same stores over time and
the number of observations in one chart. Then check the estimates
against [three public
datasets](https://farach.github.io/fasttrop/articles/empirical.md). For
automated analysis, read the [agent
guide](https://github.com/farach/fasttrop/blob/main/inst/agents/guide.md).

## What fasttrop does

Some units get a treatment, for example a new law, and other units do
not. fasttrop estimates how the treatment changed an outcome of the
treated units. For each treated unit and period, it calculates the
outcome without the treatment from the untreated data. Three ideas
control this calculation:

- Units with a similar history get more weight.
- Periods near the treated period get more weight.
- A model finds patterns that all units share over time.

The data select how much each idea counts. fasttrop then averages the
effects of all treated cells. This average is the average treatment
effect on the treated (ATT). The standard error and the confidence
interval show how uncertain the estimate is.

**Fast** The C solver can run independent fits across threads. [See the
benchmarks](https://farach.github.io/fasttrop/articles/speed.md) for the
settings and timings.

**Checked** On four test panels, the local ATTs of fasttrop and
`diff-diff` differed by at most 4e-8. The gap to the authors’ package is
up to 2.5e-5, the same as the gap between the two Python packages.

**Three designs** The local method can calculate results for block,
staggered, and general designs. The triple robustness proof is only for
a block design.

**Covariates** Both methods can use covariates, the term of Section 6.2
of the paper. Refer to the article [Use
covariates](https://farach.github.io/fasttrop/articles/covariates.md).

## Know the limits

- The triple robustness result has a proof only for a block design.
- The bootstrap interval is reliable only with many treated units.
  fasttrop gives a warning message below five treated units.
- The global method works only for a block design.
- With covariates, the weights do not remove a bias from a wrong
  covariate coefficient.
- In our simulations with larger trends for the treated units, TROP
  reduced the bias, but some bias stayed. In a staggered design, the
  bias was 20% smaller than the bias of TWFE imputation.
- Our simulations with a staggered design have 60 units, four cohorts,
  and one tuning grid. We did not compare TROP with other modern
  estimators on real data.
- fasttrop follows arXiv version 3 of the paper. A line-by-line check
  against the journal version is not complete.

The article [What TROP can and cannot
do](https://farach.github.io/fasttrop/articles/limits.md) explains each
limit.

## Install the package

fasttrop is not on CRAN at this time. To install the package from
GitHub, do these steps:

1.  Make sure that you have a C compiler. On Windows, Rtools has the
    compiler.
2.  If you do not have the `remotes` package, install it.
3.  Run this R code:

``` r

remotes::install_github("farach/fasttrop")
```

## A first example

``` r

library(fasttrop)

# A practice panel: 8 of 40 units get the treatment in the last 5 periods.
panel <- trop_simulate(n_units = 40, n_periods = 20, n_treated = 8, n_post = 5,
                       seed = 1)

fit <- trop(panel, outcome = "y", treatment = "d", unit = "unit", time = "time",
            cv_cells = 200, n_boot = 200, seed = 1)
summary(fit)
```

The article [Get
started](https://farach.github.io/fasttrop/articles/fasttrop.md)
explains each step and the output.

## After your first fit

- To see how the effect changes after treatment starts, use [Effects by
  group and many
  tests](https://farach.github.io/fasttrop/articles/event-studies.md).
  The example shows how to read the band for all event times.
- For a study with start dates, many groups, and a long bootstrap, use
  [Plan, run, and examine a large
  study](https://farach.github.io/fasttrop/articles/large-studies.md).
  It shows how to count the cells before you see the results.
- If the fit reports a value at the edge of the grid, use [Choose a
  tuning
  grid](https://farach.github.io/fasttrop/articles/tuning-grid.md). It
  shows how to change the grid when you change the units of the outcome.

## Who made what

The TROP method is from Susan Athey, Guido Imbens, Zhaonan Qu, and
Davide Viviano (2026). fasttrop is an independent R package by Alex
Farach. The authors of the method did not write this package. If you use
fasttrop, cite the paper. The [citation
page](https://farach.github.io/fasttrop/authors.html#citation) gives the
references.
