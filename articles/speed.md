# How fast is fasttrop?

Key points

- On a panel with 40 units and 20 periods, a local estimate took 146 ms
  on one thread with fasttrop 0.5.0 and 306 ms with version 0.4.0.
- With four threads the same estimate took 44 ms. The global estimate
  fits one model and gained little from more threads.
- These times use fixed tuning parameters. Tuning and the bootstrap
  usually account for most of the time in a study.

## Why speed matters

In the [example on the home
page](https://farach.github.io/fasttrop/index.md), the local estimator
fits a model for each of 40 treated cells. A bootstrap with 200 draws
can add 8,000 more fits. During tuning, each new combination of
penalties adds another 200 fits for the sampled untreated cells.

The solver spends much of its time shrinking the singular values of a
matrix. With `svd = "auto"`, fasttrop can use the eigenvectors of the
smaller cross-product matrix to compute the part that survives the
penalty. It falls back to a direct singular value decomposition when the
threshold is small relative to the matrix norm or a value is too close
to the cutoff. To compare the two calculations on your data, keep the
tuning parameters and seed fixed.

``` r

library(fasttrop)
d <- trop_simulate(20, 15, 4, 4, seed = 11)
estimate <- function(svd) {
  fit <- trop(d, "y", "d", "unit", "time", lambda = c(0.3, 0.8, 0.5),
              se = "none", control = trop_control(svd = svd, threads = 1))
  fit$estimate
}
abs(estimate("auto") - estimate("full"))
```

    ## [1] 1.121325e-14

## R implementations

Takuma Iwasaki [reported the new C++ solver in
cfcompare](https://github.com/farach/fasttrop/issues/11). We reran the
comparison on the two original panels with both versions of that solver.
We timed the complete
[`trop()`](https://farach.github.io/fasttrop/reference/trop.md) calls in
each R package, including data preparation. Each number is a median of
five runs after one warm-up. We used time decay 0.3, unit decay 0.8 and
a nuclear-norm penalty of 0.5, with no cross-validation or bootstrap.

![Dot plots show shorter times for fasttrop 0.5.0 than for 0.4.0 and
both cfcompare builds. Four threads reduce local fit times further. The
table below gives each
measurement.](speed_files/figure-html/speed-fig-1.png)

Median time per ATT in milliseconds on Windows. Each panel has its own
horizontal scale. All runs used one thread unless labeled otherwise.

| Task | Panel | fasttrop 0.4.0 | fasttrop 0.5.0 | fasttrop 0.5.0, 4 threads | cfcompare 0.2.2 | cfcompare 0.2.2.9000 |
|:---|:---|:---|:---|:---|:---|:---|
| Local ATT | 20 x 15 | 49.21 | 25.87 | 13.62 | 36.16 | 34.35 |
| Local ATT | 40 x 20 | 305.6 | 146.2 | 44.45 | 180.9 | 182.9 |
| Global ATT | 20 x 15 | 8.659 | 2.359 | 2.243 | 5.28 | 4.307 |
| Global ATT | 40 x 20 | 12.81 | 4.437 | 4.185 | 8.017 | 7.021 |

Median milliseconds per call {.table}

The local comparison uses `convention = "paper"` in cfcompare. For the
global block fit, `convention = "python"` gives both packages the same
time center. The largest absolute difference in ATT between fasttrop
0.5.0 and either cfcompare build was 5.05e-07. The two versions of
fasttrop agreed within `1e-12` on these panels.

## Python implementations

The authors’ Python package uses CVXPY for the global model. We ran
diff-diff from source in Python without its optional Rust extension. At
its default iteration limit, 36 of the 284 leave-one-out fits failed to
converge. We raised the limit to 5,000 and kept the default tolerance.
Each Python time is the median of three runs after one warm-up. The
Python code calls the fixed-penalty routines directly, so the interfaces
do different amounts of data preparation.

| Task | Panel | fasttrop 0.5.0, 1 thread | Authors’ trop 0.1.11 | diff-diff 4.3.0 |
|:---|:---|:---|:---|:---|
| Global ATT | 20 x 15 | 2.359 | 21.06 | 187.5 |
| Global ATT | 40 x 20 | 4.437 | 62.33 | 258.7 |
| Leave-one-out score | 20 x 15 | 443.1 |  | 24,910 |
| Local ATT | 20 x 15 | 25.87 |  | 1,424 |
| Local ATT | 40 x 20 | 146.2 |  | 11,920 |

Median milliseconds per call {.table}

A blank entry means we did not time that task. The largest difference in
ATT between fasttrop and the Python packages was less than `1e-5`. The
leave-one-out row measures one score for all 284 untreated cells. The
[benchmark
folder](https://github.com/farach/fasttrop/tree/main/inst/bench) lists
the exact source revisions and gives the estimates alongside the times.

## How much time does R add?

A standalone C program ran the same estimator with the same sampled
cells and bootstrap rows. The tuning parameters, estimates and draws
matched exactly. We compared elapsed times in rounds where the C program
ran for at least a second.

Across 12 pairs, the geometric mean of the R time divided by the C time
was 1.001, with a 95% interval of 0.977 to 1.025.

## More threads

The table gives the time of the full R call with one thread and with
four threads, for four workloads. The values are medians of three
rounds.

| Workload | 1 thread | 4 threads | Times faster |
|:---|---:|---:|---:|
| local, fixed lambda, no SE, 20x12 | 0.011 s | 0.004 s | 3.2 |
| local, fixed lambda + bootstrap (B=100), 30x20 | 6.4 s | 1.7 s | 3.8 |
| local, LOOCV (60 cells) + bootstrap (B=50), 30x20 | 2.2 s | 0.625 s | 3.5 |
| global, placebo CV (50 sets) + bootstrap (B=200), 50x30 | 3.4 s | 0.936 s | 3.7 |

With four threads, each workload was 3.2 to 3.8 times faster than with
one thread. The times have some noise, so a value above 4 is possible.

## How to make your runs faster

1.  Use more threads. The default is the number of physical cores. To
    set it, use `trop_control(threads = 8)`.
2.  Use a sample of cells for the leave-one-out criterion, for example
    `cv_cells = 200`. With `cv_cells = NULL`, the criterion uses all
    untreated cells. This uses all the data, but it takes more time.
3.  Use a smaller grid of tuning parameters with
    [`trop_grid()`](https://farach.github.io/fasttrop/reference/trop_grid.md).
4.  When you explore the data, use fewer bootstrap draws, or
    `se = "none"`. For the final result, use more draws.
5.  When you repeat an analysis with the same tuning parameters, set
    `lambda`. Then fasttrop does not run the cross-validation.
6.  To get many sets of groups, give them in one list to `by` of
    [`trop_effects()`](https://farach.github.io/fasttrop/reference/trop_effects.md).
    Then each draw calculates the estimator only one time.
7.  For a long bootstrap, use `checkpoint` and `progress` in
    [`trop_effects()`](https://farach.github.io/fasttrop/reference/trop_effects.md).
    Then a stop does not lose the draws that are done.

`summary(fit)` reports how much time the C code spent on tuning,
estimation and the bootstrap. Use these times to find the slow step.

The global method is also faster, because it calculates one fit for all
treated cells. But it is a different estimator, and it works only for a
block design. Do not select it only for speed.

## Windows power throttling

Windows can use power throttling on a process that runs in the
background for a long time. This can make a long calculation in R
slower. Thus, the threads of fasttrop tell Windows not to use power
throttling while the C code runs. When the C code stops, Windows
controls the threads again. To keep the usual Windows policy, use
`trop_control(throttle = TRUE)`. This option does not change the
results, and it has no effect on other operating systems.

## Your times can be different

The times on this page depend on the computer, the compiler, the BLAS
library, and the number of threads. Other work on the computer also
changes the times. The R benchmarks used R’s reference BLAS and LAPACK.
To measure the times on your own computer, use the scripts and panel
data in `inst/bench` in the GitHub repository.
