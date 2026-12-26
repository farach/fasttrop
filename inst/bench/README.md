# Benchmarks

The scripts compare the R and C paths, time other TROP implementations
on the same panels and measure the cost of covariates. Run them from a
source checkout. The tarball that `R CMD build` makes omits the panel
CSV files.

## R and C with the same C core

The C program `trop_driver.c` contains `src/trop_core.c` and `src/trop_os.c`.
It runs the same sequence of C calculations as the R function `trop_run()`:
the tuning search, the estimate, and the bootstrap. The script
`run_benchmark.R` compiles the program with the compiler, flags, BLAS, and
LAPACK of R. The flags are `R CMD config CFLAGS` and `-DNDEBUG`, as in
`R CMD INSTALL`.

The script makes one plan in R and writes it to a binary file. The plan
contains the panel, the sampled cells, the placebo sets, and the bootstrap
rows. In each round, the script runs three paths on this plan in a random
sequence:

- The C program
- The R function `trop_run()`, which starts the C calculations for a prepared
  plan
- The R function `trop_matrix()`, which also examines the inputs and makes the
  random draws

The script makes sure that the C program and R give the same tuning
parameters, estimates, and bootstrap draws. It also makes sure that 1 thread
and 4 threads give the same results. The timer on Windows is
QueryPerformanceCounter, because `proc.time()` and the `omp_get_wtime()`
function of MinGW have a resolution of approximately one millisecond or worse.

To run the benchmark, use this command in the package folder:

```
Rscript inst/bench/run_benchmark.R [rounds] [threads] [inner]
```

The script writes these files:

- `results.csv`: the medians for each workload and number of threads
- `results-rounds.csv`: the times for each round
- `results-pooled.csv`: the geometric mean of the ratio of R time to C time
  for runs of one second or more, with a 95% interval

For the December 2026 measurements we used
`Rscript inst/bench/run_benchmark.R 3 1,4 1`. The shortest workload uses
25 repetitions per round. The other three use one. The driver checks
the selected penalties, estimates, bootstrap effects and observed means
against R before timing each workload. It also checks agreement across
thread counts. A mismatch stops the script.

### Windows power throttling

Windows can use power throttling (EcoQoS) on a process that runs in the
background for a long time. Power throttling makes the process slower. An R
session with a long calculation can be such a process. A short C program
usually stops before Windows starts power throttling. Thus, the threads of
fasttrop tell Windows not to use power throttling while the C code runs.

When the C code stops, Windows controls the threads again. With
`trop_control(throttle = TRUE)`, Windows uses its usual policy. This option
does not change the results. On other operating systems, it has no effect.

## Comparison with the other implementations

### December 2026 update

Takuma Iwasaki [reported the change to a compiled solver](https://github.com/farach/fasttrop/issues/11).
The original comparison used an earlier R solver and timed a single
cfcompare fit against the fastest of several fasttrop matrix calls.
The new comparison gives both R packages the same long data frame and
times the full `trop()` call. Each package gets one warm-up, followed by
five timed calls in rotating order. The CSV files report median seconds.

Both panels are the original saved CSVs. The settings are time decay 0.3,
unit decay 0.8 and nuclear-norm penalty 0.5. We disabled standard errors and
used the default solver tolerance in each package. The local comparison
uses cfcompare's `convention = "paper"` for a separate fit per cell.
The global comparison uses `"python"` to match the time center of the
authors' block estimator. Both conventions apply the supplied penalty
without a floor. The development build of cfcompare also fixes an issue
with extreme time decay. These two panels use moderate decay.

| Task | Panel | fasttrop 0.4.0 | fasttrop 0.5.0 | cfcompare 0.2.2 | cfcompare 0.2.2.9000 |
|---|---|---:|---:|---:|---:|
| Local ATT | 20 x 15 | 49.2 ms | 25.9 ms | 36.2 ms | 34.3 ms |
| Local ATT | 40 x 20 | 305.6 ms | 146.2 ms | 180.9 ms | 182.9 ms |
| Global ATT | 20 x 15 | 8.66 ms | 2.36 ms | 5.28 ms | 4.31 ms |
| Global ATT | 40 x 20 | 12.81 ms | 4.44 ms | 8.02 ms | 7.02 ms |
| Leave-one-out score, 284 cells | 20 x 15 | 753 ms | 443 ms | | |

These are one-thread results. The four ATTs differed by less than
`1e-12` between fasttrop versions and by at most `5.1e-7` between
fasttrop and cfcompare. We did not time a leave-one-out score in cfcompare.

### How to reproduce the comparison

We used Windows 11, R 4.6.1, GCC 14.3.0, R's reference BLAS and LAPACK,
and bench 1.1.4. Install fasttrop and cfcompare in two separate R libraries
with the following revisions. Install bench on both library paths or in
a shared library. Run each command in a fresh process with the appropriate
library first on `.libPaths()`.

| Run | fasttrop | cfcompare |
|---|---|---|
| baseline | [0.4.0](https://github.com/farach/fasttrop/tree/8704ee6418c36c40a8aae33ea5a331e83a9967b1) | [0.2.2](https://github.com/takuma1102/cfcompare/tree/5e21d46a9a8e0346958c709edfa470dbc3b26cd7) |
| current | [0.5.0](https://github.com/farach/fasttrop/tree/b96d47beb664189794b157ee3162d72d43f5acff) | [0.2.2.9000](https://github.com/takuma1102/cfcompare/tree/b31436db79c2b6e379a2f9a3b1939848c8a035cc) |

The Python environment used CPython 3.12.13, NumPy 2.5.5, pandas 3.1.2,
SciPy 1.18.1, CVXPY 1.9.4, Clarabel 0.11.1 and joblib 1.6.0. Supply
the source checkouts of [trop 0.1.11](https://github.com/zhaonanq/TROP-Estimator/tree/43738cdaa8eb8356566903bb010bbf6ce4cb31b9)
and [diff-diff 4.3.0](https://github.com/igerber/diff-diff/tree/51fce189500c6c6ff02a44f5cc067d7cd0d0488e).
The Python script runs without the optional Rust extension. It calls the
fixed-penalty routines directly and takes the median of three runs after
one warm-up. With diff-diff's default limit of 100 iterations, 36 of 284
leave-one-out fits did not converge. We set `max_iter=5000` and kept
`tol=1e-6`. Large differences in the interfaces and solver stopping rules
make these timings specific to the tested configurations.

```sh
Rscript inst/bench/reference_timings.R baseline
Rscript inst/bench/reference_timings.R current
python inst/bench/reference_timings.py <path-to-TROP-Estimator> <path-to-diff-diff>
Rscript inst/bench/reference_timings.R combine
```

The first three commands write `reference-timings-baseline.csv`,
`reference-timings-r.csv` and `reference-timings-python.csv`. The last
command writes `reference-timings.csv`. Each row gives elapsed time, the
estimate or score, the ratio to fasttrop 0.5.0 on one thread and the
absolute difference from that result. The script rejects missing or
duplicate results, nonfinite values, differences above `1e-4` in ATT or
`1e-2` in the summed score, and any change in the fasttrop result across
thread counts.

## The time cost of covariates

The script `covariate_timings.R` fits panels of 100 x 30 and 400 x 50 with 0,
2, and 5 covariates. It uses fixed tuning parameters, no bootstrap, and 8
threads. The file `covariate-timings.csv` has the results. The column
`ratio_to_no_covariates` gives the time with covariates divided by the time
without covariates.

On the 100 x 30 panel the median global fit took 136 ms without
covariates and 233 ms with five, a 71% increase across three runs per
setting. On the 400 x 50 panel the local fits with covariates were
faster, but each setting ran only once. The timings vary with the panel
and solver iterations. These measurements cannot isolate the cost of
adding one covariate.

Run the benchmark from the package checkout.

```
Rscript inst/bench/covariate_timings.R 8 3
```

## Notes on the times

The times depend on the computer, the compiler, the BLAS library, and the
number of threads. Other work on the computer also changes the times.
The R comparisons used R's reference BLAS and LAPACK. Python used the
libraries supplied with its binary wheels.
