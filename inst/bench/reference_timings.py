"""Times of the Python TROP packages.

This script measures the same calculations as inst/bench/reference_timings.R,
on the same panels and with the same fixed tuning parameters. Give diff-diff
more iterations to reach its default tolerance. The script measures:

* diff-diff (in Python only, without the Rust extension): the local ATT, the
  global ATT, and one calculation of the leave-one-out criterion Q(lambda) for
  all untreated cells.
* trop (the package of the authors of the paper): the global ATT with CVXPY.

Usage, in the package folder, with the saved panels:
    python inst/bench/reference_timings.py <path-to-TROP-Estimator> <path-to-diff-diff>
"""
import os
import statistics
import sys
import time
import warnings

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[name] = "1"

import numpy as np
import pandas as pd

TROP_SRC, DIFFDIFF_SRC = sys.argv[1], sys.argv[2]
sys.path.insert(0, TROP_SRC + "/src")
sys.path.insert(0, DIFFDIFF_SRC)

import trop  # noqa: E402
from diff_diff import HAS_RUST_BACKEND, TROP  # noqa: E402

if HAS_RUST_BACKEND:
    raise RuntimeError("Use the Python source checkout without the Rust extension.")
warnings.filterwarnings("error", message=".*did not converge.*")

BENCH = "inst/bench"
LAM = (0.3, 0.8, 0.5)  # (time, unit, nn)
REPS = 3


def measure(fn, reps=REPS):
    expected = fn()
    times = []
    for _ in range(reps):
        t0 = time.perf_counter()
        val = fn()
        times.append(time.perf_counter() - t0)
        if not np.isfinite(val) or not np.isclose(val, expected, rtol=1e-10, atol=1e-12):
            raise ValueError("Nonfinite or inconsistent reference estimate")
    return statistics.median(times), expected


rows = []
for panel in ["panel_20x15", "panel_40x20"]:
    df = pd.read_csv(f"{BENCH}/{panel}.csv")
    units = sorted(df["unit"].unique())
    times = sorted(df["time"].unique())
    Y = df.pivot(index="time", columns="unit", values="y").reindex(index=times, columns=units).values
    D = df.pivot(index="time", columns="unit", values="d").reindex(index=times, columns=units)
    D = D.fillna(0).astype(int).values
    T, N = Y.shape
    treated = [i for i in range(N) if D[:, i].sum() > 0]
    k = int(D[:, treated[0]].sum())
    lt, lu, ln = LAM

    est = TROP(method="local", max_iter=5000)
    s, v = measure(lambda: est._fit_with_fixed_lambda(df, "y", "d", "unit", "time", LAM))
    rows.append(dict(panel=panel, task="local ATT, fixed lambda", implementation="diff-diff (Python)",
                     seconds=s, value=v))

    g = TROP(method="global", max_iter=5000)
    s, v = measure(lambda: g._fit_global_with_fixed_lambda(df, "y", "d", "unit", "time", LAM, k))
    rows.append(dict(panel=panel, task="global ATT, fixed lambda", implementation="diff-diff (Python)",
                     seconds=s, value=v))

    s, v = measure(lambda: trop.TROP_TWFE_average(Y.T, D.T, treated, lu, lt, ln, treated_periods=k))
    rows.append(dict(panel=panel, task="global ATT, fixed lambda",
                     implementation="trop (authors, Python/CVXPY)", seconds=s, value=v))

    if panel == "panel_20x15":
        control_mask = D == 0
        control_unit_idx = np.where(~np.any(D == 1, axis=0))[0]
        s, v = measure(lambda: est._loocv_score_obs_specific(Y, D, control_mask, control_unit_idx,
                                                             lt, lu, ln, N, T))
        rows.append(dict(panel=panel, task="LOOCV Q(lambda), all untreated cells",
                         implementation="diff-diff (Python)", seconds=s, value=v))
    print(panel, "done", flush=True)

pd.DataFrame(rows).to_csv(f"{BENCH}/reference-timings-python.csv", index=False, lineterminator="\n")
print(pd.DataFrame(rows).to_string())
