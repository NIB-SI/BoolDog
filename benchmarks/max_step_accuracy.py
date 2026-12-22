'''Accuracy of continuous_simulation as a function of max_step (issue #44).

Compares runs with different `max_step` to a reference (DOP853, rtol 1e-10,
atol 1e-12), for two 9-node ABA signalling models: one that oscillates while
ABA is held on, and one that settles.

For the oscillating model, the amplitude and period of RD29 are measured over
the last TAIL time units. For the settling model, the end values are compared.
`max_dev` is the largest difference from the reference, over all nodes and the
whole run. Curves are compared on a fine grid, with cubic Hermite interpolation
(values and derivatives), so that the solver error is not mixed up with the
coarser output of larger steps.

Small steps are slow (0.001 takes minutes per run), so choose which to run:

    python max_step_accuracy.py                   # inf, 0.1 and 0.05
    python max_step_accuracy.py --max-steps 0.01 0.001 --basals 0.25 \\
        --hill-n 6 --out results/max_step_accuracy_fine.tsv
    python max_step_accuracy.py --max-steps inf 0.1 0.05 0.01 --tau 0.1 \\
        --basals 0.25 --hill-n 6 --out results/max_step_accuracy_tau.tsv
    python max_step_accuracy.py --max-steps inf --rtol 1e-4 1e-6 1e-8 \\
        --tau 1 0.1 --basals 0.25 --hill-n 6 \\
        --out results/max_step_accuracy_rtol.tsv
    python max_step_accuracy.py --max-steps inf 0.1 0.01 --rtol 1e-3 1e-6 1e-8 \\
        --method RK45 DOP853 --basals 0.25 --hill-n 6 \\
        --out results/max_step_accuracy_method.tsv
'''
import argparse
import csv
import functools
import itertools
import logging
import multiprocessing
import time
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline

import booldog

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "tests" / "data"

MODELS = {"oscillating": "aba_feedback_escape.bnet",
          "settling": "aba_no_feedback.bnet"}
BASALS = [1.0, 0.5, 0.25]
HILL_N = [3, 6]
T_ABA, T_MAX, TAIL = 20.0, 120.0, 50.0
REFERENCE = functools.partial(solve_ivp, method="DOP853", rtol=1e-10,
                              atol=1e-12)
# (run with max_step=0.05 * tau, only to keep its interpolation error small)
GRID = np.arange(T_ABA, T_MAX, 0.002)


def run(case):
    '''Simulate one case; returns the case, run time, number of
    evaluations of the ODE system, curves on GRID and index of RD29.'''
    name, basal, n, tau, method, rtol, max_step = case
    logging.getLogger("booldog").setLevel(logging.WARNING)
    model = booldog.BoolDogModel.from_bnet(str(DATA / MODELS[name]))
    if max_step == "reference":
        solver, max_step = REFERENCE, 0.05 * tau
    else:
        # the default atol is also 1e-3 times the default rtol
        solver = functools.partial(solve_ivp, method=method, rtol=rtol,
                                   atol=rtol * 1e-3)

    n_evaluations = 0

    def counting_solver(**kwargs):
        nonlocal n_evaluations
        segment = solver(**kwargs)
        n_evaluations += segment.nfev
        return segment

    start = time.perf_counter()
    result = model.continuous_simulation(
        node_events=[
            {"time": 0, "node": "PP2C_basal", "value": basal,
             "duration": T_MAX},
            {"time": T_ABA, "node": "ABA", "value": 1,
             "duration": T_MAX - T_ABA}],
        t_max=T_MAX,
        initial_state={"default": 0, "PP2C_basal": basal, "PP2C_p": basal,
                       "PP2C": basal},
        transform="normalisedhillcube", tau=tau, n=n, k=0.5,
        solver=counting_solver, max_step=max_step)
    seconds = time.perf_counter() - start

    # From the ABA event on; the nodes held at the end are held throughout.
    first = np.flatnonzero(result.t == T_ABA)[-1]
    t, y = result.t[first:], result.y[first:]
    dydt = np.array([result.ode_system.dxdt(0, state.copy()) for state in y])
    curves = CubicHermiteSpline(t, y, dydt)(GRID)
    return case, seconds, n_evaluations, curves, model.index["RD29"]


def cycle(y):
    '''Amplitude (max - min) and mean period of the tail of one curve.'''
    tail = GRID >= T_MAX - TAIL
    t, y = GRID[tail], y[tail]
    centred = y - (y.max() + y.min()) / 2
    up = np.flatnonzero((centred[:-1] < 0) & (centred[1:] >= 0))
    if np.ptp(y) < 1e-3 or len(up) < 2:
        return np.ptp(y), np.nan
    crossings = t[up] - centred[up] * (t[up + 1] - t[up]) / (
        centred[up + 1] - centred[up])
    return np.ptp(y), np.diff(crossings).mean()


def main():
    '''Run all cases in parallel and write the table.'''
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int,
                        default=max(1, multiprocessing.cpu_count() // 2))
    parser.add_argument("--max-steps", type=float, nargs="+",
                        default=[np.inf, 0.1, 0.05])
    parser.add_argument("--basals", type=float, nargs="+", default=BASALS)
    parser.add_argument("--hill-n", type=float, nargs="+", default=HILL_N)
    parser.add_argument("--tau", type=float, nargs="+", default=[1.0])
    parser.add_argument("--rtol", type=float, nargs="+", default=[1e-3])
    parser.add_argument("--method", nargs="+", default=["RK45"])
    parser.add_argument("--out", type=Path,
                        default=HERE / "results" / "max_step_accuracy.tsv")
    args = parser.parse_args()

    groups = list(itertools.product(MODELS, args.basals, args.hill_n,
                                    args.tau))
    # the reference does not depend on method and rtol
    solvers = [(None, None, "reference")] + list(
        itertools.product(args.method, args.rtol, args.max_steps))
    # slowest first, so that the long runs don't end up last on one worker
    cases = [(*group, *solver) for solver in reversed(solvers)
             for group in groups]
    with multiprocessing.Pool(args.workers) as pool:
        done = {case: rest for case, *rest in
                pool.imap_unordered(run, cases, chunksize=1)}

    rows = []
    for group in groups:
        reference = done[(*group, None, None, "reference")][2]
        for method, rtol, max_step in solvers:
            seconds, n_evaluations, curves, i = done[
                (*group, method, rtol, max_step)]
            amplitude, period = cycle(curves[:, i])
            error = np.abs(curves - reference)
            rows.append({
                **dict(zip(("model", "basal", "n", "tau"), group)),
                "method": method or "",
                "rtol": "" if rtol is None else f"{rtol:g}",
                "max_step": max_step,
                "RD29_amplitude": f"{amplitude:.6f}",
                "RD29_period": f"{period:.5f}",
                "RD29_end": f"{curves[-1, i]:.6f}",
                "max_dev": f"{error.max():.1e}",
                "max_dev_end": f"{error[-1].max():.1e}",
                "evaluations": n_evaluations,
                "seconds": f"{seconds:.2f}"})
    with open(args.out, "w", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, rows[0], delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(args.out.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
