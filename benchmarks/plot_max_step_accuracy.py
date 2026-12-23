'''Plot the results of max_step_accuracy.py -> results/figures/max_step_accuracy.png

usage: python plot_max_step_accuracy.py    (from benchmarks/)
'''
import csv
import multiprocessing
from pathlib import Path

import matplotlib
matplotlib.use("agg")
import matplotlib.pyplot as plt
import numpy as np

from max_step_accuracy import GRID, T_MAX, run

RESULTS = Path(__file__).resolve().parent / "results"
BLUE, ORANGE = "#257de0", "#f47230"
INK, GREY = "#191919", "#666666"
MODEL = {"model": "oscillating", "basal": 0.25, "n": 6}


def rows(name, **where):
    '''Rows of a results table for the oscillating model with n = 6.'''
    path = RESULTS / f"max_step_accuracy{name}.tsv"
    with open(path, encoding="utf-8") as table:
        found = list(csv.DictReader(table, delimiter="\t"))
    where = {**MODEL, **where}
    return [row for row in found
            if all(row[key] == value if isinstance(value, str)
                   else float(row[key]) == value
                   for key, value in where.items())]


def plot_timing(ax):
    '''The last cycles of RD29, with a small and a large max_step.'''
    cases = [("oscillating", 0.25, 6.0, 0.1, "RK45", 1e-3, max_step)
             for max_step in (0.01, 0.05)]
    with multiprocessing.Pool(2) as pool:
        curves = [result[3][:, result[4]] for result in pool.map(run, cases)]
    last = GRID >= T_MAX - 1.5
    for curve, colour, label in zip(
            curves, (BLUE, ORANGE), ("0.01 (default)", "0.05")):
        ax.plot(GRID[last], curve[last], color=colour, lw=2, label=label)
    ax.set(xlabel="time", ylabel="RD29", ylim=(0, 1.35),
           title="a  Right shape, wrong time\n(tau = 0.1, after 150 cycles)")
    ax.set_xticks([118.5, 119, 119.5, 120])
    ax.set_yticks([0, 0.5, 1])
    ax.legend(title="max_step", loc="upper center", ncols=2, frameon=False)


def plot_ratio(ax):
    '''Error against max_step relative to tau.'''
    tables = {"1": rows("", tau="1.0") + rows("_fine", tau="1.0"), "0.1": rows("_tau", tau="0.1")}
    for (tau, table), colour, marker in zip(tables.items(), (BLUE, ORANGE),
                                            ("o", "s")):
        points = sorted((float(row["max_step"]) / float(tau),
                         float(row["max_dev"])) for row in table
                        if row["max_step"] not in ("reference", "inf"))
        ax.plot(*zip(*points), color=colour, marker=marker, ms=8, lw=2,
                mec="white", label=tau)
        limit = [float(row["max_dev"]) for row in table
                 if row["max_step"] == "inf"]
        ax.plot([6], limit, color=colour, marker=marker, ms=8, mec="white",
                ls="none")
    ax.axvline(0.1, color=GREY, lw=1, ls=":")
    ax.text(0.09, 3e-1, "a tenth\nof tau", ha="right", va="center", color=GREY)
    ax.set(xscale="log", yscale="log", xlabel="max_step / tau",
           ylabel="largest error", ylim=(1e-7, 3),
           title="b  Steps should be small\nrelative to tau")
    ax.set_xticks([1e-3, 1e-2, 1e-1, 1, 6],
                  ["0.001", "0.01", "0.1", "1", "no\nlimit"])
    ax.minorticks_off()
    ax.legend(title="tau", loc="lower right", frameon=False)


def plot_method(ax):
    '''Error at the end against the number of evaluations.'''
    for method, colour, marker in (("RK45", BLUE, "o"),
                                   ("DOP853", ORANGE, "s")):
        table = rows("_method", method=method, max_step="inf")
        points = [(int(row["evaluations"]), float(row["max_dev_end"]))
                  for row in table]
        ax.plot(*zip(*points), color=colour, marker=marker, ms=8, lw=2,
                mec="white", label=f"{method}, no limit")
    default, = rows("_method", method="RK45", max_step="0.01", rtol="0.001")
    point = int(default["evaluations"]), float(default["max_dev_end"])
    ax.plot(*point, color=INK, marker="D", ms=8, mec="white", ls="none",
            label="RK45, max_step = 0.01\n(BoolDog default)")
    for row in rows("_method", method="RK45", max_step="inf"):
        ax.annotate(f"rtol {float(row['rtol']):.0e}".replace("e-0", "e-"),
                    (int(row["evaluations"]), float(row["max_dev_end"])),
                    xytext=(8, 4), textcoords="offset points", color=GREY)
    ax.set(xscale="log", yscale="log", ylim=(1e-10, 1e2), xlim=(1.5e3, 2e5),
           xlabel="evaluations of the ODE system (cost)",
           ylabel="error at the end",
           title="c  Stricter tolerances cost less\nthan small steps (tau = 1)")
    ax.legend(loc="upper right", frameon=False)


def main():
    '''Draw the three panels.'''
    plt.rcParams.update({
        "font.size": 9, "axes.titlesize": 10, "axes.titlelocation": "left",
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": GREY, "text.color": INK, "axes.labelcolor": INK,
        "xtick.color": GREY, "ytick.color": GREY})
    fig, axes = plt.subplots(1, 3, figsize=(12, 4.2), layout="constrained")
    plot_timing(axes[0])
    plot_ratio(axes[1])
    plot_method(axes[2])
    for ax in axes[1:]:
        ax.grid(color="0.92", lw=0.8)
        ax.set_axisbelow(True)
    fig.savefig(RESULTS / "figures" / "max_step_accuracy.png", dpi=150)


if __name__ == "__main__":
    main()
