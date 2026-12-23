# Performance characterisation of BoolDog

This benchmarks BoolDog runtime (model load and instantiation, Boolean simulation, continuous/ODE simulation)  across (i) overall network size (**node count**) and (ii) regulatory **in-degree**. 


- **Node count:** models sampled across a wide size
  range (4-853 nodes) from
  [biodivine-boolean-models](https://github.com/sybila/biodivine-boolean-models),
  a curated repository of real-world Boolean network models. Note that
  `n_nodes` here (and in `results/nodecount.tsv`) is `variables + inputs`
  from biodivine's own `models/summary.csv` -- BoolDog counts all nodes
  uniformly (input/free nodes get a trivial self-referencing rule), while
  biodivine tracks them as a separate `inputs` count alongside `variables`.
- **In-degree:** a controlled synthetic single node with increasing
  in-degree, reproducing the exact clause pattern from a known pyboolnet
  performance issue
  ([hklarner/pyboolnet#122](https://github.com/hklarner/pyboolnet/issues/122)).

### Results

![BoolDog runtime scaling: network size and in-degree](results/figures/scaling.png)

Runtime is driven far more by a single node's in-degree
than by total node count. A network can have hundreds of nodes and stay
fast if every node's in-degree stays low (~10 or under); a handful of
high-in-degree nodes can make an otherwise-small network intractable.
Boolean simulation from a fixed initial state stays negligible regardless
of either axis; continuous simulation scales with node count *and*, like
model load, with in-degree.

Detailed results are in the results folder. 

## Usage

### Test models

`biodivine-boolean-models`'s model files are fetched on demand (into
`data/`, gitignored) rather than committed to this repository. Only
`benchmark.py run` (or `python -c "from models import fetch_all; fetch_all()"`)
downloads them, resolving `main` to a concrete commit SHA at fetch time so
every file in one run comes from the same snapshot; the resolved commit
is recorded in `data/biodivine_commit.txt` and copied into
`results/biodivine_commit.txt` alongside the BoolDog commit
(`results/booldog_commit.txt`) used for that run, so results stay
traceable even though the fetch itself always tracks upstream rather than
pinning a commit in this file.

### Running

```bash
cd benchmarks
python benchmark.py run    # fetch models, run both sweeps -> results/*.tsv
python benchmark.py plot   # -> results/figures/scaling.png
python benchmark.py all    # both, in order
```

Each data point runs as its own subprocess with a wall-clock timeout
(`TIMEOUT_S` in `benchmark.py`, currently 180s), so one pathologically
slow high-in-degree model doesn't block the rest of the sweep. The
in-degree sweep stops early on the first timeout, since each step is a
strictly higher in-degree and so at least as slow; the node-count sweep
runs every model regardless, since it deliberately mixes low- and
high-in-degree models at similar sizes (a timeout there says nothing
about later, differently-shaped models). Timeouts are recorded (`error`
column), not silently dropped.

Plotting requires `seaborn`/`matplotlib`/`pandas`, which aren't core
BoolDog dependencies (`pip install seaborn` if missing).

## Files

- `benchmark.py`: the main CLI: runs both sweeps and/or produces the plot.
- `models.py`: the curated real-model list, the synthetic in-degree
  generator, and the model-fetching logic.
- `bench_worker.py`: benchmarks a single bnet model (read from stdin);
  run as a subprocess so `benchmark.py` can bound it with a timeout.
- `results/` — TSVs, commit-provenance files, and `figures/scaling.png`
  (committed); `data/` (fetched model files, gitignored).

## Accuracy and `max_step`

**In short:** the default `max_step` of 0.01 is accurate for life-times (`tau`) of 0.1 and longer.
Larger steps are faster, and accurate as long as `max_step` is at most about a tenth of the shortest `tau` in the model.
Do not remove the limit (`max_step=numpy.inf`) without also using a stricter `rtol`, especially for models that oscillate.

### Background

`continuous_simulation` solves the ODE system with `scipy.integrate.solve_ivp` [1], by default with the `RK45` method, the Runge-Kutta pair of orders 5 and 4 of Dormand and Prince [2].
Two things limit its step size:

- **The tolerances:** in each step, the solver estimates the error by comparing the results of the two orders, and reduces the step if the estimate is above `atol + rtol * abs(y)`.
  The defaults are `rtol=1e-3` and `atol=1e-6` [3].
- **`max_step`:** the solver never takes a larger step than this, however small the estimated error is.
  In SciPy there is no limit by default [3]; in BoolDog the default is 0.01.

The tolerances apply to the *local* error, made in a single step, and not to the *global* error, the difference from the exact solution after many steps.
How local errors add up depends on the model [4]:

- **A model that settles** forgets them: curves that start close together end in the same steady state.
- **A model that oscillates** does not: a small error in the period shifts the timing of the curve a little in every cycle, and these shifts add up.
  The shape of the cycle can be correct while the value at a given time is wrong.

Steep Hill functions make this harder.
In the (normalised) Hill cube transforms [5, 6], a large Hill coefficient `n` turns the response of a node into a switch, so that its rate of change varies quickly over a short time.
The time scale of the changes is set by the life-time `tau`, so what matters is the size of the steps relative to `tau`.

### Method

`max_step_accuracy.py` runs two 9-node models of ABA signalling, one that oscillates and one that settles, with the `normalisedhillcube` transform and `k` = 0.5.
An input is switched on at `t` = 20, and the simulation ends at `t` = 120.
Each run is compared to a reference, calculated with a method of higher order (`DOP853` [4]) and much stricter tolerances (`rtol=1e-10`, `atol=1e-12`).
The error is the largest difference from the reference, over all nodes and time points after the input is switched on.

### Results

![Accuracy of continuous simulations](results/figures/max_step_accuracy.png)

*Oscillating model, `n` = 6.
(a) The same simulation with two values of `max_step`: the shape is the same, but the timing is not.
(b) Largest error, by `max_step` relative to `tau`.
(c) Error at the end of the simulation, and number of times the ODE system is evaluated.
Drawn with `python plot_max_step_accuracy.py`.*

**Effect of `max_step`**, with `tau` = 1 and the default tolerances.
Largest error over three levels of the second input, and `n` = 3 and 6 (`results/max_step_accuracy.tsv`; for 0.01 and 0.001 only one level and `n` = 6, `results/max_step_accuracy_fine.tsv`):

| `max_step` | Oscillating model | Settling model |
|---|---|---|
| none (`inf`) | 7.0e-02 | 1.7e-02 |
| 0.1 | 1.2e-05 | 1.2e-05 |
| 0.05 | 4.1e-07 | 2.3e-07 |
| 0.01 | 6.6e-07 | 1.6e-08 |
| 0.001 | 6.6e-07 | 1.6e-08 |

Without a limit, the solver takes steps that are too large for an oscillating model.
Halving `max_step` from 0.1 to 0.05 reduces the error about 30 times, as expected for a method of order 5 (2^5 = 32).
Below 0.05 the error no longer decreases, because what is left is mostly the interpolation error of the comparison itself.

**Effect of `tau`**, for the oscillating model with `n` = 6 and all life-times at 0.1 (`results/max_step_accuracy_tau.tsv`):

| `max_step` | `max_step` / `tau` | Error | Amplitude | Period |
|---|---|---|---|---|
| reference |  |  | 0.8481 | 0.65563 |
| none (`inf`) |  | 6.2e-01 | 0.9057 | 0.65651 |
| 0.1 | 1 | 7.7e-01 | 0.8498 | 0.65692 |
| 0.05 | 0.5 | 4.2e-01 | 0.8489 | 0.65613 |
| 0.01 | 0.1 | 2.6e-05 | 0.8481 | 0.65563 |

With `max_step` = 0.05, the amplitude and the period are both within 0.1% of the reference, but after about 150 cycles the timing has shifted so much that the values are wrong by up to 0.4.
With large steps, the end state or the values at given times should therefore not be used, even if the oscillation looks right.
The settling model still reaches the correct steady state in all these runs.

**Effect of `rtol`**, for the oscillating model with `n` = 6 and no `max_step` (`results/max_step_accuracy_rtol.tsv`):

| `rtol` | Error, `tau` = 1 | Error, `tau` = 0.1 |
|---|---|---|
| 1e-3 (default) | 7.0e-02 | 6.2e-01 |
| 1e-4 | 5.4e-03 | 5.1e-02 |
| 1e-6 | 8.6e-05 | 4.9e-04 |
| 1e-8 | 4.6e-06 | 5.1e-06 |

Stricter tolerances are an alternative to a small `max_step`, and adapt to the model: small steps are only used where they are needed.
They can be set through the `solver` argument:

```python
from functools import partial
import numpy as np
from scipy.integrate import solve_ivp

model.continuous_simulation(
    solver=partial(solve_ivp, rtol=1e-8, atol=1e-11), max_step=np.inf)
```

The number of time points in the result is then also lower, so plots can look less smooth.

**Choice of method**, for the oscillating model with `n` = 6 and `tau` = 1 (`results/max_step_accuracy_method.tsv`).
`DOP853` is a method of order 8, which evaluates the ODE system about 12 times per step, against 6 times for `RK45`.
The error is that at the end of the simulation, because `DOP853` takes such long steps that interpolating between them would add to the error at other times:

| Settings | `RK45` error | `RK45` evaluations | `DOP853` error | `DOP853` evaluations |
|---|---|---|---|---|
| `rtol=1e-3`, `max_step=0.01` (default) | 1.5e-09 | 72,024 | 1.5e-09 | 144,051 |
| `rtol=1e-3`, `max_step=0.1` | 2.2e-06 | 7,236 | 6.0e-09 | 14,475 |
| `rtol=1e-3`, no limit | 6.8e-02 | 2,340 | 2.2e-03 | 2,919 |
| `rtol=1e-6`, no limit | 4.6e-05 | 6,270 | 2.1e-07 | 6,279 |
| `rtol=1e-8`, no limit | 4.2e-07 | 12,222 | 3.5e-07 | 11,631 |

- **With a small `max_step`**, both methods take the same number of steps, so `DOP853` costs twice as much, and is not more accurate at the default.
- **Without a limit**, `DOP853` is more accurate for the same cost at `rtol` of 1e-3 and 1e-6, but returns few time points, so that plots look coarse and peaks can be missed.
- **Stricter tolerances** matter more than the method: with `RK45`, `rtol=1e-8` needs about 6 times fewer evaluations than the default settings.
- Both are explicit methods, and are slow for *stiff* models, in which some nodes are much faster than others.
  For those, use `LSODA`, `BDF` or `Radau` [3], in the same way as above.

### Similar analyses

- **Städter et al. (2021)** [7] compared solvers, algorithms and tolerances for 142 published models of biological systems.
  They advise against tolerances looser than 1e-6, and find 1e-8 to 1e-14 reasonable for most models, with `atol` stricter than `rtol`.
  Most of the models were stiff, and they suggest the BDF or LSODA algorithms as a default.
  They used other solver packages (CVODES and ODEPACK), and kinetic models rather than models derived from Boolean networks.
- **Creswell et al. (2024)** [8] show that insufficiently accurate solutions distort parameter inference.
  With adaptive steps and loose tolerances, the likelihood surface becomes jagged, and fitting can get stuck in false optima.
- **SciMLBenchmarks** [9] compares many solvers, including `dopri5` (the same method as `RK45`) and `dop853`, with work-precision diagrams: plots of error against run time, similar to panel (c).

### Limitations

Only these two models, the `normalisedhillcube` transform and `n` up to 6 were tested, and not `squad`.
For other models, the simplest check is to repeat a simulation with half the `max_step`, and see if the results change.

### References

1. Virtanen P, Gommers R, Oliphant TE, et al. (2020). SciPy 1.0: fundamental algorithms for scientific computing in Python. *Nature Methods* 17, 261-272. https://doi.org/10.1038/s41592-019-0686-2
2. Dormand JR, Prince PJ (1980). A family of embedded Runge-Kutta formulae. *Journal of Computational and Applied Mathematics* 6(1), 19-26. https://doi.org/10.1016/0771-050X(80)90013-3
3. SciPy documentation, `scipy.integrate.solve_ivp`. https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_ivp.html
4. Hairer E, Nørsett SP, Wanner G (1993). *Solving Ordinary Differential Equations I: Nonstiff Problems*. 2nd ed. Springer. https://doi.org/10.1007/978-3-540-78862-1
5. Wittmann DM, Krumsiek J, Saez-Rodriguez J, Lauffenburger DA, Klamt S, Theis FJ (2009). Transforming Boolean models to continuous models: methodology and application to T-cell receptor signaling. *BMC Systems Biology* 3, 98. https://doi.org/10.1186/1752-0509-3-98
6. Krumsiek J, Pölsterl S, Wittmann DM, Theis FJ (2010). Odefy - From discrete to continuous models. *BMC Bioinformatics* 11, 233. https://doi.org/10.1186/1471-2105-11-233
7. Städter P, Schälte Y, Schmiester L, Hasenauer J, Stapor PL (2021). Benchmarking of numerical integration methods for ODE models of biological systems. *Scientific Reports* 11, 2696. https://doi.org/10.1038/s41598-021-82196-2
8. Creswell R, Shepherd KM, Lambert B, Mirams GR, Lei CL, Tavener S, Robinson M, Gavaghan DJ (2024). Understanding the impact of numerical solvers on inference for differential equation models. *Journal of The Royal Society Interface* 21(212). https://doi.org/10.1098/rsif.2023.0369
9. SciMLBenchmarks. https://docs.sciml.ai/SciMLBenchmarksOutput/stable/
