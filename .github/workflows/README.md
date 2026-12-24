# CI

`tests.yml` runs on push to `main` and on pull requests, but only when a
change touches dependencies (`pyproject.toml`), `booldog/`, `tutorials/`,
`tests/`, or the workflow/scripts themselves — see the `paths:` filter in
the workflow for the exact list. Two jobs, each matrixed across
`{ubuntu, macos, windows}-latest` x Python `{3.12, 3.13}`:

- **test**: installs `.[networks,sbml,biomodels,test]` and runs
  `python -m unittest discover .` in `tests/`.
- **tutorials**: matrixed additionally over `notebook: [tutorial-basic,
  tutorial-advanced]`. Every notebook is treated the same way: strip any
  `# ci-skip: ...` cells and inject a BioModels-cassette setup cell if
  needed (see below), then execute the result headlessly with
  `jupyter execute`.

The Python/OS matrix is limited to 3.12/3.13 because those are the versions
with full prebuilt-wheel coverage (no compiler toolchain needed) for every
dependency across all three OSes, including `igraph==0.11.9`, which is pinned
exactly due to an upstream GraphML edge-id regression in `igraph>=1.0.0`
(see `booldog/io/interaction_networks.py`). Extend the matrix once newer
Python versions have equivalent wheel coverage.

macOS legs of both jobs are `continue-on-error: true`. GitHub's
`macos-latest` runners are Apple Silicon, and pyboolnet ships Intel-only
binaries. The runners have Rosetta 2, so models load
([NIB-SI/BoolDog#6](https://github.com/NIB-SI/BoolDog/issues/6)), but
`steady_states()` fails: pyboolnet pipes `gringo` into `clasp`, and `clasp`
reports `parse error in line 0: bad input stream`. The tests that call
`steady_states()` and the basic tutorial therefore fail on macOS. It stays in
the matrix for visibility, but doesn't block the pipeline.

macOS jobs can also be cancelled after about 15 minutes without having
started ("The job was not acquired by Runner"). GitHub then had no macOS
runner available, and it says nothing about the code.

## Skipping cells that need external/interactive tools

Some notebook cells can't run in a headless CI runner — e.g.
`tutorial-advanced.ipynb` drives a live Cytoscape Desktop instance via
`py4cytoscape`, which isn't available in CI. Mark such cells by making
`# ci-skip: <reason>` the first line of the cell's source. CI strips any
matching cell (`.github/scripts/strip_ci_skip_cells.py`) before execution;
the tracked notebook itself is untouched, so it still renders normally in
Jupyter, GitHub, and the docs build.

## Caching live BioModels API calls

`tutorial-advanced.ipynb` calls `booldog.io.biomodels.fetch_model_info`/
`fetch_model`, which hit the live BioModels API — unreliable from CI
runner IPs (same issue `tests/test_biomodels.py` has). Rather than adding
a `vcrpy` dependency to the tracked, user-facing notebook,
`strip_ci_skip_cells.py` detects any notebook that imports
`booldog.io.biomodels` and prepends a hidden setup cell (only to the
throwaway CI copy) that monkey-patches those two functions with VCR
cassette replay before the notebook's own imports run. Cassettes live in
`tests/cassettes/` alongside `test_biomodels.py`'s, prefixed
`notebook_*.yaml`. Record/refresh them the same way: run the (stripped)
notebook once with real network access, without `CI=true` set.

## Adding a new tutorial notebook

Add its basename (without `.ipynb`) to the `notebook` matrix list in
`tests.yml`. It'll automatically go through the same strip-then-execute
pipeline as the existing tutorials.

## Reproducing locally

```bash
pip install .[networks,sbml,biomodels,test] nbclient ipykernel

# tests
cd tests && python -m unittest discover .

# tutorials
python .github/scripts/strip_ci_skip_cells.py \
    tutorials/tutorial-basic.ipynb tutorials/.ci-tutorial-basic.ipynb
cd tutorials && jupyter execute --kernel_name=python3 --timeout=300 .ci-tutorial-basic.ipynb
```
