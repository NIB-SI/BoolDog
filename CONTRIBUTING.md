# Contributing to BoolDog


## Code style
Python formatter:
https://github.com/google/yapf

Configuration: .style.yapf


## Lint
Pylint

Configuration: .pylintrc


## Tutorials
The output that is saved in the tutorial notebooks is shown in the documentation.
Run the tutorials again if a change affects their output, and before a release.

The advanced tutorial needs a running [Cytoscape](https://cytoscape.org) (3.10 or later).
CI skips the cells that use it (marked `# ci-skip:`), so those are only tested here.

1. Install BoolDog with the extras, and Jupyter:

   ```bash
   uv sync --all-extras
   uv pip install nbclient ipykernel
   ```

2. Start Cytoscape.
   It brings its window to the front for many operations.
   On Linux, you can run it in [Xephyr](https://freedesktop.org/wiki/Software/Xephyr/), a display inside a window, so that it does not take the focus:

   ```bash
   Xephyr :2 -screen 1600x1000 -resizeable &
   cd /path/to/Cytoscape && DISPLAY=:2 bash -c 'sleep infinity | ./cytoscape.sh' &
   ```

   `sleep infinity |` keeps the console input of Cytoscape open.
   Without it, Cytoscape shuts down right away when it is started in the background.

3. Run the notebooks in place:

   ```bash
   uv run --no-sync tutorials/run-tutorials.sh
   ```

4. Check the changes in the output before committing, e.g. for errors, warnings and paths on your computer.
   Keep the saved animation in the advanced tutorial (the output of `Image(gif)`): its network was laid out by hand, and a new run replaces it with an automatic layout.


## Releasing
Releases are made by the [Release workflow](.github/workflows/release-and-publish.yml) on GitHub.
Don't change the version in `pyproject.toml` by hand, the workflow does that.

1. Check that the tests on `main` pass on Linux and Windows.
   The Release workflow only runs the tests again on Linux with Python 3.12, not the tutorials.

2. On GitHub, go to *Actions* > *Release* > *Run workflow*, keep the branch on `main`, and choose which part of the version to increase (`patch`, `minor` or `major`).
   Or, from the command line:

   ```bash
   gh workflow run release-and-publish.yml --ref main -f bump=minor
   ```

   If the tests pass, the workflow:
   - increases the version in `pyproject.toml`, and commits and tags this on `main` (the tag is the version without a "v", e.g. `0.3.0`)
   - creates a GitHub release, with notes generated from the merged pull requests
   - builds the package and publishes it to [PyPI](https://pypi.org/project/BoolDog/)

   A version on PyPI can't be replaced.
   To correct a mistake, make a new `patch` release.

3. Run the *Build and Deploy Documentation* workflow, so that the documentation shows the new version.
   The commit made by the Release workflow doesn't start it.

   ```bash
   gh workflow run deploy-docs.yml --ref main
   ```

4. Edit the notes of the GitHub release if the generated ones don't say enough.

5. Run `git pull` on your local `main` to get the new version and tag.
