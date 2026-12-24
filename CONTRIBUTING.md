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
