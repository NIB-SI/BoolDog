======================
Miscellaneous settings
======================

Adjust logging level
====================

By default, BoolDog only shows warnings and errors.
To see more or fewer messages, change the logging level:

.. code-block:: python

    import booldog
    booldog.set_log_level("INFO")   # or "DEBUG", "WARNING", "ERROR"

``"DEBUG"`` includes the node events in a continuous simulation.

BoolDog uses the ``booldog`` logger of the `logging module <https://docs.python.org/3/library/logging.html>`_ from the Python standard library, so it can also be configured from there.

Messages of py4cytoscape
========================

When py4cytoscape is installed, importing BoolDog hides its console output: progress messages in notebooks, and the text of errors, which are still raised.
Everything is still written to its log file, ``logs/py4cytoscape.log`` in the working directory.
To show the output again, e.g. when debugging:

.. code-block:: python

    from booldog.io.cytoscape import silence_py4cytoscape
    silence_py4cytoscape(False)
