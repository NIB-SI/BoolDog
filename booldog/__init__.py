# Copyright (C) 2020-2026 National Institute of Biology, Slovenia
# Author: Carissa Bleker
# Contact: carissa.bleker@nib.si
"""`booldog`: A Python package for analyses of Boolean and semi-quantitative Boolean networks.

This top-level package module re-exports the public API (`BoolDogModel`,
`BooleanStateSpace`), exposes the installed package version as
`__version__` (via `booldog.utils.misc.get_pkg_version`), and
`set_log_level`, to choose which log messages are shown.
"""

import sys
import logging
import warnings

# pyboolnet configures the root logger when it is imported, to write all INFO
# messages (of any package) to stdout. Undo that, so that logging is left to
# the user.
_root = logging.getLogger()
_root_config = (_root.handlers[:], _root.level)

# pyboolnet also warns on import if Graphviz or ImageMagick are not installed.
# Those are only needed for some plots, which raise an error without them.
def _not_a_missing_executable(record):
    return "not found in system PATH" not in record.msg


_helpers_logger = logging.getLogger("pyboolnet.helpers")
_helpers_logger.addFilter(_not_a_missing_executable)

# pyboolnet has an invalid escape sequence in a docstring, which shows a
# harmless SyntaxWarning the first time it is imported. Remove this once it is
# fixed in pyboolnet: https://github.com/hklarner/pyboolnet/issues/125
with warnings.catch_warnings():
    warnings.filterwarnings("ignore", message=".*invalid escape sequence",
                            category=SyntaxWarning)
    import pyboolnet.interaction_graphs

_helpers_logger.removeFilter(_not_a_missing_executable)
_root.handlers[:] = _root_config[0]
_root.setLevel(_root_config[1])

from booldog.utils.misc import get_pkg_version
from booldog.utils.logger import set_log_level
from booldog.network import BoolDogModel
from booldog.simulation_result import BooleanStateSpace

assert sys.version_info >= (3, 12)

__version__ = get_pkg_version()

logger = logging.getLogger(__name__)
