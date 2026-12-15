'''Import of optional dependencies.'''

import logging
from importlib import import_module
from importlib.util import find_spec

logger = logging.getLogger(__name__)


def import_optional(name):
    '''Import an optional dependency, if it is available.

    Parameters
    ----------
    name : str
        Name of the module, e.g. ``"igraph"`` or ``"PIL.Image"``.

    Returns
    -------
    module or None
        The imported module, or None if it is not installed, or is installed
        but cannot be imported. In the second case, a warning with the cause
        is logged.
    '''
    if find_spec(name.partition(".")[0]) is None:
        return None

    try:
        return import_module(name)
    except ImportError as e:
        logger.warning(
            "Optional dependency %s is installed, but could not be imported: %s",
            name, e)
        return None


def require_optional(name, extra=None, package=None):
    '''Import an optional dependency, or raise an error that says how to
    install it.

    Parameters
    ----------
    name : str
        Name of the module, e.g. ``"igraph"`` or ``"PIL.Image"``.
    extra : str, optional
        The BoolDog extra that installs the dependency, e.g. ``"networks"``.
    package : str, optional
        Name of the package, if it differs from the name of the module. Used
        in the error message, and to install it if there is no `extra`.

    Returns
    -------
    module
        The imported module.

    Raises
    ------
    ImportError
        If the dependency is not installed, or is installed but cannot be
        imported.
    '''
    package = package or name

    if find_spec(name.partition(".")[0]) is None:
        target = f"booldog[{extra}]" if extra else package
        raise ImportError(
            f"{package} is needed for this feature, but is not installed. "
            f"Install it with `pip install {target}`.")

    try:
        return import_module(name)
    except ImportError as e:
        raise ImportError(
            f"{package} is needed for this feature. It is installed, but "
            f"could not be imported: {e}") from e
