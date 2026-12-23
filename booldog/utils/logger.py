'''Logging of BoolDog.

BoolDog logs to the ``'booldog'`` logger of the standard `logging` module and,
as is usual for a library, does not configure it: Python then shows warnings
and errors, and nothing else.
'''
import logging


def set_log_level(level="INFO"):
    '''Choose which messages of BoolDog are shown.

    By default, only warnings and errors are.

    Parameters
    ----------
    level : str or int, default "INFO"
        The lowest level to show, e.g. ``"DEBUG"`` (which includes the events
        in a continuous simulation), ``"INFO"``, ``"WARNING"`` or ``"ERROR"``.

    Notes
    -----
    If logging is not configured yet (e.g. with `logging.basicConfig`), a
    handler that writes to the console is added to the ``'booldog'`` logger.
    If you use `logging.basicConfig`, call it before this function, or
    messages are shown twice. To handle the messages in another way, configure
    that logger directly.
    '''
    logger = logging.getLogger('booldog')
    logger.setLevel(level.upper() if isinstance(level, str) else level)

    # A NullHandler would hide warnings too, so there is none by default.
    if not logger.hasHandlers():
        handler = logging.StreamHandler()
        handler.setFormatter(logging.Formatter(
            '%(levelname)s %(name)s: %(message)s'))
        logger.addHandler(handler)
