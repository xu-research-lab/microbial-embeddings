from logging import getLogger

logger = getLogger(__name__)


def set_log_level(level):
    """Set the logging level for membed.

    See Python logging levels:
    https://docs.python.org/3/library/logging.html#logging-levels

    Parameters
    ----------
    level : int or str
        Numeric level (e.g. 10 for debug, 20 for info, 30 for warning) or
        level name string passed to :meth:`logging.Logger.setLevel`.
    """
    pkg_logger = getLogger(__package__)
    pkg_logger.setLevel(level.upper() if isinstance(level, str) else level)
