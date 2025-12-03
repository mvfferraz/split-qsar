import logging
import sys

def configure_logging(level=logging.INFO):
    """
    Configure global logging for the SPLIT-QSAR package.

    Parameters
    ----------
    level : int
        Logging level (default: logging.INFO)
    """

    # Avoid adding multiple handlers if already configured
    if len(logging.getLogger().handlers) > 0:
        return

    formatter = logging.Formatter(
        fmt="[%(asctime)s] [%(levelname)s] %(name)s: %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S"
    )

    handler = logging.StreamHandler(sys.stdout)
    handler.setFormatter(formatter)

    root_logger = logging.getLogger()
    root_logger.setLevel(level)
    root_logger.addHandler(handler)