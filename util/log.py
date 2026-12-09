"""Logging setup shared by the pipeline scripts: stdout plus logs/<name>.log, with timestamps."""
import logging
import sys
from pathlib import Path

LOG_FOLDER = 'logs'


def setup_logging(name: str) -> None:
    """Send every logger's INFO+ records to stdout and append them to logs/<name>.log."""
    Path(LOG_FOLDER).mkdir(exist_ok=True)
    handlers = [logging.StreamHandler(sys.stdout), logging.FileHandler(f'{LOG_FOLDER}/{name}.log')]
    logging.basicConfig(level=logging.INFO, format='%(asctime)s %(levelname)s %(name)s: %(message)s', handlers=handlers, force=True)
