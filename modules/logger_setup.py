"""
logger_setup.py
---------------
Structured logging with rotating file handler, coloured console output,
and a per-run timestamped log file stored under logs/.
"""

from __future__ import annotations
import logging
import re
import sys
from datetime import datetime
from pathlib import Path

_COLOURS = {
    "DEBUG":    "\033[36m",
    "INFO":     "\033[32m",
    "WARNING":  "\033[33m",
    "ERROR":    "\033[31m",
    "CRITICAL": "\033[35m",
}
_RESET = "\033[0m"


_SECRET = re.compile(r"(?i)\b(api[_-]?key|apikey|token|access_token)=([^&\s'\"]+)")


def redact_secrets(text: str) -> str:
    """Mask credentials that appear in URLs (e.g. NCBI api_key=...) before they reach logs or reports."""
    return _SECRET.sub(lambda m: f"{m.group(1)}=***", text)


class RedactingFormatter(logging.Formatter):
    def format(self, record: logging.LogRecord) -> str:
        return redact_secrets(super().format(record))


class _ColouredFormatter(RedactingFormatter):
    def format(self, record: logging.LogRecord) -> str:
        colour = _COLOURS.get(record.levelname, "")
        record.levelname = f"{colour}{record.levelname:<8}{_RESET}"
        return super().format(record)


def setup_logging(
    log_dir: str | Path = "logs",
    level: int = logging.INFO,
    logger_name: str = "WGSDataPipeline",
) -> logging.Logger:
    log_path = Path(log_dir)
    log_path.mkdir(parents=True, exist_ok=True)

    logger = logging.getLogger(logger_name)
    for handler in list(logger.handlers):
        logger.removeHandler(handler)
        handler.close()

    logger.setLevel(logging.DEBUG)

    console = logging.StreamHandler(sys.stdout)
    console.setLevel(level)
    console.setFormatter(
        _ColouredFormatter(
            fmt="%(asctime)s %(levelname)s %(name)s │ %(message)s",
            datefmt="%H:%M:%S",
        )
    )
    logger.addHandler(console)

    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    log_file = log_path / f"pipeline_{timestamp}.log"
    fh = logging.FileHandler(log_file, encoding="utf-8")
    fh.setLevel(logging.DEBUG)
    fh.setFormatter(
        RedactingFormatter(
            fmt="%(asctime)s [%(levelname)-8s] %(name)s:%(lineno)d │ %(message)s",
            datefmt="%Y-%m-%d %H:%M:%S",
        )
    )
    logger.addHandler(fh)

    logger.info("Log file → %s", log_file)
    return logger


def get_logger(name: str = "WGSDataPipeline") -> logging.Logger:
    return logging.getLogger(name)
