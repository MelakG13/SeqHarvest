#!/usr/bin/env python3
"""Compatibility launcher for the configurable pipeline CLI.

Despite the historical filename, this entry point no longer fixes organism,
geography, platform, or layout. Pass the same options as to ``pipeline.py``.
"""

from __future__ import annotations

import sys

if __package__:
    from .pipeline import main
else:
    from pipeline import main


if __name__ == "__main__":
    sys.exit(main())
