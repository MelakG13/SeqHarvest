"""Tolerant date handling: partial dates become intervals, never guessed day values."""

from __future__ import annotations

import calendar
import re
from datetime import date

_FULL = re.compile(r"^(\d{4})-(\d{1,2})-(\d{1,2})")
_YM = re.compile(r"^(\d{4})-(\d{1,2})$")
_Y = re.compile(r"^(\d{4})$")
_MISSING = {"", "unknown", "missing", "not collected", "not provided", "not applicable", "na", "n/a", "none"}


def _single(text: str) -> tuple[date, date] | None:
    text = text.strip()
    try:
        if m := _FULL.match(text):
            d = date(int(m[1]), int(m[2]), int(m[3]))
            return d, d
        if m := _YM.match(text):
            y, mo = int(m[1]), int(m[2])
            return date(y, mo, 1), date(y, mo, calendar.monthrange(y, mo)[1])
        if m := _Y.match(text):
            y = int(m[1])
            return date(y, 1, 1), date(y, 12, 31)
    except ValueError:
        return None
    return None


def parse_date_interval(value: object) -> tuple[date, date] | None:
    """Parse 2019 / 2019-05 / 2019-05-03 / 2019-05-03T10:00 / 2019-05/2019-07 into [lo, hi]."""
    if value is None:
        return None
    text = str(value).strip()
    if text.casefold() in _MISSING:
        return None
    if "/" in text:
        first, _, last = text.partition("/")
        a, b = _single(first), _single(last)
        return (a[0], b[1]) if a and b and a[0] <= b[1] else None
    return _single(text)


def to_date(value: object, end: bool = False) -> date | None:
    interval = parse_date_interval(value)
    if interval is None:
        return None
    return interval[1] if end else interval[0]


def in_interval(value: object, start: object, end: object, missing: str = "exclude") -> bool:
    """True if the (possibly partial) date overlaps [start, end]. No bounds -> always True."""
    lo, hi = to_date(start), to_date(end, end=True)
    if lo is None and hi is None:
        return True
    interval = parse_date_interval(value)
    if interval is None:
        return str(missing).lower() == "include"
    if lo is not None and interval[1] < lo:
        return False
    if hi is not None and interval[0] > hi:
        return False
    return True
