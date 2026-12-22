"""History-free Entrez paging.

NCBI's usual pattern (`usehistory=y` -> WebEnv/QueryKey -> efetch by retstart) needs server-side history, which some
networks/proxies block and which expires. This module provides an equivalent that needs only plain ESearch and
EFetch-by-UID:

1. `list_uids(...)` obtains every UID matching a query. ESearch can return only ~10,000 UIDs per query, so large result
   sets are split recursively by publication date ([PDAT]) into slices that each fit the window. Slices are disjoint,
   so the union is complete; the total is checked against the un-sliced ESearch count and any mismatch is reported.
   A single day holding more records than the window cannot be split by date: this raises `EntrezWindowError`
   rather than silently truncating.
2. UIDs are sorted ascending, so a retstart offset means the same thing on resume (new records have larger UIDs).
3. `encode_token` / `decode_token` carry (db, term) inside the checkpointed "web_env" string, so an interrupted search
   can rebuild its UID list after a restart without any server-side state.
"""

from __future__ import annotations

import base64
import json
import logging
import xml.etree.ElementTree as ET
from datetime import date, timedelta
from typing import Any, Callable

log = logging.getLogger("WGSDataPipeline")

TOKEN_PREFIX = "UIDLIST:"
WINDOW = 9999            # ESearch will not return UIDs beyond ~10,000 per query
EARLIEST = date(2000, 1, 1)


class EntrezWindowError(RuntimeError):
    """A single date slice still exceeds the ESearch window."""


def encode_token(db: str, term: str) -> str:
    raw = json.dumps({"db": db, "term": term}).encode()
    return TOKEN_PREFIX + base64.urlsafe_b64encode(raw).decode()


def is_token(value: str) -> bool:
    return str(value).startswith(TOKEN_PREFIX)


def decode_token(token: str) -> tuple[str, str]:
    data = json.loads(base64.urlsafe_b64decode(token[len(TOKEN_PREFIX):]))
    return data["db"], data["term"]


Getter = Callable[[str, dict[str, Any]], Any]


def _esearch(get: Getter, url: str, base: dict[str, Any], db: str, term: str, retmax: int) -> tuple[int, list[str]]:
    params = dict(base, db=db, term=term, retmax=retmax)
    root = ET.fromstring(get(url, params).text)
    err = root.findtext("ERROR")
    if err:
        raise RuntimeError(f"NCBI ESearch error for db={db}: {err}")
    ids = [n.text.strip() for n in root.findall("./IdList/Id") if n.text and n.text.strip()]
    return int(root.findtext("Count", "0")), ids


def _slice_term(term: str, lo: date, hi: date) -> str:
    return f"({term}) AND {lo:%Y/%m/%d}:{hi:%Y/%m/%d}[PDAT]"


def list_uids(
    get: Getter,
    esearch_url: str,
    db: str,
    term: str,
    *,
    base_params: dict[str, Any] | None = None,
    window: int = WINDOW,
    today: date | None = None,
) -> tuple[int, list[str]]:
    """Return (reported_count, sorted UID list) for `term`, without Entrez history."""
    base = dict(base_params or {})
    total, ids = _esearch(get, esearch_url, base, db, term, window)
    if total <= window:
        return total, sorted(set(ids), key=int)
    log.info("Entrez %s query has %d records (> %d window); splitting by publication date.", db, total, window)
    end = today or date.today() + timedelta(days=1)
    collected: set[str] = set()
    pending: list[tuple[date, date]] = [(EARLIEST, end)]
    while pending:
        lo, hi = pending.pop()
        count, ids = _esearch(get, esearch_url, base, db, _slice_term(term, lo, hi), window)
        if count == 0:
            continue
        if count <= window:
            collected.update(ids)
            continue
        if lo == hi:
            raise EntrezWindowError(
                f"{count} {db} records share the single publication date {lo}; ESearch cannot page past {window}. "
                "Enable Entrez history (search.ncbi_history: true) or narrow the query."
            )
        mid = lo + (hi - lo) // 2
        pending.extend([(mid + timedelta(days=1), hi), (lo, mid)])
    if len(collected) != total:
        # Records can be added while paging; a deficit would mean a lost slice, so say so loudly either way.
        log.warning("Entrez slice union has %d UIDs but the query reported %d (records may have changed during paging).",
                    len(collected), total)
    return total, sorted(collected, key=int)
