"""Taxonomy hierarchy for the organism check of expanded discovery.

A run whose taxon is a DESCENDANT of the queried taxon (a strain or subspecies of the queried species) is a match, not a
conflict. The hierarchy comes from NCBI Taxonomy (efetch, db=taxonomy: ``LineageEx`` of every requested TaxID) and is cached on
disk. When the hierarchy cannot be obtained (service unreachable, unknown or merged TaxID, no TaxID on the record) the
relationship stays ``None`` and the classifier reports ``taxonomy_relationship_unverified``; it never guesses a conflict.

    relationship(record_taxid, queried_taxids) ->
        "same"        the record's taxon is one of the queried taxa
        "descendant"  the record's taxon lies below a queried taxon
        "ancestor"    the record's taxon is broader than every queried taxon (e.g. the genus when the species was asked)
        "unrelated"   both lineages are known and neither contains the other
        None          cannot be decided from the hierarchy that is available
"""

from __future__ import annotations

import json
import logging
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any, Callable

log = logging.getLogger("UniversalRetrieval")

Fetch = Callable[[list[str]], dict[str, dict[str, Any]]]


class TaxonomyResolver:
    """`fetch(ids)` returns {taxid: {"name", "rank", "lineage": [ancestor taxids ... , own taxid]}} for the ids it can resolve
    and raises if the service cannot be queried. `names(list)` maps organism names to TaxIDs."""

    def __init__(self, fetch: Fetch | None = None, names: Callable[[list[str]], dict[str, int]] | None = None,
                 cache_path: str | Path | None = None, batch_size: int = 100):
        self.fetch, self._names, self.batch_size = fetch, names, int(batch_size)
        self.cache_path = Path(cache_path) if cache_path else None
        self.cache: dict[str, dict[str, Any]] = {}
        self.unresolved: dict[str, str] = {}              # taxid -> reason (this run only; never cached as 'absent')
        self.requests = 0
        if self.cache_path and self.cache_path.exists():
            try:
                self.cache = json.loads(self.cache_path.read_text())
            except (OSError, ValueError):
                self.cache = {}

    # ------------------------------------------------------------------ data
    def prefetch(self, taxids) -> None:
        todo = [t for t in dict.fromkeys(str(x).strip() for x in taxids if str(x).strip().isdigit())
                if t not in self.cache and t not in self.unresolved]
        if not todo:
            return
        if self.fetch is None:
            self.unresolved.update({t: "no taxonomy service configured" for t in todo})
            return
        for i in range(0, len(todo), self.batch_size):
            batch = todo[i:i + self.batch_size]
            try:
                self.requests += 1
                got = self.fetch(batch)
            except Exception as exc:  # noqa: BLE001 - recorded; relationship becomes 'unverified', never 'conflict'
                reason = f"{type(exc).__name__}: {exc}"[:200]
                self.unresolved.update({t: reason for t in batch})
                log.warning("taxonomy: could not resolve %d TaxID(s): %s", len(batch), reason)
                continue
            for t in batch:
                if t in got:
                    self.cache[t] = got[t]
                else:
                    self.unresolved[t] = "TaxID not returned by NCBI Taxonomy (unknown, deleted or merged)"
        self._save()

    def _save(self) -> None:
        if self.cache_path:
            try:
                self.cache_path.parent.mkdir(parents=True, exist_ok=True)
                self.cache_path.write_text(json.dumps(self.cache))
            except OSError:
                pass

    def lineage(self, taxid) -> list[str] | None:
        t = str(taxid).strip()
        if t not in self.cache:
            self.prefetch([t])
        entry = self.cache.get(t)
        return [str(x) for x in entry["lineage"]] if entry else None

    def name_of(self, taxid) -> str:
        return str((self.cache.get(str(taxid)) or {}).get("name", ""))

    def resolve_names(self, names: list[str]) -> dict[str, int]:
        if not names or self._names is None:
            return {}
        try:
            return dict(self._names(list(names)))
        except Exception as exc:  # noqa: BLE001
            log.warning("taxonomy: could not resolve organism names %s: %s", names, exc)
            return {}

    # ------------------------------------------------------------ relation
    def relationship(self, taxid, queried) -> str | None:
        t = str(taxid).strip()
        wanted = [str(q).strip() for q in queried if str(q).strip()]
        if not wanted or not t.isdigit():
            return None
        if t in wanted:
            return "same"
        mine = self.lineage(t)
        if mine is None:
            return None
        if any(w in mine for w in wanted):
            return "descendant"
        self.prefetch(wanted)
        theirs = [self.lineage(w) for w in wanted]
        if any(x and t in x for x in theirs):
            return "ancestor"
        if all(x is not None for x in theirs):
            return "unrelated"
        return None


# ---------------------------------------------------------------- NCBI
def ncbi_fetch(client) -> Fetch:
    """Fetch function backed by NCBI Taxonomy efetch through the pipeline's paced, retrying client."""
    from ..discovery import EUTILS_URL

    def fetch(ids: list[str]) -> dict[str, dict[str, Any]]:
        response = client._get(f"{EUTILS_URL}/efetch.fcgi", {"db": "taxonomy", "id": ",".join(ids), "retmode": "xml",
                                                             "email": client.email, "api_key": client.api_key})
        out: dict[str, dict[str, Any]] = {}
        for taxon in ET.fromstring(response.text).findall("Taxon"):
            own = (taxon.findtext("TaxId") or "").strip()
            if not own:
                continue
            lineage = [(n.findtext("TaxId") or "").strip() for n in taxon.findall("LineageEx/Taxon")] + [own]
            entry = {"name": taxon.findtext("ScientificName", ""), "rank": taxon.findtext("Rank", ""),
                     "lineage": [x for x in lineage if x]}
            out[own] = entry
            for aka in (taxon.findtext("AkaTaxIds") or "").split(","):    # merged TaxIDs resolve to the surviving taxon
                if aka.strip():
                    out[aka.strip()] = entry
        return out
    return fetch


def build_resolver(cfg: dict[str, Any], out: Path) -> TaxonomyResolver:
    """Resolver for the current run (NCBI Taxonomy, cached in <output>/database/taxonomy_cache.json)."""
    settings = cfg.get("taxonomy", {}) or {}
    cache = Path(out) / "database" / "taxonomy_cache.json"
    if str(settings.get("enabled", True)).lower() in ("false", "0", "off"):
        return TaxonomyResolver(None, None, cache)
    from ..discovery import SequenceRepositoryClient
    ncbi = cfg.get("ncbi", {}) or {}
    client = SequenceRepositoryClient(email=ncbi.get("email", ""), api_key=ncbi.get("api_key", ""),
                                      retries=int(ncbi.get("max_retries", 5)))
    return TaxonomyResolver(ncbi_fetch(client), client.resolve_taxids, cache)
