"""History-free Entrez paging: complete, deterministic, and loud about what it cannot do."""
import re
from datetime import date

import pytest

from modules import entrez_paging as ep
from modules.discovery import SequenceRepositoryClient


class FakeEntrez:
    """Records keyed by integer UID with a publication date; understands `A:B[PDAT]` slices and retmax."""

    def __init__(self, dated_uids):
        self.dated = dated_uids          # {uid: date}
        self.calls = []

    def __call__(self, url, params):
        self.calls.append(dict(params))
        term = params["term"]
        m = re.search(r"(\d{4})/(\d{2})/(\d{2}):(\d{4})/(\d{2})/(\d{2})\[PDAT\]", term)
        uids = sorted(self.dated)
        if m:
            lo, hi = date(*map(int, m.groups()[:3])), date(*map(int, m.groups()[3:]))
            uids = [u for u in uids if lo <= self.dated[u] <= hi]
        ids = uids[: int(params["retmax"])]
        body = f"<eSearchResult><Count>{len(uids)}</Count><IdList>{''.join(f'<Id>{u}</Id>' for u in ids)}</IdList></eSearchResult>"
        return type("R", (), {"text": body})()


def _uids(n, per_day=3, start=date(2021, 1, 1)):
    from datetime import timedelta
    return {1000 + i: start + timedelta(days=i // per_day) for i in range(n)}


def test_small_result_needs_one_request_and_is_sorted():
    fake = FakeEntrez(_uids(20))
    total, ids = ep.list_uids(fake, "u", "sra", "txid1[Organism]", window=50)
    assert total == 20 and ids == sorted(ids, key=int) and len(fake.calls) == 1


def test_large_result_is_split_by_date_and_complete_without_duplicates():
    fake = FakeEntrez(_uids(500))
    total, ids = ep.list_uids(fake, "u", "sra", "txid1[Organism]", window=40, today=date(2023, 1, 1))
    assert total == 500 and len(ids) == 500 and len(set(ids)) == 500
    assert ids == sorted(ids, key=int)


def test_single_day_over_the_window_fails_loudly_instead_of_truncating():
    fake = FakeEntrez(_uids(100, per_day=100))
    with pytest.raises(ep.EntrezWindowError, match="single publication date"):
        ep.list_uids(fake, "u", "sra", "x", window=40, today=date(2022, 1, 1))


def test_token_roundtrip_survives_checkpointing():
    token = ep.encode_token("biosample", 'txid470[Organism:exp] AND "x"[y]')
    assert ep.is_token(token) and ep.decode_token(token) == ("biosample", 'txid470[Organism:exp] AND "x"[y]')
    assert not ep.is_token("MCID_abc123")


def test_client_pages_by_uid_slice_and_rebuilds_list_after_restart():
    client = SequenceRepositoryClient()
    client.ncbi_history = "false"
    fake = FakeEntrez(_uids(30))
    fetched = []

    def fake_get(url, params):
        if "esearch" in url:
            return fake(url, params)
        fetched.append(params)
        return type("R", (), {"text": "Run\nSRR1\n"})()

    client._get = fake_get
    count, webenv, qk = client._entrez_search("sra", "txid1[Organism]")
    assert count == 30 and ep.is_token(webenv) and qk == "UIDLIST"
    client._entrez_fetch("sra", webenv, qk, 10, 5, rettype="runinfo", retmode="text")
    assert fetched[-1]["id"].split(",") == [str(u) for u in range(1010, 1015)]
    assert "WebEnv" not in fetched[-1] and "retstart" not in fetched[-1]
    client._uid_lists.clear()                      # simulate a restart: only the checkpointed token remains
    client._entrez_fetch("sra", webenv, qk, 0, 2, rettype="runinfo", retmode="text")
    assert fetched[-1]["id"] == "1000,1001"


def test_auto_mode_falls_back_when_history_is_forbidden():
    import requests
    client = SequenceRepositoryClient()
    client.ncbi_history = "auto"
    fake = FakeEntrez(_uids(8))

    def fake_get(url, params):
        if params.get("usehistory") == "y":
            err = requests.HTTPError("403 Forbidden"); err.response = None
            raise err
        return fake(url, params)

    client._get = fake_get
    count, webenv, _ = client._entrez_search("sra", "x")
    assert count == 8 and ep.is_token(webenv)

    client.ncbi_history = "true"
    with pytest.raises(requests.HTTPError):
        client._entrez_search("sra", "x")
