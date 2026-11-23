"""Retry, caching and stale-map behaviour of uniprot_numbering.NumberingBridge.

No network: a fake session stands in for UniProt.
"""
import os, pickle, sys
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "scripts"))
import uniprot_numbering as un  # noqa: E402


SEQ = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVV"


class Resp:
    def __init__(self, status, text="", headers=None):
        self.status_code, self.text, self.headers = status, text, headers or {}


class FakeSession:
    """script: {accession: [status or Resp, ...]} consumed per request; default 200."""
    def __init__(self, script=None):
        self.script, self.calls = script or {}, []

    def get(self, url, timeout=None):
        acc = url.rsplit("/", 1)[1].split(".")[0]
        self.calls.append(acc)
        seq = self.script.get(acc)
        item = seq.pop(0) if seq else 200
        if isinstance(item, Exception):
            raise item
        if isinstance(item, Resp):
            return item
        if item == 200:
            return Resp(200, f">sp|{acc}|X\n{SEQ[:35]}\n{SEQ[35:]}\n")
        return Resp(item)


@pytest.fixture(autouse=True)
def no_sleep(monkeypatch):
    monkeypatch.setattr(un.time, "sleep", lambda s: None)


def bridge(script=None, **kw):
    return un.NumberingBridge(session=FakeSession(script), verbose=False, **kw)


def test_429_is_retried_and_then_succeeds():
    b = bridge({"P1": [429, 429]})
    assert b.uniprot_sequence("P1") == SEQ
    assert b._failed_fetch == set() and b.refused == []


def test_429_that_persists_is_refused_not_unavailable():
    """The defect: a 429 must never become 'unavailable'."""
    b = bridge({"P1": [429] * 10}, max_retries=2)
    assert b.uniprot_sequence("P1") == ""
    assert b.refused == ["P1"]
    assert "P1" not in b._failed_fetch
    # and the next prefetch asks again (it used to skip anything in _failed_fetch)
    b.session.script["P1"] = []
    out = b.prefetch(["P1"])
    assert out["held"] == 1 and out["pending"] == 0 and b.refused == []


def test_404_is_permanent_and_not_asked_again():
    b = bridge({"P1": [404]})
    assert b.uniprot_sequence("P1") == ""
    n = len(b.session.calls)
    b.prefetch(["P1"], retry_rounds=2)
    assert len(b.session.calls) == n                 # not re-requested
    assert b._failed_fetch == {"P1"} and b.refused == []


def test_timeout_is_transient():
    b = bridge({"P1": [TimeoutError("x")] * 10}, max_retries=1)
    assert b.uniprot_sequence("P1") == ""
    assert b.refused == ["P1"] and b._failed_fetch == set()


def test_retry_after_header_is_honoured(monkeypatch):
    pauses = []
    monkeypatch.setattr(un.time, "sleep", lambda s: pauses.append(s))
    b = bridge({"P1": [Resp(429, headers={"Retry-After": "17"})]})
    b.uniprot_sequence("P1")
    assert 17.0 in pauses


def test_429_slows_the_rest_of_the_run():
    b = bridge({"P1": [429]})
    before = b.sleep
    b.uniprot_sequence("P1")
    assert b.sleep > before


def test_circuit_breaker_ends_a_pass_early():
    accs = [f"P{i}" for i in range(40)]
    b = bridge({a: [429] * 50 for a in accs}, max_retries=0, circuit_breaker=5)
    b.prefetch(accs)                                   # one pass, no retry rounds
    assert len(b.session.calls) == 5                   # not 40
    assert len(b.pending(accs)) == 40


def test_retry_rounds_recover_refused_accessions():
    accs = [f"P{i}" for i in range(6)]
    script = {a: [429] * 3 for a in accs}              # round 1 fails (max_retries=2 -> 3 tries)
    b = bridge(script, max_retries=2, circuit_breaker=0)
    out = b.prefetch(accs, retry_rounds=2)
    assert out["held"] == 6 and out["pending"] == 0


def test_prefetch_summary_when_read_only():
    b = un.NumberingBridge(allow_fetch=False, session=FakeSession(), verbose=False)
    out = b.prefetch(["P1", "P2"], retry_rounds=3)
    assert out["held"] == 0 and out["pending"] == 2 and b.session.calls == []


# ── maps ─────────────────────────────────────────────────────────────────────
def test_no_empty_map_is_cached_while_the_sequence_is_missing():
    b = bridge({"P1": [429] * 10}, max_retries=0)
    assert b.entity_to_uniprot_map("P1", SEQ[5:40]) == {}
    assert b._maps == {}                               # nothing stored
    b.session.script["P1"] = []
    m = b.entity_to_uniprot_map("P1", SEQ[5:40])       # sequence now arrives
    assert m and m[1] == 6


def test_empty_maps_are_dropped_on_load_whether_or_not_the_sequence_is_held(tmp_path):
    # 2026-11-13 run: the cache held 5,028 sequences and 12,102 maps, almost all empty.
    # The 2,206 accessions whose sequences were fetched LATER in the same run kept
    # their cached {} and every site of them came back "unavailable" (27% of sites).
    path = str(tmp_path / "c.pkl")
    ent = SEQ[5:40]
    key_held = ("P1", un._seq_digest(ent.upper()), 5)      # sequence held at load
    key_late = ("P2", un._seq_digest(ent.upper()), 5)      # sequence arrives after load
    with open(path, "wb") as fh:
        pickle.dump({"uniprot_seq": {"P1": SEQ},
                     "maps": {key_held: {}, key_late: {}}, "sifts": {}}, fh)
    b = un.NumberingBridge(cache_path=path, allow_fetch=True,
                           session=FakeSession({"P2": []}), verbose=False)
    assert key_held not in b._maps and key_late not in b._maps
    assert b.entity_to_uniprot_map("P1", ent)              # rebuilt from the held sequence
    b.prefetch(["P2"])                                     # sequence fetched afterwards
    m = b.entity_to_uniprot_map("P2", ent)
    assert m and m[1] == 6                                 # a real map, not the stale {}


def test_empty_maps_are_never_written_to_the_cache(tmp_path):
    path = str(tmp_path / "c.pkl")
    b = bridge(cache_path=path)
    b.prefetch(["P1"])
    assert b.entity_to_uniprot_map("P1", "W" * 30) == {}   # no block >= 5 aa in common
    assert b.entity_to_uniprot_map("P1", SEQ[5:40])
    b.save()
    with open(path, "rb") as fh:
        blob = pickle.load(fh)
    assert len(blob["maps"]) == 1 and all(blob["maps"].values())


def test_save_is_atomic_and_round_trips(tmp_path):
    path = str(tmp_path / "c.pkl")
    b = bridge(cache_path=path)
    b.prefetch(["P1"])
    b.entity_to_uniprot_map("P1", SEQ[5:40])
    b.save()
    assert not os.path.exists(path + ".tmp")
    b2 = un.NumberingBridge(cache_path=path, allow_fetch=False, verbose=False)
    assert b2._uniprot_seq["P1"] == SEQ and len(b2._maps) == 1


def test_failed_fetch_is_not_persisted(tmp_path):
    path = str(tmp_path / "c.pkl")
    b = bridge({"P1": [404]}, cache_path=path)
    b.prefetch(["P1"])
    b.save()
    b2 = un.NumberingBridge(cache_path=path, allow_fetch=True, session=FakeSession(),
                            verbose=False)
    assert b2.pending(["P1"]) == ["P1"]                # asked again in a new run


def test_summarise_audit_lists_worst_proteins_when_protein_name_is_null(capsys):
    import pandas as pd
    df = pd.DataFrame({"pdb_id": ["a", "b"], "uniprot_id": ["P1", "P1"],
                       "protein_name": [None, None], "role": [None, None],
                       "n_labels": [5, 5], "entity_frame": [1.0, 1.0],
                       "uniprot_frame": [0.0, 0.0], "mapped": [float("nan")] * 2,
                       "provenance": ["unavailable"] * 2, "offset": [None, None]})
    un.summarise_audit(df, by="provenance")
    out = capsys.readouterr().out
    assert "P1" in out.split("worst")[1]               # the table is no longer empty
