"""Step 5.3 name cache: reuse what is on disk, ask only for the rest, never store a non-answer."""
import pickle

from scripts import uniprot_names as un


class _Resp:
    def __init__(self, status, results=()):
        self.status_code = status
        self._r = list(results)

    def json(self):
        return {"results": self._r}


def _getter(known, calls, fail_chunks=()):
    def get(url, params):
        calls.append(params["accessions"].split(","))
        if len(calls) in fail_chunks:
            return _Resp(500)
        return _Resp(200, [{"primaryAccession": a, "uniProtkbId": known[a]}
                           for a in params["accessions"].split(",") if a in known])
    return get


KNOWN = {"P1": "A_HUMAN", "P2": "B_HUMAN", "P3": "C_HUMAN"}


def test_second_run_makes_no_request(tmp_path):
    f = tmp_path / "n.pkl"
    calls = []
    m1, r1 = un.get_entry_names(["P1", "P2"], f, _getter(KNOWN, calls))
    assert m1 == {"P1": "A_HUMAN", "P2": "B_HUMAN"} and r1["n_fetched"] == 2 and len(calls) == 1
    calls.clear()
    m2, r2 = un.get_entry_names(["P2", "P1"], f, _getter(KNOWN, calls))
    assert m2 == m1 and calls == [] and r2["n_from_file"] == 2


def test_only_missing_accessions_are_requested(tmp_path):
    f = tmp_path / "n.pkl"
    calls = []
    un.get_entry_names(["P1"], f, _getter(KNOWN, calls))
    calls.clear()
    m, r = un.get_entry_names(["P1", "P3"], f, _getter(KNOWN, calls))
    assert calls == [["P3"]] and m["P3"] == "C_HUMAN" and r["n_from_file"] == 1


def test_an_unanswered_accession_is_not_stored_and_asked_again(tmp_path):
    f = tmp_path / "n.pkl"
    calls = []
    m, r = un.get_entry_names(["P1", "OBSOLETE"], f, _getter(KNOWN, calls))
    assert "OBSOLETE" not in m and r["n_unanswered"] == 1
    calls.clear()
    un.get_entry_names(["P1", "OBSOLETE"], f, _getter(KNOWN, calls))
    assert calls == [["OBSOLETE"]]


def test_a_failed_chunk_is_retried_next_run_and_good_chunks_are_kept(tmp_path):
    f = tmp_path / "n.pkl"
    calls = []
    m, r = un.get_entry_names(["P1", "P2", "P3"], f, _getter(KNOWN, calls, fail_chunks={2}), chunk_size=2)
    assert r["n_failed_requests"] == 1 and set(m) == {"P1", "P2"}
    calls.clear()
    m2, _ = un.get_entry_names(["P1", "P2", "P3"], f, _getter(KNOWN, calls), chunk_size=2)
    assert calls == [["P3"]] and m2["P3"] == "C_HUMAN"


def test_force_ignores_the_file(tmp_path):
    f = tmp_path / "n.pkl"
    calls = []
    un.get_entry_names(["P1"], f, _getter(KNOWN, calls))
    calls.clear()
    un.get_entry_names(["P1"], f, _getter(KNOWN, calls), force=True)
    assert calls == [["P1"]]


def test_corrupt_or_foreign_file_loads_empty(tmp_path):
    f = tmp_path / "n.pkl"
    f.write_bytes(b"not a pickle")
    assert un.load_names(f) == {}
    with open(f, "wb") as fh:
        pickle.dump(["a", "list"], fh)
    assert un.load_names(f) == {}
