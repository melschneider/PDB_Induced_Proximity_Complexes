"""Tests for the PISA (Step 5.7) and conservation (Step 5.8) retrieval scripts.

These cover the memory-bounding behaviour that the two modules rely on, using
fake HTTP sessions so no network access is needed.  Run before a long pipeline
execution to confirm the size cap and the LRU bound are doing their job:

    pytest tests/test_retrieval_scripts.py -v
"""
import gzip
import json
import random
import sys

import pandas as pd
import pytest

from scripts import pdbe_pisa_data_retrieval as PISA
from scripts.pdbe_conservation_data_retrieval import PDBConservationRetriever


# ═══════════════════════════════════════════════════════════════════════════
# PISA — response size cap
# ═══════════════════════════════════════════════════════════════════════════

def pisa_payload(n_interfaces, n_residues):
    """A PISA-shaped response whose size scales with the assembly."""
    return {"8vl9": {"assembly_id": "1", "assembly": {
        "interface_count": n_interfaces,
        "interfaces": [
            {"interface_id": str(i), "interface_area": 900.0, "p_value": 0.1,
             "molecules": [{"molecule_class": "Protein", "chain_id": chain,
                            "residue_label_seq_ids": list(range(n_residues)),
                            "buried_surface_areas": [5.0] * n_residues}
                           for chain in ("B", "C")]}
            for i in range(n_interfaces)]}}}


class FakeResponse:
    def __init__(self, payload, status=200, send_content_length=True):
        self.status_code = status
        self.body = json.dumps(payload).encode()
        self.headers = {}
        if send_content_length:
            # Mimic a gzip-encoded response: Content-Length is the COMPRESSED size.
            self.headers["Content-Length"] = str(len(gzip.compress(self.body)))
        self.closed = False

    def raise_for_status(self):
        pass

    def iter_content(self, chunk_size=1):
        for i in range(0, len(self.body), chunk_size):
            yield self.body[i:i + chunk_size]

    def json(self):
        return json.loads(self.body)

    def close(self):
        self.closed = True


class FakeSession:
    def __init__(self, response):
        self.response = response

    def get(self, url, timeout=None, stream=None):
        return self.response


def fetch(payload, cap, **kwargs):
    response = FakeResponse(payload, **kwargs)
    status, raw = PISA._fetch_one("8vl9", "1", FakeSession(response), 0.0, cap)
    return status, raw, response


class TestPisaSizeCap:
    def test_small_response_is_parsed(self):
        status, raw, response = fetch(pisa_payload(2, 50), 25.0)
        assert status == PISA.STATUS_OK and raw is not None
        assert response.closed

    def test_cap_is_enforced_on_decompressed_bytes(self):
        """Content-Length reports the gzipped size, so a header check would let
        a response through that is an order of magnitude over the cap."""
        cap_mb = 2.0
        status, raw, response = fetch(pisa_payload(60, 4000), cap_mb)
        compressed = int(response.headers["Content-Length"])
        # A Content-Length check would wave this through...
        assert compressed < cap_mb * 1024 * 1024
        # ...even though the body it must parse is several times the cap.
        assert len(response.body) > 2 * cap_mb * 1024 * 1024
        assert status == PISA.STATUS_TOO_LARGE and raw is None

    def test_cap_works_without_a_content_length_header(self):
        """Chunked transfer encoding sends no Content-Length at all."""
        status, raw, _ = fetch(pisa_payload(60, 4000), 1.0, send_content_length=False)
        assert status == PISA.STATUS_TOO_LARGE and raw is None

    def test_cap_can_be_disabled(self):
        status, raw, _ = fetch(pisa_payload(60, 4000), None)
        assert status == PISA.STATUS_OK and raw is not None

    def test_capped_parse_allocates_far_less(self):
        import tracemalloc
        payload = pisa_payload(60, 4000)
        capped_resp, uncapped_resp = FakeResponse(payload), FakeResponse(payload)

        tracemalloc.start()
        PISA._fetch_one("8vl9", "1", FakeSession(capped_resp), 0.0, 1.0)
        capped = tracemalloc.get_traced_memory()[1]
        tracemalloc.stop()

        tracemalloc.start()
        PISA._fetch_one("8vl9", "1", FakeSession(uncapped_resp), 0.0, None)
        uncapped = tracemalloc.get_traced_memory()[1]
        tracemalloc.stop()

        # Parsing JSON costs several times the text size; the cap must bound it.
        assert uncapped > 5 * len(capped_resp.body)
        assert capped * 10 < uncapped

    def test_404_and_network_errors(self):
        status, raw = PISA._fetch_one(
            "zzzz", "1", FakeSession(FakeResponse({}, status=404)), 0.0, 25.0)
        assert (status, raw) == (PISA.STATUS_NOT_FOUND, None)

        class Boom:
            def get(self, *a, **k):
                raise OSError("connection reset")

        status, raw = PISA._fetch_one("zzzz", "1", Boom(), 0.0, 25.0)
        assert (status, raw) == (PISA.STATUS_ERROR, None)


# ═══════════════════════════════════════════════════════════════════════════
# PISA — end to end
# ═══════════════════════════════════════════════════════════════════════════

class RoutingSession:
    """Small payload for most entries; an oversized one for 9big; 404 for 9gone."""
    def get(self, url, timeout=None, stream=None):
        pdb = url.rstrip("/").split("/")[-2]
        if pdb == "9big":
            return FakeResponse(pisa_payload(60, 4000))
        if pdb == "9gone":
            return FakeResponse({}, status=404)
        return FakeResponse(pisa_payload(1, 40))


@pytest.fixture
def pisa_df():
    return pd.DataFrame([{
        "pdb_id": pdb,
        "protein_entity_to_chains_valid_int_only": {"1": ["B"], "2": ["C"]},
        "anchored_proteins_P1": {"1-bm1": {"protein_entity": "1", "boundMoleculeId": "bm1"}},
        "recruited_proteins_P2": {"2-bm1": {"protein_entity": "2", "boundMoleculeId": "bm1"}},
        "ubi_uniprots": {}, "other_uniprots": {},
        "row_marker": i,
    } for i, pdb in enumerate(["8vl9", "9efv", "9big", "9gone", "9xxx"])])


class TestFetchPisaInterfaces:
    def _run(self, df, **kwargs):
        return PISA.fetch_pisa_interfaces(
            df, session=RoutingSession(), delay=0.0, max_workers=3,
            max_response_mb=1.0, **kwargs)

    def test_statuses_and_row_alignment(self, pisa_df):
        out = self._run(pisa_df, copy=True)
        status = dict(zip(out["pdb_id"], out["pisa_fetch_status"]))
        assert status["9big"] == PISA.STATUS_TOO_LARGE
        assert status["9gone"] == PISA.STATUS_NOT_FOUND
        assert status["8vl9"] in (PISA.STATUS_OK, PISA.STATUS_NO_INTERFACE)
        assert list(out["row_marker"]) == list(range(5))
        assert all(isinstance(d, dict) for d in out["pisa_data"])

    def test_copy_flag(self, pisa_df):
        before = list(pisa_df.columns)
        out = self._run(pisa_df, copy=True)
        assert list(pisa_df.columns) == before
        assert "pisa_data" in out.columns

        out = self._run(pisa_df, copy=False)
        assert out is pisa_df and "pisa_data" in pisa_df.columns

    def test_oversized_entries_classify_as_no_data(self, pisa_df):
        out = PISA.classify_mechanism(self._run(pisa_df, copy=True))
        calls = dict(zip(out["pdb_id"], out["pisa_mechanism_call"]))
        assert calls["9big"] == "no PISA data"
        assert calls["9gone"] == "no PISA data"

    def test_classify_mechanism_copy_flag(self, pisa_df):
        out = self._run(pisa_df, copy=True)
        copied = PISA.classify_mechanism(out, copy=True)
        assert "pisa_mechanism_call" in copied.columns
        assert "pisa_mechanism_call" not in out.columns
        in_place = PISA.classify_mechanism(out, copy=False)
        assert in_place is out and "pisa_mechanism_call" in out.columns


# ═══════════════════════════════════════════════════════════════════════════
# Conservation — bounded cache and optional residue detail
# ═══════════════════════════════════════════════════════════════════════════

SEQUENCE_LENGTH = 300


class ConservationSession:
    """Serves a score map for every (pdb, entity); entity 99 returns 404."""
    def __init__(self):
        self.calls = []

    def get(self, url, timeout=None):
        pdb, entity = url.rstrip("/").split("/")[-2:]
        self.calls.append((pdb, entity))
        if entity == "99":
            return FakeResponse({}, status=404)
        rng = random.Random(f"{pdb}:{entity}")
        return FakeResponse({"data": {
            "index": list(range(1, SEQUENCE_LENGTH + 1)),
            "conservation_score": [rng.randrange(0, 10) for _ in range(SEQUENCE_LENGTH)],
        }})


def conservation_df(n):
    return pd.DataFrame([{
        "pdb_id": f"p{i:04d}",
        "valid_entity_sequences_construct": {"1": "M" * SEQUENCE_LENGTH, "2": "M" * SEQUENCE_LENGTH},
        "residues_involvement_entityseq": {
            "1 - bm1": [f"{p}A" for p in range(10, 28)],
            "2 - bm1": [f"{p}C" for p in range(40, 52)],
        },
        "row_marker": i,
    } for i in range(n)])


PISA_RESIDUES = {f"p{i:04d}": {"1": list(range(50, 110)), "2": list(range(150, 195))}
                 for i in range(300)}


def make_retriever(**kwargs):
    kwargs.setdefault("max_workers", 4)
    kwargs.setdefault("delay", 0.0)
    retriever = PDBConservationRetriever(**kwargs)
    retriever.session = ConservationSession()
    return retriever


class TestConservationCache:
    def test_cache_stays_bounded_over_a_long_run(self):
        retriever = make_retriever()
        retriever.enrich_dataframe_with_conservation(
            conservation_df(200), progress_every=0, pisa_residues=PISA_RESIDUES)
        assert len(retriever._cache) <= retriever.cache_size
        assert retriever.cache_size < 400   # far fewer than the entities touched

    def test_bound_does_not_cost_refetches(self):
        """The protein-protein layer must still hit the ligand layer's score map."""
        retriever = make_retriever()
        retriever.enrich_dataframe_with_conservation(
            conservation_df(200), progress_every=0, pisa_residues=PISA_RESIDUES)
        ideal = 200 * 2                      # 200 entries x 2 entities
        assert retriever._cache_hits > 0
        assert len(retriever.session.calls) <= ideal * 1.02

    def test_cache_can_be_disabled_without_changing_results(self):
        off = make_retriever(cache_size=0).enrich_dataframe_with_conservation(
            conservation_df(10), progress_every=0, pisa_residues=PISA_RESIDUES)
        on = make_retriever().enrich_dataframe_with_conservation(
            conservation_df(10), progress_every=0, pisa_residues=PISA_RESIDUES)
        assert list(off["avg_binding_conservation_per_entity"]) == \
               list(on["avg_binding_conservation_per_entity"])


class TestConservationResidueDetail:
    @pytest.fixture(scope="class")
    @staticmethod
    def frames():
        return {
            flag: make_retriever().enrich_dataframe_with_conservation(
                conservation_df(40), progress_every=0,
                pisa_residues=PISA_RESIDUES, keep_residue_detail=flag)
            for flag in (True, False)
        }

    SUMMARY_COLUMNS = (
        "conservation_data_available", "entities_with_conservation",
        "avg_binding_conservation_per_entity", "max_binding_conservation_per_entity",
        "highly_conserved_binding_residues_per_entity",
        "avg_pp_conservation_per_entity", "max_pp_conservation_per_entity",
        "highly_conserved_pp_residues_per_entity",
    )

    def test_summary_columns_are_unaffected(self, frames):
        for column in self.SUMMARY_COLUMNS:
            assert list(frames[True][column]) == list(frames[False][column]), column

    def test_detail_columns_keep_their_shape_and_stats(self, frames):
        with_detail = frames[True]["detailed_conservation_data_entityseq"].iloc[0]
        without = frames[False]["detailed_conservation_data_entityseq"].iloc[0]
        assert set(with_detail) == set(without)
        for key in with_detail:
            assert (with_detail[key]["conservation_stats"]["avg_binding_site_conservation"]
                    == without[key]["conservation_stats"]["avg_binding_site_conservation"])
            assert without[key]["conservation_stats"]["binding_site_conservation_scores"] is None
            assert "binding_residues" in with_detail[key]
            assert "binding_residues" not in without[key]

    def test_pp_detail_drops_the_duplicated_residue_list(self, frames):
        with_detail = frames[True]["detailed_pp_conservation_data_entityseq"].iloc[0]
        without = frames[False]["detailed_pp_conservation_data_entityseq"].iloc[0]
        assert set(with_detail) == set(without)
        assert "interface_residues" in with_detail["1"]
        assert "interface_residues" not in without["1"]


class TestConservationFrameHandling:
    def test_copy_flag(self):
        df = conservation_df(5)
        before = list(df.columns)
        out = make_retriever(max_workers=2).enrich_dataframe_with_conservation(
            df, progress_every=0, copy=True)
        assert list(df.columns) == before
        assert "detailed_conservation_data_entityseq" in out.columns

        df = conservation_df(5)
        out = make_retriever(max_workers=2).enrich_dataframe_with_conservation(
            df, progress_every=0, copy=False)
        assert out is df and "detailed_conservation_data_entityseq" in df.columns

    def test_row_alignment_and_missing_entity(self):
        df = conservation_df(6)
        df.at[3, "valid_entity_sequences_construct"] = {"99": "M" * SEQUENCE_LENGTH}
        df.at[3, "residues_involvement_entityseq"] = {"99 - bm1": ["10A"]}
        out = make_retriever(max_workers=3).enrich_dataframe_with_conservation(
            df, progress_every=0, pisa_residues=PISA_RESIDUES)
        assert list(out["row_marker"]) == list(range(6))
        assert bool(out["conservation_data_available"].iloc[3]) is False
        assert bool(out["conservation_data_available"].iloc[0]) is True
