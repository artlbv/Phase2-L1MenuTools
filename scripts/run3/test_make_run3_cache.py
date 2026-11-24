"""Unit tests of the Run-3 cacher (scripts/run3/make_run3_cache.py): renaming / layout and derived fields.

    python3 -m pytest -q scripts/run3/test_make_run3_cache.py
"""
import os
import sys

import awkward as ak
import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import make_run3_cache as m  # noqa: E402


def test_first_distinct_ancestor():
    # event 0: W(24) -> mu(13) -> mu(13, copy); event 1: tau(15) -> e(11); event 2: e without mother
    pdg = ak.Array([[24, 13, 13], [15, 11], [11]])
    mom = ak.Array([[-1, 0, 1], [-1, 0], [-1]])
    res = m._first_distinct_ancestor_pdg(pdg, mom)
    assert res.tolist() == [[0, 24, 24], [0, 15], [0]]


def test_pnet_tau_threshold():
    t1, t2 = m.PNET_TAU_WPS["Medium"]
    thr = m.pnet_tau_threshold(np.array([20.0, 30.0, 65.0, 100.0, 300.0, 500.0, 750.0, 2000.0]), t1, t2)
    assert thr[0] == pytest.approx(0.56) and thr[1] == pytest.approx(0.56)
    assert thr[2] == pytest.approx(0.515)
    assert thr[3] == pytest.approx(0.47)
    assert thr[4] == pytest.approx((0.001 - 0.47) / 400 * 200 + 0.47)
    assert thr[5] == pytest.approx(0.001) and thr[6] == pytest.approx(0.0005) and thr[7] == 0.0


def test_zip_collection_renames_and_masks():
    arrs = ak.Array({"L1Tau_pt": [[30.0, 40.0], [10.0]], "L1Tau_eta": [[0.1, 0.2], [1.0]], "L1Tau_bx": [[0, -1], [0]]})
    out = m._zip_collection(arrs, "L1Tau", ["pt", "eta", "bx"], "L1Tau", arrs["L1Tau_bx"] == 0)
    assert out.fields == ["L1Tau_pt", "L1Tau_eta", "L1Tau_bx"]
    assert out["L1Tau_pt"].tolist() == [[30.0], [10.0]]
    out = m._zip_collection(arrs, "L1Tau", ["pt"], "hltX")
    assert out.fields == ["hltX_pt"] and ak.num(out).tolist() == [2, 1]


def test_build_genpart_prunes():
    flags_prompt_last = (1 << 0) | (1 << 13)
    hard_last = (1 << 8) | (1 << 13)
    arrs = ak.Array({
        "GenPart_pt": [[100.0, 40.0, 5.0, 60.0]],
        "GenPart_eta": [[0.0, 1.0, 2.0, 0.5]],
        "GenPart_phi": [[0.0, 0.0, 0.0, 0.0]],
        "GenPart_mass": [[80.0, 0.1, 0.1, 4.7]],
        "GenPart_pdgId": [[24, 13, 211, 5]],
        "GenPart_status": [[62, 1, 1, 23]],
        "GenPart_statusFlags": [[hard_last, flags_prompt_last, 0, hard_last]],
        "GenPart_genPartIdxMother": [[-1, 0, -1, -1]],
    })
    g = m.build_genpart(arrs)
    assert g["GenPart_pdgId"].tolist() == [[24, 13, 5]]
    assert g["GenPart_motherPdgId"].tolist() == [[0, 24, 0]]
    assert "GenPart_genPartIdxMother" not in g.fields


def test_object_names_unique_and_prefixed():
    names = m.object_names()
    assert len(names) == len(set(names))
    for n in names:
        if n.startswith(("off", "hlt", "L1", "Gen")) or n in ("EventID", "Generator", "Pileup", "HLT", "L1"):
            continue
        raise AssertionError(f"unexpected object name {n}")
    assert all(n.startswith("off") for n in ["offMuon", "offElectron", "offTau", "offJet", "offPuppiMET", "offPV"])
    assert set(m.TRIGOBJ_IDS) <= set(names)
