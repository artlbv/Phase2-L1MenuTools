"""
Synthetic tests of the options for comparing L1 seeds in one turn-on:
`l1_seeds` (several named seed blocks, one set of curves each), `reference_object.all_objects`
and `reference_object.match_to`, and the `ratio` panel config.
"""
import awkward as ak
import pytest

from menu_tools.object_performance.config import PerformancePlotConfig
from menu_tools.object_performance.tests.test_l1_seed import (
    HLT,
    HLT_THR,
    L1,
    L1_THR,
    N_EV,
    REF_ETA,
    REF_PHI,
    _cfg,
    _counts,
    _vec,
)
from menu_tools.object_performance.turnon_collection import TurnOnCollection

SEEDS = [
    {"name": "low", "object": "L1gmtTkMuon:VLoose", "threshold": L1_THR},
    # 35 > the L1 pT of every event: no reference object passes
    {
        "name": "high",
        "object": "L1gmtTkMuon:VLoose",
        "threshold": 35,
        "curves": ["combined"],
        "style": {"color": "#222222"},
    },
]


def _collection(seeds):
    cfg = _cfg()
    cfg["l1_seeds"] = seeds
    coll = TurnOnCollection(cfg, threshold=HLT_THR)
    coll.ak_arrays["ref"] = _vec(
        [[50.0]] * N_EV, [[e] for e in REF_ETA], [[p] for p in REF_PHI]
    )
    hlt_key = str(coll.test_objects[0][0])
    coll.ak_arrays[hlt_key] = _vec(
        HLT[0], HLT[1], [[REF_PHI[i]] if HLT[0][i] else [] for i in range(N_EV)]
    )
    for i, (obj, _, _) in enumerate(coll.l1_seed_objects):
        coll.ak_arrays[coll._l1_seed_key(i, obj)] = _vec(
            L1[0], L1[1], [[REF_PHI[k]] * len(L1[0][k]) for k in range(N_EV)]
        )
    coll._match_test_to_ref()
    coll._match_l1_seed_to_ref()
    coll.set_threshold(HLT_THR)
    return coll, hlt_key


def test_named_seed_blocks():
    coll, hlt = _collection(SEEDS)
    # block "low": as the single l1_seed of test_l1_seed.py
    assert _counts(coll, "L1seed:low") == (2, N_EV)
    assert _counts(coll, hlt + "+L1seed:low") == (1, N_EV)
    # block "high": combined curve only, and nothing passes
    assert "L1seed:high" not in coll.hists
    assert _counts(coll, hlt + "+L1seed:high") == (0, N_EV)
    # the HLT-only curve is unchanged
    assert _counts(coll, hlt) == (4, N_EV)
    assert coll.extra_curves[hlt + "+L1seed:high"]["style"]["color"] == "#222222"
    # named blocks seeding one HLT object: the seed label only
    assert coll.curve_label(hlt + "+L1seed:high") == "L1 TkMuon, VLoose ID > 35 GeV"


def test_seed_block_errors():
    with pytest.raises(ValueError, match="name"):
        PerformancePlotConfig({**_cfg(), "l1_seeds": [{"object": "L1gmtTkMuon:VLoose", "threshold": 1}]}).l1_seed
    with pytest.raises(ValueError, match="duplicate"):
        PerformancePlotConfig({**_cfg(), "l1_seeds": [SEEDS[0], SEEDS[0]]}).l1_seed
    with pytest.raises(ValueError, match="either"):
        PerformancePlotConfig({**_cfg(SEEDS[0]), "l1_seeds": SEEDS}).l1_seed
    with pytest.raises(ValueError, match="curves"):
        PerformancePlotConfig({**_cfg(), "l1_seeds": [{**SEEDS[0], "curves": ["x"]}]}).l1_seed


def _ref_collection(all_objects, match_to=True):
    cfg = _cfg()
    cfg["reference_object"] = {
        "object": "offMuon",
        "x_arg": "pt",
        "label": "Offline",
        "all_objects": all_objects,
        "cuts": {"object": ["abs({eta}) < 2.4"]},
    }
    if match_to:
        cfg["reference_object"]["match_to"] = {
            "object": "GenPart",
            "dR": 0.1,
            "cuts": ["abs({pdgId}) == 13"],
        }
    coll = TurnOnCollection(cfg, threshold=HLT_THR)
    # event 0: two offline muons (pT 40 at eta 0, pT 30 at eta 1), a gen muon at eta 1 and a
    # gen pion at eta 0; event 1: one offline muon at eta 3 (fails the eta cut)
    coll.ak_arrays["ref"] = _vec([[40.0, 30.0], [20.0]], [[0.0, 1.0], [3.0]], [[0.0, 0.0], [0.0]])
    gen = _vec([[50.0, 30.0], []], [[0.0, 1.0], []], [[0.0, 0.0], []])
    coll.ak_arrays["ref_match"] = ak.with_field(gen, ak.Array([[211, -13], []]), "pdgId")
    coll._apply_reference_cuts()
    return coll


def test_reference_match_to_and_all_objects():
    # only the 30 GeV muon is matched to a gen muon (the 40 GeV one only to the pion)
    assert ak.to_list(_ref_collection(True).ak_arrays["ref"].pt) == [[30.0], []]
    # (the leading-object selection leaves None in empty events, as before)
    assert ak.to_list(_ref_collection(False).ak_arrays["ref"].pt) == [[30.0], [None]]
    # without match_to: all objects vs the leading one
    assert ak.to_list(_ref_collection(True, False).ak_arrays["ref"].pt) == [[40.0, 30.0], []]
    assert ak.to_list(_ref_collection(False, False).ak_arrays["ref"].pt) == [[40.0], [None]]


def test_ratio_config():
    assert PerformancePlotConfig(_cfg()).ratio is None
    r = PerformancePlotConfig({**_cfg(), "ratio": {"to": "a", "min_eff": 0.3}}).ratio
    assert r["to"] == "a" and r["min_eff"] == 0.3 and r["curves"] is None
    with pytest.raises(ValueError, match="to"):
        PerformancePlotConfig({**_cfg(), "ratio": {"min_eff": 0.3}}).ratio
