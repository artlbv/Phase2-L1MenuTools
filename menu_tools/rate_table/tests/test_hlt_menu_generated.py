"""Tests of the menu-tools additions for the HLT seeds generated from the HLT menu
(scripts/hlt/hlt_menu_to_yaml.py, configs/V50nano/rate_table/hlt_menu_generated_menu_cfg.yml)."""
import importlib.util
import os

import awkward as ak
import numpy as np
import pytest
import vector

from menu_tools.caching.make_hlt_emu_ht import make_ht
from menu_tools.rate_table import menu_table as mt
from menu_tools.utils import objects

vector.register_awkward()


def _table():
    return mt.MenuTable.__new__(mt.MenuTable)  # no config / cache needed


def _objs(pts):
    """Jagged Momentum4D records with idx, one list per event."""
    arr = ak.Array([[{"pt": p, "eta": 0.1 * i, "phi": 0.0, "mass": 0.0} for i, p in enumerate(ev)] for ev in pts])
    arr = ak.with_field(arr, ak.local_index(arr), "idx")
    return ak.with_name(arr, "Momentum4D")


def test_legs_of_one_object_are_distinct_unless_unique_false():
    arr = _objs([[30.0], [30.0, 20.0]])
    legs = {"leg1": arr, "leg2": arr}
    same = {"leg1": {"obj": "X:a:inclusive"}, "leg2": {"obj": "X:a:inclusive"}}
    shared = {"leg1": {"obj": "X:a:inclusive"}, "leg2": {"obj": "X:a:inclusive", "unique": False}}
    n_same = ak.to_list(ak.num(_table().get_combined_legs(legs, same)))
    n_shared = ak.to_list(ak.num(_table().get_combined_legs(legs, shared)))
    assert n_same == [0, 2]          # ordered pairs of different objects
    assert n_shared == [1, 4]        # all pairs, including the same object twice


def test_more_than_nine_legs():
    """Leg names leg10, leg11, ... in threshold cuts and cross masks (the regexes took one digit before)."""
    arr = _objs([[30.0], [5.0]])
    t = _table()
    seed = {f"leg{i}": {"obj": f"X:id{i}:inclusive", "threshold_cut": None} for i in range(1, 12)}
    legs = {k: arr for k in seed}
    mask = t._pass_mask_for_chunk(legs, seed, ["leg11.pt > 10", "leg1.deltaR(leg10) < 0.1"])
    assert ak.to_list(mask) == [True, False]


def test_merge_object_config_keeps_ids_of_both_files():
    hand = {"label": "hand", "eta_ranges": {"inclusive": [0, 7]}, "ids": {"IsoMu24": {"cuts": {}}}}
    gen = {"ids": {"IsoMu24_FromL1TkMuon": {"cuts": {}}}}
    m = objects._merge_object_config(objects._merge_object_config(None, hand), gen)
    assert set(m["ids"]) == {"IsoMu24", "IsoMu24_FromL1TkMuon"}
    assert m["label"] == "hand" and m["eta_ranges"] == hand["eta_ranges"]
    m2 = objects._merge_object_config(objects._merge_object_config(None, gen), hand)  # file order irrelevant
    assert set(m2["ids"]) == set(m["ids"]) and m2["label"] == "hand"


def test_rho_field_does_not_shadow_pt():
    arr = ak.Array([[{"pt": 47.0, "eta": 1.0, "phi": 0.5, "rho": 19.0}]])
    arr = ak.with_name(mt._rename_vector_shadowing(arr), "Momentum4D")
    assert ak.to_list(arr.pt) == [[47.0]]
    assert ak.to_list(arr.rho_) == [[19.0]]


def test_numpy_in_cut_strings():
    """np is available in object cuts (e/gamma E_T = scEnergy / cosh(eta))."""
    obj = objects.Object("hltEgL1Seeded:Ele32_WPTight_L1Seeded", "V50nano")
    arr = ak.Array([[{"scEnergy": 100.0, "eta": 1.0}]])
    cut = "({scEnergy} / np.cosh({eta})) < 70"
    import re
    val = eval(re.sub(objects.CUT_FIELD_RE, r"ak_array['\1']", cut), {**vars(objects), "ak_array": arr})
    assert ak.to_list(val) == [[True]]           # 100 / cosh(1) = 64.8
    assert obj.cuts  # the generated id exists and has cuts


def test_make_ht():
    jets = ak.Array([
        {"hltAK4PuppiJet_pt": [40.0, 25.0, 30.0], "hltAK4PuppiJet_eta": [0.0, 1.0, 3.0],
         "hltAK4PuppiJet_jecFactor": [1.0, 1.25, 2.0]},   # corrected 40, 31.25, 60 (|eta| 3: out)
        {"hltAK4PuppiJet_pt": [31.0] * 4, "hltAK4PuppiJet_eta": [0.0] * 4, "hltAK4PuppiJet_jecFactor": [1.0] * 4},
    ])
    r = make_ht(jets)
    assert ak.to_list(r.hltPuppiHTemu_ht) == [71.25, 124.0]
    assert ak.to_list(r.hltPuppiHTemu_htQuad) == [0.0, 124.0]
    assert ak.to_list(r.hltPuppiHTemu_nJets) == [2, 4]


def _generator():
    path = os.path.join(os.path.dirname(__file__), "../../../scripts/hlt/hlt_menu_to_yaml.py")
    spec = importlib.util.spec_from_file_location("hlt_menu_to_yaml", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_generator_requirements_to_legs():
    g = _generator()
    l3 = lambda lab, pt, n: dict(type="HLTMuonTrkL1TkMuFilter", label=lab, maxAbsEta=1e99, minPt=pt, minN=n,
                                 l1GTAlgoNames=["pDoubleTkMuon15_7"])
    pm = g.parse_path("HLT_Mu37_Mu27", [l3("f27", 27.0, 2), l3("f37", 37.0, 1)])
    groups = g.group_reqs(g.prune(pm.reqs))
    assert len(groups) == 1                                   # same id: one chain of distinct legs
    assert [t.value for t, _ in groups[0].legs] == [37.0, 27.0]
    # an e/gamma E_T-only requirement next to an ID chain stays independent (Diphoton30_23)
    w = dict(type="HLTEgammaTriggerFilterObjectWrapper", label="w", candIsolatedTag="hltEgammaCandidatesL1Seeded")
    et = lambda lab, v, n: dict(type="HLTEgammaEtFilter", label=lab, inputTag="w", etcutEB=v, etcutEE=v, ncandcut=n)
    q = dict(type="HLTEgammaGenericQuadraticFilter", label="q", candTag="e23", doRhoCorrection=False,
             energyLowEdges=[0.0], varTag="hltEgammaClusterShapeL1Seeded:sigmaIEtaIEta5x5", useEt=False,
             lessThan=True, ncandcut=2, thrRegularEB=[0.0113], thrRegularEE=[0.0113], thrOverEEB=[0],
             thrOverEEE=[0], thrOverE2EB=[0], thrOverE2EE=[0])
    pm = g.parse_path("HLT_Diphoton", [w, et("e30", 30.0, 1), et("e23", 23.0, 2), q])
    groups = g.group_reqs(g.prune(pm.reqs))
    assert sorted(len(x.legs) for x in groups) == [1, 2]
    assert {x.reqs[-1].label for x in groups} == {"e30", "q"}


@pytest.mark.parametrize("value, expected", [(1.479, "1.479"), (30.0, "30"), (0.11645, "0.11645")])
def test_generator_number_format(value, expected):
    assert _generator().num(value) == expected
