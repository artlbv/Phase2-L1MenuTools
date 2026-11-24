"""
Offline objects (nano off* collections of L1TMLHackathon customiseP2NanoOffline) as test and as
reference objects of the turn-on code: tiny synthetic parquet caches in tmp_path.
"""
import awkward as ak
import pytest

from menu_tools.object_performance.turnon_collection import TurnOnCollection
from menu_tools.utils import constants
from menu_tools.utils.objects import (
    Object,
    is_nano_object,
    is_offline_object,
    is_trigger_object,
    object_level,
    trigger_level,
)

VERSION = "Vofftest"
SAMPLE = "synthetic"


def _write(tmp_path, obj, fields):
    (tmp_path / VERSION).mkdir(exist_ok=True)
    arr = ak.Array({f"{obj}_{k}": v for k, v in fields.items()})
    ak.to_parquet(arr, tmp_path / VERSION / f"{VERSION}_{SAMPLE}_{obj}.parquet")


@pytest.fixture
def cache(tmp_path, monkeypatch):
    """Three DY-like events with one gen muon of 30 GeV and one offline muon on top of it:
    ev0: offline tight, L1 tkMuon 28 GeV matched -> passes an L1 threshold of 20
    ev1: offline tight, L1 tkMuon 15 GeV matched -> fails it
    ev2: offline muon NOT tight, L1 tkMuon 28 GeV
    """
    monkeypatch.setenv("MENU_TOOLS_CACHE", str(tmp_path))
    monkeypatch.setattr(constants, "CACHE_DIR", str(tmp_path))
    eta, phi = [[0.1], [0.2], [0.3]], [[0.0], [1.0], [2.0]]
    _write(tmp_path, "GenPart", {
        "pt": [[30.0]] * 3, "eta": eta, "phi": phi, "mass": [[0.0]] * 3,
        "pdgId": [[13], [-13], [13]], "statusFlags": [[1 << 7]] * 3,
    })
    _write(tmp_path, "offMuon", {
        "pt": [[30.0]] * 3, "eta": eta, "phi": phi, "mass": [[0.1]] * 3,
        "tightId": [[True], [True], [False]], "mediumId": [[True]] * 3,
    })
    _write(tmp_path, "L1gmtTkMuon", {
        "pt": [[28.0], [15.0], [28.0]], "eta": eta, "phi": phi,
        "looseId": [[True]] * 3, "mediumId": [[True]] * 3, "tightId": [[True]] * 3, "vlooseId": [[True]] * 3,
        "hwQual": [[15]] * 3, "z0": [[0.0]] * 3,
    })
    return tmp_path


def _cfg(reference, test_objects, threshold_label="x"):
    return {
        "sample": SAMPLE,
        "version": "V50nano",
        "match_test_to_ref": True,
        "reference_object": reference,
        "test_objects": test_objects,
        "thresholds": [20],
        "binning": {"min": 0, "max": 100, "step": 25},
        "xlabel": threshold_label,
        "ylabel": "y",
    }


GEN_MU = {
    "object": "GenPart", "x_arg": "pt", "label": "Gen Muons",
    "cuts": {"event": ["(({statusFlags}>>7)&1) == 1", "abs({pdgId}) == 13"], "object": ["abs({eta}) < 2.4"]},
}
OFF_TIGHT_MU = {
    "object": "offMuon", "x_arg": "pt", "label": "Offline Muons (tight)",
    "cuts": {"object": ["{tightId}", "abs({eta}) < 2.4"]},
}


def test_offline_helpers():
    assert is_offline_object("offMuon:tight") and is_offline_object("offAK4PuppiJet:default:barrel")
    assert not is_offline_object("L1gmtTkMuon:default") and not is_offline_object("hltMuon:default")
    assert not is_trigger_object("offMuon:tight") and is_nano_object("offMuon:tight")
    assert not is_nano_object("GenPart")
    assert object_level("offTau:default") == "Offline"
    assert trigger_level(["offMuon:tight"]) == "Offline"
    assert trigger_level(["hltMuon:default", "L1gmtTkMuon:default"]) == "L1/HLT"  # unchanged
    assert trigger_level(["offMuon:tight", "hltMuon:default", "L1gmtTkMuon:default"]) == "L1/HLT/Offline"
    assert trigger_level(["L1gmtTkMuon:default", "offMuon:tight"]) == "L1/Offline"


def test_offline_object_definitions():
    """offline.yaml: legend prefix, ids and cuts as configured."""
    mu = Object("offMuon:tight", "V50nano")
    assert mu.plot_label == "Offline Muon, tight ID"
    assert mu.match_dR == 0.1
    ele = Object("offElectronHGC:default:endcap", "V50nano")
    assert ele.plot_label.startswith("Offline Electron (HGCAL")
    assert ele.eta_ranges["endcap"] == [1.479, 2.4]
    # an L1 label still gets "L1 " only
    assert Object("L1gmtTkMuon:default", "V50nano").plot_label.startswith("L1 ")


def test_offline_as_test_object(cache):
    """offMuon:tight matched to gen: the non-tight muon (ev2) does not count."""
    coll = TurnOnCollection(_cfg(GEN_MU, {"offMuon:tight": "pt"}), -999, "test",
                            config_version="V50nano", override_version=VERSION)
    coll.create_hists()
    test_obj = str(coll.test_objects[0][0])
    assert coll.hists["ref"][test_obj][0].sum() == 3
    assert coll.hists[test_obj][0].sum() == 2


def test_offline_as_reference(cache):
    """L1 turn-on against tight offline muons: ev2 is not in the denominator, ev1 fails 20 GeV."""
    coll = TurnOnCollection(_cfg(OFF_TIGHT_MU, {"L1gmtTkMuon:default": "pt"}), 20, "test",
                            config_version="V50nano", override_version=VERSION)
    coll.create_hists()
    test_obj = str(coll.test_objects[0][0])
    assert coll.hists["ref"][test_obj][0].sum() == 2
    assert coll.hists[test_obj][0].sum() == 1
    eff, _ = coll.get_efficiency(coll.test_objects[0][0])
    assert eff[1] == pytest.approx(0.5)  # both offline muons are in the [25, 50) bin
