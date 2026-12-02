#!/usr/bin/env python3
"""Convert the Phase-2 HLT menu (HLT_75e33, filter dump of dump_menu.py) into menu-tools YAML.

Input: menu_filters.json (every EDFilter of every re-run path, in execution order, with its parameters; written by
scripts/hlt/dump_menu.py from CMSSW_17_0_0_pre6; the dump is scripts/hlt/menu_filters.json), and gt_menu.json (the
P2GT algorithm conditions, written by scripts/hlt/dump_gt_menu.py in the same release).
Output:
  configs/V50nano/objects/hlt_menu_generated.yaml           object ids: one per (path, HLT leg) holding all
                                                            single-candidate cuts of that leg's filter chain, and
                                                            the GT-object ids (P2GT algo legs rebuilt from L1GT*)
  configs/V50nano/rate_table/hlt_menu_generated_menu_cfg.yml one seed per path (HLT_<path>_emu) and its stored bit
                                                            (HLT_<path>_bit)

Semantics (the same as the standalone emulation, projects/hlt-path-emulation/hltemu.py, which closes on the bits):
  * Every counting filter is a requirement "at least N candidates pass all cuts of the filters it reads from"
    (its candTag chain). Requirements implied by another one (subset of its filters, N not larger) are dropped.
  * A requirement becomes N legs of one object id (legs of the same object are distinct candidates). Requirements
    with the same id cuts (they differ only in the pT threshold, e.g. Mu37 / Mu27, quad-jet 70/40/30) are merged into
    one id with distinct legs (>= N1 above the higher threshold and >= N2 in total). Other requirements are
    independent (other id, so no distinctness between their legs), exactly as the HLT filters are.
  * The pT / E_T cut of a requirement is the leg's threshold_cut, all other cuts are in the object id, with the filter
    label as a comment, so that the thresholds can be edited like those of the L1 seeds.
  * L1: PathStatusFilter / HLTP2GTTauFilter = the L1 bit leg (`L1:default`); L3 muons are matched (dR < 0.3) to the
    objects of the fired P2GT algo, rebuilt from L1GTgmtTkMuon with the algo's leg cuts (GT_MU below). The real
    filter uses the P2GT algo-block trigger objects (not in the nano: TODO).
Usage:
  python3 scripts/hlt/hlt_menu_to_yaml.py [scripts/hlt/menu_filters.json] [--gt-menu scripts/hlt/gt_menu.json] [--objects-out ...] [--menu-out ...]
      [--release CMSSW_17_0_0_pre6] [--version V50nano_170pre6HLTv2mu] [--run-cfg ...]   (header text only)
e.g. the CMSSW_20_0_0_patch2 (Fall26) menu:
  python3 scripts/hlt/hlt_menu_to_yaml.py scripts/hlt/menu_filters_200p2.json --gt-menu scripts/hlt/gt_menu_200p2.json \
      --objects-out configs/V50nano/objects/hlt_menu_generated_200p2.yaml \
      --menu-out configs/V50nano/rate_table/hlt_menu_generated_200p2_menu_cfg.yml \
      --release CMSSW_20_0_0_patch2 --version V50nano_200p2HLTv2test --run-cfg configs/V50nano/rate_table/hlt_menu_generated_200p2_cfg.yml
"""
import argparse
import json
import math
import os
import re
from dataclasses import dataclass, field
from typing import Optional

# ---------------------------------------------------------------------------------------------------- constants
# GT conditions of the muon seeds, filled by load_gt_menu() from the P2GT menu dump (scripts/hlt/gt_menu.json, written by
# scripts/hlt/dump_gt_menu.py in CMSSW): per algo, its GMTTkMuons legs dict(eta, q, thr, [pvdz]) with |eta| < eta,
# qualityFlags mask q, hwPT > floor(thr / LSB) in |eta| regions [0, 0.83), [0.83, 1.24), [1.24, ...) (LSB 1/32 GeV),
# pvdz: |z0 - z0(L1GTPV[0])| < pvdz cm; and per leg pair (i, j) its correlation cuts dict(maxDz, minDR).
GT_MU = {}
GT_MU_CORR = {}
GT_MU_REGIONS = [0, 0.83, 1.24]
GT_PT_LSB = 1 / 32
L3_MATCH_DR = 0.3                   # HLTMuonTrkL1TkMuFilter: L3 candidate within dR < 0.3 of an algo object
EB_EE = 1.479                       # e/gamma barrel / endcap boundary (|eta| of the candidate)

# e/gamma filter varTag -> nano column of hltEg{L1Seeded,Unseeded} (= hltemu.EG_VARTAG)
EG_VARTAG = {"sigmaIEtaIEta5x5": "sigmaIEtaIEta5x5", "sigma2vv": "sigma2vv", "sigma2ww": "sigma2ww",
             "hForHOverE": "hgcalHForHOverE", "hltEgammaHoverE": "hOverE", "hltEgammaEcalPFClusterIso": "ecalPFClusterIso",
             "hltEgammaHcalPFClusterIso": "hcalPFClusterIso", "hltEgammaHGCalLayerClusterIso": "hgcalLayerClusterIso",
             "s2": "pixelMatchS2", "DetaSeed": "gsfDEtaSeed", "Dphi": "gsfDPhi",
             "OneOESuperMinusOneOP": "gsfOneOESuperMinusOneOP", "NLayerIT": "bestGsfNLayerIT", "Chi2": "bestGsfChi2",
             "hltEgammaEleL1TrkIso": "l1TrkIso", "hltEgammaEleGsfTrackIso": "gsfTrackIso"}
MU_VARTAG = {"Ecal": "ecalPFClusterIso", "Hcal": "hcalPFClusterIso", "Hgcal": "hgcalLayerClusterIso"}

# filters that do not select anything (or nothing the nano could check)
PASSIVE = {"HLTTriggerTypeFilter", "HLTBool", "VertexSelector", "HLTPrescaler", "HLTEgammaTriggerFilterObjectWrapper"}

# paths that cannot be expressed (reason); written as comments
UNSUPPORTED = {
    "HLT_DoubleMediumChargedIsoPFTauHPS40_eta2p1":
        "HPS medium charged-isolation discriminator (hltHpsPFTauMediumAbsOrRelChargedIsolationDiscriminator) not in the nano",
    "HLT_DoublePFPuppiJets128_DoublePFPuppiBTagDeepCSV_2p4":
        "DeepCSV probb is 0 for every jet in the v2 nano",
}
# paths whose generated seed is approximate (reason), written in the seed comment and the README
APPROXIMATE = {
    "HLT_PFHT200PT30_QuadPFPuppiJet_70_40_30_30_TriplePFPuppiBTagDeepFlavour_2p4":
        "b tag: the nano DeepFlavour is the raw-jet instance; the path runs hltPfDeepFlavourJetTagsModEta2p4 on corrected jets",
    "HLT_PFHT330PT30_QuadPFPuppiJet_75_60_45_40_TriplePFPuppiBTagDeepFlavour_2p4":
        "b tag: the nano DeepFlavour is the raw-jet instance; the path runs hltPfDeepFlavourJetTagsModEta2p4 on corrected jets",
    "HLT_DoublePFPuppiJets128_DoublePFPuppiBTagDeepFlavour_2p4":
        "b tag: the nano DeepFlavour is the raw-jet instance; the path runs hltPfDeepFlavourJetTagsModEta2p4 on corrected jets",
    "HLT_DoubleMediumDeepTauPFTauHPS35_eta2p1":
        "HPS taus exist only where a tau path ran the HPS step; track-finding discriminator assumed true",
    "HLT_Ele30_WPTight_L1Seeded_LooseDeepTauPFTauHPS30_eta2p1_CrossL1":
        "HPS taus exist only where a tau path ran the HPS step; track-finding discriminator assumed true",
    "HLT_IsoMu20_eta2p1_LooseDeepTauPFTauHPS27_eta2p1_CrossL1":
        "HPS taus exist only where a tau path ran the HPS step; track-finding discriminator assumed true",
    "HLT_Mu17_TrkIsoVVL_Mu8_TrkIsoVVL_DZ_FromL1TkMuon":
        "muon vz approximated by hltMuon_dZ (candidate vz not stored)",
    "HLT_TriMu_10_5_5_DZ_FromL1TkMuon":
        "muon vz approximated by hltMuon_dZ; GT triplet: one shared triplet with all three pairs |dz| <= 1 cm "
        "(the HLT counts pairs over all algo objects)",
    "HLT_Photon187_L1Seeded": "L1TTkEmFilter reads Layer-1 TkEm, the nano has the Layer-2 L1tkPhoton",
    "HLT_Photon187_Unseeded": "L1TTkEmFilter reads Layer-1 TkEm, the nano has the Layer-2 L1tkPhoton",
}


def num(x) -> str:
    """Compact, exact float formatting (repr of the double, integers without '.0')."""
    x = float(x)
    if x == int(x) and abs(x) < 1e15:
        return str(int(x))
    return repr(x)


def tag(x) -> str:
    """Number for range names: 1.479 -> 1p479."""
    return num(x).replace(".", "p").replace("-", "m")


# ------------------------------------------------------------------------------------------------- data model
@dataclass
class Cut:
    """One filter's single-candidate cut: per |eta| range a list of cut strings ({field} syntax)."""
    label: str
    regions: dict            # range name -> list of cut strings
    ranges: dict             # range name -> [lo, hi)
    note: str = ""

    def key(self):
        return tuple(sorted((r, tuple(c)) for r, c in self.regions.items()))


@dataclass
class Thr:
    """The pT-like cut of a leg: '{L}.<expr> <op> <value>' (L = leg name), possibly per region (e/gamma E_T)."""
    label: str
    expr: str                # e.g. "{L}.pt", "{L}.pt * {L}.jecFactor"
    op: str                  # ">=", ">"
    value: float
    value_ee: Optional[float] = None   # e/gamma: endcap threshold if different
    note: str = ""

    def render(self, leg: str) -> str:
        e = self.expr.format(L=leg)
        if self.value_ee is None or self.value_ee == self.value:
            return f"{e} {self.op} {num(self.value)}"
        if self.value_ee >= 1e6:
            return f"(abs({leg}.eta) < {EB_EE}) & ({e} {self.op} {num(self.value)})"
        return (f"ak.where(abs({leg}.eta) < {EB_EE}, {e} {self.op} {num(self.value)}, "
                f"{e} {self.op} {num(self.value_ee)})")

    def group_key(self):
        return (self.expr, self.op, self.value_ee is None or self.value_ee == self.value)

    def sort_key(self):
        return (self.value, self.value_ee if self.value_ee is not None else self.value)


@dataclass
class CandSet:
    """Candidates passing a filter: collection, cuts, pT cut, L1 match."""
    coll: str
    cuts: list = field(default_factory=list)
    thr: Optional[Thr] = None
    match: Optional[tuple] = None      # (filter label, algo name)

    def extend(self, cut=None, thr=None, match=None):
        s = CandSet(self.coll, list(self.cuts), self.thr, self.match)
        if cut is not None:
            s.cuts.append(cut)
        if thr is not None:
            assert s.thr is None, "two pT cuts in one chain"
            s.thr = thr
        if match is not None:
            s.match = match
        return s

    def labels(self):
        ls = {c.label for c in self.cuts}
        if self.thr is not None:
            ls.add(self.thr.label)
        if self.match is not None:
            ls.add(self.match[0])
        return ls


@dataclass
class Req:
    """>= n candidates of `cset` (label: the counting filter); pair: extra pair condition (HLT2MuonMuonDZ, ...)."""
    label: str
    cset: CandSet
    n: int
    pair: Optional[dict] = None


@dataclass
class EventReq:
    """Event-level requirement (L1 bits, MET, MHT, HT): one leg."""
    label: str
    obj: str                 # object:id
    cut: str                 # threshold with {L}
    note: str = ""


@dataclass
class PathModel:
    name: str
    reqs: list = field(default_factory=list)
    events: list = field(default_factory=list)
    notes: list = field(default_factory=list)      # comments for the seed (implied / approximated filters)
    gt_triplet_dz: bool = False


# ----------------------------------------------------------------------------------------------- cut builders
def eg_var(vartag):
    lab, _, inst = vartag.partition(":")
    if inst:
        return EG_VARTAG[inst]
    for k, v in EG_VARTAG.items():
        if lab.startswith(k):
            return v
    raise KeyError(vartag)


def eg_quadratic(f, eta_filter):
    """HLTEgammaGenericQuadratic(Eta)Filter: var <= A + B*E + C*E^2 per |eta| region (E = SC energy, or
    E_T = SC energy / cosh(eta) if useEt); no rho correction in this menu (checked)."""
    assert not f["doRhoCorrection"] and f["energyLowEdges"] == [0.0], f["label"]
    var = eg_var(f["varTag"])
    val = f"abs({{{var}}})" if f.get("useAbs", False) else f"{{{var}}}"
    energy = "({scEnergy} / np.cosh({eta}))" if f["useEt"] else "{scEnergy}"
    op = "<=" if f["lessThan"] else ">="
    if eta_filter:
        b1, b2 = f["etaBoundaryEB12"], f["etaBoundaryEE12"]
        regs = [("EB1", 0.0, b1), ("EB2", b1, EB_EE), ("EE1", EB_EE, b2), ("EE2", b2, 7.0)]
    else:
        regs = [("EB", 0.0, EB_EE), ("EE", EB_EE, 7.0)]
    per = {}
    for r, lo, hi in regs:
        a, b, c = f[f"thrRegular{r}"][0], f[f"thrOverE{r}"][0], f[f"thrOverE2{r}"][0]
        terms = [num(a)] if (a != 0 or (b == 0 and c == 0)) else []
        if b != 0:
            terms.append(f"{energy} * {num(b)}")
        if c != 0:
            terms.append(f"{energy} * {energy} * {num(c)}")
        per[(lo, hi)] = f"{val} {op} {' + '.join(terms)}"
    # merge identical neighbouring regions
    regions, ranges = {}, {}
    items = list(per.items())
    merged = []
    for (lo, hi), s in items:
        if merged and merged[-1][2] == s and merged[-1][1] == lo:
            merged[-1] = (merged[-1][0], hi, s)
        else:
            merged.append((lo, hi, s))
    if len(merged) == 1:
        regions["inclusive"] = [merged[0][2]]
    else:
        for lo, hi, s in merged:
            name = f"eta_{tag(lo)}_{tag(hi)}"
            regions[name] = [s]
            ranges[name] = [lo, hi]
    note = ", ".join((["E_T"] if f["useEt"] else []) + (["useAbs"] if f.get("useAbs") else []))
    return Cut(f["label"], regions, ranges, note)


def mu_generic(f):
    """HLTMuonGenericFilter: iso <= thrRegular, or iso / E_T <= thrOverE (E_T = energy / cosh(eta)); one energy bin."""
    assert not f["doRhoCorrection"] and f["energyLowEdges"] == [0.0], f["label"]
    var = next(v for k, v in MU_VARTAG.items() if k in f["varTag"])
    e = "({energy} / np.cosh({eta}))" if f["useEt"] else "{energy}"

    def one(reg, ove):
        parts = []
        if reg >= 0:
            parts.append(f"({{{var}}} <= {num(reg)})")
        if ove >= 0:
            parts.append(f"({{{var}}} / {e} <= {num(ove)})")
        return " | ".join(parts) if len(parts) > 1 else parts[0][1:-1]

    eb = one(f["thrRegularEB"][0], f["thrOverEEB"][0])
    ee = one(f["thrRegularEE"][0], f["thrOverEEE"][0])
    assert f["thrOverE2EB"][0] <= 0 and f["thrOverE2EE"][0] <= 0
    note = f"thrRegular {num(f['thrRegularEB'][0])} (< 0: no absolute cut), thrOverE {num(f['thrOverEEB'][0])}"
    if eb == ee:
        return Cut(f["label"], {"inclusive": [eb]}, {}, note)
    return Cut(f["label"], {"EB": [eb], "EE": [ee]}, {"EB": [0, EB_EE], "EE": [EB_EE, 7]}, note)


def mu_iso_cut(f):
    """HLTMuonIsoFilter: the cut value is in the isolation producer's name (...Cut0p07)."""
    m = re.search(r"Cut(\d+)p(\d+)$", f["DepTag"][0])
    c = float(f"{m.group(1)}.{m.group(2)}")
    return Cut(f["label"], {"inclusive": [f"{{trkRelIso}} < {num(c)}"]}, {})


def tau_wp(s):
    head = s.split(";")[0].replace("double", "")
    p = {k.strip(): float(v) for k, v in (x.split("=") for x in head.split(","))}
    t1, t2, t3, x1, x2, x3 = (num(p[k]) for k in ("t1", "t2", "t3", "x1", "x2", "x3"))
    return (f"ak.where({{pt}} <= {x1}, {t1}, ak.where({{pt}} >= {x3}, {t3}, ak.where({{pt}} < {x2}, "
            f"({t2} - {t1}) / ({x2} - {x1}) * ({{pt}} - {x1}) + {t1}, "
            f"({t3} - {t2}) / ({x3} - {x2}) * ({{pt}} - {x2}) + {t2})))")


def eta_cut(label, max_eta=None, min_eta=None, strict=False):
    cuts = []
    if max_eta is not None and max_eta >= 0 and max_eta < 1e98:
        cuts.append(f"abs({{eta}}) {'<' if strict else '<='} {num(max_eta)}")
    if min_eta is not None and min_eta >= 0:
        cuts.append(f"abs({{eta}}) >= {num(min_eta)}")
    return Cut(label, {"inclusive": cuts}, {}) if cuts else None


def l1_bits(expr):
    """PathStatusFilter expression -> bit fields of the `L1` record (the nano stores 'a and b' as one bit)."""
    if " and " in expr:
        return "{L}." + "_".join(s.strip() for s in expr.split(" and ")) + "_final"
    seeds = [s.strip() for s in expr.split(" or ")]
    if len(seeds) == 1:
        return "{L}." + seeds[0] + "_final"
    return "(" + " | ".join("{L}." + s + "_final" for s in seeds) + ")"


# ---------------------------------------------------------------------------------------------- path parsing
def parse_path(name, chain):
    pm = PathModel(name)
    sets = {}
    taus_all = CandSet("hltHpsPFTau")
    for f in chain:
        ty, lab = f["type"], f["label"]
        if ty in PASSIVE and ty != "HLTEgammaTriggerFilterObjectWrapper":
            continue
        # ---------------------------------------------------------------- L1
        if ty == "PathStatusFilter":
            pm.events.append(EventReq(lab, "L1:default", l1_bits(f["logicalExpression"]),
                                      f"L1 seed: {f['logicalExpression']}"))
        elif ty == "HLTP2GTTauFilter":
            pm.events.append(EventReq(lab, "L1:default", l1_bits(" or ".join(f["l1GTAlgoNames"])),
                                      f"L1 algo bit(s) {f['l1GTAlgoNames']} (minN 1, minPt 5: the algo's own objects)"))
        elif ty == "L1TTkEmFilter":
            pm.reqs.append(Req(lab, CandSet("L1tkPhoton", [tkem_cut(f)], None), int(f["MinN"])))
        # ---------------------------------------------------------------- e/gamma
        elif ty == "HLTEgammaTriggerFilterObjectWrapper":
            coll = "hltEg" + f["candIsolatedTag"].replace("hltEgammaCandidates", "")
            sets[lab] = CandSet(coll)
        elif ty == "HLTEgammaEtFilter":
            thr = Thr(lab, "{L}.pt", ">=", f["etcutEB"], f["etcutEE"],
                      "E_T >= etcutEB (|eta| < 1.479) / etcutEE")
            s = sets[f["inputTag"]].extend(thr=thr)
            sets[lab] = s
            pm.reqs.append(Req(lab, s, int(f["ncandcut"])))
        elif ty in ("HLTEgammaGenericQuadraticFilter", "HLTEgammaGenericQuadraticEtaFilter"):
            s = sets[f["candTag"]].extend(cut=eg_quadratic(f, ty.endswith("EtaFilter")))
            sets[lab] = s
            pm.reqs.append(Req(lab, s, int(f["ncandcut"])))
        elif ty == "HLTElectronPixelMatchFilter":
            assert not f["pixelVeto"] and not f["useS"] and f["npixelmatchcut"] == 1.0
            cut = Cut(lab, {"inclusive": ["{pixelMatchS2} < 3e38"]}, {}, ">= 1 pixel seed (no seed: s2 = FLT_MAX)")
            s = sets[f["candTag"]].extend(cut=cut)
            sets[lab] = s
            pm.reqs.append(Req(lab, s, int(f["ncandcut"])))
        # ---------------------------------------------------------------- muons
        elif ty == "HLTMuonTrkL1TkMuFilter":
            assert len(f["l1GTAlgoNames"]) == 1, lab
            algo = f["l1GTAlgoNames"][0]
            s = CandSet("hltMuonCand").extend(cut=eta_cut(lab, f["maxAbsEta"]),
                                              thr=Thr(lab, "{L}.pt", ">=", f["minPt"]), match=(lab, algo))
            sets[lab] = s
            pm.reqs.append(Req(lab, s, int(f["minN"])))
        elif ty == "HLTMuonGenericFilter":
            s = sets[f["candTag"]].extend(cut=mu_generic(f))
            sets[lab] = s
            pm.reqs.append(Req(lab, s, int(f["ncandcut"])))
        elif ty == "HLTMuonIsoFilter":
            s = sets[f["PreviousCandTag"]].extend(cut=mu_iso_cut(f))
            sets[lab] = s
            pm.reqs.append(Req(lab, s, int(f["MinN"])))
        elif ty == "HLT2MuonMuonDZ":
            assert f["inputTag1"] == f["inputTag2"]
            s = sets[f["inputTag1"]]
            npairs = int(f["MinN"])
            pm.reqs.append(Req(lab, s, 2 if npairs == 1 else 3,
                               pair=dict(kind="mudz", maxdz=f["MaxDZ"], mindr=f["MinDR"], minpix=f["MinPixHitsForDZ"],
                                         npairs=npairs)))
        elif ty == "HLT2L1P2GTCandL1P2GTCandDZ":
            algo = f["l1GTAlgoName1"]
            nlegs = len(GT_MU[algo])
            if nlegs == 2 and f["MinN"] == 1 and f["MaxDZ"] >= GT_MU_CORR[algo][(0, 1)].get("maxDz", 1e9) and f["MinDR"] < 0:
                pm.notes.append(f"{lab}: >= 1 pair of {algo} objects with |dz| <= {num(f['MaxDZ'])}: implied by the "
                                f"algo (its objects are pairs with |dz| <= 1 cm)")
            elif nlegs == 3:
                pm.gt_triplet_dz = True
                pm.notes.append(f"{lab}: >= {f['MinN']} pairs of {algo} objects with "
                                + (f"|dz| <= {num(f['MaxDZ'])}" if f["MaxDZ"] > 0 else f"dR > {num(f['MinDR'])}")
                                + ": approximated by one triplet with all three pairs passing")
            else:
                raise NotImplementedError(lab)
            pm.events.append(EventReq(lab + "_bit", "L1:default", "{L}." + algo + "_final",
                                      f"the {algo} objects exist only if the algo fired"))
        # ---------------------------------------------------------------- jets, sums
        elif ty == "HLT1PFJet":
            corrected = f["inputTag"] == "hltAK4PFPuppiJetsCorrected"
            assert corrected or f["inputTag"] == "hltAK4PFPuppiJets", lab
            expr = "{L}.pt * {L}.jecFactor" if corrected else "{L}.pt"
            s = CandSet("hltAK4PuppiJet").extend(cut=eta_cut(lab, f["MaxEta"], f["MinEta"]),
                                                 thr=Thr(lab, expr, ">=", f["MinPt"],
                                                         note="corrected pT = pt * jecFactor" if corrected else
                                                         "raw jet pT (hltAK4PFPuppiJets)"))
            sets[lab] = s
            pm.reqs.append(Req(lab, s, int(f["MinN"])))
        elif ty == "HLT2PFJetPFJet":
            assert f["inputTag1"] == f["inputTag2"]
            s = sets[f["inputTag1"]]
            assert f["MinN"] == 1 and f["MaxDelR"] >= 1000 and f["MaxMinv"] >= 1e7 and f["MaxDphi"] >= 1e7
            pm.reqs.append(Req(lab, s, 2, pair=dict(kind="deta", mindeta=f["MinDeta"], maxdeta=f["MaxDeta"])))
        elif ty == "HLTHtMhtFilter":
            prod = f["htLabels"][0]
            fld = {"hltPFPuppiHT": "ht", "hltHtMhtPFPuppiCentralJetsQuadC30MaxEta2p4": "htQuad"}[prod]
            assert f["minMht"] == [0.0] and f["minMeff"] == [0.0]
            pm.events.append(EventReq(lab, "hltPuppiHTemu:default", "{L}." + fld + " > " + num(f["minHt"][0]),
                                      f"{prod}: sum of corrected jet pT > 30, |eta| < 2.4"
                                      + (", >= 4 jets" if fld == "htQuad" else "")))
        elif ty == "HLTMhtFilter":
            assert f["mhtLabels"][0] == "hltPFPuppiMHT"
            pm.events.append(EventReq(lab, "hltPFPuppiHT:hltmenu", "{L}.mhtPt > " + num(f["minMht"][0]),
                                      "hltPFPuppiMHT = nano hltPFPuppiHT_mhtPt"))
        elif ty == "HLT1PFMET":
            assert f["inputTag"] == "hltPFPuppiMETTypeOne"
            pm.events.append(EventReq(lab, "hltPFPuppiMET:hltmenu", "{L}.pt >= " + num(f["MinPt"]),
                                      "type-1 PUPPI MET"))
        elif ty == "HLTPFJetTag":
            if "DeepCSV" in f["JetTags"]:
                raise NotImplementedError("DeepCSV")
            cuts = [Cut(lab + "_jets", {"inclusive": ["abs({eta}) <= 2.4"]}, {},
                        "jets of hltPFPuppiJetForBtagEta2p4 (hltPFPuppiJetForBtagSelectorEta2p4)"),
                    Cut(lab, {"inclusive": [f"{{DeepFlavour_prob_b}} >= {num(f['MinTag'])}"]
                              + ([f"{{DeepFlavour_prob_b}} <= {num(f['MaxTag'])}"] if f["MaxTag"] < 1e5 else [])},
                        {}, f"{f['JetTags']} (approx.: the nano score is the raw-jet DeepFlavour instance)")]
            s = CandSet("hltAK4PuppiJet", cuts, Thr(lab + "_jets", "{L}.pt * {L}.jecFactor", ">=", 30.0,
                                                    note="corrected pT >= 30 (hltPFPuppiJetForBtagSelectorEta2p4)"))
            pm.reqs.append(Req(lab, s, int(f["MinJets"])))
        # ---------------------------------------------------------------- taus
        elif ty == "PFTauSelector":
            if f["discriminatorContainers"]:
                parts = [p.strip() for p in f["cut"].split("&&")]
                ptc = float(parts[0].split(">")[1])
                etac = float(parts[1].split("<")[1]) if len(parts) > 1 else None
                wp = tau_wp(f["discriminatorContainers"][0]["workingPoints"][0])
                cs = [f"{{pt}} > {num(ptc)}"] + ([f"abs({{eta}}) < {num(etac)}"] if etac is not None else [])
                cs.append(f"{{deepTauVSjet}} > {wp}")
                sets[lab] = taus_all.extend(cut=Cut(lab, {"inclusive": cs}, {},
                                                    f"'{f['cut']}' and DeepTau vs jet > pT-dependent WP"))
            else:
                disc = f["discriminators"][0]["discriminator"]
                if "ChargedIsolation" in disc:
                    raise NotImplementedError("charged isolation")
                sets[lab] = taus_all.extend(cut=Cut(lab, {"inclusive": []}, {},
                                                    f"{disc}: not in the nano, assumed true"))
        elif ty == "HLT1PFTau":
            base = sets.get(f["inputTag"], taus_all)
            s = base.extend(cut=eta_cut(lab, f["MaxEta"]), thr=Thr(lab, "{L}.pt", ">=", f["MinPt"]))
            pm.reqs.append(Req(lab, s, int(f["MinN"])))
        elif ty == "TauTagFilter":
            assert f["taus"] == "hltAK4PFPuppiJets" and not f["usePtCorr"] and not f["matchWithSeeds"]
            cut = Cut(lab, {"inclusive": [f"abs({{eta}}) < {num(f['maxEta'])}",
                                          f"{{ParT_TauvsAll}} > {f['selection']}"]}, {}, "ParT TauvsAll on raw jets")
            s = CandSet("hltAK4PuppiJet", [cut], Thr(lab, "{L}.pt", ">", f["minPt"], note="raw jet pT"))
            pm.reqs.append(Req(lab, s, int(f["nExpected"])))
        else:
            raise NotImplementedError(f"{name}: {ty} ({lab})")
    return pm


def tkem_cut(f):
    """L1TTkEmFilter (Photon187) on the nano L1tkPhoton: offline pT (barrel scaling for |eta| < 1.5) >= MinPt,
    quality masks Quality1 (|eta| < MaxAbsEta1) / Quality2 (MinAbsEta2 <= |eta| <= MaxAbsEta2); TrkIsolation 99999."""
    sb, se = f["Scalings"]["barrel"], f["Scalings"]["endcap"]
    assert f["Qual1IsMask"] and f["Qual2IsMask"] and f["TrkIsolation"][0] > 9e4
    assert f["MaxAbsEta1"] == f["MinAbsEta2"] == EB_EE

    def off(s):
        t = [num(s[0]), f"{{pt}} * {num(s[1])}"] + ([f"{{pt}} * {{pt}} * {num(s[2])}"] if s[2] else [])
        return " + ".join(t) + f" >= {num(f['MinPt'])}"

    regions = {
        "inclusive": [f"abs({{eta}}) < {num(f['MaxAbsEta2'])}"],
        "eta_0_1p479": [f"({{hwQual}} & {f['Quality1']}) > 0", off(sb)],
        "eta_1p479_1p5": [f"({{hwQual}} & {f['Quality2']}) > 0", off(sb)],
        "eta_1p5_7": [f"({{hwQual}} & {f['Quality2']}) > 0", off(se)],
    }
    ranges = {"eta_0_1p479": [0, EB_EE], "eta_1p479_1p5": [EB_EE, 1.5], "eta_1p5_7": [1.5, 7]}
    return Cut(f["label"], regions, ranges, "offline pT from the barrel scaling below |eta| 1.5 (as the C++ filter); "
               "the isolation eta bins exclude |eta| = 0 and 1.479 exactly (not applied)")


# ----------------------------------------------------------------------------------------- requirement logic
def prune(reqs):
    """Drop requirements implied by another one: same collection, its filters a subset, n not larger, no pair cut."""
    out = []
    for i, a in enumerate(reqs):
        implied = False
        for j, b in enumerate(reqs):
            if i == j or a.cset.coll != b.cset.coll or a.pair is not None:
                continue
            if a.cset.labels() <= b.cset.labels() and a.n <= b.n:
                if a.cset.labels() == b.cset.labels() and a.n == b.n and b.pair is None and j > i:
                    continue      # identical: keep the first
                implied = True
                break
        if not implied:
            out.append(a)
    return out


def id_key(cset):
    return (cset.coll, tuple(c.key() for c in cset.cuts if c.regions), cset.match[1] if cset.match else None,
            cset.thr.group_key() if cset.thr else None)


@dataclass
class Group:
    """Requirements on one object id: legs with thresholds (all distinct candidates)."""
    coll: str
    cuts: list
    match: Optional[tuple]
    legs: list                         # list of (Thr or None, filter label)
    reqs: list
    pair: Optional[dict] = None
    key: Optional[tuple] = None


def group_reqs(reqs):
    """Requirements with the same id cuts (and pT-cut form) form one chain: legs above the highest threshold first,
    then n_k - n_(k-1) legs above the next one, all distinct. Pair requirements stay alone."""
    groups = []
    for r in reqs:
        if r.pair is not None:
            groups.append(Group(r.cset.coll, r.cset.cuts, r.cset.match, [(r.cset.thr, r.label)] * r.n, [r], r.pair))
            continue
        k = id_key(r.cset)
        for g in groups:
            if g.pair is None and g.key == k:
                g.reqs.append(r)
                break
        else:
            groups.append(Group(r.cset.coll, r.cset.cuts, r.cset.match, [], [r], key=k))
    for g in groups:
        if g.pair is not None:
            continue
        rs = sorted(g.reqs, key=lambda r: ((r.cset.thr.sort_key() if r.cset.thr else (0, 0)), r.n), reverse=True)
        legs, have = [], 0
        for r in rs:
            for _ in range(r.n - have):
                legs.append((r.cset.thr, r.label))
            have = max(have, r.n)
        g.legs = legs
        if len(g.reqs) > 1:       # identical cuts up to the labels: keep all labels for the comments
            g.cuts = merge_cut_labels([r.cset.cuts for r in g.reqs])
    return groups


def merge_cut_labels(cut_lists):
    out = []
    for cs in zip(*[[c for c in cl if c.regions] for cl in cut_lists]):
        labels = sorted({c.label for c in cs})
        out.append(Cut(", ".join(labels), cs[0].regions, cs[0].ranges, cs[0].note))
    return out


# ----------------------------------------------------------------------------------------------- YAML writing
def q(s):
    return json.dumps(s)


class ObjectIds:
    """Collects the generated ids per object, de-duplicating identical GT ids."""

    def __init__(self):
        self.ids = {}            # obj -> {id: (lines)}

    def add(self, obj, idname, lines):
        d = self.ids.setdefault(obj, {})
        if idname in d:
            assert d[idname] == lines, (obj, idname)
        d[idname] = lines


def id_lines(label, cuts, comment_lines, extra_ranges=None):
    """YAML lines (indented for under `ids:`) of one id."""
    ranges = {}
    for c in cuts:
        ranges.update(c.ranges)
    if extra_ranges:
        ranges.update(extra_ranges)
    L = [f"      # {x}" for x in comment_lines]
    L.append(f"      label: {q(label)}")
    L.append("      apply_scalings: false")
    if ranges:
        L.append("      eta_ranges:")
        L.append("        inclusive: [0, 7]")
        for r, (lo, hi) in ranges.items():
            L.append(f"        {r}: [{num(lo)}, {num(hi)}]")
    L.append("      cuts:")
    by_region = {}
    for c in cuts:
        for r, cl in c.regions.items():
            for s in cl:
                by_region.setdefault(r, []).append((s, c))
        if not any(c.regions.values()):
            by_region.setdefault("inclusive", [])
            by_region["inclusive"].append((None, c))
    if "inclusive" not in by_region:
        by_region = {"inclusive": [], **by_region}
    for r in ["inclusive"] + [x for x in by_region if x != "inclusive"]:
        items = by_region[r]
        real = [(s, c) for s, c in items if s is not None]
        if not real:
            L.append(f"        {r}: []")
        else:
            L.append(f"        {r}:")
        for s, c in items:
            note = f" ({c.note})" if c.note else ""
            if s is None:
                L.append(f"          # {c.label}: no cut{note}")
            else:
                L.append(f"          - {q(s)}   # {c.label}{note}")
    return L


def gt_leg_cut(algo, k):
    leg = GT_MU[algo][k]
    regs = {"inclusive": [f"abs({{eta}}) < {num(leg['eta'])}", f"({{hwQual}} & {leg['q']}) == {leg['q']}"]}
    if leg["thr"] is None:
        return Cut(f"{algo} leg {k + 1}", regs, {}, "no pT cut")
    for name, t in zip(("barrel", "overlap", "endcap"), leg["thr"]):
        regs[name] = [f"{{pt}} * 32 > {math.floor(t * 32 + 1e-9)}"]
    return Cut(f"{algo} leg {k + 1}", regs, {"barrel": [0, 0.83], "overlap": [0.83, 1.24], "endcap": [1.24, 7]},
               f"pT > {', '.join(num(x) for x in leg['thr'])} GeV in |eta| < 0.83 / 1.24 / ..., LSB 1/32")


def load_gt_menu(path):
    """Fill GT_MU / GT_MU_CORR from the dump of dump_gt_menu.py (only GMTTkMuons legs; other legs of mixed algos,
    e.g. the tau of pPuppiTauTkMuon42_18, are covered by the L1 bit leg of the seed)."""
    gt = json.load(open(path))
    assert abs(gt["scales"]["pT_lsb"] - GT_PT_LSB) < 1e-12, gt["scales"]
    known = {"tag", "minEta", "maxEta", "regionsAbsEtaLowerBounds", "qualityFlags", "regionsMinPt", "minPt",
             "maxPrimVertDz", "primVertex", "label", "type", "primVertTag"}
    for algo, conds in gt["algos"].items():
        if len(conds) != 1:
            continue
        c = conds[0]
        colls = [c] if c["type"] == "L1GTSingleObjectCond" else [c[k] for k in sorted(c) if k.startswith("collection")]
        idx = [i for i, x in enumerate(colls) if x["tag"].endswith(":GMTTkMuons")]
        if not idx:
            continue
        legs = []
        for i in idx:
            x = colls[i]
            extra = set(x) - known
            assert not extra, f"{algo}: unsupported GT cuts {extra}"
            assert x["minEta"] == -x["maxEta"] and x["regionsAbsEtaLowerBounds"] == GT_MU_REGIONS, (algo, x)
            thr = x.get("regionsMinPt") or ([x["minPt"]] * 3 if "minPt" in x else None)   # None: no pT cut
            leg = dict(eta=x["maxEta"], q=x.get("qualityFlags", 0), thr=tuple(thr) if thr else None)
            if "maxPrimVertDz" in x:
                assert x.get("primVertex", 0) == 0, (algo, x)
                leg["pvdz"] = x["maxPrimVertDz"]
            legs.append(leg)
        GT_MU[algo] = legs
        corr = {}
        if len(idx) == 2 and len(colls) == 2:
            corr[(0, 1)] = {k: c[k] for k in ("maxDz", "minDR") if k in c}
        elif len(idx) == 3:
            for a, b in ((0, 1), (0, 2), (1, 2)):
                corr[(a, b)] = dict(c.get(f"correl{a + 1}{b + 1}", {}))
        GT_MU_CORR[algo] = corr


class SeedBuilder:
    def __init__(self, short, ids: ObjectIds):
        self.short = short
        self.ids = ids
        self.legs = []           # (name, obj, threshold, comment, unique)
        self.cross = []          # (mask, comment)

    def leg(self, obj, thr, comment, unique=True):
        name = f"leg{len(self.legs) + 1}"
        self.legs.append((name, obj, thr.format(L=name) if thr is not None else None, comment, unique))
        return name

    def gt_id(self, algo, which):
        """L1GTgmtTkMuon id of algo leg(s) `which` (tuple of leg indices)."""
        idname = f"{algo}_leg" + "".join(str(k + 1) for k in which)
        cuts = [gt_leg_cut(algo, k) for k in which]
        lines = id_lines(f"GT tkMuon, {algo} leg(s) {', '.join(str(k + 1) for k in which)}",
                         merge_regions(cuts),
                         [f"P2GT {algo}: leg(s) {', '.join(str(k + 1) for k in which)} (rebuilt from L1GTgmtTkMuon; "
                          "TODO: the stored P2GT algo-block objects)"])
        self.ids.add("L1GTgmtTkMuon", idname, lines)
        return f"L1GTgmtTkMuon:{idname}:inclusive"

    def match_l3(self, mu_leg, algo, triplet=None):
        """Legs and cross masks: L3 muon `mu_leg` within dR < 0.3 of an object of the fired `algo`."""
        legs = GT_MU[algo]
        if len(legs) == 1:
            g = self.leg(self.gt_id(algo, (0,)), "{L}.pt >= 0", f"{algo} object matched to {mu_leg}", unique=False)
            self.cross.append((f"{mu_leg}.deltaR({g}) < {L3_MATCH_DR}", f"{mu_leg}: L3-L1 match (HLTMuonTrkL1TkMuFilter)"))
            if "pvdz" in legs[0]:
                pv = self.pv_leg()
                self.cross.append((f"abs({g}.z0 - {pv}.z0) < {num(legs[0]['pvdz'])}", f"{algo}: |z0 - PV z0|"))
        elif len(legs) == 2:
            a = self.leg(self.gt_id(algo, (0,)), "{L}.pt >= 0", f"{algo} pair object (leg 1) for {mu_leg}", unique=False)
            b = self.leg(self.gt_id(algo, (1,)), "{L}.pt >= 0", f"{algo} pair object (leg 2) for {mu_leg}", unique=False)
            cc = GT_MU_CORR[algo][(0, 1)]
            if "maxDz" in cc:
                self.cross.append((f"abs({a}.z0 - {b}.z0) <= {num(cc['maxDz'])}", f"{algo} pair: |dz| <= {num(cc['maxDz'])} cm"))
            if "minDR" in cc:
                self.cross.append((f"{a}.deltaR({b}) > {num(cc['minDR'])}", f"{algo} pair: dR > {num(cc['minDR'])}"))
            self.cross.append((f"({mu_leg}.deltaR({a}) < {L3_MATCH_DR}) | ({mu_leg}.deltaR({b}) < {L3_MATCH_DR})",
                               f"{mu_leg}: L3-L1 match to an object of a valid {algo} pair"))
        else:
            x, y, z = triplet
            self.cross.append((f"({mu_leg}.deltaR({x}) < {L3_MATCH_DR}) | ({mu_leg}.deltaR({y}) < {L3_MATCH_DR}) | "
                               f"({mu_leg}.deltaR({z}) < {L3_MATCH_DR})",
                               f"{mu_leg}: L3-L1 match to an object of the {algo} triplet"))

    def triplet(self, algo, all_pairs_dz):
        x = self.leg(self.gt_id(algo, (0, 1, 2)), "{L}.pt >= 0", f"{algo} triplet, leading object (legs 1-3)",
                     unique=False)
        y = self.leg(self.gt_id(algo, (1, 2)), "{L}.pt >= 0", f"{algo} triplet object (legs 2, 3)")
        z = self.leg(self.gt_id(algo, (1, 2)), "{L}.pt >= 0", f"{algo} triplet object (legs 2, 3)")
        cc = GT_MU_CORR[algo]
        assert cc[(0, 1)] == cc[(0, 2)] and "maxDz" not in cc[(1, 2)], (algo, cc)   # what the leg assignment assumes
        if "maxDz" in cc[(0, 1)]:
            d = num(cc[(0, 1)]["maxDz"])
            self.cross.append((f"abs({x}.z0 - {y}.z0) <= {d}", f"{algo}: lead |dz| <= {d} cm"))
            self.cross.append((f"abs({x}.z0 - {z}.z0) <= {d}", f"{algo}: lead |dz| <= {d} cm"))
        if all_pairs_dz:
            self.cross.append((f"abs({y}.z0 - {z}.z0) <= 1", "GT dz filter: third pair |dz| <= 1 cm (approx.)"))
        self.cross.append((f"{x}.deltaR({y}) > 0", f"{algo}: dR > 0"))
        self.cross.append((f"{x}.deltaR({z}) > 0", f"{algo}: dR > 0"))
        self.cross.append((f"{y}.deltaR({z}) > 0", f"{algo}: dR > 0"))
        return (x, y, z)

    def pv_leg(self):
        for name, obj, *_ in self.legs:
            if obj.startswith("L1GTPV:"):
                return name
        self.ids.add("L1GTPV", "first", id_lines("GT primary vertex", [], ["all GT PVs; the seed leg takes the first"]))
        return self.leg("L1GTPV:first:inclusive", "{L}.idx == 0", "first GT primary vertex (L1GTPV[0])")

    def render(self, seed, header):
        out = [f"# {h}" if h else "#" for h in header]
        out.append(f"{seed}:")
        if not self.cross:
            out.append("  cross_masks: []")
        else:
            out.append("  cross_masks:")
            for m, c in self.cross:
                out.append(f"    - {q(m)}   # {c}")
        for name, obj, thr, comment, unique in self.legs:
            out.append(f"  {name}:   # {comment}")
            out.append(f"    obj: {obj}")
            out.append(f"    threshold_cut: {q(thr) if thr is not None else 'null'}")
            if not unique:
                out.append("    unique: false")
        return out


def merge_regions(cuts):
    """Several GT leg cuts on one object: keep them as separate Cut entries (same ranges)."""
    return cuts


def build_seed(pm: PathModel, ids: ObjectIds):
    short = pm.name.removeprefix("HLT_")
    sb = SeedBuilder(short, ids)
    reqs = prune(pm.reqs)
    groups = group_reqs(reqs)
    # id names: per path and collection; several ids on one collection get the deciding filter label as suffix
    per_coll = {}
    for g in groups:
        per_coll.setdefault(g.coll, []).append(g)
    triplets = {}
    for g in groups:
        cuts = [c for c in g.cuts if c is not None]
        rep = max(g.reqs, key=lambda r: r.n)          # the requirement naming the id: largest multiplicity
        idname = short if len(per_coll[g.coll]) == 1 else f"{short}__{rep.label}"
        comment = [f"{pm.name}: " + "; ".join(f">= {r.n} passing {r.label}" for r in g.reqs)
                   + ("" if g.legs[0][0] is None else " (pT cut in the seed legs)")]
        if g.match:
            comment.append(f"L3-L1 match to {g.match[1]} objects: cross masks of the seed")
        lines = id_lines(f"{short} ({rep.label})", cuts, comment)
        ids.add(g.coll, idname, lines)
        obj = f"{g.coll}:{idname}:inclusive"
        names = []
        for thr, lab in g.legs:
            t = thr.render("{L}") if thr is not None else "{L}.pt >= 0" if g.coll != "L1tkPhoton" else "{L}.pt >= 0"
            note = f" ({thr.note})" if thr is not None and thr.note else ""
            names.append(sb.leg(obj, t, f"{lab}{note}"))
        if g.pair is not None:
            p = g.pair
            if p["kind"] == "deta":
                a, b = names
                c = []
                if p["mindeta"] > -1000:
                    c.append(f"abs({a}.eta - {b}.eta) >= {num(p['mindeta'])}")
                c.append(f"abs({a}.eta - {b}.eta) <= {num(p['maxdeta'])}")
                for m in c:
                    sb.cross.append((m, f"{g.reqs[0].label}: |delta eta| of a jet pair"))
            elif p["kind"] == "mudz":
                hl = []
                for n in names:
                    ids.add("hltMuon", "aligned", id_lines("HLT L3 muon (aligned with hltMuonCand)", [],
                                                           ["no cut: the hltMuon entry of a hltMuonCand leg (same index)"]))
                    h = sb.leg("hltMuon:aligned:inclusive", "{L}.pt >= 0", f"hltMuon of {n} (dZ, nPixelHits)",
                               unique=False)
                    sb.cross.append((f"{h}.idx == {n}.idx", f"{h} is the hltMuon entry of {n}"))
                    hl.append(h)
                pairs = [(0, 1)] if len(names) == 2 else [(0, 1), (0, 2), (1, 2)]
                for i, j in pairs:
                    sb.cross.append((f"{names[i]}.deltaR({names[j]}) >= {num(p['mindr'])}",
                                     f"{g.reqs[0].label}: dR >= MinDR"))
                    dz = f"abs({hl[i]}.dZ - {hl[j]}.dZ) <= {num(p['maxdz'])}"
                    if p["minpix"] > 0:
                        dz = (f"(({hl[i]}.nPixelHits < {p['minpix']}) | ({hl[j]}.nPixelHits < {p['minpix']}) | "
                              f"({dz}))")
                    sb.cross.append((dz, f"{g.reqs[0].label}: |dz| <= MaxDZ (vz ~ hltMuon_dZ)"
                                     + (f" if both have >= {p['minpix']} pixel hits" if p["minpix"] > 0 else "")))
                if p["npairs"] > 1:
                    pm.notes.append(f"{g.reqs[0].label}: >= {p['npairs']} pairs: approximated by 3 candidates with "
                                    "all three pairs passing")
        if g.match:
            algo = g.match[1]
            trip = None
            if len(GT_MU[algo]) == 3:
                if algo not in triplets:
                    triplets[algo] = sb.triplet(algo, pm.gt_triplet_dz)
                trip = triplets[algo]
            for n in names:
                sb.match_l3(n, algo, trip)
    for e in pm.events:
        obj = e.obj
        if obj == "L1:default" and any(o == obj and t == e.cut.format(L=n) for n, o, t, *_ in sb.legs):
            continue
        sb.leg(obj, e.cut, f"{e.label}: {e.note}")
    return sb


def fmt_chain(chain):
    out = []
    for f in chain:
        if f["type"] in PASSIVE:
            continue
        n = f.get("ncandcut", f.get("MinN", f.get("minN", f.get("MinJets", f.get("nExpected", "")))))
        out.append(f"  {f['label']} [{f['type']}]" + (f" n>={n}" if n != "" else ""))
    return out


# ------------------------------------------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("menu", nargs="?", default="scripts/hlt/menu_filters.json", help="menu dump (default: scripts/hlt/menu_filters.json)")
    ap.add_argument("--objects-out", default="configs/V50nano/objects/hlt_menu_generated.yaml")
    ap.add_argument("--menu-out", default="configs/V50nano/rate_table/hlt_menu_generated_menu_cfg.yml")
    ap.add_argument("--gt-menu", default="scripts/hlt/gt_menu.json",
                    help="P2GT menu dump of dump_gt_menu.py (default: scripts/hlt/gt_menu.json)")
    # header text only (the release the dumps come from, the menu-tools version and run config to quote)
    ap.add_argument("--release", default="CMSSW_17_0_0_pre6")
    ap.add_argument("--version", default="V50nano_170pre6HLTv2mu")
    ap.add_argument("--run-cfg", default="configs/V50nano/rate_table/hlt_menu_generated_cfg.yml")
    args = ap.parse_args()
    objects_ref = "configs/V50nano/objects/" + os.path.basename(args.objects_out)
    menu_ref = "configs/V50nano/rate_table/" + os.path.basename(args.menu_out)
    menu = json.load(open(args.menu))
    load_gt_menu(args.gt_menu)

    ids = ObjectIds()
    seeds, skipped = [], []
    for name, chain in menu.items():
        short = name.removeprefix("HLT_")
        bit = [f"{name}_bit:", "  cross_masks: []", "  leg1:", "    obj: HLT:default",
               f"    threshold_cut: {q('leg1.' + short)}", ""]
        if name in UNSUPPORTED:
            skipped.append((name, UNSUPPORTED[name]))
            seeds += [f"# {name}_emu: NOT GENERATED: {UNSUPPORTED[name]}", "# filter chain:"]
            seeds += ["#" + x for x in fmt_chain(chain)] + [""] + bit
            continue
        pm = parse_path(name, chain)
        sb = build_seed(pm, ids)
        header = [f"{name} ({'APPROXIMATE: ' + APPROXIMATE[name] if name in APPROXIMATE else 'exact up to the nano storage precision'})",
                  "filter chain:"] + fmt_chain(chain)
        if pm.notes:
            header += ["notes:"] + [f"  {x}" for x in pm.notes]
        seeds += sb.render(f"{name}_emu", header) + [""] + bit

    src = os.path.relpath(args.menu) if not os.path.isabs(args.menu) else args.menu
    gen = f"# GENERATED by scripts/hlt/hlt_menu_to_yaml.py from {src}. Edit thresholds here, or regenerate."
    with open(args.menu_out, "w") as f:
        f.write("\n".join([
            gen,
            f"# One seed per HLT path of HLT_75e33 ({args.release}): HLT_<path>_emu, emulated from the nano objects,",
            f"# and HLT_<path>_bit, the stored decision. Objects: {objects_ref}.",
            "# Conventions: legs of one object id are distinct candidates (`unique: false`: may coincide, used for the",
            "# L1 objects an L3 muon is matched to); each id holds all cuts of one HLT leg except the pT / E_T cut, which is",
            "# the leg's threshold_cut. e/gamma E_T cuts with different barrel / endcap thresholds use ak.where on |eta|.",
            f"# Run: rate_table {args.run_cfg} --version {args.version}",
            "# README: configs/V50nano/rate_table/README_hlt_menu_generated.md",
            "", ""] + seeds))
    obj_header = {
        "hltEgL1Seeded": ["label: \"HLT e/gamma candidate (L1-seeded)\"", "match_dR: 0.1", "apply_scalings: false"],
        "hltEgUnseeded": ["label: \"HLT e/gamma candidate (unseeded)\"", "match_dR: 0.1", "apply_scalings: false"],
        "hltPuppiHTemu": ["label: \"HLT PUPPI HT (HLT HT filters)\"", "apply_scalings: false",
                          "# made by menu_tools/caching/make_hlt_emu_ht.py: ht = sum of corrected jet pT (pt * jecFactor)",
                          "# > 30 GeV, |eta| < 2.4 (hltPFPuppiHT); htQuad = the same, 0 if < 4 jets (QuadC30 HT); nJets"],
        "L1GTPV": ["label: \"GT primary vertex\"", "apply_scalings: false"],
    }
    lines = [gen,
             f"# Object ids of the HLT paths of HLT_75e33 ({args.release}) for the generated rate-table seeds",
             f"# ({menu_ref}). Each id = all single-candidate cuts of one",
             "# HLT leg, with the filter label as comment; the pT / E_T cut is in the seed. Objects defined in other files",
             "# (hltMuonCand, L1GTgmtTkMuon, hltMuon, hltAK4PuppiJet, hltHpsPFTau, hltPFPuppiMET/HT, L1tkPhoton) only get",
             "# ids here (menu_tools/utils/objects.py merges the ids of an object over the files).",
             "# Cut syntax: {field} = nano branch without the collection prefix; np / ak are available.",
             "# e/gamma E_T = scEnergy / cosh(eta) (as the C++ filters with useEt), muon E_T = energy / cosh(eta).", ""]
    hltemu_order = ["hltEgL1Seeded", "hltEgUnseeded", "hltMuonCand", "hltMuon", "L1GTgmtTkMuon", "L1GTPV",
                    "hltAK4PuppiJet", "hltPuppiHTemu", "hltPFPuppiMET", "hltPFPuppiHT", "hltHpsPFTau", "L1tkPhoton"]
    ids.add("hltPuppiHTemu", "default", id_lines("HLT PUPPI HT", [], ["one record per event"]))
    ids.add("hltPFPuppiMET", "hltmenu", id_lines("HLT PUPPI MET (type-1)", [], ["one record per event"]))
    ids.add("hltPFPuppiHT", "hltmenu", id_lines("HLT PUPPI MHT", [], ["one record per event"]))
    for obj in hltemu_order + [o for o in ids.ids if o not in hltemu_order]:
        if obj not in ids.ids:
            continue
        lines.append(f"{obj}:")
        for h in obj_header.get(obj, []):
            lines.append(f"  {h}")
        lines.append("  ids:")
        for idname, ls in ids.ids[obj].items():
            lines.append(f"    {idname}:")
            lines += ls
        lines.append("")
    with open(args.objects_out, "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"wrote {args.objects_out} ({sum(len(v) for v in ids.ids.values())} ids) and {args.menu_out} "
          f"({len(menu) - len(skipped)} emulated paths, {len(skipped)} not generated)")
    for n, r in skipped:
        print(f"  not generated: {n}: {r}")


if __name__ == "__main__":
    main()
