"""Run-3 L1 + HLT + offline nano -> menu-tools parquet cache (cache version R3nano_2026HLTv5).

Input: the Run-3 2026-HLT NANO production `v5_2026HLT_fixL1bits_fixPNet` (CMSSW_16_1_2,
`-s L1REPACK:uGT,HLT:GRun,L1Reco,NANO:@PHYS+@L1FULL+@ScoutMonitor --era Run3_2026`, Winter25 premix):
full PHYS nano (offline), Gen, L1 (uGT re-emulated), the re-run 2026 GRun HLT bits, TrigObj, the custom
hltAK4Jet / hltAK4JetPNet tables and the scouting collections.

Output, in the menu-tools cache layout
    <MENU_TOOLS_CACHE>/<version>/<version>_<sample>_<object>.parquet
collections as one list column of records with nano field names `<object>_<field>`, singletons (MET,
Pileup, ...) as flat columns `<object>_<field>`, `EventID` as run / luminosityBlock / event, bits as
per-event records of booleans (`L1`: L1_*; `HLT`: HLT_* / DST_* of the 2026 re-run and `*_pHLT` of the
original Winter25 HLT). Collections are renamed to the menu-tools level prefixes (off* offline, hlt* HLT,
L1* L1) so that the menu tools work unchanged; see OBJECTS below and configs/R3nano/objects/.

All objects of one sample are written from the same per-file arrays, so they are row-aligned by
construction; `--merge` concatenates the chunks of every object in job order (one row group per chunk)
and `--check` verifies that every object has the same row-group sizes and number of rows as EventID.

    # one job (files [job*fpj, (job+1)*fpj) of the sample's file list) -> <cache>/<version>/chunks/
    python3 scripts/run3/make_run3_cache.py --sample TT --files-per-job 15 --job 0
    # after all jobs: merge chunks -> the cache files, then check the alignment
    python3 scripts/run3/make_run3_cache.py --sample TT --files-per-job 15 --merge --check
    # local test on explicit files, into another version
    python3 scripts/run3/make_run3_cache.py --sample TT --version R3nano_test --files f1.root --job 0 --merge

Samples (SAMPLES): the file list is the sorted glob of the sample's task directory, every `stride`-th file
(TT: every 7th of 2,936 files = 420 files); it is written to <cache>/<version>/<version>_<sample>_files.txt.
"""
import argparse
import glob
import os
import re
import sys
import time

import awkward as ak
import numpy as np
import pyarrow.parquet as pq
import uproot

VERSION = "R3nano_2026HLTv5"
BASE = "/eos/cms/store/group/dpg_trigger/comm_trigger/L1Trigger/alobanov/run3/NANO/2026HLT/MC"
SAMPLES = {
    # name: (task directory glob below BASE, stride over the sorted file list)
    "TT": (
        "TT_TuneCP5_13p6TeV_powheg-pythia8/Winter25_TTbar_v5_2026HLT_fixL1bits_fixPNet/260812_203859/*/out_nano_*.root",
        7,
    ),
    "HHbbWW": (
        "GluGlutoHHto2B2WtoLNu2Q_Par-c2-0-kl-1-kt-1_TuneCP5_13p6TeV_powheg-pythia8/"
        "Winter25_HH2b2W_lnuqq_v5_2026HLT_fixL1bits_fixPNet/260812_203826/*/out_nano_*.root",
        1,
    ),
    "HHTo2B2Tau": (
        "GluGluToHHTo2B2Tau_Par-c2-0-kl-1-kt-1_TuneCP5_13p6TeV_powheg-pythia8/"
        "Winter25_HH2b2tau_full_v5_2026HLT_fixL1bits_fixPNet/260814_212433/*/out_nano_*.root",
        1,
    ),
}

# Run-3 2024+ AK4 PUPPI jet ID (JME correctionlib; the 2026 file is a copy of the 2025 one). The nano
# of this release has no Jet_jetId any more: it is evaluated here from the energy fractions.
JETID_JSON = (
    "/cvmfs/cms-griddata.cern.ch/cat/metadata/JME/Run3-26Prompt-Summer24-NanoAODv15/latest/jetid.json.gz"
)

# Collections: output object -> (nano collection, fields). Field names are kept (with the new prefix).
COLLECTIONS = {
    # offline (PHYS nano)
    "offMuon": ("Muon", [
        "pt", "eta", "phi", "mass", "charge", "pdgId", "looseId", "mediumId", "mediumPromptId", "tightId",
        "highPtId", "isGlobal", "isTracker", "isPFcand", "pfRelIso03_all", "pfRelIso04_all", "tkRelIso",
        "miniPFRelIso_all", "dxy", "dz", "genPartFlav"]),
    "offElectron": ("Electron", [
        "pt", "eta", "phi", "mass", "charge", "pdgId", "cutBased", "mvaIso_WP80", "mvaIso_WP90",
        "mvaNoIso_WP90", "pfRelIso03_all", "miniPFRelIso_all", "deltaEtaSC", "hoe", "sieie", "dxy", "dz",
        "convVeto", "lostHits", "genPartFlav"]),
    "offTau": ("Tau", [
        "pt", "eta", "phi", "mass", "charge", "decayMode", "idDecayModeNewDMs", "idDeepTau2018v2p5VSjet",
        "idDeepTau2018v2p5VSe", "idDeepTau2018v2p5VSmu", "rawDeepTau2018v2p5VSjet", "rawPNetVSjet",
        "rawUParTVSjet", "dz", "genPartFlav"]),
    "offJet": ("Jet", [
        "pt", "eta", "phi", "mass", "area", "rawFactor", "chHEF", "neHEF", "chEmEF", "neEmEF", "muEF",
        "chMultiplicity", "neMultiplicity", "nConstituents", "btagPNetB", "btagUParTAK4B", "btagDeepFlavB",
        "btagPNetTauVJet", "hadronFlavour", "partonFlavour", "genJetIdx"]),
    "offFatJet": ("FatJet", ["pt", "eta", "phi", "mass", "msoftdrop", "particleNet_XbbVsQCD", "globalParT3_Xbb",
                             "globalParT3_QCD"]),
    "offOtherPV": ("OtherPV", ["z", "score"]),
    # gen
    "GenJet": ("GenJet", ["pt", "eta", "phi", "mass", "hadronFlavour", "partonFlavour"]),
    "GenVisTau": ("GenVisTau", ["pt", "eta", "phi", "mass", "charge", "status", "genPartIdxMother"]),
    # L1 (uGT re-emulated; objects from the Winter25 emulation in the RAW), bx == 0 only
    "L1Mu": ("L1Mu", ["pt", "eta", "phi", "etaAtVtx", "phiAtVtx", "ptUnconstrained", "hwCharge", "hwQual",
                      "hwIso", "hwDXY", "tfMuonIndex", "bx"]),
    "L1EG": ("L1EG", ["pt", "eta", "phi", "hwIso", "hwQual", "bx"]),
    "L1Tau": ("L1Tau", ["pt", "eta", "phi", "hwIso", "hwQual", "isMerged", "bx"]),
    "L1Jet": ("L1Jet", ["pt", "eta", "phi", "rawEt", "puEt", "bx"]),
    "L1EtSum": ("L1EtSum", ["pt", "phi", "etSumType", "bx"]),
    # HLT (2026 GRun re-run): custom tables and scouting
    "hltAK4Jet": ("hltAK4Jet", [
        "pt", "eta", "phi", "mass", "jetArea", "nConstituents", "chargedHadronEnergyFraction",
        "neutralHadronEnergyFraction", "neutralEmEnergyFraction", "photonEnergyFraction",
        "muonEnergyFraction", "chargedMultiplicity", "neutralMultiplicity"]),
    "hltAK4JetPNet": ("hltAK4JetPNet", [
        "pt", "eta", "phi", "mass", "btagPNet_probb", "btagPNet_probc", "btagPNet_probuds", "btagPNet_probg",
        "btagPNet_probtauhp", "btagPNet_probtauhm", "btagPNet_ptcorr", "btagPNetBvsAll", "btagPNetCvsAll",
        "btagPNetCvsL", "btagPNetTauhvsAll"]),
    "hltScoutMuon": ("ScoutingMuonVtx", [
        "pt", "eta", "phi", "m", "charge", "type", "normchi2", "ecalIso", "hcalIso", "trackIso",
        "nValidPixelHits", "nTrackerLayersWithMeasurement", "nValidRecoMuonHits", "nRecoMuonMatchedStations",
        "trk_dxy", "trk_dz"]),
    "hltScoutMuonNoVtx": ("ScoutingMuonNoVtx", ["pt", "eta", "phi", "m", "charge", "normchi2", "trackIso",
                                                "trk_dxy", "trk_dz"]),
    "hltScoutElectron": ("ScoutingElectron", [
        "pt", "eta", "phi", "m", "dEtaIn", "dPhiIn", "sigmaIetaIeta", "hOverE", "ooEMOop", "missingHits",
        "ecalIso", "hcalIso", "trackIso", "r9", "bestTrack_pt", "bestTrack_charge", "bestTrack_d0",
        "bestTrack_dz"]),
    "hltScoutPFJet": ("ScoutingPFJet", ["pt", "eta", "phi", "m", "jetArea", "chargedHadronEnergy",
                                        "neutralHadronEnergy", "photonEnergy", "electronEnergy", "muonEnergy",
                                        "HFHadronEnergy", "HFEMEnergy"]),
    "hltScoutPV": ("ScoutingPrimaryVertex", ["x", "y", "z", "ndof", "chi2", "tracksSize", "isValidVtx"]),
}

# Singletons: output object -> (nano prefix, fields), one value per event.
SINGLETONS = {
    "offPuppiMET": ("PuppiMET", ["pt", "phi", "sumEt"]),
    "offPFMET": ("PFMET", ["pt", "phi", "sumEt"]),
    "offRawPuppiMET": ("RawPuppiMET", ["pt", "phi", "sumEt"]),
    "offPV": ("PV", ["x", "y", "z", "npvs", "npvsGood", "ndof", "chi2", "score", "sumpt2"]),
    "hltScoutMET": ("ScoutingMET", ["pt", "phi"]),
    "GenMET": ("GenMET", ["pt", "phi"]),
    "GenVtx": ("GenVtx", ["x", "y", "z"]),
    "Pileup": ("Pileup", ["nPU", "nTrueInt"]),
}

# TrigObj (path-filter objects) split by id. NOTE: the TrigObj table of this production is filled from
# slimmedPatTrigger / TriggerResults::HLT, i.e. the ORIGINAL Winter25 HLT of the input MINIAOD, not the
# 2026 re-run (checked: the objects reproduce the *_pHLT bits event by event, not the re-run bits).
TRIGOBJ_IDS = {
    "hltTrigObjElectron": 11,
    "hltTrigObjPhoton": 22,
    "hltTrigObjMuon": 13,
    "hltTrigObjTau": 15,
    "hltTrigObjJet": 1,
    "hltTrigObjFatJet": 6,
    "hltTrigObjMET": 2,
    "hltTrigObjHT": 3,
    "hltTrigObjMHT": 4,
}
TRIGOBJ_FIELDS = ["pt", "eta", "phi", "l1pt", "l1iso", "l1charge", "l2pt", "filterBits"]

GENPART_FIELDS = ["pt", "eta", "phi", "mass", "pdgId", "status", "statusFlags", "genPartIdxMother"]

# Bits kept (the full lists are 504 L1 and 1,526 HLT / 43 DST bits; only the ones the configs and the
# path efficiencies use, plus close relatives, to keep the per-event records small).
L1_BITS_RE = re.compile(
    r"^L1_(SingleMu\d+$|SingleMu22_|SingleMuOpen$|DoubleMu\d+|SingleEG\d+|SingleIsoEG|SingleLooseIsoEG|DoubleEG|"
    r"DoubleIsoTau\d+er2p1$|DoubleTau70er2p1$|SingleTau\d+er2p1$|Mu18er2p1_Tau|LooseIsoEG2\d_|IsoEG2\d|"
    r"SingleJet\d+$|SingleJet\d+er2p5$|DoubleJet|QuadJet|HTT\d+er|ETMHF\d+$|ETMHF\d+_HTT60er$|ETM\d+$|"
    r"ETT\d+|ZeroBias$)"
)
HLT_BITS_RE = re.compile(
    r"^(HLT_(IsoMu\d+$|IsoMu\d+_eta2p1$|Mu50$|Ele\d+_WPTight_Gsf$|Ele\d+_eta2p1_WPTight_Gsf$|PFJet\d+$|"
    r"PFJetFwd\d+$|PFHT\d+$|PFMET\d+_PFMHT\d+_IDTight$|PFMETNoMu\d+_PFMHTNoMu\d+_IDTight$|"
    r"PFMETTypeOne\d+_PFMHT\d+_IDTight$|DoublePNetTauh|DoubleMediumDeepTauPFTauHPS|SinglePNetTauh|"
    r"LooseDeepTauPFTauHPS180|IsoMu20_eta2p1_PNetTauhTag|IsoMu24_eta2p1_PNetTauhTag|"
    r"Ele24_eta2p1_WPTight_Gsf_PNetTauhTag|Ele30_eta2p1_WPTight_Gsf_PNetTauhTag|PFHT\d+_QuadPFJet|"
    r"QuadPFJet\d+_\d+_\d+_\d+_PNet|AK8PFJet\d+$|Photon\d+$)|DST_PFScouting_)"
)

# HLT PNet di-tau working points of HLT_DoublePNetTauhPFJet30_{Medium,Tight}_L2NN_eta2p3 (CMSSW_16_1_2
# HLT_GRun, TauTagFilter hltDoublePFJets30PNetTauhTag{Medium,Tight}WPL2DoubleTau): TauhvsAll > t(pt), with
# pt the PNet-regressed jet pT (usePtCorr: pt x ptcorr), piecewise linear through
# (30, t1), (100, t2), (500, 0.001), (1000, 0), t = t1 below 30 GeV and 0 above 1 TeV; minPt 30, |eta| < 2.3,
# and the jets must match the L2NN tau seeds (dR < 0.5), which is not emulated here.
PNET_TAU_WPS = {"Medium": (0.56, 0.47), "Tight": (0.60, 0.50)}


def pnet_tau_threshold(pt, t1, t2):
    return np.interp(pt, [30.0, 100.0, 500.0, 1000.0], [t1, t2, 0.001, 0.0])


def sample_files(sample):
    pattern, stride = SAMPLES[sample]
    files = sorted(glob.glob(os.path.join(BASE, pattern)))
    if not files:
        sys.exit(f"No files for {sample}: {pattern}")
    return files[::stride]


def cache_dir(version):
    return os.path.join(os.environ.get("MENU_TOOLS_CACHE", "cache"), version)


def chunk_path(version, sample, obj, job):
    return os.path.join(cache_dir(version), "chunks", f"{version}_{sample}_{obj}_chunk{job:05d}.parquet")


def final_path(version, sample, obj):
    return os.path.join(cache_dir(version), f"{version}_{sample}_{obj}.parquet")


def _zip_collection(arrs, src, fields, target, mask=None):
    recs = {}
    for f in fields:
        a = arrs[f"{src}_{f}"]
        if mask is not None:
            a = a[mask]
        recs[f"{target}_{f}"] = a
    return ak.zip(recs, depth_limit=2)


def _first_distinct_ancestor_pdg(pdg, mother):
    """pdgId of the first ancestor with a different pdgId (0 if none), per GenPart, vectorised."""
    counts = ak.num(pdg)
    offsets = np.concatenate([[0], np.cumsum(ak.to_numpy(counts))])
    flat_pdg = ak.to_numpy(ak.flatten(pdg)).astype(np.int64)
    flat_mom = ak.to_numpy(ak.flatten(mother)).astype(np.int64)
    evt = np.repeat(np.arange(len(counts)), ak.to_numpy(counts))
    glob_mom = np.where(flat_mom >= 0, flat_mom + offsets[evt], -1)
    cur = glob_mom.copy()
    result = np.zeros_like(flat_pdg)
    todo = cur >= 0
    for _ in range(100):
        if not todo.any():
            break
        mp = np.where(todo, flat_pdg[np.where(todo, cur, 0)], 0)
        same = todo & (mp == flat_pdg)
        done = todo & ~same
        result[done] = mp[done]
        nxt = np.where(same, glob_mom[np.where(same, cur, 0)], -1)
        cur = np.where(same, nxt, -1)
        todo = same & (cur >= 0)
    return ak.unflatten(result, counts)


def build_genpart(arrs):
    """GenPart pruned to the particles the configs use, with the pdgId of the first distinct ancestor.

    Kept: e / mu with status 1 and isPrompt (bit 0) or isDirectPromptTauDecayProduct (bit 5); taus with
    isPrompt and isLastCopy (bit 13); b, t, Z, W, H with fromHardProcess (bit 8) and isLastCopy.
    """
    pdg = arrs["GenPart_pdgId"]
    apdg = abs(pdg)
    flags = arrs["GenPart_statusFlags"]
    status = arrs["GenPart_status"]
    prompt = (flags & 1) == 1
    tau_dec = ((flags >> 5) & 1) == 1
    last = ((flags >> 13) & 1) == 1
    hard = ((flags >> 8) & 1) == 1
    keep = (((apdg == 11) | (apdg == 13)) & (status == 1) & (prompt | tau_dec)) | (
        (apdg == 15) & prompt & last
    ) | (((apdg == 5) | (apdg == 6) | (apdg == 23) | (apdg == 24) | (apdg == 25)) & hard & last)
    mother_pdg = _first_distinct_ancestor_pdg(pdg, arrs["GenPart_genPartIdxMother"])
    recs = {f"GenPart_{f}": arrs[f"GenPart_{f}"][keep] for f in GENPART_FIELDS if f != "genPartIdxMother"}
    recs["GenPart_motherPdgId"] = mother_pdg[keep]
    return ak.zip(recs, depth_limit=2)


def build_objects(arrs, bit_names, jetid):
    """All output objects of one file: {object: ak.Array}."""
    out = {}
    out["EventID"] = ak.zip(
        {"run": arrs["run"], "luminosityBlock": arrs["luminosityBlock"], "event": arrs["event"]}
    )
    out["Generator"] = ak.zip({"Generator_weight": arrs["genWeight"]})
    for obj, (src, fields) in COLLECTIONS.items():
        mask = None
        if obj.startswith("L1"):
            mask = arrs[f"{src}_bx"] == 0
        out[obj] = _zip_collection(arrs, src, fields, obj, mask)
    # L1 muons: eta / phi extrapolated to the vertex (used for matching); the muon-station values are kept
    # as etaSt / phiSt
    mu = out["L1Mu"]
    mu["L1Mu_etaSt"], mu["L1Mu_phiSt"] = mu["L1Mu_eta"], mu["L1Mu_phi"]
    mu["L1Mu_eta"], mu["L1Mu_phi"] = mu["L1Mu_etaAtVtx"], mu["L1Mu_phiAtVtx"]
    out["L1Mu"] = mu
    # derived offline fields
    el = out["offElectron"]
    el["offElectron_scEta"] = el["offElectron_eta"] + el["offElectron_deltaEtaSC"]
    out["offElectron"] = el
    jet = out["offJet"]
    counts = ak.num(jet)
    flat = {f: ak.to_numpy(ak.flatten(jet[f"offJet_{f}"])) for f in
            ["eta", "chHEF", "neHEF", "chEmEF", "neEmEF", "muEF", "chMultiplicity", "neMultiplicity"]}
    mult = flat["chMultiplicity"].astype(np.float64) + flat["neMultiplicity"].astype(np.float64)
    args = [flat["eta"], flat["chHEF"], flat["neHEF"], flat["chEmEF"], flat["neEmEF"], flat["muEF"],
            flat["chMultiplicity"].astype(np.float64), flat["neMultiplicity"].astype(np.float64), mult]
    for name, key in [("jetIdTight", "AK4PUPPI_Tight"), ("jetIdTightLepVeto", "AK4PUPPI_TightLeptonVeto")]:
        val = jetid[key].evaluate(*[np.asarray(a, dtype=np.float64) for a in args]) if len(mult) else np.zeros(0)
        jet[f"offJet_{name}"] = ak.unflatten(np.asarray(val) > 0.5, counts)
    out["offJet"] = jet
    # derived HLT PNet fields
    pn = out["hltAK4JetPNet"]
    ptc = pn["hltAK4JetPNet_pt"] * pn["hltAK4JetPNet_btagPNet_ptcorr"]
    pn["hltAK4JetPNet_ptCorr"] = ptc
    counts = ak.num(pn)
    flat_ptc = ak.to_numpy(ak.flatten(ptc))
    flat_tag = ak.to_numpy(ak.flatten(pn["hltAK4JetPNet_btagPNetTauhvsAll"]))
    for wp, (t1, t2) in PNET_TAU_WPS.items():
        pn[f"hltAK4JetPNet_passTauh{wp}"] = ak.unflatten(flat_tag > pnet_tau_threshold(flat_ptc, t1, t2), counts)
    out["hltAK4JetPNet"] = pn
    # TrigObj split by id
    for obj, tid in TRIGOBJ_IDS.items():
        m = arrs["TrigObj_id"] == tid
        recs = {}
        for f in TRIGOBJ_FIELDS:
            a = arrs[f"TrigObj_{f}"][m]
            if f == "filterBits":
                a = ak.values_astype(a, np.int64)
            recs[f"{obj}_{f}"] = a
        out[obj] = ak.zip(recs, depth_limit=2)
    out["GenPart"] = build_genpart(arrs)
    for obj, (src, fields) in SINGLETONS.items():
        out[obj] = ak.zip({f"{obj}_{f}": arrs[f"{src}_{f}"] for f in fields})
    out["L1"] = ak.zip({b: arrs[b] for b in bit_names if b.startswith("L1_")})
    out["HLT"] = ak.zip({b: arrs[b] for b in bit_names if not b.startswith("L1_")})
    return out


def branches_and_bits(tree_keys):
    keys = set(tree_keys)
    br = ["run", "luminosityBlock", "event", "genWeight"]
    for src, fields in list(COLLECTIONS.values()) + list(SINGLETONS.values()):
        br += [f"{src}_{f}" for f in fields]
    br += [f"TrigObj_{f}" for f in TRIGOBJ_FIELDS + ["id"]]
    br += [f"GenPart_{f}" for f in GENPART_FIELDS]
    bits = sorted(k for k in keys if L1_BITS_RE.match(k)) + sorted(
        k for k in keys if HLT_BITS_RE.match(k.removesuffix("_pHLT"))
    )
    missing = [b for b in br if b not in keys]
    if missing:
        raise KeyError(f"branches missing in input: {missing}")
    return br + bits, bits


def run_job(version, sample, files, job, bits_ref=None):
    import correctionlib

    jetid = correctionlib.CorrectionSet.from_file(JETID_JSON)
    os.makedirs(os.path.join(cache_dir(version), "chunks"), exist_ok=True)
    pieces = {}
    bit_names = None
    t0 = time.time()
    n = 0
    for i, fname in enumerate(files):
        for attempt in range(4):
            try:
                with uproot.open(fname) as f:
                    tree = f["Events"]
                    br, bits = branches_and_bits(tree.keys())
                    if bit_names is None:
                        bit_names = bits
                    elif bits != bit_names:
                        raise RuntimeError(f"{fname}: different bit list than the first file of the job")
                    arrs = tree.arrays(br, library="ak")
                break
            except OSError as e:  # transient EOS read errors
                print(f"read error on {fname} (attempt {attempt + 1}): {e}")
                if attempt == 3:
                    raise
                time.sleep(30)
        objs = build_objects(arrs, bit_names, jetid)
        for k, v in objs.items():
            pieces.setdefault(k, []).append(v)
        n += len(arrs)
        print(f"[{i + 1}/{len(files)}] {os.path.basename(fname)}: {len(arrs)} events ({time.time() - t0:.0f} s)")
        del arrs, objs
    for obj, plist in pieces.items():
        arr = ak.concatenate(plist) if len(plist) > 1 else plist[0]
        if len(arr) != n:
            raise RuntimeError(f"{obj}: {len(arr)} rows, expected {n}")
        target = chunk_path(version, sample, obj, job)
        ak.to_parquet(arr, target + ".tmp")
        os.replace(target + ".tmp", target)
    print(f"job {job}: {n} events, {len(pieces)} objects written ({time.time() - t0:.0f} s)")


def object_names():
    return (["EventID", "Generator", "GenPart", "L1", "HLT"] + list(COLLECTIONS) + list(SINGLETONS)
            + list(TRIGOBJ_IDS))


def merge(version, sample, njobs, overwrite=False):
    ok = True
    for obj in object_names():
        target = final_path(version, sample, obj)
        if os.path.exists(target) and not overwrite:
            print(f"{target} exists, skipping")
            continue
        chunks = [chunk_path(version, sample, obj, j) for j in range(njobs)]
        missing = [j for j, c in enumerate(chunks) if not os.path.exists(c)]
        if missing:
            print(f"{obj}: {len(missing)}/{njobs} chunks missing: {missing[:20]}")
            ok = False
            continue

        def _iter():
            for c in chunks:
                yield ak.from_parquet(c)

        ak.to_parquet_row_groups(_iter(), target + ".tmp")
        os.replace(target + ".tmp", target)
        print(f"merged {obj}: {pq.ParquetFile(target).metadata.num_rows} rows")
    return ok


def check(version, sample):
    """Every object: same number of rows and the same row-group sizes as EventID (row alignment)."""
    ref = pq.ParquetFile(final_path(version, sample, "EventID")).metadata
    ref_rg = [ref.row_group(i).num_rows for i in range(ref.num_row_groups)]
    ok = True
    for obj in object_names():
        md = pq.ParquetFile(final_path(version, sample, obj)).metadata
        rg = [md.row_group(i).num_rows for i in range(md.num_row_groups)]
        if rg != ref_rg:
            print(f"MISALIGNED {obj}: {md.num_rows} rows in {len(rg)} row groups, EventID {ref.num_rows} in {len(ref_rg)}")
            ok = False
    ev = ak.from_parquet(final_path(version, sample, "EventID"))
    keys = ak.to_numpy(ev.run).astype(np.int64) * 10**12 + ak.to_numpy(ev.event).astype(np.int64)
    ndup = len(keys) - len(np.unique(keys))
    print(f"{version} {sample}: {ref.num_rows} events in {len(ref_rg)} chunks, {len(object_names())} objects, "
          f"aligned: {ok}, duplicate (run, event): {ndup}")
    return ok and ndup == 0


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(line_buffering=True)
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--sample", required=True, choices=list(SAMPLES))
    p.add_argument("--version", default=VERSION)
    p.add_argument("--files-per-job", type=int, default=15)
    p.add_argument("--job", type=int, default=None)
    p.add_argument("--files", nargs="+", default=None, help="explicit input files (test; one job)")
    p.add_argument("--merge", action="store_true")
    p.add_argument("--check", action="store_true")
    p.add_argument("--overwrite", action="store_true")
    p.add_argument("--njobs", action="store_true", help="print the number of jobs and exit")
    args = p.parse_args()

    files = args.files or sample_files(args.sample)
    njobs = -(-len(files) // args.files_per_job)
    if args.njobs:
        print(njobs)
        return
    if args.job is not None:
        if args.files is None and args.job == 0:
            os.makedirs(cache_dir(args.version), exist_ok=True)
            with open(os.path.join(cache_dir(args.version), f"{args.version}_{args.sample}_files.txt"), "w") as f:
                f.write("\n".join(files) + "\n")
        sel = files[args.job * args.files_per_job:(args.job + 1) * args.files_per_job]
        run_job(args.version, args.sample, sel, args.job)
    if args.merge:
        if not merge(args.version, args.sample, njobs, args.overwrite):
            sys.exit("merge incomplete")
    if args.check:
        if not check(args.version, args.sample):
            sys.exit("check failed")


if __name__ == "__main__":
    main()
