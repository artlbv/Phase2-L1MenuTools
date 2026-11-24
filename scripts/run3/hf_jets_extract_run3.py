"""Run-3 forward jets: per-gen-jet matching records and jet occupancy from the nano (TT of cache R3nano_2026HLTv5).

The menu-tools cache lacks the HF energy fractions (offline Jet_hfHEF / hfEmEF, the hltAK4Jet HF fractions and the
fraction sum that gives the HLT raw pT), so this reads the same nano files as the cache, in the same order, job by job
(15 files per job = one row group of the cache), and checks that (run, lumi, event) agree with the cache EventID.

Per job, written to <MENU_TOOLS_CACHE>/<version>/hfjets/ (new files; the cache objects are not touched):
- <version>_<sample>_hfgenjets_chunkNNNNN.parquet: one row per gen jet with pT > 30 and |eta| > 2.0: gen pT / eta / phi
  and, for each collection, the nearest jet (any pT) with its dR and fields: offline AK4 PUPPI jets (`off`: all jets,
  `offT`: tight ID), HLT hltAK4PFJetsCorrected (`hlt`), scouting PF jets (`sc`), L1 jets (`l1`, bx 0).
- <version>_<sample>_hfevents_chunkNNNNN.parquet: per event with a tight-ID offline jet pT > 30 at |eta| > 2.5: the
  leading such jet in 2.5-3.0 / 3.0-4.0 / 4.0-5.0 and the forward L1 seed / HLT PFJetFwd bits (2026 re-run).
- <version>_<sample>_hfocc_chunkNNNNN.json: number of events and |eta| histograms of jets with pT > 30.

    python3 scripts/run3/hf_jets_extract_run3.py --job 0            # one job (condor: scripts/run3/hf_jets_run3.sub)
    python3 scripts/run3/hf_jets_extract_run3.py --merge            # after all jobs
"""
import argparse
import json
import os
import sys
import time

import awkward as ak
import numpy as np
import pyarrow.parquet as pq
import uproot

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_run3_cache import JETID_JSON, cache_dir  # noqa: E402

VERSION = "R3nano_2026HLTv5"
GEN_PT, GEN_ETA = 30.0, 2.0
OCC_BINS = np.round(np.arange(0.0, 5.2001, 0.05), 3)
FIELDS = {  # prefix: (nano collection, fields kept for the nearest jet)
    "off": ("Jet", ["pt", "eta", "phi", "rawFactor", "chHEF", "neHEF", "chEmEF", "neEmEF", "muEF", "hfHEF", "hfEmEF",
                    "chMultiplicity", "neMultiplicity"]),
    "hlt": ("hltAK4Jet", ["pt", "eta", "phi", "chargedHadronEnergyFraction", "neutralHadronEnergyFraction",
                          "neutralEmEnergyFraction", "photonEnergyFraction", "chargedMuEnergyFraction",
                          "muonEnergyFraction", "HFHadronEnergyFraction", "HFEMEnergyFraction", "chargedMultiplicity",
                          "neutralMultiplicity", "neutralHadronMultiplicity", "photonMultiplicity",
                          "HFHadronMultiplicity", "HFEMMultiplicity"]),
    "sc": ("ScoutingPFJet", ["pt", "eta", "phi", "m", "chargedHadronEnergy", "neutralHadronEnergy", "photonEnergy",
                             "electronEnergy", "muonEnergy", "HFHadronEnergy", "HFEMEnergy", "chargedHadronMultiplicity",
                             "neutralHadronMultiplicity", "photonMultiplicity", "HFHadronMultiplicity",
                             "HFEMMultiplicity"]),
    "l1": ("L1Jet", ["pt", "eta", "phi", "bx"]),
}
BITS = ["L1_SingleJet35_FWD3p0", "L1_SingleJet60er3p0to5p0", "L1_SingleJet120_FWD3p0", "L1_SingleJet60_FWD2p5",
        "L1_SingleJet90_FWD2p5", "L1_SingleJet120_FWD2p5", "HLT_PFJetFwd80", "HLT_PFJetFwd140", "HLT_PFJetFwd200"]
EV_REGIONS = {"r25": (2.5, 3.0), "r30": (3.0, 4.0), "r40": (4.0, 5.0)}


def file_list(version, sample):
    with open(os.path.join(cache_dir(version), f"{version}_{sample}_files.txt")) as f:
        return [x.strip() for x in f if x.strip()]


def out_dir(version):
    return os.path.join(cache_dir(version), "hfjets")


def chunk(version, sample, what, job, ext="parquet"):
    return os.path.join(out_dir(version), f"{version}_{sample}_{what}_chunk{job:05d}.{ext}")


def jet_id_tight(jetid, a):
    j = {f: a[f"Jet_{f}"] for f in ["eta", "chHEF", "neHEF", "chEmEF", "neEmEF", "muEF", "chMultiplicity",
                                     "neMultiplicity"]}
    counts = ak.num(j["eta"])
    flat = {k: np.asarray(ak.to_numpy(ak.flatten(v)), dtype=np.float64) for k, v in j.items()}
    args = [flat["eta"], flat["chHEF"], flat["neHEF"], flat["chEmEF"], flat["neEmEF"], flat["muEF"],
            flat["chMultiplicity"], flat["neMultiplicity"], flat["chMultiplicity"] + flat["neMultiplicity"]]
    val = jetid["AK4PUPPI_Tight"].evaluate(*args) if len(flat["eta"]) else np.zeros(0)
    return ak.unflatten(np.asarray(val) > 0.5, counts)


def nearest(gen, jets, prefix, fields):
    """Flat per gen jet: dR to the nearest jet of `jets` and its fields (NaN if the event has no jet)."""
    pr = ak.cartesian([gen, jets], nested=True)
    dphi = (pr["0"].phi - pr["1"].phi + np.pi) % (2 * np.pi) - np.pi
    dr = np.sqrt((pr["0"].eta - pr["1"].eta) ** 2 + dphi**2)
    i = ak.argmin(dr, axis=2, keepdims=True)
    best = ak.flatten(ak.firsts(pr["1"][i], axis=2))
    out = {f"{prefix}_dr": ak.to_numpy(ak.fill_none(ak.flatten(ak.firsts(dr[i], axis=2)), 99.0)).astype(np.float32)}
    for f in fields:
        if f in ("phi", "bx"):
            continue
        out[f"{prefix}_{f}"] = ak.to_numpy(ak.fill_none(best[f], np.nan)).astype(np.float32)
    return out


def process(a, jetid, ev0):
    n = len(a)
    col = {}
    for p, (src, fs) in FIELDS.items():
        col[p] = ak.zip({f: a[f"{src}_{f}"] for f in fs}, depth_limit=2)
    col["l1"] = col["l1"][col["l1"].bx == 0]
    col["off"] = ak.with_field(col["off"], jet_id_tight(jetid, a), "jetIdTight")
    col["offT"] = col["off"][col["off"].jetIdTight]
    gen = ak.zip({f: a[f"GenJet_{f}"] for f in ["pt", "eta", "phi", "hadronFlavour"]}, depth_limit=2)

    # occupancy: jets with pT > 30 per |eta| bin
    occ = {"GenJet": gen, "off": col["off"], "offT": col["offT"], "hlt": col["hlt"], "sc": col["sc"], "l1": col["l1"]}
    hist = {k: np.histogram(ak.to_numpy(ak.flatten(abs(v.eta[v.pt > 30]))), bins=OCC_BINS)[0] for k, v in occ.items()}

    # per gen jet records
    g = gen[(gen.pt > GEN_PT) & (abs(gen.eta) > GEN_ETA)]
    rec = {"evt": ak.to_numpy(ak.flatten(ak.broadcast_arrays(ak.local_index(a.run, axis=0) + ev0, g.pt)[0])).astype(np.int64),
           "gen_pt": ak.to_numpy(ak.flatten(g.pt)).astype(np.float32),
           "gen_eta": ak.to_numpy(ak.flatten(g.eta)).astype(np.float32),
           "gen_phi": ak.to_numpy(ak.flatten(g.phi)).astype(np.float32),
           "gen_flav": ak.to_numpy(ak.flatten(g.hadronFlavour)).astype(np.int8),
           "nTrueInt": ak.to_numpy(ak.flatten(ak.broadcast_arrays(a.Pileup_nTrueInt, g.pt)[0])).astype(np.float32)}
    gg = ak.zip({"eta": g.eta, "phi": g.phi}, depth_limit=2)
    for p in ("off", "offT", "hlt", "sc", "l1"):
        fs = FIELDS["off"][1] + ["jetIdTight"] if p.startswith("off") else FIELDS[p][1]
        rec.update(nearest(gg, col[p], p, fs))

    # per event: leading tight-ID offline jet per forward region, forward seed / path bits
    ev = {"evt": np.arange(n, dtype=np.int64) + ev0}
    ot = col["offT"]
    for r, (lo, hi) in EV_REGIONS.items():
        j = ot[(abs(ot.eta) >= lo) & (abs(ot.eta) < hi)]
        j = j[ak.argsort(j.pt, ascending=False)]
        ev[f"off_{r}_pt"] = ak.to_numpy(ak.fill_none(ak.firsts(j.pt), 0.0)).astype(np.float32)
        ev[f"off_{r}_eta"] = ak.to_numpy(ak.fill_none(ak.firsts(j.eta), 0.0)).astype(np.float32)
    for b in BITS:
        ev[b] = ak.to_numpy(a[b]).astype(bool)
    keep = (ev["off_r25_pt"] > 30) | (ev["off_r30_pt"] > 30) | (ev["off_r40_pt"] > 30)
    ev = {k: v[keep] for k, v in ev.items()}
    return hist, rec, ev


def run_job(version, sample, job, fpj, test_files=None):
    import correctionlib

    jetid = correctionlib.CorrectionSet.from_file(JETID_JSON)
    files = file_list(version, sample)[job * fpj:(job + 1) * fpj][:test_files]
    md = pq.ParquetFile(os.path.join(cache_dir(version), f"{version}_{sample}_EventID.parquet"))
    ev0 = sum(md.metadata.row_group(i).num_rows for i in range(job))
    ref = md.read_row_group(job)
    ref_ids = np.stack([ref["run"].to_numpy(), ref["luminosityBlock"].to_numpy(), ref["event"].to_numpy()], axis=1)
    branches = (["run", "luminosityBlock", "event", "Pileup_nTrueInt"] + BITS
                + [f"GenJet_{f}" for f in ["pt", "eta", "phi", "hadronFlavour"]]
                + sorted({f"Jet_{f}" for f in FIELDS["off"][1] + ["chMultiplicity", "neMultiplicity"]})
                + [f"{src}_{f}" for p, (src, fs) in FIELDS.items() if p != "off" for f in fs])
    hist_tot, recs, evs, ids, n = None, [], [], [], 0
    t0 = time.time()
    for i, fname in enumerate(files):
        for attempt in range(4):
            try:
                with uproot.open(fname) as f:
                    a = f["Events"].arrays(branches, library="ak")
                break
            except OSError as e:  # transient EOS read errors
                print(f"read error on {fname} (attempt {attempt + 1}): {e}")
                if attempt == 3:
                    raise
                time.sleep(30)
        ids.append(np.stack([ak.to_numpy(a.run), ak.to_numpy(a.luminosityBlock), ak.to_numpy(a.event)], axis=1))
        hist, rec, ev = process(a, jetid, ev0 + n)
        hist_tot = hist if hist_tot is None else {k: hist_tot[k] + v for k, v in hist.items()}
        recs.append(rec)
        evs.append(ev)
        n += len(a)
        print(f"[{i + 1}/{len(files)}] {os.path.basename(fname)}: {len(a)} events, {len(rec['gen_pt'])} gen jets "
              f"({time.time() - t0:.0f} s)")
        del a
    ids = np.concatenate(ids)
    if test_files:  # test: compare the first rows only, write into the scratch area
        ref_ids = ref_ids[:len(ids)]
    if ids.shape != ref_ids.shape or not np.array_equal(ids.astype(np.uint64), ref_ids.astype(np.uint64)):
        sys.exit(f"job {job}: events not aligned with the cache EventID row group ({len(ids)} vs {len(ref_ids)})")
    print(f"job {job}: {n} events aligned with the cache EventID (rows {ev0}-{ev0 + n - 1})")
    if test_files:
        print("test run: nothing written")
        return
    os.makedirs(out_dir(version), exist_ok=True)
    cat = lambda lst: {k: np.concatenate([d[k] for d in lst]) for k in lst[0]}  # noqa: E731
    for what, data in (("hfgenjets", cat(recs)), ("hfevents", cat(evs))):
        target = chunk(version, sample, what, job)
        ak.to_parquet(ak.zip(data), target + ".tmp")
        os.replace(target + ".tmp", target)
    with open(chunk(version, sample, "hfocc", job, "json"), "w") as f:
        json.dump({"n_events": n, "bins": OCC_BINS.tolist(), "jets_pt30": {k: v.tolist() for k, v in hist_tot.items()}}, f)
    print(f"job {job} done ({time.time() - t0:.0f} s)")


def merge(version, sample, njobs):
    missing = [j for j in range(njobs) if not os.path.exists(chunk(version, sample, "hfocc", j, "json"))]
    if missing:
        sys.exit(f"missing jobs: {missing}")
    for what in ("hfgenjets", "hfevents"):
        arr = ak.concatenate([ak.from_parquet(chunk(version, sample, what, j)) for j in range(njobs)])
        target = os.path.join(out_dir(version), f"{version}_{sample}_{what}.parquet")
        ak.to_parquet(arr, target)
        print(f"{target}: {len(arr)} rows")
    occ = None
    for j in range(njobs):
        with open(chunk(version, sample, "hfocc", j, "json")) as f:
            d = json.load(f)
        if occ is None:
            occ = d
        else:
            occ["n_events"] += d["n_events"]
            occ["jets_pt30"] = {k: list(np.add(occ["jets_pt30"][k], v).tolist()) for k, v in d["jets_pt30"].items()}
    with open(os.path.join(out_dir(version), f"{version}_{sample}_hfocc.json"), "w") as f:
        json.dump(occ, f)
    print(f"occupancy: {occ['n_events']} events")


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(line_buffering=True)
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--version", default=VERSION)
    p.add_argument("--sample", default="TT")
    p.add_argument("--files-per-job", type=int, default=15)
    p.add_argument("--job", type=int, default=None)
    p.add_argument("--merge", action="store_true")
    p.add_argument("--test-files", type=int, default=None, help="test: only the first N files of the job, no output")
    a = p.parse_args()
    njobs = -(-len(file_list(a.version, a.sample)) // a.files_per_job)
    if a.job is not None:
        run_job(a.version, a.sample, a.job, a.files_per_job, a.test_files)
    if a.merge:
        merge(a.version, a.sample, njobs)


if __name__ == "__main__":
    main()
