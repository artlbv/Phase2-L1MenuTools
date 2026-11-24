"""L1 HF trigger primitives vs the HLT PF reconstruction (from rechits) around gen jets across the HGCAL-HF transition.

Is the missing energy at |eta| ~ 3.1-3.4 a trigger-level effect (TP zero suppression / LUT) or already in the detector
response? For gen jets with 100 < pT < 300 GeV (v2 ttbar nano), pileup-subtracted sums in a cone dR < 0.4 (pileup: the
same cone rotated by pi in phi) of
  L1 HF trigger primitives   E_T = HF_compressedEt x 0.5 GeV (assumed linear LSB), Phase-1 HF 1x1 tower centres;
  HLT PF HF candidates       hltPFCandidate pdgId 1 (HF had) and 2 (HF EM), from HF rechits, PF-calibrated, no PUPPI;
  HLT PF neutrals            HF candidates + neutral hadrons (130) + photons (22);
  HLT PF all                 all HLT PF candidates (incl. charged hadrons from tracks, |eta| < 4).

    python3 scripts/offline/hf_pf_vs_tp.py --files 300                      # compute + plot (~6.5 min per 30 files)
    python3 scripts/offline/hf_pf_vs_tp.py --plot-only <npy> --nfiles-label 30 --out <dir>
Outputs (default outputs/V50nano_170pre6HLTv2offFull/object_performance/hftransition): hf_pf_vs_tp_TT.npy/.png/.pdf/.json
"""
import argparse
import glob
import json
import os

import numpy as np

NANO = ("/eos/cms/store/group/dpg_trigger/comm_trigger/L1Trigger/alobanov/phase2/menu/ntuples/Spring24/170pre6/"
        "TT_TuneCP5_14TeV-powheg-pythia8/P2Nano_L1HLT_noSel_v2/261113_201325/0000")
EDGES = [2.964, 3.139, 3.314, 3.489, 3.664, 3.839, 4.013, 4.191, 4.363, 4.538, 4.716, 4.889, 5.191]  # HF ieta 30..41
ETA_C = {30 + i: 0.5 * (EDGES[i] + EDGES[i + 1]) for i in range(12)}
BINS = np.round(np.arange(2.8, 4.0001, 0.1), 2)
# columns of the npy: |eta|, gen pT, then (cone, rotated cone) for each source
SOURCES = [  # key, label, colour (mplhep CMS palette, no red / green), marker
    ("tp", "L1 HF trigger primitives", "#5790fc", "s"),
    ("pfhf", "HLT PF HF candidates (rechits)", "#f89c20", "^"),
    ("pfneu", "HLT PF neutrals (HF + n. had. + photons)", "#964a8b", "v"),
    ("pfall", "HLT PF all (incl. tracks)", "#000000", "o"),
]


def phi_c(iphi, ieta):
    w = np.where(np.abs(ieta) >= 40, 20.0, 10.0)
    return np.deg2rad(((iphi - 1) * 5.0 + w / 2 + 180) % 360 - 180)


def compute(nfiles):
    import awkward as ak
    import uproot

    def cone(gen, obj, dphi0=0.0):
        pr = ak.cartesian([gen, obj], nested=True)
        dphi = (pr["0"].phi + dphi0 - pr["1"].phi + np.pi) % (2 * np.pi) - np.pi
        dr = np.sqrt((pr["0"].eta - pr["1"].eta) ** 2 + dphi**2)
        return ak.to_numpy(ak.flatten(ak.sum(ak.where(dr < 0.4, pr["1"].et, 0.0), axis=2)))

    files = sorted(glob.glob(f"{NANO}/p2nano_*.root"))[:nfiles]
    rows = []
    for f in files:
        a = uproot.open(f)["Events"].arrays(["GenJet_pt", "GenJet_eta", "GenJet_phi", "HF_compressedEt", "HF_ieta",
                                              "HF_iphi", "hltPFCandidate_pdgId", "hltPFCandidate_pt",
                                              "hltPFCandidate_eta", "hltPFCandidate_phi"])
        ieta = ak.to_numpy(ak.flatten(a.HF_ieta))
        iphi = ak.to_numpy(ak.flatten(a.HF_iphi))
        cnt = ak.num(a.HF_ieta)
        tp = ak.zip({"eta": ak.unflatten(np.sign(ieta) * np.vectorize(ETA_C.get)(np.abs(ieta)), cnt),
                     "phi": ak.unflatten(phi_c(iphi, ieta), cnt), "et": a.HF_compressedEt * 0.5})
        pid = a.hltPFCandidate_pdgId
        is_hf = (pid == 1) | (pid == 2)
        mk = lambda m: ak.zip({"eta": a.hltPFCandidate_eta[m], "phi": a.hltPFCandidate_phi[m],  # noqa: E731
                               "et": a.hltPFCandidate_pt[m]})
        objs = [tp, mk(is_hf), mk(is_hf | (pid == 130) | (pid == 22)), mk(a.hltPFCandidate_pt > 0)]
        sel = (a.GenJet_pt > 100) & (a.GenJet_pt < 300) & (abs(a.GenJet_eta) > BINS[0]) & (abs(a.GenJet_eta) < BINS[-1])
        gj = ak.zip({"pt": a.GenJet_pt[sel], "eta": a.GenJet_eta[sel], "phi": a.GenJet_phi[sel]})
        cols = [ak.to_numpy(ak.flatten(abs(gj.eta))), ak.to_numpy(ak.flatten(gj.pt))]
        for o in objs:
            cols += [cone(gj, o), cone(gj, o, np.pi)]
        rows.append(np.stack(cols, axis=1))
        print(f"  {os.path.basename(f)}", flush=True)
    return np.concatenate(rows), len(files)


def plot(r, nfiles, out):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import mplhep as hep

    hep.style.use("CMS")
    c, w = 0.5 * (BINS[1:] + BINS[:-1]), np.diff(BINS)
    idx = np.digitize(r[:, 0], BINS) - 1
    res = {"n": [], **{f"{k}_{q}": [] for k, *_ in SOURCES for q in ("sig", "err", "pu")}}
    for b in range(len(BINS) - 1):
        m = idx == b
        res["n"].append(int(m.sum()))
        for i, (k, *_) in enumerate(SOURCES):
            if m.sum() < 10:
                res[f"{k}_sig"].append(np.nan), res[f"{k}_err"].append(np.nan), res[f"{k}_pu"].append(np.nan)
                continue
            g = r[m, 1]
            s = (r[m, 2 + 2 * i] - r[m, 3 + 2 * i]) / g
            res[f"{k}_sig"].append(np.median(s))
            res[f"{k}_err"].append(1.253 * np.std(s) / np.sqrt(m.sum()))
            res[f"{k}_pu"].append(np.median(r[m, 3 + 2 * i] / g))
    a = {k: np.array(v, dtype=float) for k, v in res.items()}

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 12), sharex=True, gridspec_kw={"height_ratios": [1.3, 1]})
    for k, lab, col, mk in SOURCES:
        ax1.errorbar(c, a[f"{k}_sig"], yerr=a[f"{k}_err"], xerr=0.5 * w, fmt=mk, color=col, ms=7, label=lab)
        ax2.errorbar(c, a[f"{k}_pu"], xerr=0.5 * w, fmt=mk, color=col, mfc="none", ms=7, label=lab)
    ax1.axhline(1, ls=":", c="k")
    ax1.axhline(0, ls="-", c="gray", lw=0.8)
    ax1.set_ylim(-0.1, 1.75)
    ax1.set_ylabel(r"$\sum E_T$(cone) $-$ PU / gen $p_T$", fontsize=20)
    ax1.legend(fontsize=14, loc="upper left")
    ax2.set_ylim(0, 1.4)
    ax2.set_ylabel(r"PU in cone / gen $p_T$", fontsize=20)
    ax2.set_xlabel(r"Gen jet $|\eta|$")
    for ax in (ax1, ax2):
        ax.axvline(3.0, ls="--", c="gray", lw=1)
        ax.axvspan(3.1, 3.4, color="gray", alpha=0.12)
    ax1.text(3.0, 1.2, " HGCAL | HF", fontsize=13, color="gray", va="top")
    ax2.text(0.98, 0.8, rf"gen jets, 100 < $p_T$ < 300 GeV, $\Delta R$ < 0.4; {nfiles} files",
             transform=ax2.transAxes, ha="right", va="top", fontsize=14)
    ax2.text(0.98, 0.9, "pileup (cone rotated by $\\pi$ in $\\phi$), medians", transform=ax2.transAxes, ha="right",
             va="top", fontsize=14)
    hep.cms.label(ax=ax1, llabel="Phase-2 Simulation", rlabel=r"200 PU, $t\bar{t}$", loc=0)
    fig.subplots_adjust(hspace=0.05)
    fig.align_ylabels([ax1, ax2])
    stem = f"{out}/hf_pf_vs_tp_TT"
    for ext in ("png", "pdf"):
        fig.savefig(f"{stem}.{ext}", bbox_inches="tight")
    plt.close(fig)
    with open(f"{stem}.json", "w") as f:
        json.dump({"bins": BINS.tolist(), "n_files": nfiles, "hf_lsb_gev_assumed": 0.5,
                   **{k: np.nan_to_num(v, nan=-1).tolist() for k, v in a.items()}}, f, indent=1)
    print(f"wrote {stem}.png")


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--files", type=int, default=300)
    p.add_argument("--out", default="outputs/V50nano_170pre6HLTv2offFull/object_performance/hftransition")
    p.add_argument("--plot-only", default=None, help="npy file from an earlier run")
    p.add_argument("--nfiles-label", type=int, default=None)
    a = p.parse_args()
    os.makedirs(a.out, exist_ok=True)
    if a.plot_only:
        r, n = np.load(a.plot_only), a.nfiles_label or 0
    else:
        r, n = compute(a.files)
        np.save(f"{a.out}/hf_pf_vs_tp_TT.npy", r)
    print(f"{len(r)} gen jets")
    plot(r, n, a.out)


if __name__ == "__main__":
    main()
