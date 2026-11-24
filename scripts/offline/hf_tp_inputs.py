"""Raw L1 calorimeter input energy around gen jets across the HGCAL-HF transition (v2 ttbar nano).

Is the L1 jet loss at |eta| ~ 3.1-3.4 recoverable from the L1 inputs? For gen jets with 100 < pT < 300 GeV, sums in a
cone dR < 0.4 around the gen jet:
  HF trigger primitives: E_T = compressedEt x 0.5 GeV (the nano stores the raw 8-bit code; a linear 0.5 GeV LSB is
      assumed, it closes to ~1 at 3.5 < |eta| < 4), tower centres from the Phase-1 HF 1x1 geometry (ieta 30-41);
  HGCAL L1 towers: pt as stored (they end at |eta| = 2.96).
Pileup baseline: the same cone rotated by pi in phi. Reads the v2 nano directly (these collections are not cached).

    python3 scripts/offline/hf_tp_inputs.py --files 300 --out <dir>          # compute (+ plot); ~6 min per 60 files
    python3 scripts/offline/hf_tp_inputs.py --plot-only <dir>/hf_tp_inputs_TT.npy --out <dir>
Outputs: hf_tp_inputs_TT.npy (per jet: |eta|, gen pT, HF cone, HF PU cone, HGCAL cone, HGCAL PU cone), .png/.pdf/.json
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
BINS = np.round(np.arange(2.6, 4.0001, 0.1), 2)
COLS = {"hf": "#5790fc", "hgc": "#f89c20", "tot": "#000000", "frac": "#964a8b"}  # mplhep CMS palette


def phi_c(iphi, ieta):
    w = np.where(np.abs(ieta) >= 40, 20.0, 10.0)
    return np.deg2rad(((iphi - 1) * 5.0 + w / 2 + 180) % 360 - 180)


def compute(nfiles):
    import awkward as ak
    import uproot

    files = sorted(glob.glob(f"{NANO}/p2nano_*.root"))[:nfiles]
    rows = []
    for f in files:
        a = uproot.open(f)["Events"].arrays(["GenJet_pt", "GenJet_eta", "GenJet_phi", "HF_compressedEt", "HF_ieta",
                                              "HF_iphi", "HGCalTowers_eta", "HGCalTowers_phi", "HGCalTowers_pt"])
        ieta = ak.to_numpy(ak.flatten(a.HF_ieta))
        iphi = ak.to_numpy(ak.flatten(a.HF_iphi))
        heta = np.sign(ieta) * np.vectorize(ETA_C.get)(np.abs(ieta))
        cnt = ak.num(a.HF_ieta)
        hf = ak.zip({"eta": ak.unflatten(heta, cnt), "phi": ak.unflatten(phi_c(iphi, ieta), cnt),
                     "et": a.HF_compressedEt * 0.5})
        hg = ak.zip({"eta": a.HGCalTowers_eta, "phi": a.HGCalTowers_phi, "et": a.HGCalTowers_pt})
        sel = (a.GenJet_pt > 100) & (a.GenJet_pt < 300) & (abs(a.GenJet_eta) > BINS[0]) & (abs(a.GenJet_eta) < BINS[-1])
        gj = ak.zip({"pt": a.GenJet_pt[sel], "eta": a.GenJet_eta[sel], "phi": a.GenJet_phi[sel]})

        def cone(gen, tw, dphi0=0.0):
            pr = ak.cartesian([gen, tw], nested=True)
            dphi = (pr["0"].phi + dphi0 - pr["1"].phi + np.pi) % (2 * np.pi) - np.pi
            dr = np.sqrt((pr["0"].eta - pr["1"].eta) ** 2 + dphi**2)
            return ak.to_numpy(ak.flatten(ak.sum(ak.where(dr < 0.4, pr["1"].et, 0.0), axis=2)))

        rows.append(np.stack([ak.to_numpy(ak.flatten(abs(gj.eta))), ak.to_numpy(ak.flatten(gj.pt)), cone(gj, hf),
                              cone(gj, hf, np.pi), cone(gj, hg), cone(gj, hg, np.pi)], axis=1))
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
    res = {k: [] for k in ("n", "hf", "hgc", "tot", "tot16", "tot84", "sig_over_pu", "frac2sigma", "sig_gev", "pu_std")}
    for b in range(len(BINS) - 1):
        m = idx == b
        n = int(m.sum())
        res["n"].append(n)
        if n < 10:
            for k in list(res)[1:]:
                res[k].append(np.nan)
            continue
        g = r[m, 1]
        hf, hg = (r[m, 2] - r[m, 3]) / g, (r[m, 4] - r[m, 5]) / g
        sig, pu = r[m, 2] + r[m, 4] - r[m, 3] - r[m, 5], r[m, 3] + r[m, 5]
        res["hf"].append(np.median(hf))
        res["hgc"].append(np.median(hg))
        q = np.quantile(hf + hg, [0.16, 0.5, 0.84])
        res["tot16"].append(q[0])
        res["tot"].append(q[1])
        res["tot84"].append(q[2])
        res["sig_gev"].append(np.median(sig))
        res["pu_std"].append(np.std(pu))
        res["sig_over_pu"].append(np.median(sig) / np.std(pu))
        res["frac2sigma"].append(np.mean(sig > 2 * np.std(pu)))
    a = {k: np.array(v, dtype=float) for k, v in res.items()}

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 12), sharex=True, gridspec_kw={"height_ratios": [1.2, 1]})
    ax1.fill_between(c, a["tot16"], a["tot84"], step="mid", color="gray", alpha=0.25, label="HF + HGCAL, 16-84%")
    ax1.errorbar(c, a["tot"], xerr=0.5 * w, fmt="o", color=COLS["tot"], label="HF + HGCAL (median)")
    ax1.errorbar(c, a["hf"], xerr=0.5 * w, fmt="s", color=COLS["hf"], mfc="none", label="HF trigger primitives")
    ax1.errorbar(c, a["hgc"], xerr=0.5 * w, fmt="^", color=COLS["hgc"], mfc="none", label="HGCAL L1 towers")
    ax1.axhline(1, ls=":", c="k")
    ax1.set_ylim(-0.1, 1.9)
    ax1.set_ylabel(r"$\sum E_T$(cone) $-$ PU / gen $p_T$", fontsize=20)
    ax1.legend(fontsize=14, loc="upper left", ncol=2)
    ax2.errorbar(c, a["sig_over_pu"], xerr=0.5 * w, fmt="o", color=COLS["tot"], label=r"median signal / $\sigma$(PU in cone)")
    ax2.set_ylabel(r"Signal / $\sigma$(PU)", fontsize=20)
    ax2.set_ylim(0, 11)
    ax2r = ax2.twinx()
    ax2r.errorbar(c, a["frac2sigma"], xerr=0.5 * w, fmt="D", color=COLS["frac"], mfc="none",
                  label=r"jets with signal > 2$\sigma$(PU)")
    ax2r.set_ylim(0, 1.1)
    ax2r.set_ylabel(r"Fraction > 2$\sigma$(PU)", fontsize=20, color=COLS["frac"])
    ax2r.tick_params(axis="y", colors=COLS["frac"])
    h1, l1 = ax2.get_legend_handles_labels()
    h2, l2 = ax2r.get_legend_handles_labels()
    ax2.legend(h1 + h2, l1 + l2, fontsize=14, loc="lower right", bbox_to_anchor=(1.0, 0.02))
    ax2.set_xlabel(r"Gen jet $|\eta|$")
    for ax in (ax1, ax2):
        ax.axvline(3.0, ls="--", c="gray", lw=1)
        ax.axvspan(3.1, 3.4, color="gray", alpha=0.12)
    ax1.text(3.0, 1.3, " HGCAL | HF", fontsize=13, color="gray", va="top")
    ax1.text(0.98, 0.72, rf"gen jets, 100 < $p_T$ < 300 GeV, $\Delta R$ < 0.4; {nfiles} files",
             transform=ax1.transAxes, ha="right", fontsize=14)
    hep.cms.label(ax=ax1, llabel="Phase-2 Simulation", rlabel=r"200 PU, $t\bar{t}$", loc=0)
    fig.subplots_adjust(hspace=0.05)
    fig.align_ylabels([ax1, ax2])
    stem = f"{out}/hf_tp_inputs_TT"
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
        np.save(f"{a.out}/hf_tp_inputs_TT.npy", r)
    print(f"{len(r)} gen jets")
    plot(r, n, a.out)


if __name__ == "__main__":
    main()
