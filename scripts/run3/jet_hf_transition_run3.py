"""Run-3 jets across the HE-HF transition (2.4 < |eta| < 5): is there an L1 jet hole as in Phase 2?

Run-3 version of the Phase-2 scripts/offline/jet_hf_transition.py (worktree ar26_s15), on the per-gen-jet records of
scripts/run3/hf_jets_extract_run3.py (TT of cache R3nano_2026HLTv5, 1,032,903 events).

- jet_hf_transition_<sample>_pt<lo>to<hi>: top: jets with pT > 30 GeV per event per unit |eta| (gen, offline AK4 PUPPI
  tight ID, HLT hltAK4PFJetsCorrected, scouting PF jets, L1 jets); bottom: matching efficiency of gen jets (nearest jet
  of any pT within dR < 0.35, as in Phase 2) vs gen |eta|, for gen pT 100-300 and 50-100 GeV.
- jet_hf_composition_<sample>_pt100to300: medians vs gen |eta| of the jets matched to gen jets (dR < 0.3 offline / HLT
  / scouting, 0.35 L1): charged and non-HF neutral energy fractions, HF hadron and HF EM fractions, neutral
  constituents, pT response (offline raw / corrected, HLT raw / corrected, scouting (uncorrected), L1).
- jet_hf_fwdpaths_<sample>: event-level efficiency of the 2026 forward seeds L1_SingleJet60/90/120_FWD2p5 and of
  HLT_PFJetFwd80/140/200 (re-run bits) vs the leading tight-ID offline jet with 3 < |eta| < 5.
- jet_hf_summary_<sample>.json: the numbers of the page tables.

The L1 jets of this nano are the uGT inputs: rawEt / puEt (and seedEt, towerIEta) are 0 for every jet, so the L1 energy
before calibration and the pileup subtraction are not available; there are no calorimeter trigger primitives.

    python3 scripts/run3/jet_hf_transition_run3.py --version R3nano_2026HLTv5 --sample TT
Outputs: outputs/<version>/object_performance/hftransition/
"""
import argparse
import json
import os

import awkward as ak
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import mplhep as hep  # noqa: E402
import numpy as np  # noqa: E402

from menu_tools.utils import constants  # noqa: E402
from menu_tools.utils.plotting import cms_label_kwargs  # noqa: E402

# collection, label, colour (mplhep CMS palette without red / green), marker
COLLECTIONS = [
    ("GenJet", "Gen jets", "#000000", "o"),
    ("offT", "Offline AK4 PUPPI jets (tight ID)", "#5790fc", "s"),
    ("hlt", "HLT AK4 PF jets (corrected)", "#f89c20", "^"),
    ("sc", "Scouting PF jets (uncorrected)", "#7a21dd", "D"),
    ("l1", "L1 jets", "#964a8b", "v"),
    ("off", "Offline AK4 PUPPI jets (no ID)", "#9c9ca1", "o"),  # matching only
]
DX = {"off": -0.02, "hlt": 0.0, "sc": 0.02, "l1": 0.01}  # x offsets of the composition markers (HLT and scouting jets
# are the same PF jets, so their fractions coincide)
OFF, HLT, SC, L1 = "#5790fc", "#f89c20", "#7a21dd", "#964a8b"
BINS = np.round(np.concatenate([np.arange(2.4, 3.5, 0.05), np.arange(3.5, 5.0001, 0.1)]), 3)
COMP_BINS = np.round(np.arange(2.4, 5.0001, 0.1), 3)
DR_SCAN = 0.35  # eta scan (as the Phase-2 plot); composition: 0.3 offline / HLT / scouting, 0.35 L1
REGIONS = [(2.5, 3.0), (3.0, 3.2), (3.2, 3.5), (3.5, 4.0), (4.0, 4.5), (4.5, 5.0), (3.0, 4.0), (4.0, 5.0)]
COMP_REGIONS = [(2.5, 2.8), (2.8, 3.0), (3.0, 3.2), (3.2, 3.5), (3.5, 4.0), (4.0, 4.5), (4.5, 5.0)]


def marks(ax, ytext=None):
    for x in (2.5, 3.0):
        ax.axvline(x, ls="--", c="gray", lw=1)
    if ytext is not None:
        ax.text(2.5, ytext, "tracker edge ", fontsize=13, color="gray", va="top", ha="right")
        ax.text(3.0, ytext, " HE | HF", fontsize=13, color="gray", va="top")


def label(ax, version):
    hep.cms.label(ax=ax, loc=0, **cms_label_kwargs(version))


def binned_median(x, y, bins):
    """Median of y in bins of x with the error 1.253 * std / sqrt(n); NaN for < 10 entries."""
    idx = np.digitize(x, bins) - 1
    med, err = np.full(len(bins) - 1, np.nan), np.full(len(bins) - 1, np.nan)
    for b in range(len(bins) - 1):
        v = y[(idx == b) & np.isfinite(y)]
        if len(v) >= 10:
            med[b] = np.median(v)
            err[b] = 1.253 * np.std(v) / np.sqrt(len(v))
    return med, err


def eff(ok, x, bins):
    num = np.histogram(x[ok], bins=bins)[0]
    den = np.histogram(x, bins=bins)[0]
    e = np.divide(num, den, out=np.full(len(den), np.nan), where=den > 0)
    err = np.sqrt(np.clip(e * (1 - e), 0, None) / np.where(den > 0, den, 1))
    return e, err, num, den


def quantities(r):
    """Per gen jet (numpy dict r): derived fractions / responses per collection; NaN where not matched."""
    g = r["gen_pt"]
    q = {}
    # offline (fractions of the raw energy; neHEF / neEmEF include the HF hadron / HF EM parts)
    o = {k[4:]: r[k] for k in r if k.startswith("off_")}
    q["off"] = {"pt": o["pt"] / g, "raw": o["pt"] * (1 - o["rawFactor"]) / g,
                "chf": o["chHEF"] + o["chEmEF"] + o["muEF"], "nhf": o["neHEF"] - o["hfHEF"],
                "nemf": o["neEmEF"] - o["hfEmEF"], "hfh": o["hfHEF"], "hfem": o["hfEmEF"],
                "sum": o["chHEF"] + o["chEmEF"] + o["muEF"] + o["neHEF"] + o["neEmEF"],
                "nneu": o["neMultiplicity"]}
    # HLT: fractions are energies / corrected energy, so their sum S = raw / corrected (charged-EM / electron energy
    # not in the table: S misses it); normalise by S
    h = {k[4:]: r[k] for k in r if k.startswith("hlt_")}
    s = (h["chargedHadronEnergyFraction"] + h["neutralHadronEnergyFraction"] + h["neutralEmEnergyFraction"]
         + h["chargedMuEnergyFraction"])
    q["hlt"] = {"pt": h["pt"] / g, "raw": h["pt"] * s / g,
                "chf": (h["chargedHadronEnergyFraction"] + h["chargedMuEnergyFraction"]) / s,
                "nhf": (h["neutralHadronEnergyFraction"] - h["HFHadronEnergyFraction"]) / s,
                "nemf": (h["neutralEmEnergyFraction"] - h["HFEMEnergyFraction"]) / s,
                "hfh": h["HFHadronEnergyFraction"] / s, "hfem": h["HFEMEnergyFraction"] / s, "sum": s,
                "nneu": h["neutralMultiplicity"]}
    # scouting: absolute energies (uncorrected); neutralHadronEnergy includes HF hadrons, photonEnergy excludes HF EM
    c = {k[3:]: r[k] for k in r if k.startswith("sc_")}
    t = (c["chargedHadronEnergy"] + c["neutralHadronEnergy"] + c["photonEnergy"] + c["electronEnergy"]
         + c["muonEnergy"] + c["HFEMEnergy"])
    e = np.sqrt((c["pt"] * np.cosh(c["eta"])) ** 2 + c["m"] ** 2)
    q["sc"] = {"pt": c["pt"] / g, "chf": (c["chargedHadronEnergy"] + c["electronEnergy"] + c["muonEnergy"]) / t,
               "nhf": (c["neutralHadronEnergy"] - c["HFHadronEnergy"]) / t, "nemf": c["photonEnergy"] / t,
               "hfh": c["HFHadronEnergy"] / t, "hfem": c["HFEMEnergy"] / t, "sum": t / e,
               "nneu": c["neutralHadronMultiplicity"] + c["photonMultiplicity"] + c["HFHadronMultiplicity"]
               + c["HFEMMultiplicity"]}  # neutralHadronMultiplicity excludes the HF hadrons (HLT: neutralMultiplicity = all 4)
    q["l1"] = {"pt": r["l1_pt"] / g}
    return q


def matched(r, p):
    return r[f"{p}_dr"] < (DR_SCAN if p == "l1" else 0.3)


def scan_plots(version, sample, r, occ, out, summary):
    nev = occ["n_events"]
    ob = np.array(occ["bins"])
    sel = (ob >= BINS[0] - 1e-6) & (ob <= BINS[-1] + 1e-6)
    oc = 0.5 * (ob[1:] + ob[:-1])
    gabs = np.abs(r["gen_eta"])
    summary["occupancy"] = {}
    for lo, hi in ((100, 300), (50, 100)):
        s = (r["gen_pt"] > lo) & (r["gen_pt"] < hi)
        effs = {p: eff(r[f"{p}_dr"][s] < DR_SCAN, gabs[s], BINS) for p, *_ in COLLECTIONS[1:]}
        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 12), sharex=True, gridspec_kw={"height_ratios": [1, 1.1]})
        for p, lab, col, mk in COLLECTIONS[:-1]:
            h = np.array(occ["jets_pt30"][p], dtype=float) / nev / np.diff(ob)
            m = sel[:-1] & (oc < BINS[-1])
            x = ob[:-1][m]
            ax1.step(np.append(x, x[-1] + 0.05), np.append(h[m], h[m][-1]), where="post", color=col, lw=2, label=lab)
        ax1.set_yscale("log")
        ax1.set_ylim(1e-3, 30)
        ax1.set_ylabel(r"Jets / event / unit $|\eta|$", fontsize=20)
        ax1.legend(fontsize=13, loc="lower left", title=r"$t\bar{t}$, jets with $p_T$ > 30 GeV", title_fontsize=14)
        c, w = 0.5 * (BINS[1:] + BINS[:-1]), np.diff(BINS)
        for p, lab, col, mk in COLLECTIONS[1:]:
            e, err, *_ = effs[p]
            ax2.errorbar(c, e, yerr=err, xerr=0.5 * w, fmt=mk, color=col, ms=6, label=lab)
        ax2.set_ylim(0, 1.15)
        ax2.axhline(1, ls=":", c="k")
        ax2.set_ylabel(rf"Matching eff. ($\Delta R$ < {DR_SCAN})", fontsize=20)
        ax2.set_xlabel(r"$|\eta|$ (top: jet, bottom: gen jet)")
        ax2.text(0.02, 0.05, rf"gen jets, {lo} < $p_T$ < {hi} GeV", transform=ax2.transAxes, fontsize=16)
        marks(ax1, 20)
        marks(ax2)
        label(ax1, version)
        fig.subplots_adjust(hspace=0.05)
        fig.align_ylabels([ax1, ax2])
        stem = f"{out}/jet_hf_transition_{sample}_pt{lo}to{hi}"
        for ext in ("png", "pdf"):
            fig.savefig(f"{stem}.{ext}", bbox_inches="tight")
        plt.close(fig)
        with open(f"{stem}.json", "w") as f:
            json.dump({"version": version, "sample": sample, "n_events": nev, "bins": BINS.tolist(), "gen_pt": [lo, hi],
                       "dR": DR_SCAN, "occupancy_bins": occ["bins"], "jets_pt30_per_bin": occ["jets_pt30"],
                       "matching": {p: {"eff": np.nan_to_num(v[0], nan=-1).tolist(), "num": v[2].tolist(),
                                        "den": v[3].tolist()} for p, v in effs.items()}}, f, indent=1)
        print(f"wrote {stem}.png")
        tab = {}
        for a, b in REGIONS:
            m = s & (gabs >= a) & (gabs < b)
            tab[f"{a}-{b}"] = {"n_gen": int(m.sum()),
                               **{p: float(np.mean(r[f"{p}_dr"][m] < DR_SCAN)) if m.any() else None
                                  for p in ("offT", "off", "hlt", "sc", "l1")}}
        summary[f"matching_pt{lo}to{hi}"] = tab
    for a, b in [(2.5, 3.0), (3.0, 3.2), (3.2, 3.5), (3.5, 4.0), (4.0, 4.5), (4.5, 5.0)]:
        m = (ob[:-1] >= a - 1e-6) & (ob[1:] <= b + 1e-6)
        summary["occupancy"][f"{a}-{b}"] = {p: float(np.sum(np.array(occ["jets_pt30"][p])[m]) / nev / (b - a))
                                            for p in occ["jets_pt30"]}


def composition_plot(version, sample, r, out, summary, lo=100, hi=300):
    s = (r["gen_pt"] > lo) & (r["gen_pt"] < hi) & (np.abs(r["gen_eta"]) < COMP_BINS[-1])
    rr = {k: v[s] for k, v in r.items()}
    gabs = np.abs(rr["gen_eta"])
    q = quantities(rr)
    res = {}
    for p in ("off", "hlt", "sc", "l1"):
        ok = matched(rr, p)
        res[p] = {k: binned_median(gabs[ok], v[ok], COMP_BINS) for k, v in q[p].items()}
    c = 0.5 * (COMP_BINS[1:] + COMP_BINS[:-1])
    fig, axs = plt.subplots(4, 1, figsize=(11, 19), sharex=True, gridspec_kw={"height_ratios": [1, 1, 0.75, 1.2]})
    lv = (("off", OFF, "Offline"), ("hlt", HLT, "HLT"), ("sc", SC, "Scouting"))
    for p, col, lab in lv:
        for ax, key, mk, face, what in ((axs[0], "chf", "o", col, "charged"), (axs[0], "nhf", "s", "none", "neutral had."),
                                        (axs[0], "nemf", "D", "none", "neutral EM"),
                                        (axs[1], "hfh", "o", col, "HF hadronic"), (axs[1], "hfem", "s", "none", "HF EM")):
            m, e = res[p][key]
            ax.errorbar(c + DX[p], m, yerr=e, fmt=mk, color=col, mfc=face, ms=7, label=f"{lab}, {what}")
        m, e = res[p]["nneu"]
        axs[2].errorbar(c + DX[p], m, yerr=e, fmt="o", color=col, label=lab)
    axs[0].set_ylabel("Energy fraction\n(barrel / endcap / HE)", fontsize=18)
    axs[0].set_ylim(-0.05, 1.5)
    axs[0].legend(fontsize=12, loc="upper right", ncol=3)
    axs[1].set_ylabel("Energy fraction (HF)", fontsize=18)
    axs[1].set_ylim(-0.05, 1.4)
    axs[1].legend(fontsize=12, loc="upper left", ncol=3)
    axs[2].set_ylabel("Neutral constituents", fontsize=18)
    axs[2].set_ylim(0, None)
    axs[2].legend(fontsize=13, loc="upper left", ncol=3, title="median of matched jets", title_fontsize=13)
    curves = [("off", "raw", OFF, "o", "none", "Offline raw"),
              ("off", "pt", OFF, "o", OFF, "Offline corrected"),
              ("hlt", "raw", HLT, "^", "none", "HLT raw (from the fractions)"),
              ("hlt", "pt", HLT, "^", HLT, "HLT corrected"),
              ("sc", "pt", SC, "D", "none", "Scouting (uncorrected)"),
              ("l1", "pt", L1, "v", L1, "L1 jet (calibrated)")]
    for p, k, col, mk, face, lab in curves:
        m, e = res[p][k]
        axs[3].errorbar(c + DX[p], m, yerr=e, fmt=mk, color=col, mfc=face, ms=7, label=lab)
    axs[3].axhline(1, ls=":", c="k")
    axs[3].set_ylabel(r"$p_T$ response (median)", fontsize=18)
    axs[3].legend(fontsize=13, loc="upper left", ncol=2, bbox_to_anchor=(0.0, 0.88))
    axs[3].set_ylim(0.3, 2.2)
    axs[3].set_xlabel(r"Gen jet $|\eta|$")
    axs[3].text(0.98, 0.9, rf"$t\bar{{t}}$, gen jets {lo} < $p_T$ < {hi} GeV", transform=axs[3].transAxes,
                ha="right", fontsize=15)
    for i, ax in enumerate(axs):
        marks(ax, 0.42 if i == 3 else None)
    label(axs[0], version)
    fig.subplots_adjust(hspace=0.05)
    fig.align_ylabels(axs)
    stem = f"{out}/jet_hf_composition_{sample}_pt{lo}to{hi}"
    for ext in ("png", "pdf"):
        fig.savefig(f"{stem}.{ext}", bbox_inches="tight")
    plt.close(fig)
    with open(f"{stem}.json", "w") as f:
        json.dump({"version": version, "sample": sample, "bins": COMP_BINS.tolist(), "gen_pt": [lo, hi],
                   "median": {p: {k: np.nan_to_num(v[0], nan=-1).tolist() for k, v in d.items()} for p, d in res.items()}},
                  f, indent=1)
    print(f"wrote {stem}.png")
    tab = {}
    for a, b in COMP_REGIONS:
        m = (gabs >= a) & (gabs < b)
        tab[f"{a}-{b}"] = {p: {k: float(np.nanmedian(v[m & matched(rr, p)])) if (m & matched(rr, p)).sum() >= 10 else None
                               for k, v in q[p].items()} for p in q}
        for p in q:
            tab[f"{a}-{b}"][p]["n"] = int((m & matched(rr, p)).sum())
    summary[f"composition_pt{lo}to{hi}"] = tab


def fwd_paths_plot(version, sample, ev, out, summary):
    lead = np.maximum(ev["off_r30_pt"], ev["off_r40_pt"])
    s = lead > 30
    bins = np.arange(30, 410, 10)
    c = 0.5 * (bins[1:] + bins[:-1])
    cols = ("#5790fc", "#f89c20", "#964a8b")
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 12), sharex=True)
    res = {}
    for ax, bits in ((ax1, ("L1_SingleJet60_FWD2p5", "L1_SingleJet90_FWD2p5", "L1_SingleJet120_FWD2p5")),
                     (ax2, ("HLT_PFJetFwd80", "HLT_PFJetFwd140", "HLT_PFJetFwd200"))):
        for b, col in zip(bits, cols):
            e, err, num, den = eff(ev[b][s], lead[s], bins)
            ax.errorbar(c, e, yerr=err, xerr=5, fmt="o", color=col, ms=6, label=b)
            res[b] = {"eff": np.nan_to_num(e, nan=-1).tolist(), "num": num.tolist(), "den": den.tolist()}
        ax.set_ylim(0, 1.15)
        ax.axhline(1, ls=":", c="k")
        ax.set_ylabel("Event efficiency", fontsize=20)
        ax.legend(fontsize=14, loc="lower right")
    ax2.set_xlabel(r"Leading offline jet $p_T$ in 3 < $|\eta|$ < 5 (GeV)")
    ax1.text(0.02, 0.92, r"$t\bar{t}$, tight-ID AK4 PUPPI jets; 2026 L1 seeds (uGT) and HLT re-run bits",
             transform=ax1.transAxes, fontsize=14)
    label(ax1, version)
    fig.subplots_adjust(hspace=0.05)
    stem = f"{out}/jet_hf_fwdpaths_{sample}"
    for ext in ("png", "pdf"):
        fig.savefig(f"{stem}.{ext}", bbox_inches="tight")
    plt.close(fig)
    with open(f"{stem}.json", "w") as f:
        json.dump({"version": version, "sample": sample, "bins": bins.tolist(), "efficiency": res}, f, indent=1)
    print(f"wrote {stem}.png")
    tab = {}
    for b, thr in (("L1_SingleJet60_FWD2p5", 60), ("L1_SingleJet90_FWD2p5", 90), ("L1_SingleJet120_FWD2p5", 120),
                   ("HLT_PFJetFwd80", 80), ("HLT_PFJetFwd140", 140), ("HLT_PFJetFwd200", 200)):
        x, y = lead[s], ev[b][s]
        e50 = None
        for lo_ in range(30, 400, 5):  # first 10 GeV window above 50% (window mean)
            m = (x >= lo_) & (x < lo_ + 10)
            if m.sum() > 20 and y[m].mean() >= 0.5:
                e50 = lo_ + 5
                break
        pl = (x > 2 * thr) & (x < 2 * thr + 100)
        tab[b] = {"x50": e50, "plateau_2thr_to_2thr+100": float(y[pl].mean()) if pl.sum() else None, "n_plateau": int(pl.sum())}
    summary["fwd_paths"] = tab


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--version", default="R3nano_2026HLTv5")
    p.add_argument("--sample", default="TT")
    a = p.parse_args()
    hep.style.use("CMS")
    out = f"outputs/{a.version}/object_performance/hftransition"
    os.makedirs(out, exist_ok=True)
    d = f"{constants.CACHE_DIR}/{a.version}/hfjets/{a.version}_{a.sample}"
    arr = ak.from_parquet(f"{d}_hfgenjets.parquet")
    r = {k: ak.to_numpy(arr[k]).astype(np.float64) for k in arr.fields}
    evs = ak.from_parquet(f"{d}_hfevents.parquet")
    ev = {k: ak.to_numpy(evs[k]) for k in evs.fields}
    with open(f"{d}_hfocc.json") as f:
        occ = json.load(f)
    summary = {"version": a.version, "sample": a.sample, "n_events": occ["n_events"], "n_gen_jets": len(r["gen_pt"])}
    scan_plots(a.version, a.sample, r, occ, out, summary)
    composition_plot(a.version, a.sample, r, out, summary)
    composition_plot(a.version, a.sample, r, out, summary, 50, 100)
    fwd_paths_plot(a.version, a.sample, ev, out, summary)
    with open(f"{out}/jet_hf_summary_{a.sample}.json", "w") as f:
        json.dump(summary, f, indent=1)
    print(f"wrote {out}/jet_hf_summary_{a.sample}.json")


if __name__ == "__main__":
    main()
