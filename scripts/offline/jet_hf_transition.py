"""Jets across the HGCAL-HF transition (2.6 < |eta| < 4.0): where the L1 jets are missing.

Top: jets with pT > 30 GeV per event per |eta| bin (gen, offline, HLT corrected, L1 seeded-cone, L1 calo).
Bottom: matching efficiency of gen jets (dR < 0.35, nearest jet of each collection, any pT) vs gen |eta|, for gen pT
100-300 GeV (and, as a second plot, 50-100 GeV). Shows the L1 jet hole at |eta| ~ 3.1-3.4.
Second figure (jet_hf_composition_*): charged and neutral energy fractions, neutral multiplicity and pT response (raw / corrected,
L1) of jets matched to gen jets (100-300 GeV) vs gen |eta| up to 4.6.

    python3 scripts/offline/jet_hf_transition.py --version V50nano_170pre6HLTv2offFull --sample TT
Outputs: outputs/<version>/object_performance/hftransition/jet_hf_transition_<sample>_pt<lo>to<hi>.png/.pdf, .json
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

COLLECTIONS = [  # object, label, colour (mplhep CMS palette, no red / green), marker
    ("GenJet", "Gen jets", "#000000", "o"),
    ("offAK4PuppiJet", "Offline AK4 PUPPI jets", "#5790fc", "s"),
    ("hltAK4PuppiJetCorr", "HLT AK4 PUPPI jets (corrected)", "#f89c20", "^"),
    ("L1puppiJetSC4", "L1 seeded-cone PUPPI jets", "#964a8b", "v"),
    ("L1caloJet", "L1 calo jets", "#9c9ca1", "D"),
]
BINS = np.round(np.arange(2.6, 4.0001, 0.05), 3)
DR = 0.35


def load(version, sample, obj):
    cols = [f"{obj}_{f}" for f in ("pt", "eta", "phi")]
    a = ak.from_parquet(f"{constants.CACHE_DIR}/{version}/{version}_{sample}_{obj}.parquet", columns=cols)
    return a[cols[0]], a[cols[1]], a[cols[2]]


def min_dr(geta, gphi, eta, phi):
    pe = ak.cartesian([geta, eta], nested=True)
    pp = ak.cartesian([gphi, phi], nested=True)
    dphi = (pp["0"] - pp["1"] + np.pi) % (2 * np.pi) - np.pi
    dr = np.sqrt((pe["0"] - pe["1"]) ** 2 + dphi**2)
    return ak.to_numpy(ak.flatten(ak.fill_none(ak.min(dr, axis=2), 99.0)))


COMP_BINS = np.round(np.arange(2.6, 4.6001, 0.1), 3)


def nearest_matched(gen_eta, gen_phi, jets, o, dr_max):
    """Per gen jet (flattened): the nearest jet record of collection o within dr_max (None otherwise)."""
    pr = ak.cartesian([ak.zip({"eta": gen_eta, "phi": gen_phi}), jets], nested=True)
    dphi = (pr["0"].phi - pr["1"][o + "_phi"] + np.pi) % (2 * np.pi) - np.pi
    dr = np.sqrt((pr["0"].eta - pr["1"][o + "_eta"]) ** 2 + dphi**2)
    i = ak.argmin(dr, axis=2, keepdims=True)
    best = ak.flatten(ak.firsts(pr["1"][i], axis=2))
    ok = ak.to_numpy(ak.flatten(ak.fill_none(ak.firsts(dr[i], axis=2), 99.0))) < dr_max
    return best, ok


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


def composition_plot(version, sample, out, lo=100, hi=300):
    """Charged-energy fraction, neutral multiplicity and pT response of jets matched to gen jets vs gen |eta|."""
    cols = {"offAK4PuppiJet": ["pt", "eta", "phi", "rawFactor", "chHEF", "chEmEF", "muEF", "neHEF", "neEmEF", "neMultiplicity"],
            "hltAK4PuppiJetCorr": ["pt", "eta", "phi", "rawPt", "chHEF", "chEmEF", "muEF", "neHEF", "neEmEF", "nNh", "nPhotons"],
            "L1puppiJetSC4": ["pt", "eta", "phi"], "L1caloJet": ["pt", "eta", "phi"]}
    path = f"{constants.CACHE_DIR}/{version}/{version}_{sample}_%s.parquet"
    jets = {o: ak.from_parquet(path % o, columns=[f"{o}_{f}" for f in fs]) for o, fs in cols.items()}
    g = ak.from_parquet(path % "GenJet", columns=["GenJet_pt", "GenJet_eta", "GenJet_phi"])
    sel = (g.GenJet_pt > lo) & (g.GenJet_pt < hi) & (abs(g.GenJet_eta) > COMP_BINS[0]) & (abs(g.GenJet_eta) < COMP_BINS[-1])
    geta, gphi = g.GenJet_eta[sel], g.GenJet_phi[sel]
    gpt = ak.to_numpy(ak.flatten(g.GenJet_pt[sel]))
    gabs = np.abs(ak.to_numpy(ak.flatten(geta)))
    res = {}
    for o in cols:
        best, ok = nearest_matched(geta, gphi, jets[o], o, 0.3 if o.startswith(("off", "hlt")) else 0.35)
        num = lambda f: ak.to_numpy(ak.fill_none(best[f"{o}_{f}"], np.nan)).astype(float)  # noqa: E731
        r = {"pt": num("pt") / gpt}
        if o == "offAK4PuppiJet":
            r["raw"] = num("pt") * (1 - num("rawFactor")) / gpt
            r["chf"] = num("chHEF") + num("chEmEF") + num("muEF")
            r["nef"] = num("neHEF") + num("neEmEF")
            r["nneu"] = num("neMultiplicity")
        elif o == "hltAK4PuppiJetCorr":
            r["raw"] = num("rawPt") / gpt
            r["chf"] = num("chHEF") + num("chEmEF") + num("muEF")
            r["nef"] = num("neHEF") + num("neEmEF")
            r["nneu"] = num("nNh") + num("nPhotons")
        res[o] = {k: binned_median(gabs[ok], v[ok], COMP_BINS) for k, v in r.items()}

    c, w = 0.5 * (COMP_BINS[1:] + COMP_BINS[:-1]), np.diff(COMP_BINS)
    fig, axs = plt.subplots(3, 1, figsize=(11, 15), sharex=True, gridspec_kw={"height_ratios": [1, 0.8, 1.3]})
    OFF, HLT = ("#5790fc", "Offline"), ("#f89c20", "HLT")
    for (o, (col, lab)) in (("offAK4PuppiJet", OFF), ("hltAK4PuppiJetCorr", HLT)):
        m, e = res[o]["chf"]
        axs[0].errorbar(c, m, yerr=e, xerr=0.5 * w, fmt="o", color=col, label=f"{lab}, charged")
        m, e = res[o]["nef"]
        axs[0].errorbar(c, m, yerr=e, xerr=0.5 * w, fmt="s", color=col, mfc="none", label=f"{lab}, neutral")
        m, e = res[o]["nneu"]
        axs[1].errorbar(c, m, yerr=e, xerr=0.5 * w, fmt="o", color=col,
                        label=lab if o.startswith("off") else "HLT (neutral hadrons + photons; HF candidates not counted)")
    axs[0].set_ylabel("Energy fraction", fontsize=20)
    axs[0].legend(fontsize=13, loc="upper center", bbox_to_anchor=(0.45, 1.0), ncol=2)
    axs[0].set_ylim(-0.05, 1.45)
    axs[1].legend(fontsize=14, loc="upper right", title="median of matched jets", title_fontsize=14)
    axs[1].set_ylabel("Neutral constituents", fontsize=20)
    axs[1].set_ylim(0, None)
    curves = [("offAK4PuppiJet", "raw", OFF[0], "o", "none", "Offline raw"),
              ("offAK4PuppiJet", "pt", OFF[0], "o", OFF[0], "Offline corrected (MINIAOD JEC)"),
              ("hltAK4PuppiJetCorr", "raw", HLT[0], "^", "none", "HLT raw"),
              ("hltAK4PuppiJetCorr", "pt", HLT[0], "^", HLT[0], "HLT corrected (HLT JEC)"),
              ("L1puppiJetSC4", "pt", "#964a8b", "v", "#964a8b", "L1 seeded-cone PUPPI jet"),
              ("L1caloJet", "pt", "#9c9ca1", "D", "#9c9ca1", "L1 calo jet")]
    for o, k, col, mk, face, lab in curves:
        m, e = res[o][k]
        axs[2].errorbar(c, m, yerr=e, xerr=0.5 * w, fmt=mk, color=col, mfc=face, ms=7, label=lab)
    axs[2].axhline(1, ls=":", c="k")
    axs[2].set_ylim(0, 2.3)
    axs[2].set_ylabel(r"$p_T$ response (median)", fontsize=20)
    axs[2].legend(fontsize=13, loc="upper right", ncol=2)
    axs[2].set_xlabel(r"Gen jet $|\eta|$")
    for ax in axs:
        ax.axvline(3.0, ls="--", c="gray", lw=1)
        ax.axvline(4.0, ls="--", c="gray", lw=1)
        ax.axvspan(3.1, 3.4, color="gray", alpha=0.12)
    axs[0].text(3.0, 1.12, " HGCAL | HF", fontsize=13, color="gray", va="top")
    axs[0].text(4.0, 1.12, " tracker edge", fontsize=13, color="gray", va="top", ha="left")
    axs[2].text(0.98, 0.04, rf"gen jets, {lo} < $p_T$ < {hi} GeV", transform=axs[2].transAxes, ha="right", fontsize=15)
    hep.cms.label(ax=axs[0], llabel="Phase-2 Simulation", rlabel=r"200 PU, $t\bar{t}$", loc=0)
    fig.subplots_adjust(hspace=0.05)
    fig.align_ylabels(axs)
    stem = f"{out}/jet_hf_composition_{sample}_pt{lo}to{hi}"
    for ext in ("png", "pdf"):
        fig.savefig(f"{stem}.{ext}", bbox_inches="tight")
    plt.close(fig)
    with open(f"{stem}.json", "w") as f:
        json.dump({"version": version, "sample": sample, "bins": COMP_BINS.tolist(), "gen_pt": [lo, hi],
                   "median": {o: {k: np.nan_to_num(v[0], nan=-1).tolist() for k, v in d.items()} for o, d in res.items()}},
                  f, indent=1)
    print(f"wrote {stem}.png")


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--version", default="V50nano_170pre6HLTv2offFull")
    p.add_argument("--sample", default="TT")
    a = p.parse_args()
    hep.style.use("CMS")
    out = f"outputs/{a.version}/object_performance/hftransition"
    os.makedirs(out, exist_ok=True)

    arrs = {o: load(a.version, a.sample, o) for o, *_ in COLLECTIONS}
    gpt, geta, gphi = arrs["GenJet"]
    nev = len(gpt)
    c = 0.5 * (BINS[1:] + BINS[:-1])
    w = np.diff(BINS)
    occ = {}
    for o, *_ in COLLECTIONS:
        pt, eta, _ = arrs[o]
        e = ak.to_numpy(ak.flatten(abs(eta[pt > 30])))
        occ[o] = np.histogram(e, bins=BINS)[0]

    for lo, hi in ((100, 300), (50, 100)):
        sel = (gpt > lo) & (gpt < hi) & (abs(geta) > BINS[0]) & (abs(geta) < BINS[-1])
        gabs = ak.to_numpy(ak.flatten(abs(geta[sel])))
        eff = {}
        for o, *_ in COLLECTIONS[1:]:
            _, eta, phi = arrs[o]
            ok = min_dr(geta[sel], gphi[sel], eta, phi) < DR
            num = np.histogram(gabs[ok], bins=BINS)[0]
            den = np.histogram(gabs, bins=BINS)[0]
            e = np.divide(num, den, out=np.full(len(den), np.nan), where=den > 0)
            err = np.sqrt(np.clip(e * (1 - e), 0, None) / np.where(den > 0, den, 1))
            eff[o] = (e, err, num, den)

        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 12), sharex=True, gridspec_kw={"height_ratios": [1, 1.1]})
        for o, lab, col, mk in COLLECTIONS:
            ax1.step(BINS, np.append(occ[o] / nev / w, (occ[o] / nev / w)[-1]), where="post", color=col, lw=2,
                     label=lab)
        ax1.set_yscale("log")
        ax1.set_ylabel(r"Jets / event / unit $|\eta|$", fontsize=20)
        ax1.legend(fontsize=14, loc="lower left", ncol=1, title=r"jets with $p_T$ > 30 GeV", title_fontsize=14)
        for o, lab, col, mk in COLLECTIONS[1:]:
            e, err, *_ = eff[o]
            ax2.errorbar(c, e, yerr=err, xerr=0.5 * w, fmt=mk, color=col, ms=6, label=lab)
        ax2.set_ylim(0, 1.15)
        ax2.axhline(1, ls=":", c="k")
        ax2.set_ylabel(rf"Matching eff. ($\Delta R$ < {DR})", fontsize=20)
        ax2.set_xlabel(r"$|\eta|$ (top: jet, bottom: gen jet)")
        ax2.text(0.02, 0.05, rf"gen jets, {lo} < $p_T$ < {hi} GeV", transform=ax2.transAxes, fontsize=16)
        for ax in (ax1, ax2):
            for x, t in ((3.0, "HGCAL | HF"), (4.0, "tracker edge")):
                ax.axvline(x, ls="--", c="gray", lw=1)
            ax.axvspan(3.1, 3.4, color="gray", alpha=0.12)
        ax1.text(3.0, ax1.get_ylim()[1] * 0.5, " HGCAL | HF", fontsize=13, color="gray", va="top")
        ax1.text(4.0, ax1.get_ylim()[1] * 0.5, "tracker edge ", fontsize=13, color="gray", va="top", ha="right")
        hep.cms.label(ax=ax1, llabel="Phase-2 Simulation", rlabel=r"200 PU, $t\bar{t}$", loc=0)
        fig.subplots_adjust(hspace=0.05)
        fig.align_ylabels([ax1, ax2])
        stem = f"{out}/jet_hf_transition_{a.sample}_pt{lo}to{hi}"
        for ext in ("png", "pdf"):
            fig.savefig(f"{stem}.{ext}", bbox_inches="tight")
        plt.close(fig)
        with open(f"{stem}.json", "w") as f:
            json.dump({"version": a.version, "sample": a.sample, "n_events": nev, "bins": BINS.tolist(),
                       "gen_pt": [lo, hi], "dR": DR,
                       "jets_pt30_per_bin": {o: occ[o].tolist() for o, *_ in COLLECTIONS},
                       "matching": {o: {"eff": np.nan_to_num(v[0], nan=-1).tolist(), "num": v[2].tolist(),
                                        "den": v[3].tolist()} for o, v in eff.items()}}, f, indent=1)
        print(f"wrote {stem}.png")
    composition_plot(a.version, a.sample, out)


if __name__ == "__main__":
    main()
