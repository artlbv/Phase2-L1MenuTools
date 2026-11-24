"""Effect of the negative generator weights of the Run-3 HH samples on the efficiencies.

The menu tools do not support event weights (every event counts 1). The HH powheg samples have ~5% events with
genWeight < 0 (|genWeight| is nearly constant). This script recomputes two efficiencies of the R3nano configs by hand,
unweighted (as the menu tools) and weighted with genWeight, and reports the difference per bin:
  - HHTo2B2Tau: L1 IsoTau34er2p1 leg and HLT PNet tau Medium (regressed pT > 30) matched to the leading offline tau
    (DeepTau Medium vs jet, VVLoose vs e, VLoose vs mu, |eta| < 2.1), vs offline tau pT (as R3OffRefTauTrigger_inclusive);
  - HHbbWW: offline tight muon, L1 muon (quality >= 12) and scouting muon matched to the leading gen muon from W
    (|eta| < 2.4), vs gen pT (as R3MuonMatching_HHbbWW_inclusive).
Weighted efficiency = sum(w, pass) / sum(w, all); its error from the effective number of events.
Outputs: outputs/<version>/object_performance/weights/weight_check_<version>.{json,png,pdf}

    python3 scripts/run3/weight_check.py --version R3nano_2026HLTv5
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
import vector  # noqa: E402

from menu_tools.utils import constants  # noqa: E402

vector.register_awkward()


def load(version, sample, obj):
    arr = ak.from_parquet(f"{constants.CACHE_DIR}/{version}/{version}_{sample}_{obj}.parquet")
    return arr


def p4(arr, prefix):
    f = {k.removeprefix(prefix + "_"): arr[k] for k in arr.fields}
    if "mass" not in f:
        f["mass"] = f["pt"] * 0
    return ak.zip({k: f[k] for k in ("pt", "eta", "phi", "mass")} | {k: v for k, v in f.items() if k not in ("pt", "eta", "phi", "mass")},
                  with_name="Momentum4D")


def leading(objs):
    return ak.firsts(objs[ak.argmax(objs.pt, axis=1, keepdims=True)])


def matched(ref, test, dr):
    """per event: the reference has a test object within dR (False if no reference)."""
    pairs = ak.cartesian({"r": ak.singletons(ref), "t": test}, nested=True)
    d = pairs.r.deltaR(pairs.t)
    return ak.to_numpy(ak.fill_none(ak.firsts(ak.any(d < dr, axis=-1)), False))


def eff(x, ok, w, bins):
    idx = np.digitize(x, bins) - 1
    res = {"unweighted": [], "unweighted_err": [], "weighted": [], "weighted_err": [], "n": [], "frac_neg": []}
    for b in range(len(bins) - 1):
        m = idx == b
        n = m.sum()
        res["n"].append(int(n))
        if n == 0:
            for k in ("unweighted", "unweighted_err", "weighted", "weighted_err", "frac_neg"):
                res[k].append(np.nan)
            continue
        e = ok[m].mean()
        res["unweighted"].append(e)
        res["unweighted_err"].append(np.sqrt(e * (1 - e) / n))
        ww = w[m]
        ew = np.sum(ww * ok[m]) / np.sum(ww)
        neff = np.sum(ww) ** 2 / np.sum(ww ** 2)
        res["weighted"].append(ew)
        res["weighted_err"].append(np.sqrt(max(ew * (1 - ew), 0) / neff))
        res["frac_neg"].append(float(np.mean(ww < 0)))
    return res


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--version", default="R3nano_2026HLTv5")
    a = p.parse_args()
    hep.style.use("CMS")
    out = f"outputs/{a.version}/object_performance/weights"
    os.makedirs(out, exist_ok=True)
    results = {}

    # taus, HH -> bbtautau
    s = "HHTo2B2Tau"
    w = ak.to_numpy(load(a.version, s, "Generator").Generator_weight).astype(float)
    tau = p4(load(a.version, s, "offTau"), "offTau")
    tau = tau[tau.idDecayModeNewDMs & (tau.idDeepTau2018v2p5VSjet >= 5) & (tau.idDeepTau2018v2p5VSe >= 2)
              & (tau.idDeepTau2018v2p5VSmu >= 1) & (abs(tau.eta) < 2.1)]
    ref = leading(tau)
    has = ak.to_numpy(~ak.is_none(ref))
    x = ak.to_numpy(ak.fill_none(ref.pt, -1.0))
    l1 = p4(load(a.version, s, "L1Tau"), "L1Tau")
    l1 = l1[(l1.eta > -2.14) & (l1.eta < 2.13) & ((l1.hwIso & 1) == 1) & (l1.pt >= 34)]
    pn = p4(load(a.version, s, "hltAK4JetPNet"), "hltAK4JetPNet")
    pn = pn[(abs(pn.eta) < 2.3) & pn.passTauhMedium & (pn.ptCorr > 30)]
    bins = np.arange(0, 155, 10.0)
    results["tau"] = {"sample": s, "bins": bins.tolist(), "frac_neg_weight_all": float(np.mean(w < 0)),
                      "L1Tau:IsoTau34er2p1": eff(x[has], matched(ref, l1, 0.3)[has], w[has], bins),
                      "hltAK4JetPNet:TauhMedium": eff(x[has], matched(ref, pn, 0.3)[has], w[has], bins)}

    # muons, HH -> bbWW
    s = "HHbbWW"
    w = ak.to_numpy(load(a.version, s, "Generator").Generator_weight).astype(float)
    g = p4(load(a.version, s, "GenPart"), "GenPart")
    g = g[(abs(g.pdgId) == 13) & (abs(g.motherPdgId) == 24) & (abs(g.eta) < 2.4)]
    ref = leading(g)
    has = ak.to_numpy(~ak.is_none(ref))
    x = ak.to_numpy(ak.fill_none(ref.pt, -1.0))
    om = p4(load(a.version, s, "offMuon"), "offMuon")
    om = om[om.tightId & (abs(om.eta) < 2.4)]
    lm = p4(load(a.version, s, "L1Mu"), "L1Mu")
    lm = lm[(lm.hwQual >= 12) & (abs(lm.eta) < 2.4)]
    sm = p4(load(a.version, s, "hltScoutMuon"), "hltScoutMuon")
    sm = sm[abs(sm.eta) < 2.4]
    bins = np.arange(0, 155, 10.0)
    results["muon"] = {"sample": s, "bins": bins.tolist(), "frac_neg_weight_all": float(np.mean(w < 0)),
                       "offMuon:tight": eff(x[has], matched(ref, om, 0.1)[has], w[has], bins),
                       "L1Mu:default": eff(x[has], matched(ref, lm, 0.3)[has], w[has], bins),
                       "hltScoutMuon:default": eff(x[has], matched(ref, sm, 0.1)[has], w[has], bins)}

    # summary and plot
    fig, axes = plt.subplots(2, 1, figsize=(10, 11), sharex=False, gridspec_kw={"height_ratios": [1, 1]})
    for ax, (key, xl) in zip(axes, (("tau", r"Offline $\tau_h$ $p_T$ (GeV)"), ("muon", r"Gen. muon $p_T$ (GeV)"))):
        r = results[key]
        c = 0.5 * (np.array(r["bins"][1:]) + np.array(r["bins"][:-1]))
        for obj, v in r.items():
            if not isinstance(v, dict):
                continue
            u, ww = np.array(v["unweighted"], float), np.array(v["weighted"], float)
            uerr = np.array(v["unweighted_err"], float)
            d = ww - u
            v["max_abs_diff"] = float(np.nanmax(np.abs(d)))
            v["max_abs_diff_over_err"] = float(np.nanmax(np.abs(d) / np.where(uerr > 0, uerr, np.nan)))
            print(f"{r['sample']:11s} {obj:26s} max |weighted - unweighted| = {v['max_abs_diff']:.4f} "
                  f"({v['max_abs_diff_over_err']:.2f} x stat. error)")
            ax.errorbar(c, d, yerr=uerr, fmt="o", label=f"{obj}")
        ax.axhline(0, c="k", ls=":")
        ax.set_xlabel(xl)
        ax.set_ylabel(r"$\varepsilon_{w} - \varepsilon$")
        ax.set_ylim(-0.1, 0.1)
        ax.legend(fontsize=13, title={"tau": r"HH$\rightarrow$bb$\tau\tau$", "muon": r"HH$\rightarrow$bbWW"}[key], title_fontsize=13)
    hep.cms.label(ax=axes[0], llabel="Simulation", com=13.6, rlabel="Run 3 (13.6 TeV)")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(f"{out}/weight_check_{a.version}.{ext}", bbox_inches="tight")
    with open(f"{out}/weight_check_{a.version}.json", "w") as f:
        json.dump(results, f, indent=1, default=float)
    print(f"outputs in {out}")


if __name__ == "__main__":
    main()
