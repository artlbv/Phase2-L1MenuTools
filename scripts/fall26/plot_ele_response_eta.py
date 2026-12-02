"""Electron pT response (median pT^online / pT^gen) and resolution vs gen eta, Spring24 vs Fall26, one column per
object (L1 EG, L1 TkElectron, HLT electron without ID); lower row: Fall26 - Spring24. Reads the
HLTElectronsResolutionVsEta resolution jsons (hlt_electron_resolution_eta.yaml: DY, gen electrons pT > 10, |eta| < 2.4)
of the two caches.

    python3 scripts/fall26/plot_ele_response_eta.py --out outputs/V50nano_200p2HLTv2test/comparison_Spring24v2/electron_eta
"""

import argparse
import json
import os

import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np

hep.style.use("CMS")

CAMPAIGNS = [  # (label, version, colour, marker, filled)
    ("Spring24", "V50nano_170pre6HLTv2", "#3f90da", "o", True),
    ("Fall26", "V50nano_200p2HLTv2test", "#ffa90e", "s", False),
]
OBJECTS = ["L1EG:default:inclusive", "L1tkElectron:NoIso:inclusive", "hltElectron:default:inclusive"]
QUANT = {"response": ("median", r"Median $p_T^{online}/p_T^{gen}$"),
         "resolution": ("resolution", r"$\sigma_{eff}(p_T^{online}/p_T^{gen})$ / median")}


def load(base, ver):
    with open(f"{base}/outputs/{ver}/object_performance/resolution/HLTElectronsResolutionVsEta_pt_vs_eta_{ver}.json") as f:
        return json.load(f)


def plot(data, quant, out):
    key, ylab = QUANT[quant]
    fig, axes = plt.subplots(2, 3, figsize=(24, 11), sharex=True, sharey="row",
                             gridspec_kw={"height_ratios": [3, 1], "hspace": 0.05, "wspace": 0.05})
    for j, obj in enumerate(OBJECTS):
        ax, rax = axes[0, j], axes[1, j]
        cur = {}
        for lab, ver, col, mk, filled in CAMPAIGNS:
            v = data[lab][obj]
            x, y, e = (np.array(v[k], float) for k in ("xbins", key, f"{key}_err"))
            cur[lab] = (x, y, e, np.array(v["xerr"], float))
            ax.errorbar(x, y, yerr=e, xerr=v["xerr"], ls="none", marker=mk, ms=8, color=col,
                        mfc=col if filled else "none", label=lab)
        (xr, yr, er, xe), (xn, yn, en, _) = cur["Spring24"], cur["Fall26"]
        assert np.allclose(xr, xn)
        rax.errorbar(xr, yn - yr, yerr=np.hypot(er, en), xerr=xe, ls="none", marker="s", ms=7, color="#832db6")
        rax.axhline(0, ls="--", c="k", lw=1)
        if quant == "response":
            ax.axhline(1, ls=":", c="k")
        for a in (ax, rax):
            for b in (-1.479, 1.479):
                a.axvline(b, ls=":", c="grey", lw=1)
        ax.set_title(data["Spring24"][obj]["label"], fontsize=22, loc="right")
        ax.legend(loc="upper center", frameon=False, fontsize=18)
        rax.set_xlabel(r"Gen electron $\eta$")
        if j == 0:
            hep.cms.label(ax=ax, llabel="Phase-2 Simulation", rlabel="", com=14)
            ax.set_ylabel(ylab)
            rax.set_ylabel("Fall26 $-$ Spring24", fontsize=18)
    ymin = min(np.nanmin(np.array(data[c][o][key], float)) for c in data for o in OBJECTS)
    ymax = max(np.nanmax(np.array(data[c][o][key], float)) for c in data for o in OBJECTS)
    pad = 0.1 * (ymax - ymin)
    axes[0, 0].set_ylim(0 if quant == "resolution" else ymin - pad, ymax + 3 * pad)
    axes[0, 2].text(0.98, 0.04, r"DY$\to\ell\ell$, 200 PU, gen $e$ $p_T$ > 10 GeV", transform=axes[0, 2].transAxes,
                    ha="right", fontsize=16)
    fig.savefig(f"{out}/ElectronsVsEta_pt_{quant}.png", bbox_inches="tight")
    fig.savefig(f"{out}/ElectronsVsEta_pt_{quant}.pdf", bbox_inches="tight")
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--base", default=".")
    p.add_argument("--out", required=True)
    args = p.parse_args()
    os.makedirs(args.out, exist_ok=True)
    data = {lab: load(args.base, ver) for lab, ver, *_ in CAMPAIGNS}
    for q in QUANT:
        plot(data, q, args.out)
    # table: per object, mean response in barrel (|eta| < 1.479) and endcap for both campaigns
    for obj in OBJECTS:
        for lab in data:
            v = data[lab][obj]
            x, m, n = (np.array(v[k], float) for k in ("xbins", "median", "n"))
            b = np.abs(x) < 1.479
            print(f"{obj:32s} {lab:9s} barrel {np.average(m[b], weights=n[b]):.3f}  endcap {np.average(m[~b], weights=n[~b]):.3f}")


if __name__ == "__main__":
    main()
