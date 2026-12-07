"""Summary figure of offline_ref_muon_ids.yaml: L1 tkMuon ID working points (matching + ID + pT > 22 GeV) against offline
Medium muons, vs offline pT in barrel / overlap / endcap, and matching + ID vs offline eta (offline pT > 30 GeV).
Reads the menu-tools JSON outputs; colours without red / green.
    object_performance configs/V50nano/object_performance/offline/offline_ref_muon_ids.yaml --version V50nano_170pre6HLTv2offFull
    python3 scripts/hlt/plot_muon_ids_vs_offline.py
"""
import json
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np

hep.style.use("CMS")
VER = "V50nano_170pre6HLTv2offFull"
D = f"outputs/{VER}/object_performance/turnons"
IDS = {"VLoose": ("#3f90da", "o"), "Loose": ("#ffa90e", "s"), "Medium": ("#832db6", "^"), "Tight": ("#a96b59", "v")}
fig, axes = plt.subplots(1, 4, figsize=(40, 10), gridspec_kw={"wspace": 0.18})
panels = [(f"OfflineRefMuonIDsTrigger_{r}_22", r, lab) for r, lab in
          (("barrel", r"$|\eta| < 0.83$"), ("overlap", r"$0.83 < |\eta| < 1.24$"), ("endcap", r"$1.24 < |\eta| < 2.4$"))]
panels.append(("OfflineRefMuonIDs_eta_-999", "inclusive", r"offline $p_T$ > 30 GeV"))
for ax, (name, reg, lab) in zip(axes, panels):
    d = json.load(open(f"{D}/{name}_{VER}.json"))
    for wp, (col, mk) in IDS.items():
        v = d[f"L1gmtTkMuon:{wp}:{reg}"]
        x, e = np.array(v["xbins"]), np.array(v["efficiency"], float)
        err = np.array(v["efficiency_err"], float)
        ax.errorbar(x, e, yerr=err, color=col, marker=mk, ms=6, lw=1.5, ls="-", label=f"L1 TkMuon {wp} ID")
    eta = reg == "inclusive"
    ax.axhline(1, ls=":", c="grey", lw=1)
    if not eta:
        ax.axvline(22, ls=":", c="grey", lw=1)
    ax.set_xlim((-2.4, 2.4) if eta else (0, 100))
    ax.set_ylim(0.75 if eta else 0, 1.05)
    ax.set_xlabel(r"Offline muon $\eta$" if eta else r"Offline muon $p_T$ [GeV]")
    ax.set_ylabel("Matching + ID efficiency" if eta else r"Matching + ID + $p_T^{L1}$ > 22 GeV efficiency")
    ax.text(0.97, 0.04 if eta else 0.30, rf"DY, offline Medium muons" + "\n" + lab, transform=ax.transAxes, ha="right",
            va="bottom", fontsize=17, multialignment="right")
    hep.cms.label(ax=ax, llabel="Phase-2 Simulation", rlabel="200 PU (14 TeV)", com=14, fontsize=20)
axes[0].legend(frameon=False, fontsize=17, loc="lower right", bbox_to_anchor=(1.0, 0.04))
for ext in ("png", "pdf"):
    fig.savefig(f"{D}/L1TkMuonIDs_vs_offlineMedium_{VER}.{ext}", bbox_inches="tight")
for name, reg, _ in panels:
    d = json.load(open(f"{D}/{name}_{VER}.json"))
    s = f"{reg:9s}"
    for wp in IDS:
        v = d[f"L1gmtTkMuon:{wp}:{reg}"]
        x, e = np.array(v["xbins"]), np.array(v["efficiency"], float)
        s += f"  {wp}: " + (f"mean {np.nanmean(e):.3f}" if reg == "inclusive" else f"30-60 GeV {np.nanmean(e[(x >= 30) & (x < 60)]):.3f}")
    print(s)
