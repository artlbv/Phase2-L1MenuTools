"""MinBias MET rate vs offline-equivalent threshold T: L1 alone, HLT alone, and L1 AND HLT with both objects cut at the
same T (online cut of each = its scaling inverted: (T - offset) / slope; scalings = 90% point vs gen MET on tt,
configs/V50nano/object_performance/met_l1_hlt_scalings.yaml). Spring24 minimum bias, 2M events (V50nano_170pre6HLTv2mu;
the L1 MET parquet is the V50nano_170pre6HLTv2 one, same events and order).
    python3 scripts/hlt/plot_met_rates_l1_and_hlt.py
"""
import os

import awkward as ak
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
import yaml

hep.style.use("CMS")
VER = "V50nano_170pre6HLTv2mu"
CACHE = f"{os.environ.get('MENU_TOOLS_CACHE', '/eos/cms/store/group/dpg_trigger/comm_trigger/L1Trigger/alobanov/phase2/menu/ntuples/cache_ar26')}/{VER}"
SCAL = "outputs/V50nano_170pre6HLTv2offFull/object_performance/scalings"
OUT = f"outputs/{VER}/object_performance/rates"
NEV = 1998400
EV_KHZ = 31038 / NEV                  # one minimum-bias event in kHz


def met(obj):
    return ak.to_numpy(ak.from_parquet(f"{CACHE}/{VER}_MinBias_{obj}.parquet", columns=[f"{obj}_pt"])[f"{obj}_pt"])


def online_cut(obj, T):
    s = yaml.safe_load(open(f"{SCAL}/{obj}:default:inclusive.yaml"))
    return (T - s["offset"]) / s["slope"]


mets = {o: met(o) for o in ("L1puppiMET", "L1puppiMLMET", "hltPFPuppiMET", "hltPFPuppiMETRaw")}
assert all(len(v) == NEV for v in mets.values())
T = np.arange(100, 501, 10.0)
pas = {o: mets[o][None, :] > online_cut(o, T)[:, None] for o in mets}     # (threshold, event)
curves = {   # label, colour, marker, linestyle, mask
    "L1 PUPPI MET": ("#3f90da", "o", "-", pas["L1puppiMET"]),
    "L1 PUPPI ML MET": ("#ffa90e", "s", "-", pas["L1puppiMLMET"]),
    "HLT PUPPI MET (type-1)": ("#832db6", "D", "-", pas["hltPFPuppiMET"]),
    "L1 PUPPI MET AND HLT MET": ("#3f90da", "o", "--", pas["L1puppiMET"] & pas["hltPFPuppiMET"]),
    "L1 PUPPI ML MET AND HLT MET": ("#ffa90e", "s", "--", pas["L1puppiMLMET"] & pas["hltPFPuppiMET"]),
    "HLT PUPPI MET (raw)": ("#a96b59", "^", "-", pas["hltPFPuppiMETRaw"]),
    "L1 PUPPI MET AND HLT raw MET": ("#3f90da", "o", ":", pas["L1puppiMET"] & pas["hltPFPuppiMETRaw"]),
    "L1 PUPPI ML MET AND HLT raw MET": ("#ffa90e", "s", ":", pas["L1puppiMLMET"] & pas["hltPFPuppiMETRaw"]),
}
fig, ax = plt.subplots(figsize=(11, 10))
rows = {}
for lab, (col, mk, ls, m) in curves.items():
    n = m.sum(axis=1)
    rows[lab] = n
    k = n > 0
    and_ = "AND" in lab
    ax.errorbar(T[k], n[k] * EV_KHZ, yerr=np.sqrt(n[k]) * EV_KHZ, color=col, marker=mk, ms=6, lw=1.5, ls=ls,
                mfc="white" if and_ else col, label=lab)
ax.axhline(EV_KHZ, ls=":", c="grey", lw=1)
ax.text(495, EV_KHZ * 1.15, "1 event", ha="right", fontsize=14, color="grey")
ax.set_yscale("log")
ax.set_xlim(100, 500)
ax.set_ylim(5e-3, 1e5)
ax.set_xlabel(r"Offline-equivalent $p_T^{miss}$ threshold (90% on tt, gen) [GeV]")
ax.set_ylabel("Rate [kHz]")
ax.legend(frameon=False, fontsize=15)
ax.text(0.03, 0.04, "Spring24 minimum bias, 200 PU, 2.0M events\nAND: both cut at the same offline-equivalent threshold",
        transform=ax.transAxes, ha="left", va="bottom", fontsize=14)
hep.cms.label(ax=ax, llabel="Phase-2 Simulation", rlabel="", com=14)
for ext in ("png", "pdf"):
    fig.savefig(f"{OUT}/{VER}_MET_rates_L1_AND_HLT_offline.{ext}", bbox_inches="tight")
with open(f"{OUT}/{VER}_MET_rates_L1_AND_HLT_offline.csv", "w") as f:
    f.write("offline_threshold," + ",".join(f"n[{l}]" for l in rows) + "\n")
    for i, t in enumerate(T):
        f.write(f"{t:.0f}," + ",".join(str(int(rows[l][i])) for l in rows) + "\n")
print(f"{'T':>5}" + "".join(f"{l[:26]:>28}" for l in rows))
for t in (150, 200, 250, 300, 350):
    i = int(np.where(T == t)[0][0])
    print(f"{t:5.0f}" + "".join(f"{rows[l][i]:>12d} ev {rows[l][i] * EV_KHZ:>8.3g} kHz" for l in rows))
