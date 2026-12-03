"""MET rate (Spring24 minimum bias, 2M) vs efficiency (tt, events with gen MET above a cut) when scanning the threshold:
L1 PUPPI MET, L1 PUPPI ML MET, HLT type-1 PUPPI MET alone (online threshold scanned), and L1 AND HLT with both cut at
the same offline-equivalent threshold T (scalings: configs/V50nano/object_performance/met_l1_hlt_scalings.yaml).
Efficiency and rate of the same selection (an AND point: AND efficiency vs AND rate).
    python3 scripts/hlt/plot_met_rate_vs_eff.py
"""
import os

import awkward as ak
import matplotlib.pyplot as plt
import mplhep as hep
import numpy as np
import yaml

hep.style.use("CMS")
CBASE = os.environ.get("MENU_TOOLS_CACHE", "/eos/cms/store/group/dpg_trigger/comm_trigger/L1Trigger/alobanov/phase2/menu/ntuples/cache_ar26")
MB, TT = "V50nano_170pre6HLTv2mu", "V50nano_170pre6HLTv2offFull"
SCAL = f"outputs/{TT}/object_performance/scalings"
OUT = f"outputs/{MB}/object_performance/rates"
NEV = 1998400
EV_KHZ = 31038 / NEV
OBJS = ("L1puppiMET", "L1puppiMLMET", "hltPFPuppiMET", "hltPFPuppiMETRaw")
GENCUTS = (150, 250)


def load(ver, sample, obj):
    a = ak.from_parquet(f"{CBASE}/{ver}/{ver}_{sample}_{obj}.parquet", columns=[f"{obj}_pt"])
    return ak.to_numpy(a[f"{obj}_pt"])


def scal(obj):
    s = yaml.safe_load(open(f"{SCAL}/{obj}:default:inclusive.yaml"))
    return s["slope"], s["offset"]


mb = {o: load(MB, "MinBias", o) for o in OBJS}
tt = {o: load(TT, "TT", o) for o in OBJS}
gen = load(TT, "TT", "GenMET")
assert all(len(v) == NEV for v in mb.values()) and all(len(v) == len(gen) for v in tt.values())

T = np.arange(80, 600, 2.0)                       # offline-equivalent thresholds
cut = {o: (T - scal(o)[1]) / scal(o)[0] for o in OBJS}


def curve(sel_mb, sel_tt, g):
    """sel_*: (threshold, event) masks -> rate [kHz], efficiency, counts."""
    n_mb = sel_mb.sum(1)
    den = gen > g
    eff = sel_tt[:, den].sum(1) / den.sum()
    return n_mb * EV_KHZ, eff, n_mb


def passes(d, o):
    return d[o][None, :] > cut[o][:, None]


CURVES = {  # label: (colour, marker, linestyle, mb mask, tt mask)
    "L1 PUPPI MET": ("#3f90da", "o", "-", passes(mb, "L1puppiMET"), passes(tt, "L1puppiMET")),
    "L1 PUPPI ML MET": ("#ffa90e", "s", "-", passes(mb, "L1puppiMLMET"), passes(tt, "L1puppiMLMET")),
    "HLT PUPPI MET (type-1)": ("#832db6", "D", "-", passes(mb, "hltPFPuppiMET"), passes(tt, "hltPFPuppiMET")),
    "L1 PUPPI MET AND HLT MET": ("#3f90da", "o", "--", passes(mb, "L1puppiMET") & passes(mb, "hltPFPuppiMET"),
                                 passes(tt, "L1puppiMET") & passes(tt, "hltPFPuppiMET")),
    "L1 PUPPI ML MET AND HLT MET": ("#ffa90e", "s", "--", passes(mb, "L1puppiMLMET") & passes(mb, "hltPFPuppiMET"),
                                    passes(tt, "L1puppiMLMET") & passes(tt, "hltPFPuppiMET")),
    "HLT PUPPI MET (raw)": ("#a96b59", "^", "-", passes(mb, "hltPFPuppiMETRaw"), passes(tt, "hltPFPuppiMETRaw")),
    "L1 PUPPI MET AND HLT raw MET": ("#3f90da", "o", ":", passes(mb, "L1puppiMET") & passes(mb, "hltPFPuppiMETRaw"),
                                     passes(tt, "L1puppiMET") & passes(tt, "hltPFPuppiMETRaw")),
    "L1 PUPPI ML MET AND HLT raw MET": ("#ffa90e", "s", ":", passes(mb, "L1puppiMLMET") & passes(mb, "hltPFPuppiMETRaw"),
                                        passes(tt, "L1puppiMLMET") & passes(tt, "hltPFPuppiMETRaw")),
}
MARK_T = (150, 200, 250, 300)                     # marker at these offline-equivalent thresholds

fig, axes = plt.subplots(1, len(GENCUTS), figsize=(11 * len(GENCUTS), 10), sharey=True, gridspec_kw={"wspace": 0.05})
summary = []
for ax, g in zip(axes, GENCUTS):
    for lab, (col, mk, ls, smb, stt) in CURVES.items():
        rate, eff, n = curve(smb, stt, g)
        k = n > 0
        ax.plot(eff[k], rate[k], color=col, ls=ls, lw=2, label=lab)
        for t in MARK_T:
            i = int(np.where(T == t)[0][0])
            if n[i] > 0:
                ax.plot(eff[i], rate[i], marker=mk, color=col, ms=9, mfc="white" if "AND" in lab else col)
        for r in (10, 1):
            # efficiency at a fixed rate: highest-efficiency threshold with rate <= r
            ok = rate <= r
            summary.append((g, lab, r, eff[ok].max() if ok.any() else np.nan, T[ok][np.argmax(eff[ok])] if ok.any() else np.nan))
    ax.axhline(EV_KHZ, ls=":", c="grey", lw=1)
    ax.set_yscale("log")
    ax.set_ylim(5e-3, 1e4)
    ax.set_xlim(0, 1.0)
    ax.set_xlabel(rf"Efficiency, $t\bar{{t}}$ with gen $p_T^{{miss}}$ > {g} GeV")
    ax.text(0.03, 0.96, rf"gen $p_T^{{miss}}$ > {g} GeV" + "\nmarkers: offline-equiv. threshold 150 / 200 / 250 / 300 GeV",
            transform=ax.transAxes, va="top", fontsize=14)
    hep.cms.label(ax=ax, llabel="Phase-2 Simulation", rlabel="", com=14)
axes[0].set_ylabel("Rate, Spring24 minimum bias [kHz]")
h, l = axes[0].get_legend_handles_labels()
axes[1].legend(h, l, frameon=False, fontsize=15, loc="upper left", bbox_to_anchor=(0.0, 0.88))
for ext in ("png", "pdf"):
    fig.savefig(f"{OUT}/{MB}_MET_rate_vs_eff.{ext}", bbox_inches="tight")
print(f"{'gen>':>5} {'selection':30s} {'rate':>6} {'eff':>6} {'T':>5}")
for g, lab, r, e, t in summary:
    print(f"{g:5d} {lab:30s} {r:5d}k {e:6.3f} {t:5.0f}")
