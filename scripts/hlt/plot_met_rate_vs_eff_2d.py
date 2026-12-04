"""Two-threshold scan of L1 MET AND HLT MET: the L1 and the HLT online thresholds are scanned independently; for each
pair the minimum-bias rate (Spring24, 2M) and the tt efficiency (gen MET > 150 / 250 GeV) are computed, and the best
efficiency at each rate (Pareto front) is compared with the single objects and with the common offline-equivalent
threshold of plot_met_rate_vs_eff.py. Counts per threshold pair from 2D cumulative histograms.
    python3 scripts/hlt/plot_met_rate_vs_eff_2d.py [--gen-cuts 150 250] [--inverted]
    (one cut: single panel, file suffix _gen<cut>; --inverted: rate on x, efficiency on y, suffix _inv)
"""
import argparse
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
ap = argparse.ArgumentParser()
ap.add_argument("--gen-cuts", type=int, nargs="+", default=[150, 250])
ap.add_argument("--inverted", action="store_true")
ARGS = ap.parse_args()
GENCUTS, INV = tuple(ARGS.gen_cuts), ARGS.inverted
SUFFIX = ("" if GENCUTS == (150, 250) else "_gen" + "_".join(map(str, GENCUTS))) + ("_inv" if INV else "")
EDGES = np.arange(0, 600.5, 2.0)          # online threshold grid (GeV) for both levels
LABEL = {"L1puppiMET": "L1 MET", "L1puppiMLMET": "L1 ML MET", "hltPFPuppiMET": "HLT MET",
         "hltPFPuppiMETRaw": "HLT MET (raw)"}


def load(ver, sample, obj):
    a = ak.from_parquet(f"{CBASE}/{ver}/{ver}_{sample}_{obj}.parquet", columns=[f"{obj}_pt"])
    return ak.to_numpy(a[f"{obj}_pt"]).astype(np.float64)


def scal(obj):
    s = yaml.safe_load(open(f"{SCAL}/{obj}:default:inclusive.yaml"))
    return s["slope"], s["offset"]


def n_pass_2d(x, y):
    """n[i, j] = #events with x > EDGES[i] and y > EDGES[j] (values on an edge count as failing, as x > cut)."""
    ix = np.clip(np.searchsorted(EDGES, x, side="left") - 1, -1, len(EDGES) - 1)   # x > EDGES[i] for i <= ix
    iy = np.clip(np.searchsorted(EDGES, y, side="left") - 1, -1, len(EDGES) - 1)
    h = np.zeros((len(EDGES) + 1, len(EDGES) + 1))
    np.add.at(h, (ix + 1, iy + 1), 1)
    c = h[::-1, ::-1].cumsum(0).cumsum(1)[::-1, ::-1]       # c[a, b] = sum over ix+1 >= a, iy+1 >= b
    return c[1:, 1:]                                         # n[i, j] = #(ix >= i, iy >= j)


def pareto(rate, eff):
    """Best efficiency at rate <= r for each r in the sorted rates of all points."""
    o = np.argsort(rate.ravel())
    r, e = rate.ravel()[o], eff.ravel()[o]
    best = np.maximum.accumulate(e)
    keep = np.r_[True, np.diff(best) > 0]
    return r[keep], best[keep], o[keep]


mb = {o: load(MB, "MinBias", o) for o in LABEL}
tt = {o: load(TT, "TT", o) for o in LABEL}
gen = load(TT, "TT", "GenMET")
PAIRS = [("L1puppiMET", "hltPFPuppiMET", "#3f90da"), ("L1puppiMLMET", "hltPFPuppiMET", "#ffa90e")]
T = np.arange(80, 600, 2.0)

def draw(ax, e, r, step=False, **kw):
    """Rate vs efficiency curve; with --inverted, efficiency vs rate."""
    if INV:
        ax.plot(r, e, drawstyle="steps-post" if step else "default", **kw)
    else:
        ax.plot(e, r, drawstyle="steps-pre" if step else "default", **kw)


fig, axes = plt.subplots(1, len(GENCUTS), figsize=(11 * len(GENCUTS), 10), sharey=True, squeeze=False,
                         gridspec_kw={"wspace": 0.05})
axes = axes[0]
report = []
for ax, g in zip(axes, GENCUTS):
    den = gen > g
    ntt = den.sum()
    # single objects (online threshold scan)
    for o, col in (("L1puppiMET", "#3f90da"), ("L1puppiMLMET", "#ffa90e"), ("hltPFPuppiMET", "#832db6")):
        r = (mb[o][None, :] > EDGES[:, None]).sum(1) * EV_KHZ
        e = (tt[o][den][None, :] > EDGES[:, None]).sum(1) / ntt
        draw(ax, e[r > 0], r[r > 0], color=col, lw=2, ls="-", label=f"{LABEL[o]} alone")
    for l1, hlt, col in PAIRS:
        rate = n_pass_2d(mb[l1], mb[hlt]) * EV_KHZ
        eff = n_pass_2d(tt[l1][den], tt[hlt][den]) / ntt
        r, e, idx = pareto(rate, eff)
        k = r > 0
        draw(ax, e[k], r[k], step=True, color=col, lw=2.5, ls="--",
                label=f"{LABEL[l1]} AND {LABEL[hlt]}, best pair")
        # common offline-equivalent threshold, for comparison
        (a1, b1), (a2, b2) = scal(l1), scal(hlt)
        c1, c2 = (T - b1) / a1, (T - b2) / a2
        rc = ((mb[l1][None, :] > c1[:, None]) & (mb[hlt][None, :] > c2[:, None])).sum(1) * EV_KHZ
        ec = ((tt[l1][den][None, :] > c1[:, None]) & (tt[hlt][den][None, :] > c2[:, None])).sum(1) / ntt
        if l1 == "L1puppiMLMET":
            draw(ax, ec[rc > 0], rc[rc > 0], color=col, lw=1.8, ls=":", label=f"{LABEL[l1]} AND {LABEL[hlt]}, same offline thr.")
        for R in (10, 1, 0.1):
            ok = rate <= R
            i = np.argmax(np.where(ok, eff, -1))
            i1, i2 = np.unravel_index(i, rate.shape)
            okc = rc <= R
            report.append((g, f"{LABEL[l1]} AND {LABEL[hlt]}", R, eff.flat[i], EDGES[i1], EDGES[i2],
                           a1 * EDGES[i1] + b1, a2 * EDGES[i2] + b2, rate.flat[i], ec[okc].max() if okc.any() else np.nan))
    for o in ("L1puppiMET", "L1puppiMLMET", "hltPFPuppiMET"):
        r = (mb[o][None, :] > EDGES[:, None]).sum(1) * EV_KHZ
        e = (tt[o][den][None, :] > EDGES[:, None]).sum(1) / ntt
        for R in (10, 1, 0.1):
            ok = r <= R
            report.append((g, f"{LABEL[o]} alone", R, e[ok].max(), EDGES[ok][np.argmax(e[ok])], np.nan, np.nan, np.nan,
                           r[ok][np.argmax(e[ok])], np.nan))
    effl = rf"Efficiency, $t\bar{{t}}$ with gen $p_T^{{miss}}$ > {g} GeV"
    if INV:
        ax.axvline(EV_KHZ, ls=":", c="grey", lw=1)
        ax.set_xscale("log")
        ax.set_xlim(3e-2, 100)
        ax.set_ylim(0, 1.0)
        ax.set_xlabel("Rate, Spring24 minimum bias [kHz]")
        if ax is axes[0]:
            ax.set_ylabel(effl)
        ax.text(0.97, 0.33, "L1: PUPPI MET / ML MET\nHLT: PF PUPPI MET (Type-1)\n" + rf"gen $p_T^{{miss}}$ > {g} GeV", transform=ax.transAxes,
                ha="right", va="bottom", fontsize=15, multialignment="right")
    else:
        ax.axhline(EV_KHZ, ls=":", c="grey", lw=1)
        ax.set_yscale("log")
        ax.set_ylim(3e-2, 100)
        ax.set_xlim(0 if g < 200 else 0.5, 1.0)
        ax.set_xlabel(effl)
        ax.text(0.03, 0.96, rf"gen $p_T^{{miss}}$ > {g} GeV", transform=ax.transAxes, va="top", fontsize=15)
    hep.cms.label(ax=ax, llabel="Phase-2 Simulation", rlabel="", com=14)
fs = 15 if len(axes) == 1 else 13
h, l = axes[0].get_legend_handles_labels()
if INV:
    axes[-1].legend(h, l, frameon=False, fontsize=fs - 1, loc="lower right", bbox_to_anchor=(1.0, 0.0))
else:
    if len(axes) > 1:
        axes[0].set_xticks([0.0, 0.2, 0.4, 0.6, 0.8])
    axes[0].set_ylabel("Rate, Spring24 minimum bias [kHz]")
    axes[-1].legend(h, l, frameon=False, fontsize=fs, loc="upper left", bbox_to_anchor=(0.0, 0.92))
for ext in ("png", "pdf"):
    fig.savefig(f"{OUT}/{MB}_MET_rate_vs_eff_2thr{SUFFIX}.{ext}", bbox_inches="tight")

with open(f"{OUT}/{MB}_MET_rate_vs_eff_2thr{SUFFIX}.csv", "w") as f:
    f.write("gen_cut,selection,max_rate_kHz,eff,l1_online,hlt_online,l1_offline_equiv,hlt_offline_equiv,rate_kHz,eff_same_offline_thr\n")
    for row in report:
        f.write(",".join(str(round(x, 4)) if isinstance(x, (float, np.floating)) else str(x) for x in row) + "\n")
print(f"{'gen':>4} {'selection':44s} {'max':>5} {'eff':>6} {'L1 on':>6} {'HLT on':>6} {'L1 off':>6} {'HLT off':>7} {'rate':>7} {'same-T':>7}")
for g, s, R, e, t1, t2, o1, o2, r, ec in report:
    print(f"{g:4d} {s:44s} {R:5g} {e:6.3f} {t1:6.0f} {t2:6.0f} {o1:6.0f} {o2:7.0f} {r:7.3f} {ec:7.3f}")
