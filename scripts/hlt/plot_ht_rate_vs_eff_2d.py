"""Two-threshold scan of L1 HT AND HLT HT, as plot_met_rate_vs_eff_2d.py for MET: the L1 and the HLT online HT
thresholds are scanned independently; for each pair the minimum-bias rate (Spring24, 2M) and the tt efficiency
(gen HT > 300 / 500 GeV; gen HT = sum of GenJet pT > 30, |eta| < 2.4) are computed, and the best efficiency at each
rate (Pareto front) is compared with the single objects (the common offline-equivalent threshold is only in the csv).
HLT HT = hltPuppiJetCorrSums:HT (JEC-corrected jets pT > 30, |eta| < 2.4, as HLT_PFPuppiHT1070).
Scalings: configs/V50nano/object_performance/ht_l1_hlt_scalings.yaml (tt, same events).
    python3 scripts/hlt/plot_ht_rate_vs_eff_2d.py [--gen-cuts 300 500] [--inverted]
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
MB, TT = "V50nano_170pre6HLTv2", "V50nano_170pre6HLTv2offFull"
SCAL = f"outputs/{TT}/object_performance/scalings"
OUTVER = "V50nano_170pre6HLTv2mu"                 # same folder as the MET plots
OUT = f"outputs/{OUTVER}/object_performance/rates"
NEV = 1998400
EV_KHZ = 31038 / NEV
ap = argparse.ArgumentParser()
ap.add_argument("--gen-cuts", type=int, nargs="+", default=[300, 500])
ap.add_argument("--inverted", action="store_true")
ARGS = ap.parse_args()
GENCUTS, INV = tuple(ARGS.gen_cuts), ARGS.inverted
SUFFIX = ("" if GENCUTS == (300, 500) else "_gen" + "_".join(map(str, GENCUTS))) + ("_inv" if INV else "")
EDGES = np.arange(0, 2000.5, 5.0)         # online threshold grid (GeV) for both levels
LABEL = {"L1puppiJetSC4sums": "L1 PUPPI HT", "hltPuppiJetCorrSums": "HLT PUPPI HT"}
COL = {"L1puppiJetSC4sums": "#3f90da", "hltPuppiJetCorrSums": "#832db6"}


def load_ht(ver, sample, obj):
    a = ak.from_parquet(f"{CBASE}/{ver}/{ver}_{sample}_{obj}.parquet", columns=[f"{obj}_pt", f"{obj}_sumType"])
    pt = a[f"{obj}_pt"][a[f"{obj}_sumType"] == 0]
    return ak.to_numpy(ak.fill_none(ak.firsts(pt), 0.0)).astype(np.float64)


def gen_ht(ver, sample):
    a = ak.from_parquet(f"{CBASE}/{ver}/{ver}_{sample}_GenJet.parquet", columns=["GenJet_pt", "GenJet_eta"])
    sel = (a.GenJet_pt > 30) & (abs(a.GenJet_eta) < 2.4)
    return ak.to_numpy(ak.sum(a.GenJet_pt[sel], axis=1)).astype(np.float64)


def scal(obj):
    s = yaml.safe_load(open(f"{SCAL}/{obj}:HT:inclusive.yaml"))
    return s["slope"], s["offset"]


def n_pass_2d(x, y):
    """n[i, j] = #events with x > EDGES[i] and y > EDGES[j]."""
    ix = np.clip(np.searchsorted(EDGES, x, side="left") - 1, -1, len(EDGES) - 1)
    iy = np.clip(np.searchsorted(EDGES, y, side="left") - 1, -1, len(EDGES) - 1)
    h = np.zeros((len(EDGES) + 1, len(EDGES) + 1))
    np.add.at(h, (ix + 1, iy + 1), 1)
    c = h[::-1, ::-1].cumsum(0).cumsum(1)[::-1, ::-1]
    return c[1:, 1:]


def pareto(rate, eff):
    o = np.argsort(rate.ravel())
    r, e = rate.ravel()[o], eff.ravel()[o]
    best = np.maximum.accumulate(e)
    keep = np.r_[True, np.diff(best) > 0]
    return r[keep], best[keep], o[keep]


mb = {o: load_ht(MB, "MinBias", o) for o in LABEL}
tt = {o: load_ht(TT, "TT", o) for o in LABEL}
gen = gen_ht(TT, "TT")
assert all(len(v) == NEV for v in mb.values())
# alignment check of the two minimum-bias caches: the HLT HT here vs the emulated HLT HT of the v2mu cache
emu = ak.to_numpy(ak.from_parquet(f"{CBASE}/V50nano_170pre6HLTv2mu/V50nano_170pre6HLTv2mu_MinBias_hltPuppiHTemu.parquet",
                                  columns=["hltPuppiHTemu_ht"])["hltPuppiHTemu_ht"])
print(f"MB HLT HT vs hltPuppiHTemu: max |diff| = {np.abs(mb['hltPuppiJetCorrSums'] - emu).max():.3g} GeV")
PAIRS = [("L1puppiJetSC4sums", "hltPuppiJetCorrSums", "#ffa90e")]
T = np.arange(100, 2000, 5.0)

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
    print(f"gen HT > {g}: {ntt} tt events")
    for o in LABEL:
        r = (mb[o][None, :] > EDGES[:, None]).sum(1) * EV_KHZ
        e = (tt[o][den][None, :] > EDGES[:, None]).sum(1) / ntt
        draw(ax, e[r > 0], r[r > 0], color=COL[o], lw=2, ls="-", label=f"{LABEL[o]} alone")
        for R in (10, 1, 0.1):
            ok = r <= R
            k = np.argmax(np.where(ok, e, -1))
            report.append((g, f"{LABEL[o]} alone", R, e[k], EDGES[k], np.nan, np.nan, np.nan, r[k], np.nan))
    for l1, hlt, col in PAIRS:
        rate = n_pass_2d(mb[l1], mb[hlt]) * EV_KHZ
        eff = n_pass_2d(tt[l1][den], tt[hlt][den]) / ntt
        r, e, idx = pareto(rate, eff)
        k = r > 0
        draw(ax, e[k], r[k], step=True, color=col, lw=2.5, ls="--",
                label=f"{LABEL[l1]} AND {LABEL[hlt]} (best threshold pair)")
        (a1, b1), (a2, b2) = scal(l1), scal(hlt)
        c1, c2 = (T - b1) / a1, (T - b2) / a2
        rc = ((mb[l1][None, :] > c1[:, None]) & (mb[hlt][None, :] > c2[:, None])).sum(1) * EV_KHZ
        ec = ((tt[l1][den][None, :] > c1[:, None]) & (tt[hlt][den][None, :] > c2[:, None])).sum(1) / ntt
        for R in (10, 1, 0.1):
            i = np.argmax(np.where(rate <= R, eff, -1))
            i1, i2 = np.unravel_index(i, rate.shape)
            okc = rc <= R
            report.append((g, f"{LABEL[l1]} AND {LABEL[hlt]}", R, eff.flat[i], EDGES[i1], EDGES[i2],
                           a1 * EDGES[i1] + b1, a2 * EDGES[i2] + b2, rate.flat[i], ec[okc].max() if okc.any() else np.nan))
    effl = rf"Efficiency, $t\bar{{t}}$ with gen $H_T$ > {g} GeV"
    if INV:
        ax.axvline(EV_KHZ, ls=":", c="grey", lw=1)
        ax.set_xscale("log")
        ax.set_xlim(3e-2, 100)
        ax.set_ylim(0, 1.0)
        ax.set_xlabel("Rate, Spring24 minimum bias [kHz]")
        if ax is axes[0]:
            ax.set_ylabel(effl)
    else:
        ax.axhline(EV_KHZ, ls=":", c="grey", lw=1)
        ax.set_yscale("log")
        ax.set_ylim(3e-2, 100)
        ax.set_xlim(0, 1.0)
        ax.set_xlabel(effl)
    if INV:
        ax.text(0.97, 0.30, rf"gen $H_T$ > {g} GeV", transform=ax.transAxes, ha="right", va="bottom", fontsize=15)
    else:
        ax.text(0.03, 0.96, rf"gen $H_T$ > {g} GeV", transform=ax.transAxes, va="top", fontsize=15)
    hep.cms.label(ax=ax, llabel="Phase-2 Simulation", rlabel="", com=14)
if not INV:
    for ax in axes[1:]:
        ax.set_xticks([0.2, 0.4, 0.6, 0.8, 1.0])
    axes[0].set_ylabel("Rate, Spring24 minimum bias [kHz]")
h, l = axes[0].get_legend_handles_labels()
if INV:
    axes[-1].legend(h, l, frameon=False, fontsize=15 if len(axes) == 1 else 13, loc="lower right", bbox_to_anchor=(1.0, 0.04))
else:
    axes[-1].legend(h, l, frameon=False, fontsize=15 if len(axes) == 1 else 13, loc="upper left", bbox_to_anchor=(0.0, 0.92))
for ext in ("png", "pdf"):
    fig.savefig(f"{OUT}/{OUTVER}_HT_rate_vs_eff_2thr{SUFFIX}.{ext}", bbox_inches="tight")

with open(f"{OUT}/{OUTVER}_HT_rate_vs_eff_2thr{SUFFIX}.csv", "w") as f:
    f.write("gen_cut,selection,max_rate_kHz,eff,l1_online,hlt_online,l1_offline_equiv,hlt_offline_equiv,rate_kHz,eff_same_offline_thr\n")
    for row in report:
        f.write(",".join(str(round(x, 4)) if isinstance(x, (float, np.floating)) else str(x) for x in row) + "\n")
print(f"{'gen':>4} {'selection':44s} {'max':>5} {'eff':>6} {'L1 on':>6} {'HLT on':>6} {'L1 off':>6} {'HLT off':>7} {'rate':>7} {'same-T':>7}")
for g, s, R, e, t1, t2, o1, o2, r, ec in report:
    print(f"{g:4d} {s:44s} {R:5g} {e:6.3f} {t1:6.0f} {t2:6.0f} {o1:6.0f} {o2:7.0f} {r:7.3f} {ec:7.3f}")
