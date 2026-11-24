"""Primary-vertex performance of L1, HLT and offline against the generated hard-scatter vertex (GenVtx_z).

Vertices (leading = first stored; the script prints how often that is the highest-sum-pT2 one where stored):
  L1       L1PV_z0[0] (track-trigger vertex finder; L1GTVertex_z0[0] is identical)
  HLT      hltPixelVertex_z[0], hltPrimaryVertex_z[0], and the hltPrimaryVertex with the largest sum pT2
  Offline  offPV_z (offlineSlimmedPrimaryVertices[0], from customiseP2NanoOffline)
  and, as the best possible choice, the hltPrimaryVertex closest to the gen vertex (finding vs choosing).
Needs a cache with the offline and vertex objects: V50nano_170pre6HLTv2off (50k DY events; built by
make_offline_test_cache.py and add_v2_nano_vertices.py, hackathon repo production/p2nano_v2/offline_test).

Outputs (outputs/<version>/object_performance/pv/):
  pv_dz_<sample>.png/.pdf          dz = z(reco) - z(gen) for all vertices (wide, log y; and zoom)
  pv_eff_npu_<sample>.png/.pdf     fraction with |dz| < 1 mm vs the number of pileup interactions
  pv_eff_zpt_<sample>.png/.pdf     same vs the gen Z pT
  pv_summary_<sample>.csv / .json  core width, tail fractions, efficiencies

    python3 scripts/offline/pv_performance.py --version V50nano_170pre6HLTv2off --sample DYLL_M50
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
import pandas as pd  # noqa: E402

from menu_tools.utils import constants  # noqa: E402

VERTICES = [
    # key, object, field, choice, label, colour; choice: first stored, max sum pT2, closest to gen (best possible)
    ("L1PV", "L1PV", "L1PV_z0", "first", "L1 PV (track trigger)", "#5790fc"),
    ("hltPixelVertex", "hltPixelVertex", "hltPixelVertex_z", "first", "HLT pixel vertex", "#f89c20"),
    ("hltPrimaryVertex", "hltPrimaryVertex", "hltPrimaryVertex_z", "first", "HLT primary vertex", "#e42536"),
    ("hltPrimaryVertex_maxSumPt2", "hltPrimaryVertex", "hltPrimaryVertex_z", "sumpt2",
     r"HLT primary vertex, max $\sum p_T^2$", "#964a8b"),
    ("offPV", "offPV", "offPV_z", "first", "Offline primary vertex", "#009966"),
    ("hltPrimaryVertex_closest", "hltPrimaryVertex", "hltPrimaryVertex_z", "closest",
     "HLT primary vertex closest to gen", "#9c9ca1"),
]
# L1GTVertex_z0 equals L1PV_z0 in every event (checked in main), so it is not drawn separately.
WINDOW_MM = 1.0


def load(version, sample, obj):
    return ak.from_parquet(f"{constants.CACHE_DIR}/{version}/{version}_{sample}_{obj}.parquet")


def choose(arr, obj, field, choice, zgen):
    """z (cm) of the chosen vertex, NaN if none: first stored, largest sum pT2, or closest to the gen vertex."""
    z = arr[field]
    if choice == "sumpt2":
        z = z[ak.argmax(arr[obj + "_sumpt2"], axis=1, keepdims=True)]
    elif choice == "closest":
        z = z[ak.argmin(abs(z - zgen), axis=1, keepdims=True)]
    return ak.to_numpy(ak.fill_none(ak.firsts(z), np.nan)).astype(float)


def binned_eff(x, ok, bins):
    idx = np.digitize(x, bins) - 1
    eff, err, n = [], [], []
    for b in range(len(bins) - 1):
        m = idx == b
        k, nn = np.sum(ok[m]), np.sum(m)
        e = k / nn if nn else np.nan
        eff.append(e)
        err.append(np.sqrt(e * (1 - e) / nn) if nn else np.nan)
        n.append(int(nn))
    return np.array(eff), np.array(err), n


def label_plot(ax, sample):
    hep.cms.label(ax=ax, llabel="Phase-2 Simulation", rlabel="200 PU", loc=0)
    ax.text(0.97, 0.03, {"DYLL_M50": r"DY $\to \ell\ell$"}.get(sample, sample), transform=ax.transAxes,
            ha="right", va="bottom", fontsize=16)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--version", default="V50nano_170pre6HLTv2off")
    p.add_argument("--sample", default="DYLL_M50")
    a = p.parse_args()
    hep.style.use("CMS")
    out = f"outputs/{a.version}/object_performance/pv"
    os.makedirs(out, exist_ok=True)

    zgen = ak.to_numpy(load(a.version, a.sample, "GenVtx").GenVtx_z).astype(float)
    npu = ak.to_numpy(load(a.version, a.sample, "Pileup").Pileup_nPU)
    gp = load(a.version, a.sample, "GenPart")
    z_last = gp[(gp.GenPart_pdgId == 23) & ((gp.GenPart_statusFlags & (1 << 13)) > 0)]
    zpt = ak.to_numpy(ak.fill_none(ak.firsts(z_last.GenPart_pt), np.nan)).astype(float)
    print(f"{a.sample}: {len(zgen)} events; <nPU> {npu.mean():.1f}; events with a gen Z: {np.mean(~np.isnan(zpt)):.3f}")

    l1pv, l1gt = load(a.version, a.sample, "L1PV"), load(a.version, a.sample, "L1GTVertex")
    same = np.mean(ak.to_numpy(ak.firsts(l1pv.L1PV_z0)) == ak.to_numpy(ak.firsts(l1gt.L1GTVertex_z0)))
    print(f"  L1GTVertex_z0[0] == L1PV_z0[0] in {same:.4f} of the events")
    dz = {}
    for key, obj, field, choice, *_ in VERTICES:
        arr = load(a.version, a.sample, obj)
        dz[key] = (choose(arr, obj, field, choice, zgen) - zgen) * 10.0  # mm
        nmult = ak.num(arr[field])
        extra = ""
        if "sumpt2" in "".join(arr.fields):
            s = arr[obj + "_sumpt2"]
            first_is_max = ak.to_numpy(ak.fill_none(ak.firsts(ak.argmax(s, axis=1, keepdims=True)), -1)) == 0
            extra = f"; first vertex has the largest sumpt2 in {np.mean(first_is_max[ak.to_numpy(nmult) > 0]):.3f}"
        print(f"  {key:17s} vertices/event {ak.mean(nmult):6.1f}, events without vertex {np.mean(ak.to_numpy(nmult) == 0):.4f}{extra}")

    rows = []
    for key, _, _, _, label, _ in VERTICES:
        d = dz[key]
        v = d[~np.isnan(d)]
        q16, q50, q84 = np.quantile(v, [0.16, 0.5, 0.84])
        core = v[np.abs(v) < WINDOW_MM]
        c16, c84 = np.quantile(core, [0.16, 0.84])
        rows.append(dict(vertex=key, label=label, n=len(v), median_mm=q50, half_width_16_84_mm=(q84 - q16) / 2,
                         core_half_width_16_84_mm=(c84 - c16) / 2,
                         **{f"frac_abs_dz_lt_{w}mm": float(np.mean(np.abs(d) < w)) for w in (0.1, 0.5, 1.0, 2.0, 5.0)}))
    summ = pd.DataFrame(rows)
    pd.set_option("display.width", 250)
    print(summ.drop(columns="label").round(4).to_string(index=False))
    summ.to_csv(f"{out}/pv_summary_{a.sample}.csv", index=False)

    # dz distributions: wide (log) and zoom
    for name, rng, nb, logy in (("", 20.0, 200, True), ("_zoom", 1.0, 100, False)):
        fig, ax = plt.subplots(figsize=(10, 9))
        for key, _, _, _, label, col in VERTICES:
            d = dz[key][~np.isnan(dz[key])]
            out_of_range = np.mean(np.abs(d) > rng)
            ax.hist(d, bins=np.linspace(-rng, rng, nb + 1), histtype="step", lw=2, color=col,
                    weights=np.full(len(d), 1.0 / len(d)), label=f"{label} ({100 * out_of_range:.0f}% outside)")
        ax.set_xlabel(r"$z_\mathrm{reco} - z_\mathrm{gen}$ (mm)")
        ax.set_ylabel(f"Fraction of events / {2 * rng / nb * 1000:.0f} $\\mu$m")
        if logy:
            ax.set_yscale("log")
        ax.legend(fontsize=15, loc="upper right")
        label_plot(ax, a.sample)
        for ext in ("png", "pdf"):
            fig.savefig(f"{out}/pv_dz{name}_{a.sample}.{ext}", bbox_inches="tight")
        plt.close(fig)

    # efficiency |dz| < 1 mm vs nPU and gen Z pT
    effs = {}
    for name, x, bins, xl in (("npu", npu, np.arange(170, 232, 6), "Number of pileup interactions"),
                              ("zpt", zpt, np.array([0, 5, 10, 15, 20, 30, 40, 60, 100, 200]), r"Gen. Z $p_T$ (GeV)")):
        fig, ax = plt.subplots(figsize=(10, 9))
        effs[name] = {"bins": bins.tolist()}
        for key, _, _, _, label, col in VERTICES:
            ok = np.abs(dz[key]) < WINDOW_MM
            e, err, n = binned_eff(x, ok, bins)
            effs[name][key] = {"eff": np.nan_to_num(e, nan=-1).tolist(), "err": np.nan_to_num(err, nan=-1).tolist(), "n": n}
            c = 0.5 * (bins[1:] + bins[:-1])
            ax.errorbar(c, e, yerr=err, xerr=0.5 * np.diff(bins), fmt="o", color=col, label=label)
        ax.set_xlabel(xl)
        ax.set_ylabel(rf"Fraction with $|z_\mathrm{{reco}} - z_\mathrm{{gen}}| < {WINDOW_MM:g}$ mm")
        ax.set_ylim(0, 1.15)
        ax.axhline(1, ls=":", c="k")
        ax.legend(fontsize=15, loc="lower right", bbox_to_anchor=(1, 0.08))
        label_plot(ax, a.sample)
        for ext in ("png", "pdf"):
            fig.savefig(f"{out}/pv_eff_{name}_{a.sample}.{ext}", bbox_inches="tight")
        plt.close(fig)
    with open(f"{out}/pv_summary_{a.sample}.json", "w") as f:
        json.dump({"summary": rows, "efficiency_window_mm": WINDOW_MM, "efficiency": effs}, f, indent=1)
    print(f"outputs in {out}")


if __name__ == "__main__":
    main()
