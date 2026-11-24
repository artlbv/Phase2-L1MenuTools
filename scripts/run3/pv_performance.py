"""Run-3 primary-vertex performance: offline and HLT scouting vertices against the generated vertex (GenVtx_z).

Adapted from scripts/offline/pv_performance.py (Phase 2). There is no L1 vertex in Run 3.
Vertices (cache R3nano_2026HLTv5, scripts/run3/make_run3_cache.py):
  Offline   offPV_z (the nano PV = offline primary vertex with the largest score); the offline vertex closest to
            the gen vertex among PV and the (at most 3) OtherPV of the nano
  Scouting  hltScoutPV_z[0] (first stored scouting primary vertex, HLT pixel-track vertices); the scouting vertex
            with the most tracks; the scouting vertex closest to the gen vertex (best possible choice)
"Closest to gen" is an oracle (finding vs choosing): with N vertices along the luminous region one lies near any z
by chance; the script also gives the same search around points shifted by +-5 and +-10 mm ("chance").

Outputs (outputs/<version>/object_performance/pv/):
  pv_dz[_zoom]_<sample>.png/.pdf     dz = z(reco) - z(gen)
  pv_eff_npu_<sample>.png/.pdf       fraction with |dz| < 1 mm vs nPU
  pv_eff_genht_<sample>.png/.pdf     same vs gen HT (gen jets pT > 30, |eta| < 2.4)
  pv_summary_<sample>.csv / .json

    python3 scripts/run3/pv_performance.py --version R3nano_2026HLTv5 --sample TT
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
    # key, label, colour
    ("offPV", "Offline primary vertex (nano PV)", "#009966"),
    ("offPV_closest", "Offline vertex closest to gen (PV + 3 OtherPV)", "#7fd4b3"),
    ("hltScoutPV", "Scouting vertex, first", "#e42536"),
    ("hltScoutPV_maxTracks", "Scouting vertex, most tracks", "#964a8b"),
    ("hltScoutPV_closest", "Scouting vertex closest to gen", "#9c9ca1"),
]
WINDOW_MM = 1.0
SAMPLE_LABELS = {"TT": r"$t\bar{t}$", "HHbbWW": r"HH$\rightarrow$bbWW", "HHTo2B2Tau": r"HH$\rightarrow$bb$\tau\tau$"}


def load(version, sample, obj):
    return ak.from_parquet(f"{constants.CACHE_DIR}/{version}/{version}_{sample}_{obj}.parquet")


def closest(z, zref):
    """z of the entry of the jagged z closest to zref (NaN if none)."""
    c = z[ak.argmin(abs(z - zref), axis=1, keepdims=True)]
    return ak.to_numpy(ak.fill_none(ak.firsts(c), np.nan)).astype(float)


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
    hep.cms.label(ax=ax, llabel="Simulation", com=13.6, rlabel="Run 3 (13.6 TeV)", loc=0)
    ax.text(0.97, 0.03, SAMPLE_LABELS.get(sample, sample), transform=ax.transAxes, ha="right", va="bottom", fontsize=16)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--version", default="R3nano_2026HLTv5")
    p.add_argument("--sample", default="TT")
    a = p.parse_args()
    hep.style.use("CMS")
    out = f"outputs/{a.version}/object_performance/pv"
    os.makedirs(out, exist_ok=True)

    zgen = ak.to_numpy(load(a.version, a.sample, "GenVtx").GenVtx_z).astype(float)
    npu = ak.to_numpy(load(a.version, a.sample, "Pileup").Pileup_nPU)
    gj = load(a.version, a.sample, "GenJet")
    sel = (gj.GenJet_pt > 30) & (abs(gj.GenJet_eta) < 2.4)
    genht = ak.to_numpy(ak.sum(gj.GenJet_pt[sel], axis=1)).astype(float)
    offpv = load(a.version, a.sample, "offPV")
    other = load(a.version, a.sample, "offOtherPV")
    spv = load(a.version, a.sample, "hltScoutPV")
    print(f"{a.sample}: {len(zgen)} events; <nPU> {npu.mean():.1f}")

    zoff = ak.to_numpy(offpv.offPV_z).astype(float)
    zall_off = ak.concatenate([ak.unflatten(offpv.offPV_z, 1), other.offOtherPV_z], axis=1)
    zs = spv.hltScoutPV_z
    nsc = ak.to_numpy(ak.num(zs))
    first_valid = ak.to_numpy(ak.fill_none(ak.firsts(spv.hltScoutPV_isValidVtx), False))
    maxtrk = zs[ak.argmax(spv.hltScoutPV_tracksSize, axis=1, keepdims=True)]
    first_is_maxtrk = ak.to_numpy(ak.fill_none(ak.firsts(ak.argmax(spv.hltScoutPV_tracksSize, axis=1, keepdims=True)), -1)) == 0
    print(f"  offline: nano PV + <= 3 OtherPV ({ak.mean(ak.num(other.offOtherPV_z)):.2f}/event); offPV_npvsGood mean "
          f"{np.mean(ak.to_numpy(offpv.offPV_npvsGood)):.1f}")
    print(f"  scouting vertices/event {nsc.mean():.1f}, events without {np.mean(nsc == 0):.4f}, first valid "
          f"{np.mean(first_valid):.4f}, first has the most tracks {np.mean(first_is_maxtrk[nsc > 0]):.3f}")
    zreco = {
        "offPV": zoff,
        "offPV_closest": closest(zall_off, zgen),
        "hltScoutPV": ak.to_numpy(ak.fill_none(ak.firsts(zs), np.nan)).astype(float),
        "hltScoutPV_maxTracks": ak.to_numpy(ak.fill_none(ak.firsts(maxtrk), np.nan)).astype(float),
        "hltScoutPV_closest": closest(zs, zgen),
    }
    dz = {k: (v - zgen) * 10.0 for k, v in zreco.items()}  # mm
    # chance level of the oracle choices: the same search around points 5 and 10 mm away
    chance = {}
    for key, zz in (("offPV_closest", zall_off), ("hltScoutPV_closest", zs)):
        fr = {0.1: [], 1.0: []}
        for shift in (-1.0, -0.5, 0.5, 1.0):  # cm
            d = (closest(zz, zgen + shift) - (zgen + shift)) * 10.0
            for w in fr:
                fr[w].append(np.mean(np.abs(d) < w))
        chance[key] = {w: float(np.mean(v)) for w, v in fr.items()}

    rows = []
    for key, label, _ in VERTICES:
        d = dz[key]
        v = d[~np.isnan(d)]
        q16, q50, q84 = np.quantile(v, [0.16, 0.5, 0.84])
        core = v[np.abs(v) < WINDOW_MM]
        c16, c84 = np.quantile(core, [0.16, 0.84])
        row = dict(vertex=key, label=label, n=len(v), median_mm=q50, half_width_16_84_mm=(q84 - q16) / 2,
                   core_half_width_16_84_mm=(c84 - c16) / 2,
                   **{f"frac_abs_dz_lt_{w}mm": float(np.mean(np.abs(d) < w)) for w in (0.1, 0.5, 1.0, 2.0, 5.0)})
        if key in chance:
            row["chance_lt_0.1mm"] = chance[key][0.1]
            row["chance_lt_1.0mm"] = chance[key][1.0]
        rows.append(row)
    summ = pd.DataFrame(rows)
    pd.set_option("display.width", 250)
    print(summ.drop(columns="label").round(4).to_string(index=False))
    summ.to_csv(f"{out}/pv_summary_{a.sample}.csv", index=False)

    for name, rng, nb, logy in (("", 20.0, 200, True), ("_zoom", 1.0, 100, False)):
        fig, ax = plt.subplots(figsize=(10, 9))
        for key, label, col in VERTICES:
            d = dz[key][~np.isnan(dz[key])]
            out_of_range = np.mean(np.abs(d) > rng)
            ax.hist(d, bins=np.linspace(-rng, rng, nb + 1), histtype="step", lw=2, color=col,
                    weights=np.full(len(d), 1.0 / len(d)), label=f"{label} ({100 * out_of_range:.0f}% outside)")
        ax.set_xlabel(r"$z_\mathrm{reco} - z_\mathrm{gen}$ (mm)")
        ax.set_ylabel(f"Fraction of events / {2 * rng / nb * 1000:.0f} $\\mu$m")
        if logy:
            ax.set_yscale("log")
            ax.set_ylim(top=ax.get_ylim()[1] * 30)
        else:
            ax.set_ylim(top=ax.get_ylim()[1] * 1.5)
        ax.legend(fontsize=13, loc="upper right")
        label_plot(ax, a.sample)
        for ext in ("png", "pdf"):
            fig.savefig(f"{out}/pv_dz{name}_{a.sample}.{ext}", bbox_inches="tight")
        plt.close(fig)

    effs = {}
    for name, x, bins, xl in (("npu", npu, np.array([25, 40, 50, 60, 70, 80, 90, 105]), "Number of pileup interactions"),
                              ("genht", genht, np.array([0, 50, 100, 200, 300, 400, 600, 1000]), "Gen. HT (GeV)")):
        fig, ax = plt.subplots(figsize=(10, 9))
        effs[name] = {"bins": bins.tolist()}
        for key, label, col in VERTICES:
            ok = np.abs(dz[key]) < WINDOW_MM
            e, err, n = binned_eff(x, ok, bins)
            effs[name][key] = {"eff": np.nan_to_num(e, nan=-1).tolist(), "err": np.nan_to_num(err, nan=-1).tolist(), "n": n}
            c = 0.5 * (bins[1:] + bins[:-1])
            ax.errorbar(c, e, yerr=err, xerr=0.5 * np.diff(bins), fmt="o", color=col, label=label)
        ax.set_xlabel(xl)
        ax.set_ylabel(rf"Fraction with $|z_\mathrm{{reco}} - z_\mathrm{{gen}}| < {WINDOW_MM:g}$ mm")
        ax.set_ylim(0, 1.3)
        ax.axhline(1, ls=":", c="k")
        ax.legend(fontsize=13, loc="upper left", bbox_to_anchor=(0, 0.93))
        label_plot(ax, a.sample)
        for ext in ("png", "pdf"):
            fig.savefig(f"{out}/pv_eff_{name}_{a.sample}.{ext}", bbox_inches="tight")
        plt.close(fig)
    with open(f"{out}/pv_summary_{a.sample}.json", "w") as f:
        json.dump({"summary": rows, "efficiency_window_mm": WINDOW_MM, "efficiency": effs}, f, indent=1)
    print(f"outputs in {out}")


if __name__ == "__main__":
    main()
