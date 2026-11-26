"""Campaign comparison with menu_tools/object_performance/compare_plots.py: for every efficiency
json (turnons, path_efficiency) that two caches produced with the same config, e.g. Spring24 v2
(V50nano_170pre6HLTv2) and the Fall26 test nano (V50nano_200p2HLTv2test), write one
compare_plots config with every curve present in both (one colour per curve; reference = filled
circles, new = open squares; lower panel new - reference per curve) and run ComparisonCentral on it. Also writes summary.csv with the
per-curve differences: max |diff|, max |pull|, chi2/ndf and the plateau of both campaigns
(error-weighted mean over the bins above 90% of the reference maximum).

    python3 scripts/fall26/compare_campaigns.py \\
        --ref-dir outputs/V50nano_170pre6HLTv2/object_performance --ref-version V50nano_170pre6HLTv2 \\
        --new-dir outputs/V50nano_200p2HLTv2test/object_performance --new-version V50nano_200p2HLTv2test \\
        --out outputs/V50nano_200p2HLTv2test/comparison_Spring24v2

Configs go to <out>/configs/<subdir>/<plot>.yaml, plots to <out>/<subdir>/<plot>.{png,pdf}.
compare_plots draws efficiency-like curves only, so the resolution and purity jsons are first converted
(<out>/inputs/<subdir>/): each resolution json gives two plots, <plot>_response (median response) and
<plot>_resolution, each purity json one plot; bins without entries are dropped. For these the summary has
no plateau (only max |diff|, max |pull| and chi2/ndf), and the lower-panel range follows the data.
"""

import argparse
import glob
import json
import os

import numpy as np
import pandas as pd
import yaml

from menu_tools.object_performance.compare_plots import ComparisonCentral

# no red / green
COLORS = ["#3f90da", "#ffa90e", "#832db6", "#94a4a2", "#a96b59", "#717581", "#92dadd", "#b9ac70", "#1f3a93"]


def eff_curves(d: dict) -> dict:
    out = {}
    for k, v in d.items():
        if isinstance(v, dict) and {"efficiency", "efficiency_err", "xbins", "err_kwargs"} <= set(v):
            out[k] = v
    return out


def _xerr(v):
    if "xerr" in v:
        return list(v["xerr"])
    e = np.asarray(v["edges"], float)
    return list((e[1:] - e[:-1]) / 2)


def _keep(y, *more):
    ok = [i for i, x in enumerate(y) if x is not None and np.isfinite(x)]
    return [[a[i] for i in ok] for a in (y, *more)]


def adapt(sub: str, d: dict) -> dict:
    """{suffix: (curves, ylabel, efficiency-like)}: efficiency-like curves (xbins, efficiency, efficiency_err,
    err_kwargs) per plot variant of one json."""
    if sub in ("turnons", "path_efficiency"):
        return {"": (eff_curves(d), d.get("ylabel", "Efficiency"), True)}
    objs = {k: v for k, v in d.items() if isinstance(v, dict) and "xbins" in v}
    if sub == "purity":
        cur = {}
        for k, v in objs.items():
            if "y" not in v:
                continue
            y, x, lo, hi, xe = _keep(v["y"], v["xbins"], v["err_lo"], v["err_hi"], _xerr(v))
            if y:
                cur[k] = dict(label=v["label"], xbins=x, efficiency=y, efficiency_err=[lo, hi],
                              err_kwargs={"xerr": xe, "capsize": 3})
        return {"": (cur, d.get("ylabel", "Purity"), False)}
    if sub == "resolution":
        out = {}
        resp = d.get("response", "response")
        for suf, key, ylab in (("_response", "median", f"Median {resp}"),
                               ("_resolution", "resolution", f"Resolution of {resp}")):
            cur = {}
            for k, v in objs.items():
                if key not in v:
                    continue
                y, x, e, xe = _keep(v[key], v["xbins"], v[f"{key}_err"], _xerr(v))
                if y:
                    cur[k] = dict(label=v["label"], xbins=x, efficiency=y, efficiency_err=e,
                                  err_kwargs={"xerr": xe, "capsize": 3})
            out[suf] = (cur, ylab, False)
        return out
    raise ValueError(sub)


def _yerr(v) -> np.ndarray:
    e = np.array(v["efficiency_err"], dtype=float)
    return e.mean(axis=0) if e.ndim == 2 else e


def stats(r: dict, n: dict, plateau: bool = True) -> dict | None:
    # bins without entries are dropped from the json, so the two curves are aligned on their common bin centres
    xr, xn = np.round(np.array(r["xbins"], float), 6), np.round(np.array(n["xbins"], float), 6)
    common, ir, i_n = np.intersect1d(xr, xn, return_indices=True)
    if not len(common):
        return None
    yr, yn = np.array(r["efficiency"], float)[ir], np.array(n["efficiency"], float)[i_n]
    er, en = _yerr(r)[ir], _yerr(n)[i_n]
    s = np.sqrt(er**2 + en**2)
    ok = np.isfinite(yr) & np.isfinite(yn) & (s > 0)
    if not ok.any():
        return None
    pull = (yn - yr)[ok] / s[ok]
    base = dict(bins=int(ok.sum()), max_abs_diff=float(np.max(np.abs(yn - yr)[ok])),
                max_abs_pull=float(np.max(np.abs(pull))), chi2_ndf=float(np.mean(pull**2)))
    if not plateau:
        return dict(base, plateau_ref=np.nan, plateau_ref_err=np.nan, plateau_new=np.nan, plateau_new_err=np.nan,
                    plateau_pull=np.nan)
    # plateau: error-weighted mean over the bins from the first one where the reference reaches 90% of its maximum
    first = int(np.argmax(np.nan_to_num(yr) >= 0.9 * np.nanmax(yr)))
    sel = np.zeros_like(ok)
    sel[first:] = True
    sel &= ok & (er > 0) & (en > 0)

    def wmean(y, e):
        if not sel.any():
            return np.nan, np.nan
        w = 1 / e[sel] ** 2
        return float(np.sum(w * y[sel]) / np.sum(w)), float(1 / np.sqrt(np.sum(w)))

    (pr, pre), (pn, pne) = wmean(yr, er), wmean(yn, en)
    return dict(base, plateau_ref=pr, plateau_ref_err=pre, plateau_new=pn, plateau_new_err=pne,
                plateau_pull=(pn - pr) / np.hypot(pre, pne) if np.isfinite(pr + pn) else np.nan)


def _write(path, d):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        json.dump(d, f)


def plot_one(args, sub, name, suf, dn, cn, cr, keys, ylabel, is_eff, rows):
    plot = name + suf
    if is_eff:  # compare_plots reads the original jsons
        dirs = {args.ref_version: os.path.join(args.ref_dir, sub), args.new_version: os.path.join(args.new_dir, sub)}
    else:  # converted copies
        dirs = {v: os.path.join(args.out, "inputs", sub) for v in (args.ref_version, args.new_version)}
        _write(os.path.join(dirs[args.ref_version], f"{plot}_{args.ref_version}.json"), {k: cr[k] for k in keys})
        _write(os.path.join(dirs[args.new_version], f"{plot}_{args.new_version}.json"), {k: cn[k] for k in keys})
    files, ratios, diffs, ys = {}, [], [], []
    for i, k in enumerate(keys):
        col = COLORS[i % len(COLORS)]
        for ver, lab, kw in (
            (args.ref_version, args.ref_label, {"marker": "o", "markerfacecolor": col}),
            (args.new_version, args.new_label, {"marker": "s", "markerfacecolor": "none"}),
        ):
            files[f"{k} {ver}"] = {
                "dir": os.path.abspath(dirs[ver]),
                "file": f"{plot}_{ver}",
                "object": k,
                "label": f"{cn[k]['label']} ({lab})",
                "err_kwargs": {"color": col, "markersize": 7, "linestyle": "none", **kw},
            }
        ratios.append({"num": f"{k} {args.new_version}", "den": f"{k} {args.ref_version}"})
        r = stats(cr[k], cn[k], plateau=is_eff)
        if r:
            rows.append(dict(subdir=sub, plot=plot, curve=k, label=cn[k]["label"], **r))
            diffs.append(r["max_abs_diff"])
        ys += [y for c in (cr[k], cn[k]) for y in c["efficiency"]]
    if is_eff:
        ylim, rylim = [0.0, 1.05], [-0.3, 0.3]
    else:
        lo, hi = float(np.nanpercentile(ys, 1)), float(np.nanpercentile(ys, 99))
        pad = 0.15 * (hi - lo) if hi > lo else 0.05 * max(abs(hi), 1e-3)
        ylim = [lo - pad, hi + 2.5 * pad]  # room for the legend
        if sub == "purity":
            ylim = [max(0.0, ylim[0]), min(1.05, ylim[1])]
        m = 1.3 * max(diffs) if diffs and max(diffs) > 0 else 0.1
        rylim = [-m, m]
    cfg = {
        plot: {
            "files": files,
            "save_dir": os.path.abspath(os.path.join(args.out, sub)),
            "xlabel": dn.get("xlabel", ""),
            "ylabel": ylabel,
            "watermark": f"{args.new_label} vs {args.ref_label}: {plot}",
            "version": args.new_version,
            "ylim": ylim,
            "legend_loc": "best",
            "legend_fontsize": 12,
            "ratios": ratios,
            "ratio_mode": "difference",
            "ratio_label": f"{args.new_label} $-$ {args.ref_label}",
            "ratio_ylim": rylim,
        }
    }
    os.makedirs(os.path.join(args.out, "configs", sub), exist_ok=True)
    cfg_path = os.path.join(args.out, "configs", sub, f"{plot}.yaml")
    with open(cfg_path, "w") as f:
        yaml.safe_dump(cfg, f, sort_keys=False)
    ComparisonCentral(cfg_path).run()


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("--ref-dir", required=True)
    p.add_argument("--ref-version", required=True)
    p.add_argument("--new-dir", required=True)
    p.add_argument("--new-version", required=True)
    p.add_argument("--ref-label", default="Spring24")
    p.add_argument("--new-label", default="Fall26")
    p.add_argument("--subdirs", nargs="+", default=["turnons", "path_efficiency", "resolution", "purity"])
    p.add_argument("--out", required=True)
    args = p.parse_args()

    rows = []
    for sub in args.subdirs:
        os.makedirs(os.path.join(args.out, "configs", sub), exist_ok=True)
        for fn in sorted(glob.glob(os.path.join(args.new_dir, sub, f"*_{args.new_version}.json"))):
            name = os.path.basename(fn)[: -len(f"_{args.new_version}.json")]
            fr = os.path.join(args.ref_dir, sub, f"{name}_{args.ref_version}.json")
            if not os.path.exists(fr):
                continue
            try:
                with open(fn) as f:
                    dn = json.load(f)
                with open(fr) as f:
                    dr = json.load(f)
            except json.JSONDecodeError:
                continue
            an, ar = adapt(sub, dn), adapt(sub, dr)
            for suf, (cn, ylabel, is_eff) in an.items():
                cr = ar.get(suf, ({},))[0]
                keys = [k for k in cn if k in cr]  # keep the plot's curve order
                if keys:
                    plot_one(args, sub, name, suf, dn, cn, cr, keys, ylabel, is_eff, rows)

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(args.out, "summary.csv"), index=False, float_format="%.4g")
    print(f"{len(df)} curves, {df['plot'].nunique() if len(df) else 0} plots -> {args.out}")


if __name__ == "__main__":
    main()
