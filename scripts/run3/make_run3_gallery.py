"""HTML index of the Run-3 offline vs L1 vs HLT plots (cache R3nano_2026HLTv5).

Adapted from projects/hlt-extension/scripts/make_offline_gallery.py (Phase 2), whose CSS, JS and helpers it reuses
from make_hlt_gallery.py in that directory. The plots are found from the plot configs (configs/R3nano/object_performance):
every config key is looked up in the published outputs, so stale outputs are left out and missing ones reported.
Sections: matching to gen, turn-ons against offline, 2026 path efficiencies, energy sums, response and resolution,
purity, primary vertex, generator weights. Key numbers come from the plot JSONs; the tables are collapsed by default.

    cd <worktree>; rsync -a outputs/R3nano_2026HLTv5 /eos/user/a/alobanov/www/L1T/Phase2/menu/Validation/MenuTools_AR26/
    source ../../env.sh; nice python3 scripts/run3/make_run3_gallery.py
"""
import argparse
import datetime
import glob
import html as _html
import os
import re
import sys

sys.path.insert(0, "/eos/home-a/alobanov/SWAN_projects/L1TML/topo-hackathon-2026/projects/hlt-extension/scripts")
from make_hlt_gallery import CSS, JS, DEFAULT_URL, DEFAULT_WWW, crossing, esc, fmt, load_json, load_yaml, plateau, rel, tex, valid  # noqa: E402

OUT_NAME = "index_run3.html"
VERSION = "R3nano_2026HLTv5"
HERE = os.path.dirname(os.path.abspath(__file__))
CONFIGS = os.path.join(os.path.dirname(os.path.dirname(HERE)), "configs", "R3nano", "object_performance")
SAMPLES = {
    "TT": "inclusive t&#773;t (TT_TuneCP5_13p6TeV_powheg-pythia8, every 7th file: 420 files, 1,032,903 events)",
    "HHbbWW": "HH &rarr; bbWW (&ell;&nu;qq), &kappa;<sub>&lambda;</sub> = 1 (66 files, 295,921 events)",
    "HHTo2B2Tau": "HH &rarr; bb&tau;&tau;, &kappa;<sub>&lambda;</sub> = 1 (229 files, 983,623 events)",
}
SAMPLE_SHORT = {"TT": "t&#773;t", "HHbbWW": "HH&rarr;bbWW", "HHTo2B2Tau": "HH&rarr;bb&tau;&tau;"}
LEVEL_ORDER = {"Offline": 0, "HLT": 1, "L1": 2}
FAMS = ("Muon", "Electron", "Tau", "Jet", "BJet", "HT", "MHT", "MET")
FAM_TITLE = {"Muon": "Muons", "Electron": "Electrons", "Tau": "Taus", "Jet": "Jets", "BJet": "b jets", "HT": "HT",
             "MHT": "MHT", "MET": "MET"}
REGION_TEXT = {
    "Muon": {"barrel": "|&eta;| &lt; 0.83", "overlap": "0.83 &lt; |&eta;| &lt; 1.24", "endcap": "1.24 &lt; |&eta;| &lt; 2.4",
             "inclusive": "|&eta;| &lt; 2.4"},
    "Electron": {"barrel": "|&eta;| &lt; 1.479", "endcap": "1.479 &lt; |&eta;| &lt; 2.5", "inclusive": "|&eta;| &lt; 2.5"},
    "Tau": {"inclusive": "|&eta;| &lt; 2.1", "barrel": "|&eta;| &lt; 1.5", "endcap": "1.5 &lt; |&eta;| &lt; 2.1"},
    "Jet": {"barrel": "|&eta;| &lt; 1.3", "endcap": "1.3 &lt; |&eta;| &lt; 2.5", "forward": "2.5 &lt; |&eta;| &lt; 3.0",
            "HF": "3.0 &lt; |&eta;| &lt; 5.0", "inclusive": "|&eta;| &lt; 5"},
    "BJet": {"inclusive": "|&eta;| &lt; 2.4"},
}
ETA_TEXT = {"Muon": 30, "Electron": 35, "Tau": 40, "Jet": 50}
MATCH_WINDOW = {"Muon": (40, 60), "Electron": (40, 60), "Tau": (50, 80), "Jet": (50, 100), "BJet": (50, 100)}
PLATEAU_LO = {"Muon": 40, "Electron": 50, "Tau": 80, "Jet": 700}  # turn-on plateau for the path-leg ids (thr in the id)
RES_POINTS = {"Muon": (45,), "Electron": (45,), "Tau": (45, 90), "Jet": (60, 120, 250), "HT": (350, 600), "MET": (120, 175)}
KEY_RX = re.compile(r"^R3(OffRef)?(Muon|Electron|Tau|BJet|Jet|HT|MHT|MET)(Matching|Trigger|Thresholds)(?:_(.*))?$")
EXTRA_CSS = r"""
:root{--off:#1e7a52;--off-bg:#dff1e7}
@media (prefers-color-scheme:dark){:root{--off:#7fd1a6;--off-bg:#183a2a}}
.lv-offline{background:var(--off-bg);color:var(--off)}
details.ktable>summary{cursor:pointer}
details.ktable>summary::after{content:" (click to show)";font-weight:400;color:var(--muted);font-size:.85em}
details.ktable[open]>summary::after{content:""}
td.c-offline{background:color-mix(in srgb,var(--off-bg) 45%,transparent)}
td.c-hlt{background:transparent}
#lb .cap .lv-offline{background:#183a2a;color:#7fd1a6}
"""
MISSING = []


def level(key):
    if key.startswith("off"):
        return "Offline"
    return "HLT" if key.lower().startswith("hlt") else "L1"


def short(label, lev):
    return label[len(lev) + 1:] if label.startswith(lev + " ") else label


def obj_labels(objs):
    return "; ".join(f'<span class="lv lv-{level(k).lower()}">{level(k)}</span> {esc(short(v["label"], level(k)))}'
                     for k, v in objs)


def window_mean(x, y, lo, hi):
    vals = [b for a, b in zip(x, y) if lo <= a < hi and valid(b)]
    return sum(vals) / len(vals) if vals else None


def table_html(title, note, cols, rows):
    if not rows or not cols:
        return ""
    h = [f'<details class="ktable"><summary class="kt-title">{title}</summary><div class="kt-note">{note}</div>',
         '<div class="tscroll"><table><thead><tr><th></th>']
    for _, lab, lev in cols:
        h.append(f'<th><span class="lv lv-{lev.lower()}">{lev}</span> {esc(lab)}</th>')
    h.append("</tr></thead><tbody>")
    for rh, cells in rows:
        h.append(f"<tr><th>{rh}</th>" + "".join(f'<td class="c-{lev.lower()}">{cells.get(k, "&ndash;")}</td>'
                                                 for k, _, lev in cols) + "</tr>")
    h.append("</tbody></table></div></details>")
    return "".join(h)


def columns(plots):
    cols, seen = [], set()
    for p in plots:
        for k, v in p.objects():
            ck = ":".join(k.split(":")[:2])
            if ck not in seen:
                seen.add(ck)
                cols.append((ck, short(v["label"], level(k)), level(k)))
    return sorted(cols, key=lambda c: LEVEL_ORDER[c[2]])


def figure(png, name, page_dir, lb_text, caption, links):
    p = rel(png, page_dir)
    lk = "".join(f'<a href="{rel(f, page_dir)}">{t}</a>' for t, f in links if f and os.path.exists(f))
    return (f'<figure class="th" data-png="{p}" data-name="{esc(name)}">'
            f'<a class="img" href="{p}"><img loading="lazy" src="{p}" alt="{esc(name)}"></a>'
            f'<figcaption><span class="pn">{esc(name)}</span><span class="meta">{caption}</span>'
            f'<div class="links">{lk}</div></figcaption>'
            f'<template>{lb_text}<br><a href="{p}">PNG</a>{lk}</template></figure>')


def files(stem):
    return {e: stem + "." + e for e in ("png", "pdf", "json", "yaml") if os.path.exists(stem + "." + e)}


# ------------------------------------------------------------------------------------------- turn-on type plots
class Plot:
    """One turn-on / matching plot (outputs/.../turnons/<key>_<thr>_<version>.png) of a config entry."""

    def __init__(self, key, cfg, cfg_file, thr, op, version):
        self.key, self.cfg, self.cfg_file, self.thr = key, cfg, cfg_file, thr
        m = KEY_RX.match(key)
        self.ref, self.fam, self.kind_word, rest = m.groups()
        rest = rest or ""
        self.sample = cfg.get("sample")
        parts = rest.split("_")
        self.is_eta = "eta" in parts
        self.region = next((x for x in parts if x in ("barrel", "overlap", "endcap", "forward", "HF", "inclusive")), "inclusive")
        self.core = f"{key}_{thr}"
        stem = os.path.join(op, "turnons", f"{key}_{thr}_{version}")
        self.f = files(stem)
        d = os.path.join(op, "distributions", f"{key}_{thr}_dist_{version}.png")
        self.dist = d if os.path.exists(d) else None
        self.data = load_json(self.f["json"]) if "json" in self.f else {}
        self.ok = "png" in self.f
        if not self.ok:
            MISSING.append(stem + ".png")

    def objects(self):
        objs = [(k, v) for k, v in self.data.items() if isinstance(v, dict) and "label" in v]
        return sorted(objs, key=lambda kv: LEVEL_ORDER[level(kv[0])])

    def region_text(self):
        smp = SAMPLE_SHORT.get(self.sample, esc(self.sample))
        if self.fam in ("HT", "MHT", "MET"):
            return f"{smp}, vs {'offline' if self.ref else 'gen'}"
        if self.is_eta:
            return f"{smp}, vs gen &eta;, gen p<sub>T</sub> &gt; {ETA_TEXT[self.fam]} GeV"
        reg = REGION_TEXT.get(self.fam, {}).get(self.region, esc(self.region))
        return f"{smp}, {reg}"

    def figure(self, page_dir):
        cap = self.region_text() + (f" &middot; threshold {self.thr} GeV" if self.thr != -999 else "")
        lb = (f"<b>{esc(self.core)}</b> &middot; {tex(self.data.get('ylabel', ''))} &middot; {cap} &middot; "
              f"{obj_labels(self.objects())} &middot; config: configs/R3nano/object_performance/{self.cfg_file}")
        return figure(self.f["png"], self.core, page_dir, lb, cap,
                      [("PDF", self.f.get("pdf")), ("JSON", self.f.get("json")), ("YAML", self.f.get("yaml")),
                       ("distributions", self.dist)])


def matching_table(fam, plots):
    plots = [p for p in plots if not p.is_eta]
    lo, hi = MATCH_WINDOW[fam]
    cols, rows = columns(plots), []
    for p in plots:
        cells = {}
        for k, v in p.objects():
            x, y = v["xbins"], v["efficiency"]
            cells[":".join(k.split(":")[:2])] = (f'<b>{fmt(window_mean(x, y, lo, hi), 1, True)}</b>'
                                                 f'<span class="sub">&ge; {hi} GeV: {fmt(plateau(x, y, hi), 1, True)}; '
                                                 f'50% at {fmt(crossing(x, y, 0.5), 0)}</span>')
        rows.append((p.region_text(), cells))
    note = (f"<b>Bold</b>: mean efficiency of the bins with gen p<sub>T</sub> in {lo}&ndash;{hi} GeV (from the binned "
            f"JSON, unweighted bin mean); below: mean of the bins &ge; {hi} GeV and the gen p<sub>T</sub> where the "
            "efficiency first crosses 50% (GeV, linear interpolation between bin centres).")
    return table_html(f"{FAM_TITLE[fam]}: matching efficiency to gen", note, cols, rows)


def eta_table(fam, plots):
    plots = [p for p in plots if p.is_eta]
    cols, rows = columns(plots), []
    for p in plots:
        cells = {}
        for k, v in p.objects():
            x, y = v["xbins"], v["efficiency"]
            ab = [(abs(a), b) for a, b in zip(x, y)]
            bins = [(0, 1.5), (1.5, 2.5), (2.5, 3.0), (3.0, 5.0)] if fam == "Jet" else [(0, 1.5), (1.5, 2.5)]
            cells[":".join(k.split(":")[:2])] = " / ".join(
                fmt(window_mean([a for a, _ in ab], [b for _, b in ab], l, h), 0, True) for l, h in bins)
        rows.append((p.region_text() + (" &middot; |&eta;| bins 0&ndash;1.5 / 1.5&ndash;2.5 / 2.5&ndash;3 / 3&ndash;5"
                                         if fam == "Jet" else " &middot; |&eta;| bins 0&ndash;1.5 / 1.5&ndash;2.5"), cells))
    return table_html(f"{FAM_TITLE[fam]}: matching efficiency vs &eta; (above the turn-on)",
                      "Unweighted mean of the &eta; bins in each |&eta;| range.", cols, rows)


def turnon_table(fam, plots, sums=False):
    cols, rows = columns(plots), []
    for p in plots:
        lo = 2 * p.thr if p.thr > 0 else PLATEAU_LO.get(fam, 0)
        cells = {}
        for k, v in p.objects():
            x, y = v["xbins"], v["efficiency"]
            cells[":".join(k.split(":")[:2])] = (f"<b>{fmt(crossing(x, y, 0.5), 0)}</b> / {fmt(crossing(x, y, 0.9), 0)}"
                                                 f'<span class="sub">plateau (&ge; {lo} GeV) {fmt(plateau(x, y, lo), 1, True)}</span>')
        thr = f" &middot; threshold <b>{p.thr}</b> GeV" if p.thr > 0 else " &middot; path legs (thresholds in the ids)"
        rows.append((p.region_text() + thr, cells))
    ref = "reference (gen or offline)" if sums else "offline p<sub>T</sub>"
    note = (f"Cells: {ref} at <b>50%</b> / 90% efficiency (first upward crossing, GeV); plateau: mean efficiency of the bins "
            "above twice the threshold (path-leg ids: above the value given). "
            + ("Event quantities, no matching." if sums else "The offline object is the denominator; the L1 / HLT object "
               "must be matched to it and pass the id (with the threshold)."))
    return table_html(f"{FAM_TITLE[fam]}: turn-ons" + ("" if sums else " against offline"), note, cols, rows)


def config_plots(cfg_file, op, version):
    cfg = load_yaml(os.path.join(CONFIGS, cfg_file)) or {}
    out = []
    for key, c in cfg.items():
        if not KEY_RX.match(key) or any(b in c for b in ("resolution", "purity", "path_efficiency")):
            continue
        for thr in c.get("thresholds", [-999]):
            out.append(Plot(key, c, cfg_file, thr, op, version))
    return [p for p in out if p.ok]


def plot_section(sid, title, intro, plots, page_dir, kind):
    if not plots:
        return [], [], 0
    toc = [f'<li><a href="#{sid}">{title}</a> <span class="cnt">{len(plots)}</span><ul>']
    body = [f'<section id="{sid}"><h2>{title}</h2><div class="box info">{intro}</div>']
    for fam in FAMS:
        fp = [p for p in plots if p.fam == fam]
        if not fp:
            continue
        aid = f"{sid}-{fam.lower()}"
        toc.append(f'<li><a href="#{aid}">{FAM_TITLE[fam]}</a> <span class="cnt">{len(fp)}</span></li>')
        body.append(f'<h3 id="{aid}">{FAM_TITLE[fam]} <span class="cnt">({len(fp)})</span></h3>')
        if kind == "matching":
            body.append(matching_table(fam, fp))
            body.append(eta_table(fam, fp))
        else:
            body.append(turnon_table(fam, fp, sums=kind == "sums"))
        smp = sorted({p.sample for p in fp if p.sample})
        body.append(f'<div class="kt-note">Samples: {"; ".join(SAMPLES.get(x, esc(x)) for x in smp)}</div>')
        body.append('<div class="grid">' + "".join(p.figure(page_dir) for p in fp) + "</div>")
    toc.append("</ul></li>")
    body.append("</section>")
    return toc, body, len(plots)


# ------------------------------------------------------------------------------------------- path efficiencies
def path_section(op, page_dir, version):
    cfg = load_yaml(os.path.join(CONFIGS, "r3_path_eff.yaml")) or {}
    figs, rows, n = [], [], 0
    curves_all = {}
    for key, c in cfg.items():
        stem = os.path.join(op, "path_efficiency", f"{key}_{version}")
        f = files(stem)
        if "png" not in f:
            MISSING.append(stem + ".png")
            continue
        n += 1
        d = load_json(f.get("json")) or {}
        cells = {}
        for ck, v in d.items():
            if not (isinstance(v, dict) and "efficiency" in v):
                continue
            curves_all.setdefault(ck, v["label"])
            pl = v.get("plateau") or {}
            cells[ck] = (f"<b>{fmt(crossing(v['xbins'], v['efficiency'], 0.5), 0)}</b> / "
                         f"{fmt(crossing(v['xbins'], v['efficiency'], 0.9), 0)}"
                         f'<span class="sub">plateau (&ge; {pl.get("x_min", "")}): {fmt(pl.get("efficiency"), 1, True)} '
                         f'({pl.get("n_pass", "")}/{pl.get("n_total", "")})</span>')
        rows.append((key, c.get("sample"), cells, d))
        cap = f"{SAMPLE_SHORT.get(c.get('sample'), '')} &middot; {esc(c['reference_object'].get('label', ''))}"
        cap = tex(cap)
        lb = f"<b>{esc(key)}</b> &middot; {cap} &middot; config: configs/R3nano/object_performance/r3_path_eff.yaml"
        figs.append(figure(f["png"], key, page_dir, lb, cap, [("PDF", f.get("pdf")), ("JSON", f.get("json")), ("YAML", f.get("yaml"))]))
    if not n:
        return [], [], 0
    h = ['<details class="ktable"><summary class="kt-title">2026 L1 seeds and HLT paths: turn-on points and plateaus</summary>'
         '<div class="kt-note">Per curve: reference value at <b>50%</b> / 90% efficiency (GeV) and the integrated efficiency '
         'above the plateau start of the config (passing / all events). Event-level bits, no matching. HLT = HLT &and; L1 '
         '(the HLT bit includes its seed); HLT/L1 = HLT efficiency in events where the L1 OR fired; "orig." = same path in '
         'the original Winter25 HLT of the input.</div><div class="tscroll"><table><thead><tr><th>plot</th><th>curve</th>'
         '<th>50% / 90% &middot; plateau</th></tr></thead><tbody>']
    for key, smp, cells, d in rows:
        first = True
        for ck, cell in cells.items():
            lev = "L1" if ck.endswith(":L1") or ck == "L1" else "HLT"
            h.append(f"<tr><th>{esc(key) if first else ''}</th><td><span class=\"lv lv-{lev.lower()}\">{lev}</span> "
                     f"{esc(d[ck]['label'])}</td><td>{cell}</td></tr>")
            first = False
    h.append("</tbody></table></div></details>")
    toc = [f'<li><a href="#paths">2026 L1 seeds and HLT paths</a> <span class="cnt">{n}</span></li>']
    body = ['<section id="paths"><h2>2026 L1 seeds and HLT paths (re-run bits) against offline</h2><div class="box info">'
            'Event-level efficiency of the 2026 GRun paths of the re-run (plain <code>HLT_*</code> bits) and their L1 seeds '
            '(hltL1s* expressions of the CMSSW_16_1_2 menu) vs the leading (di-&tau;: subleading) offline object, HT or MET; '
            'no matching to trigger objects, so the bit can fire on another object of the event. These are the actual 2026 '
            'decisions, unlike the TrigObj legs of the previous section, which come from the original Winter25 HLT (also drawn '
            'here as the "orig." curves for IsoMu24 and Ele32). Config: <code>configs/R3nano/object_performance/r3_path_eff.yaml</code>.'
            '</div>', "".join(h), '<div class="grid">' + "".join(figs) + "</div></section>"]
    return toc, body, n


# ------------------------------------------------------------------------------------------- resolution
RES_RX = re.compile(r"^(R3(Muon|Electron|Tau|Jet|HT|MET)Resolution(?:_([a-zA-Z]+))?)_(pt|eta|phi)_vs_(pt|pu)_(.+)\.png$")


class ResPlot:
    def __init__(self, png, version):
        self.png = png
        name = os.path.basename(png)
        self.base, self.fam, region, self.var, self.vs, _ = RES_RX.match(name).groups()
        self.region = region or "inclusive"
        self.core = name[:-len(f"_{version}.png")]
        stem = png[:-4]
        self.f = files(stem)
        d = png.replace(f"_{self.var}_vs_{self.vs}_", f"_{self.var}_vs_{self.vs}_dist_")
        self.dist = d if os.path.exists(d) else None
        self.data = load_json(self.f.get("json")) or {}

    def objects(self):
        objs = [(k, v) for k, v in self.data.items() if isinstance(v, dict) and "median" in v]
        return sorted(objs, key=lambda kv: LEVEL_ORDER[level(kv[0])])

    def region_text(self):
        if self.fam in ("HT", "MET"):
            return "t&#773;t, event quantity"
        smp = "HH&rarr;bb&tau;&tau;" if self.fam == "Tau" else "t&#773;t"
        return f"{smp}, {REGION_TEXT.get(self.fam, {}).get(self.region, esc(self.region))}"

    def sort_key(self):
        order = ["barrel", "overlap", "endcap", "forward", "HF", "inclusive"]
        return (order.index(self.region) if self.region in order else 9, ["pt", "eta", "phi"].index(self.var), self.vs)


def res_table(fam, plots):
    plots = [p for p in plots if p.var == "pt" and p.vs == "pt"]
    cols, rows = columns(plots), []
    for p in plots:
        objs = p.objects()
        if not objs:
            continue
        e = objs[0][1]["edges"]
        for xpt in RES_POINTS[fam]:
            i = next((j for j in range(len(e) - 1) if e[j] <= xpt < e[j + 1]), None)
            if i is None:
                continue
            cells = {}
            for k, v in objs:
                if i < len(v["median"]) and valid(v["median"][i]):
                    cells[":".join(k.split(":")[:2])] = (f'<b>{fmt(v["median"][i], 3)}</b><span class="sub">res. '
                                                         f'{fmt(v["resolution"][i], 1, True)} &middot; n={v["n"][i]}</span>')
            rows.append((f'{p.region_text()} &middot; gen {e[i]:g}&ndash;{e[i + 1]:g} GeV', cells))
    d = plots[0].data if plots else {}
    note = (f"<b>Median</b> of the p<sub>T</sub> response {tex(d.get('response', ''))} and the resolution "
            f"({esc(d.get('resolution_definition', ''))}) in gen-p<sub>T</sub> bins; n = matched objects (events for sums).")
    return table_html(f"{FAM_TITLE[fam]}: p<sub>T</sub> response and resolution", note, cols, rows)


def res_section(op, page_dir, version):
    keys = set(load_yaml(os.path.join(CONFIGS, "r3_resolution.yaml")) or {})
    plots = [ResPlot(f, version) for f in glob.glob(f"{op}/resolution/R3*Resolution*_{version}.png")
             if "_dist_" not in os.path.basename(f) and RES_RX.match(os.path.basename(f))]
    plots = [p for p in plots if p.base in keys]
    for k in keys:
        if not any(p.base == k for p in plots):
            MISSING.append(f"{op}/resolution/{k}_*")
    if not plots:
        return [], [], 0
    toc = [f'<li><a href="#res">Response and resolution</a> <span class="cnt">{len(plots)}</span><ul>']
    body = ['<section id="res"><h2>Response and resolution</h2><div class="box info">Each object is matched to gen (sums: '
            'event by event); response = test / gen p<sub>T</sub> (&eta; and &phi;: differences), resolution = half of the '
            '16&ndash;84% range divided by the median, vs gen p<sub>T</sub> and vs the number of pileup interactions. Leptons: '
            't&#773;t (gen e/&mu; from W); taus: HH&rarr;bb&tau;&tau;; jets and sums: t&#773;t. L1 values online; scouting jets '
            'and MET uncorrected; HLT jets (hltAK4PFJetsCorrected) corrected. Config: '
            '<code>configs/R3nano/object_performance/r3_resolution.yaml</code>.</div>']
    for fam in FAMS:
        fp = sorted((p for p in plots if p.fam == fam), key=ResPlot.sort_key)
        if not fp:
            continue
        aid = f"res-{fam.lower()}"
        toc.append(f'<li><a href="#{aid}">{FAM_TITLE[fam]}</a> <span class="cnt">{len(fp)}</span></li>')
        body.append(f'<h3 id="{aid}">{FAM_TITLE[fam]} <span class="cnt">({len(fp)})</span></h3>')
        body.append(res_table(fam, fp))
        figs = []
        for p in fp:
            cap = f"{p.region_text()} &middot; {p.var} vs {'PU' if p.vs == 'pu' else 'gen p<sub>T</sub>'}"
            figs.append(figure(p.png, p.core, page_dir, f"<b>{esc(p.core)}</b> &middot; {cap} &middot; {obj_labels(p.objects())}",
                               cap, [("PDF", p.f.get("pdf")), ("JSON", p.f.get("json")), ("distributions", p.dist)]))
        body.append('<div class="grid">' + "".join(figs) + "</div>")
    toc.append("</ul></li>")
    body.append("</section>")
    return toc, body, len(plots)


# ------------------------------------------------------------------------------------------- purity
PUR_RX = re.compile(r"^R3(Muon|Electron|Tau|Jet)s(Purity|FakeRate)_(.+?)_vs_([a-z]+)(?:_thr([\d.]+))?_(.+)\.png$")
PUR_ORDER = ["purity", "fake_fraction", "event_fraction", "unmatched_per_event", "unmatched_density"]


class PurPlot:
    def __init__(self, png, version):
        self.png = png
        name = os.path.basename(png)
        self.fam, self.mode, self.quantity, self.vs, thr, _ = PUR_RX.match(name).groups()
        self.thr = float(thr) if thr else None
        self.base = f"R3{self.fam}s{self.mode}"
        self.var = f"{self.quantity}_vs_{self.vs}"
        self.core = name[:-len(f"_{version}.png")]
        self.f = files(png[:-4])
        self.data = load_json(self.f.get("json")) or {}

    def objects(self):
        objs = [(k, v) for k, v in self.data.items() if isinstance(v, dict) and "label" in v]
        return sorted(objs, key=lambda kv: LEVEL_ORDER[level(kv[0])])

    def sort_key(self):
        q = PUR_ORDER.index(self.quantity) if self.quantity in PUR_ORDER else 9
        vs = ("pt", "eta", "abseta", "phi", "pu", "threshold")
        return (self.mode != "Purity", q, vs.index(self.vs) if self.vs in vs else 9, self.thr or 0)


def pur_table(fam, plots, thrs):
    byvar = {p.var: p for p in plots if p.thr is None}
    rows, cols = [], []
    p = byvar.get("purity_vs_pt")
    if p:
        cols = columns([p])
        cells = {}
        for k, v in p.objects():
            cells[":".join(k.split(":")[:2])] = f'<b>{fmt(v.get("integral"), 1, True)}</b><span class="sub">n={v.get("integral_n", "")}</span>'
        rows.append(("purity, all p<sub>T</sub>", cells))
        for t in thrs:
            cells = {}
            for k, v in p.objects():
                num = sum(n for lo_, n in zip(v["edges"], v["num"]) if lo_ >= t)
                den = sum(n for lo_, n in zip(v["edges"], v["den"]) if lo_ >= t)
                cells[":".join(k.split(":")[:2])] = f'<b>{fmt(num / den if den else None, 1, True)}</b><span class="sub">{num}/{den}</span>'
            rows.append((f"purity, p<sub>T</sub> &ge; {t:g} GeV", cells))
    q = byvar.get("event_fraction_vs_threshold")
    if q:
        cols = cols or columns([q])
        for t in thrs:
            cells = {}
            for k, v in q.objects():
                th = v.get("thresholds", [])
                if t in th:
                    i = th.index(t)
                    cells[":".join(k.split(":")[:2])] = f"<b>{fmt(v['y'][i], 2, True)}</b><span class=\"sub\">{v['num'][i]}/{v['den'][i]} ev.</span>"
            rows.append((f"events with &ge;1 unmatched, p<sub>T</sub> &ge; {t:g} GeV", cells))
    note = ("Purity: matched / all objects (&Delta;R to a gen object, not one-to-one); bins with p<sub>T</sub> &ge; threshold "
            "summed (bin lower edge). Events with &ge;1 unmatched: fraction of t&#773;t events with an unmatched object above the threshold.")
    return table_html(f"{FAM_TITLE[fam]}: purity / fake rate", note, cols, rows)


def pur_section(op, page_dir, version):
    cfg = load_yaml(os.path.join(CONFIGS, "r3_purity.yaml")) or {}
    plots = [PurPlot(f, version) for f in glob.glob(f"{op}/purity/R3*_{version}.png") if PUR_RX.match(os.path.basename(f))]
    plots = [p for p in plots if p.base in cfg]
    for k in cfg:
        if not any(p.base == k for p in plots):
            MISSING.append(f"{op}/purity/{k}_*")
    if not plots:
        return [], [], 0
    toc = [f'<li><a href="#pur">Purity and fake rate</a> <span class="cnt">{len(plots)}</span><ul>']
    body = ['<section id="pur"><h2>Purity and fake rate</h2><div class="box info">Every offline / HLT / L1 object is matched '
            'to gen (status-1 e/&mu;, prompt or from a prompt &tau; decay, in t&#773;t; visible &tau;<sub>h</sub> in HH&rarr;bb&tau;&tau;; '
            'gen jets with p<sub>T</sub> &gt; 10 GeV in t&#773;t); unmatched objects are fakes (leptons from b/c decays and '
            'pileup jets included). Thresholds on each object\'s own p<sub>T</sub>. No minimum bias, so no rates. Config: '
            '<code>configs/R3nano/object_performance/r3_purity.yaml</code>.</div>']
    for fam in ("Muon", "Electron", "Tau", "Jet"):
        fp = sorted((p for p in plots if p.fam == fam), key=PurPlot.sort_key)
        if not fp:
            continue
        thrs = (cfg.get(f"R3{fam}sPurity", {}).get("purity", {}) or {}).get("thresholds", [])
        aid = f"pur-{fam.lower()}"
        toc.append(f'<li><a href="#{aid}">{FAM_TITLE[fam]}</a> <span class="cnt">{len(fp)}</span></li>')
        body.append(f'<h3 id="{aid}">{FAM_TITLE[fam]} <span class="cnt">({len(fp)})</span></h3>')
        body.append(pur_table(fam, fp, thrs))
        figs = []
        for p in fp:
            cap = (f"{p.quantity.replace('_', ' ')} vs {'PU' if p.vs == 'pu' else p.vs}"
                   + (f" &middot; p<sub>T</sub> &ge; {p.thr:g} GeV" if p.thr is not None else ""))
            figs.append(figure(p.png, p.core, page_dir, f"<b>{esc(p.core)}</b> &middot; {cap} &middot; {obj_labels(p.objects())}",
                               cap, [("PDF", p.f.get("pdf")), ("JSON", p.f.get("json"))]))
        body.append('<div class="grid">' + "".join(figs) + "</div>")
    toc.append("</ul></li>")
    body.append("</section>")
    return toc, body, len(plots)


# ------------------------------------------------------------------------------------------- PV and weights
PV_ROWS = {
    "offPV": ("Offline", "primary vertex (nano PV)"),
    "offPV_closest": ("Offline", "closest to gen of PV + 3 OtherPV (oracle)"),
    "hltScoutPV": ("HLT", "scouting vertex, first"),
    "hltScoutPV_maxTracks": ("HLT", "scouting vertex, most tracks"),
    "hltScoutPV_closest": ("HLT", "scouting vertex closest to gen (oracle)"),
}
PV_PLOTS = [("pv_dz", "z<sub>reco</sub> &minus; z<sub>gen</sub>, &plusmn;20 mm, log scale"),
            ("pv_dz_zoom", "z<sub>reco</sub> &minus; z<sub>gen</sub>, &plusmn;1 mm"),
            ("pv_eff_npu", "fraction with |&Delta;z| &lt; 1 mm vs nPU"),
            ("pv_eff_genht", "fraction with |&Delta;z| &lt; 1 mm vs gen HT")]


def pv_section(op, page_dir):
    pv_dir = f"{op}/pv"
    figs, tables, n = [], [], 0
    for sample in SAMPLES:
        summ = load_json(f"{pv_dir}/pv_summary_{sample}.json")
        if not summ:
            MISSING.append(f"{pv_dir}/pv_summary_{sample}.json")
            continue
        rows = []
        for r in summ["summary"]:
            lev, lab = PV_ROWS.get(r["vertex"], ("HLT", esc(r["vertex"])))
            ch = lambda w: (f'<span class="sub">chance {r[f"chance_lt_{w}mm"]:.3f}</span>' if f"chance_lt_{w}mm" in r else "")
            core = (f"{1000 * r['core_half_width_16_84_mm']:.0f} &micro;m" if r["core_half_width_16_84_mm"] < 0.1
                    else f"{r['core_half_width_16_84_mm']:.2f} mm")
            rows.append(f'<tr><th><span class="lv lv-{lev.lower()}">{lev}</span> {lab}</th>'
                        f'<td>{fmt(r["frac_abs_dz_lt_1.0mm"], 3)}{ch("1.0")}</td><td>{fmt(r["frac_abs_dz_lt_0.1mm"], 3)}{ch("0.1")}</td>'
                        f'<td>{fmt(r["frac_abs_dz_lt_5.0mm"], 3)}</td><td>{core}</td></tr>')
        tables.append(f'<details class="ktable"><summary class="kt-title">{SAMPLE_SHORT[sample]}: fraction of events with the '
                      'chosen vertex near the gen vertex</summary><div class="kt-note">From pv_summary_' + esc(sample) + '.json. Core '
                      'width: half of the 16&ndash;84% range of &Delta;z for |&Delta;z| &lt; 1 mm. "chance": the same closest-vertex '
                      'search around points shifted by &plusmn;5 and &plusmn;10 mm.</div><div class="tscroll"><table><thead><tr>'
                      '<th>vertex</th><th>|&Delta;z| &lt; 1 mm</th><th>|&Delta;z| &lt; 0.1 mm</th><th>|&Delta;z| &lt; 5 mm</th>'
                      '<th>core width</th></tr></thead><tbody>' + "".join(rows) + "</tbody></table></div></details>")
        for stem, cap in PV_PLOTS:
            png = f"{pv_dir}/{stem}_{sample}.png"
            if os.path.exists(png):
                n += 1
                c = f"{SAMPLE_SHORT[sample]} &middot; {cap}"
                figs.append(figure(png, f"{stem}_{sample}", page_dir, f"<b>{stem}_{sample}</b> &middot; {c}", c,
                                   [("PDF", png[:-4] + ".pdf"), ("JSON", f"{pv_dir}/pv_summary_{sample}.json"),
                                    ("CSV", f"{pv_dir}/pv_summary_{sample}.csv")]))
    if not n:
        return "", 0
    body = ('<section id="pv"><h2>Primary vertex: offline and HLT scouting</h2><div class="box info">Reference: the generated '
            'vertex (<code>GenVtx_z</code>). Offline: the nano <code>PV</code> (largest score) and, as an oracle, the closest '
            'to gen of PV and the at most 3 <code>OtherPV</code> stored. HLT: the scouting primary vertices of the 2026 re-run '
            '(first, most tracks, closest to gen = oracle; no &sum;p<sub>T</sub><sup>2</sup> stored). No L1 vertex in Run 3. '
            'Script: <code>scripts/run3/pv_performance.py</code>.</div>' + "".join(tables)
            + '<div class="grid">' + "".join(figs) + "</div></section>")
    return body, n


def weights_section(op, page_dir, version):
    stem = f"{op}/weights/weight_check_{version}"
    d = load_json(stem + ".json")
    if not d or not os.path.exists(stem + ".png"):
        MISSING.append(stem + ".png")
        return "", 0
    rows = []
    for key, r in d.items():
        for obj, v in r.items():
            if isinstance(v, dict):
                rows.append(f"<tr><th>{SAMPLE_SHORT.get(r['sample'], r['sample'])}</th><td>{esc(obj)}</td>"
                            f"<td>{fmt(v.get('max_abs_diff'), 3)}</td><td>{fmt(v.get('max_abs_diff_over_err'), 2)}</td>"
                            f"<td>{fmt(r['frac_neg_weight_all'], 1, True)}</td></tr>")
    table = ('<details class="ktable"><summary class="kt-title">Weighted minus unweighted efficiency</summary><div class="kt-note">'
             'Largest |difference| over the p<sub>T</sub> bins (10 GeV bins), and in units of the statistical error of the '
             'unweighted efficiency.</div><div class="tscroll"><table><thead><tr><th>sample</th><th>object</th><th>max |&Delta;&epsilon;|</th>'
             '<th>/ stat. error</th><th>events with w &lt; 0</th></tr></thead><tbody>' + "".join(rows) + "</tbody></table></div></details>")
    fig = figure(stem + ".png", f"weight_check_{version}", page_dir, "<b>weight check</b>", "weighted &minus; unweighted efficiency",
                 [("PDF", stem + ".pdf"), ("JSON", stem + ".json")])
    body = ('<section id="weights"><h2>Generator weights of the HH samples</h2><div class="box info">The menu tools count every '
            'event once; the HH powheg samples have about 5% events with negative <code>genWeight</code> (|w| almost constant), '
            't&#773;t none. <code>scripts/run3/weight_check.py</code> recomputes two efficiencies with and without the weights: the '
            'L1 IsoTau34er2p1 leg and the HLT PNet Medium tau against the leading offline DeepTau-Medium &tau;<sub>h</sub> '
            '(HH&rarr;bb&tau;&tau;) and the offline / L1 / scouting muon matching to gen muons from W (HH&rarr;bbWW).</div>'
            + table + f'<div class="grid">{fig}</div></section>')
    return body, 1


CAVEATS = [
    "<b>HLT TrigObj objects (<code>hltTrigObj*</code>) are from the original Winter25 HLT, not the 2026 re-run.</b> In this "
    "production the nano TrigObj table is filled from <code>slimmedPatTrigger</code> / <code>TriggerResults::HLT</code> of the "
    "input MINIAOD: the objects reproduce the original-HLT bits (<code>HLT_*_pHLT</code>) event by event, not the re-run bits "
    "(e.g. t&#773;t: 15 / 526 re-run IsoMu24 and 22 / 333 Ele32_WPTight events have no object). The 2026 decisions are in the "
    "path-efficiency section. TrigObj are <i>path-filter</i> objects: they exist only where some filter accepted them, so their "
    "&laquo;matching efficiency&raquo; is a filter efficiency (incl. the L1 seed), not a reconstruction efficiency. No HLT MET "
    "object is stored (TrigObj id 2 empty).",
    "Scouting objects (<code>hltScout*</code>, 2026 re-run) exist here in every event because <code>DST_PFScouting_ZeroBias</code> "
    "fires in every MC event (no prescales); in data they exist only in scouting-triggered events. Scouting PF jets and MET "
    "are uncorrected (no pileup subtraction for the jets).",
    "<code>hltAK4JetPNet</code> working points: the PNet tau Medium / Tight cut of HLT_DoublePNetTauhPFJet30 on every jet; the "
    "matching to the L2NN tau seeds is not emulated (a 2-jet emulation fires ~4&times; as often as the path).",
    "No photon, DY or minimum-bias sample: no photons, no rates, no multiplicity-based fake rates. Efficiencies are "
    "efficiencies at one level, against offline or gen.",
    "L1 saturation: 2.2% of the t&#773;t events (HH&rarr;bbWW 2.6%, HH&rarr;bb&tau;&tau; 4.9%) have an L1 jet at the "
    "saturation value 1023.5 GeV (L1 EG / &tau; also reach 255.5 GeV, the sums 2047.5 GeV). The saturated jets are real jets "
    "(matched gen jet p<sub>T</sub> 150&ndash;530 GeV, median 260 GeV; rawEt 0) and are 15% of the L1_SingleJet180 events. "
    "They make the tails of the L1 jet / MET / HT responses (e.g. the L1 HF-jet and MET bins with resolution &gt; 1) and let "
    "the L1 seeds fire early; not investigated further (MC conditions or emulator).",
    "The HH samples have ~5% negative generator weights and the menu tools do not apply weights: see the last section "
    "(effect at the per-cent level, within the statistical errors).",
    "Offline: Run-3 PHYS nano of CMSSW_16_1_2 on Winter25 MC; jet tight ID evaluated from the energy fractions (JME 2026 "
    "file, the nano has no Jet_jetId); electron cut-based IDs Run-3 Winter22 V1; DeepTau 2018v2p5.",
]


def build(a):
    vdir = os.path.join(a.www, a.version)
    op = os.path.join(vdir, "object_performance")
    toc, body, counts = [], [], []

    def add(sid, title, t, b, n):
        if n:
            toc.extend(t)
            body.extend(b)
            counts.append((sid, title, n))

    mplots = config_plots("r3_matching.yaml", op, a.version) + config_plots("r3_eta.yaml", op, a.version)
    add("matching", "Matching", *plot_section(
        "matching", "Matching to gen: offline, L1 and HLT",
        "Each object matched to the leading gen object (e/&mu; from W, visible &tau;, gen jet, b quark from H) within its "
        "&Delta;R (e/&mu; 0.1 offline / HLT, 0.2&ndash;0.3 L1; &tau; and jets 0.3), efficiency vs gen p<sub>T</sub> by region "
        "and, above the turn-on, vs gen &eta; (last plot of each object). Configs: <code>configs/R3nano/object_performance/"
        "r3_matching.yaml</code>, <code>r3_eta.yaml</code>.", mplots, vdir, "matching"))
    rplots = config_plots("r3_ref_trigger.yaml", op, a.version)
    add("reference", "Turn-ons vs offline", *plot_section(
        "reference", "L1 and HLT turn-ons against offline objects",
        "Denominator: the leading offline object (tight isolated muons, cut-based tight electrons, DeepTau Medium taus, tight-ID "
        "AK4 PUPPI jets); numerator: an L1 / HLT object matched to it that passes the path-leg id, whose cuts include the "
        "2026-menu threshold (L1 SingleMu22, LooseIsoEG30er2p5 / IsoEG30er2p1 / EG36er2p5, IsoTau34er2p1, SingleJet180; HLT "
        "IsoMu24, Mu50, Ele32_WPTight, PNet / DeepTau di-&tau; legs, PFJet500). The L1 leg ids reproduce the 2026 L1 bits event "
        "by event. The <i>Thresholds</i> plots: L1 / HLT / scouting jets with plain thresholds. Config: "
        "<code>configs/R3nano/object_performance/r3_ref_trigger.yaml</code>.", rplots, vdir, "reference"))
    add("paths", "2026 paths", *path_section(op, vdir, a.version))
    splots = config_plots("r3_sums_tt.yaml", op, a.version)
    add("sums", "Energy sums", *plot_section(
        "sums", "Energy sums: HT, MHT and MET (t&#773;t)",
        "Turn-ons vs gen (HT / MHT from gen jets with p<sub>T</sub> &gt; 30 GeV, |&eta;| &lt; 2.4; GenMET) and vs offline. "
        "Offline HT / MHT: AK4 PUPPI jets p<sub>T</sub> &gt; 30, |&eta;| &lt; 2.4 (no ID); HLT HT / MHT: hltAK4PFJetsCorrected "
        "p<sub>T</sub> &gt; 30, |&eta;| &lt; 2.5 (the PFHT definition; reproduces HLT_PFHT1050); HLT MET: scouting PF MET (raw); "
        "L1: EtSum HTT, HTM, HTMHF, ETM, ETMHF (online). Config: <code>configs/R3nano/object_performance/r3_sums_tt.yaml</code>.",
        splots, vdir, "sums"))
    add("res", "Resolution", *res_section(op, vdir, a.version))
    add("pur", "Purity", *pur_section(op, vdir, a.version))
    pvb, npv = pv_section(op, vdir)
    if npv:
        toc.append(f'<li><a href="#pv">Primary vertex</a> <span class="cnt">{npv}</span></li>')
        body.append(pvb)
        counts.append(("pv", "Primary vertex", npv))
    wb, nw = weights_section(op, vdir, a.version)
    if nw:
        toc.append(f'<li><a href="#weights">Generator weights</a> <span class="cnt">{nw}</span></li>')
        body.append(wb)
        counts.append(("weights", "Weights", nw))

    now = datetime.datetime.now().astimezone().strftime("%Y-%m-%d %H:%M %Z")
    ntot = sum(n for *_, n in counts)
    cnt = "".join(f'<span><a href="#{s}">{t}</a>: {n}</span>' for s, t, n in counts)
    samples = "".join(f"<li>{v}</li>" for v in SAMPLES.values())
    title = f"Run 3: offline vs L1 vs HLT objects (2026 GRun re-run, CMSSW_16_1_2, {a.version})"
    page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta name="color-scheme" content="light dark">
<title>Run-3 object performance</title>
<link rel="preconnect" href="https://fonts.googleapis.com">
<link href="https://fonts.googleapis.com/css2?family=Source+Sans+3:wght@400;600;700&display=swap" rel="stylesheet">
<style>{CSS}{EXTRA_CSS}</style></head><body>
<header class="top"><h1>{esc(title)}</h1>
<div class="intro">
<p>Run-3 version of the <a href="../V50nano_170pre6HLTv2off/index_offline.html">Phase-2 offline vs L1 vs HLT study</a>, made with
the Phase-2 L1 menu tools on the Run-3 2026-HLT nano production <code>v5_2026HLT_fixL1bits_fixPNet</code>
(CMSSW_16_1_2, <code>-s L1REPACK:uGT,HLT:GRun,L1Reco,NANO:@PHYS+@L1FULL+@ScoutMonitor --era Run3_2026</code>,
<code>auto:phase1_2026_realistic</code>, Winter25 premix pileup, nPU 30&ndash;100, median 65): offline PHYS nano, Stage-2 L1
(uGT re-emulated with the 2026 menu), the 2026 GRun re-run (bits, custom HLT jet / ParticleNet tables, PF scouting) and the
nano TrigObj. Samples:</p><ul>{samples}</ul>
<p>Side study: <a href="hf_l1jets_run3.html">jets at the HE&ndash;HF transition</a> (is there an L1 jet hole as in Phase 2?).</p>
<p><span class="lv lv-offline">Offline</span> <span class="lv lv-hlt">HLT</span> <span class="lv lv-l1">L1</span> mark the level
of each object; HLT objects are of three kinds: <code>hltTrigObj*</code> (path-filter objects, original Winter25 HLT),
<code>hltAK4Jet</code> / <code>hltAK4JetPNet</code> (2026 re-run, all jets) and <code>hltScout*</code> (2026 re-run scouting).
Click a plot for the full PNG with links to PDF, JSON, the plot config and the distributions; &larr;/&rarr; browse, Esc closes.
Key-number tables (click to open) are computed from the JSON outputs.</p>
</div>
<div class="box"><b>Caveats:</b><ul>{"".join(f"<li>{c}</li>" for c in CAVEATS)}</ul></div>
<div class="counts"><span><b>{ntot}</b> plots</span>{cnt}</div>
</header>
<div class="layout">
<nav class="toc"><details open><summary>Contents</summary><ul>{"".join(toc)}</ul></details></nav>
<main>{"".join(body)}</main></div>
<footer>
<p>Last generated {now}. Plots: <code>{esc(op)}</code></p>
<p>Reproduce (menu tools, branch <code>ar26_s16_run3</code>): cache <code>scripts/run3/make_run3_cache.py</code>
(condor: <code>scripts/run3/cache_run3.sub</code>, <code>cache_run3_post.sub</code>); plots <code>object_performance
configs/R3nano/object_performance/&lt;config&gt;.yaml --version {esc(a.version)}</code> (condor: <code>scripts/run3/plots_run3.sub</code>);
<code>scripts/run3/pv_performance.py</code>, <code>scripts/run3/weight_check.py</code>. Details:
<code>configs/R3nano/object_performance/README.md</code>.</p>
<p>Regenerate this page: <code>nice python3 scripts/run3/make_run3_gallery.py</code></p>
</footer>
<div id="lb" role="dialog" aria-modal="true"><button class="x" aria-label="Close">&times;</button>
<button class="prev" aria-label="Previous">&lsaquo;</button><button class="next" aria-label="Next">&rsaquo;</button>
<div class="frame"><img alt=""></div><div class="cap"></div></div>
<script>{JS}</script>
</body></html>
"""
    page = page.replace("document.querySelector('nav.toc')", "document.querySelector('nav.toc details')")
    out = a.out or os.path.join(vdir, OUT_NAME)
    with open(out, "w") as f:
        f.write(page)
    print(f"wrote {out}: {ntot} plots", *[f"{t}: {n}" for _, t, n in counts], sep="\n  ")
    if MISSING:
        print("MISSING outputs:", *MISSING, sep="\n  ")
    # link check: every src / href of the page that is a relative path must exist
    bad = []
    for m in re.finditer(r'(?:src|href|data-png)="([^"#:]+)"', page):
        p = _html.unescape(m.group(1))
        import urllib.parse
        if not os.path.exists(os.path.join(os.path.dirname(out), urllib.parse.unquote(p))):
            bad.append(p)
    print(f"link check: {len(bad)} broken" + (":" if bad else ""), *bad[:20], sep="\n  ")
    print(f"URL: {DEFAULT_URL}/{a.version}/{OUT_NAME}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", default=VERSION)
    ap.add_argument("--www", default=DEFAULT_WWW, help="parent of the <version>/object_performance folder")
    ap.add_argument("--out", default=None, help=f"output file (default <www>/<version>/{OUT_NAME})")
    build(ap.parse_args())


if __name__ == "__main__":
    main()
