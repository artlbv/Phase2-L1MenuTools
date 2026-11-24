"""Stand-alone HTML page of the Run-3 jets at the HE-HF transition, next to the Phase-2 L1-jet / HGCAL-HF page.

Run-3 version of projects/hlt-extension/scripts/make_hf_jets_page.py (CSS / JS / helpers from make_hlt_gallery.py and
make_offline_gallery.py in that directory). Collects the plots of scripts/run3/jet_hf_transition_run3.py and of the
HF-split config configs/R3nano/object_performance/r3_hf_jets.yaml published under MenuTools_AR26/<version>/
object_performance, takes the key numbers from their JSON outputs and writes <www>/<version>/hf_l1jets_run3.html.

    cd <worktree>; rsync -a outputs/R3nano_2026HLTv5 /eos/user/a/alobanov/www/L1T/Phase2/menu/Validation/MenuTools_AR26/
    source ../../env.sh; nice python3 scripts/run3/make_hf_jets_page_run3.py
"""
import argparse
import datetime
import html as _html
import os
import re
import sys
import urllib.parse

sys.path.insert(0, "/eos/home-a/alobanov/SWAN_projects/L1TML/topo-hackathon-2026/projects/hlt-extension/scripts")
from make_hlt_gallery import CSS, DEFAULT_URL, DEFAULT_WWW, JS, crossing, esc, load_json, valid  # noqa: E402
from make_offline_gallery import EXTRA_CSS, figure  # noqa: E402

OUT_NAME = "hf_l1jets_run3.html"
VERSION = "R3nano_2026HLTv5"
PHASE2_PAGE = "../V50nano_170pre6HLTv2offFull/hf_l1jets.html"
REGIONS = [("forward", "2.5&ndash;3.0 (HE, beyond the tracker)"), ("innerHF", "3.0&ndash;4.0 (inner HF)"),
           ("outerHF", "4.0&ndash;5.0 (outer HF)"), ("HF", "3.0&ndash;5.0 (all HF)")]
TEST = {"L1Jet:extended:inclusive": "L1", "hltAK4Jet:extended:inclusive": "HLT",
        "hltScoutPFJet:extended:inclusive": "scouting", "offJet:extended:inclusive": "offline"}


def fig(page_dir, png, cap, lb=None):
    stem = png[:-4]
    links = [("PDF", stem + ".pdf" if os.path.exists(stem + ".pdf") else None),
             ("JSON", stem + ".json" if os.path.exists(stem + ".json") else None)]
    if os.path.exists(stem + ".yaml"):
        links.append(("YAML", stem + ".yaml"))
    name = os.path.basename(stem)
    return figure(png, name, page_dir, lb or f"<b>{esc(name)}</b> &middot; {cap}", cap, links)


def grid(figs):
    return '<div class="grid">' + "".join(f for f in figs if f) + "</div>"


def table(head, rows):
    h = '<div class="tscroll"><table><thead><tr>' + "".join(f"<th>{x}</th>" for x in head) + "</tr></thead><tbody>"
    for r in rows:
        h += "<tr>" + "".join(f"<td>{x}</td>" for x in r) + "</tr>"
    return h + "</tbody></table></div>"


def f2(v, nd=2):
    return "&ndash;" if v is None else f"{v:.{nd}f}"


def turnon(d, key, thr, width=100):
    """(x at 50 %, mean efficiency of the bins in [2 thr, 2 thr + width)) of curve `key` of a menu-tools JSON."""
    if not d or key not in d:
        return None, None
    x, y = d[key]["xbins"], d[key]["efficiency"]
    vals = [b for a, b in zip(x, y) if 2 * thr <= a < 2 * thr + width and valid(b)]
    return crossing(x, y, 0.5), (sum(vals) / len(vals) if vals else None)


def window(d, key, lo, hi):
    """Mean matching efficiency of the bins with centre in [lo, hi)."""
    if not d or key not in d:
        return None
    vals = [b for a, b in zip(d[key]["xbins"], d[key]["efficiency"]) if lo <= a < hi and valid(b)]
    return sum(vals) / len(vals) if vals else None


def build(a):
    vdir = os.path.join(a.www, a.version)
    op = os.path.join(vdir, "object_performance")
    hf, tu = f"{op}/hftransition", f"{op}/turnons"
    v = a.version
    ex = lambda p: p if os.path.exists(p) else None  # noqa: E731
    S = load_json(f"{hf}/jet_hf_summary_TT.json") or {}
    m1, m2 = S.get("matching_pt100to300", {}), S.get("matching_pt50to100", {})
    c1 = S.get("composition_pt100to300", {})
    occ = S.get("occupancy", {})
    fp = S.get("fwd_paths", {})
    g = lambda t, r, p: (t.get(r) or {}).get(p)  # noqa: E731
    cm = lambda r, p, k: ((c1.get(r) or {}).get(p) or {}).get(k)  # noqa: E731

    # turn-on numbers from the menu-tools JSONs
    thr = {}
    for reg, _ in REGIONS:
        for t in (50, 100, 200):
            d = load_json(f"{tu}/R3HFOffRefJetThresholds_{reg}_{t}_{v}.json")
            for k, lab in TEST.items():
                thr[(reg, t, lab)] = turnon(d, k, t)
    seeds = {}
    for reg in ("innerHF", "outerHF", "HF"):
        for h, l1 in ((80, 60), (140, 90), (200, 120)):
            d = load_json(f"{tu}/R3HFOffRefJetFwd{h}_{reg}_{h}_{v}.json")
            seeds[(reg, h, "L1")] = turnon(d, "L1seed", l1)
            seeds[(reg, h, "HLT")] = turnon(d, "hltAK4Jet:extended:inclusive", h)
            seeds[(reg, h, "both")] = turnon(d, "hltAK4Jet:extended:inclusive+L1seed", h)
    match = {}
    for reg, _ in REGIONS:
        d = load_json(f"{tu}/R3HFJetMatching_{reg}_-999_{v}.json")
        for k, lab in TEST.items():
            match[(reg, lab)] = (window(d, k, 100, 200), window(d, k, 200, 400), window(d, k, 50, 100))

    def pl(reg, t, lab):
        x50, p = thr[(reg, t, lab)]
        return f"{f2(x50, 0)} / {f2(p, 3)}"

    nev = S.get("n_events", 0)
    sec = []
    sec.append(("summary", "Summary", f"""
<div class="box info"><b>Sample:</b> inclusive t&#773;t, Run 3 (13.6 TeV), Winter25 premix pileup (nPU 30&ndash;100, median 65),
2026 GRun HLT re-run on CMSSW_16_1_2, cache <code>{esc(v)}</code>: {nev:,} events (every 7th of the 2,936 nano files).
Gen jets: AK4. The Run-3 reference for the <a href="{PHASE2_PAGE}">Phase-2 L1-jet / HGCAL&ndash;HF study</a>: no HGCAL
(HE up to |&eta;| = 3.0, HF 3.0&ndash;5.2) and tracking only up to |&eta;| = 2.5, so beyond 2.5 offline, HLT and L1 are all
calorimeter-only.</div>
<ul>
<li><b>No L1 jet hole in HF in Run 3.</b> Gen jets of 100&ndash;300 GeV are matched (&Delta;R &lt; 0.35, any p<sub>T</sub>) to an
L1 jet with efficiency {f2(g(m1, '3.0-3.2', 'l1'), 3)} at 3.0&ndash;3.2, {f2(g(m1, '3.2-3.5', 'l1'), 3)} at 3.2&ndash;3.5,
{f2(g(m1, '3.5-4.0', 'l1'), 3)} at 3.5&ndash;4.0 and {f2(g(m1, '4.0-5.0', 'l1'), 3)} at 4&ndash;5 (offline no ID
{f2(g(m1, '3.0-4.0', 'off'), 3)}, HLT {f2(g(m1, '3.0-4.0', 'hlt'), 3)}, scouting {f2(g(m1, '3.0-4.0', 'sc'), 3)} in 3&ndash;4).
At 50&ndash;100 GeV: L1 {f2(g(m2, '3.0-3.2', 'l1'), 3)} at 3.0&ndash;3.2, {f2(g(m2, '3.0-4.0', 'l1'), 3)} in 3&ndash;4,
{f2(g(m2, '4.0-5.0', 'l1'), 3)} in 4&ndash;5. The Phase-2 L1 jets drop to 0.1&ndash;0.3 (100&ndash;300 GeV) at
3.1&ndash;3.4 in the same kind of plot.</li>
<li><b>The Run-3 L1 weak spot is 2.6&ndash;3.0 at low p<sub>T</sub>, not HF.</b> There, at the end of HE, the L1 jets are
low (median response {f2(cm('2.5-2.8', 'l1', 'pt'))} at 2.5&ndash;2.8, {f2(cm('2.8-3.0', 'l1', 'pt'))} at 2.8&ndash;3.0) and the matching of 50&ndash;100 GeV
gen jets falls to 0.65&ndash;0.69 at 2.65&ndash;2.95 ({f2(g(m2, '2.5-3.0', 'l1'), 3)} for 2.5&ndash;3.0, against
{f2(g(m1, '2.5-3.0', 'l1'), 3)} at 100&ndash;300 GeV); there are half as many L1 jets with p<sub>T</sub> &gt; 30 GeV as gen jets
({f2(g(occ, '2.5-3.0', 'l1'))} vs {f2(g(occ, '2.5-3.0', 'GenJet'))} per event and unit |&eta;|), and the L1 turn-on for p<sub>T</sub> &gt; 50 GeV against offline jets reaches 50% at {f2(thr[('forward', 50, 'L1')][0], 0)} GeV (HF: {f2(thr[('innerHF', 50, 'L1')][0], 0)} GeV).</li>
<li><b>Turn-ons against offline jets are sharp in HF.</b> L1 jet p<sub>T</sub> &gt; 50 / 100 / 200 GeV in 3&ndash;4 (offline
p<sub>T</sub> at 50% / plateau): {pl('innerHF', 50, 'L1')}, {pl('innerHF', 100, 'L1')}, {pl('innerHF', 200, 'L1')}; in
4&ndash;5: {pl('outerHF', 50, 'L1')}, {pl('outerHF', 100, 'L1')}. Phase-2 (3&ndash;4, 100 / 200 GeV): plateau 0.88 / 0.63
(seeded cone), 0.76 / 0.33 (calo).</li>
<li><b>In HF all levels see the same calorimeter.</b> The matched jets are made of HF hadronic PF candidates
(HF hadron fraction {f2(cm('3.2-3.5', 'off', 'hfh'))} offline, {f2(cm('3.2-3.5', 'hlt', 'hfh'))} HLT at 3.2&ndash;3.5),
no charged energy, and the median L1 response is {f2(cm('3.0-3.2', 'l1', 'pt'))} at 3.0&ndash;3.2, {f2(cm('3.2-3.5', 'l1', 'pt'))} at 3.2&ndash;3.5 and {f2(cm('3.5-4.0', 'l1', 'pt'))} at 3.5&ndash;4.0. The HLT
raw (and scouting, = the same uncorrected PF jets) response is high in HF ({f2(cm('3.2-3.5', 'hlt', 'raw'))}&ndash;{f2(cm('4.0-4.5', 'hlt', 'raw'))}),
the HLT JEC brings it to &asymp; 1.0; offline PUPPI raw {f2(cm('3.0-3.2', 'off', 'raw'))}&ndash;{f2(cm('3.5-4.0', 'off', 'raw'))}.</li>
<li><b>L1 rawEt / puEt cannot be used:</b> they are 0 for every L1 jet of the nano (also seedEt and towerIEta): the nano
L1 jets are the unpacked uGT inputs, with the calibrated p<sub>T</sub>, &eta;, &phi; only. There are no calorimeter trigger
primitives either, so the Phase-2 "L1 inputs" study cannot be repeated.</li>
</ul>"""))

    p2rows = [
        ["matching, gen 100&ndash;300 GeV, |&eta;| 3.1&ndash;3.4 (Phase-2 hole)",
         "L1 seeded cone 0.25&ndash;0.26, calo 0.19&ndash;0.26; offline / HLT 0.97&ndash;1.00",
         f"L1 {f2(g(m1, '3.0-3.2', 'l1'))} (3.0&ndash;3.2), {f2(g(m1, '3.2-3.5', 'l1'))} (3.2&ndash;3.5); offline no ID / HLT / "
         f"scouting &ge; {f2(min(x for x in [g(m1, '3.0-3.2', 'off'), g(m1, '3.0-3.2', 'hlt'), g(m1, '3.0-3.2', 'sc')] if x is not None) if g(m1, '3.0-3.2', 'off') is not None else None)}"],
        ["matching, gen 50&ndash;100 GeV, same region", "L1 &asymp; 0",
         f"L1 {f2(g(m2, '3.0-3.2', 'l1'))} (3.0&ndash;3.2), {f2(g(m2, '3.2-3.5', 'l1'))} (3.2&ndash;3.5)"],
        ["matching 3&ndash;4, gen 100&ndash;200 / 200&ndash;400 GeV (menu tools)",
         "offline 0.99 / 1.00, HLT 0.99 / 1.00, L1 SC 0.70 / 0.86, L1 calo 0.60 / 0.71",
         f"offline (tight ID) {f2(match[('innerHF', 'offline')][0])} / {f2(match[('innerHF', 'offline')][1])}, "
         f"HLT {f2(match[('innerHF', 'HLT')][0])} / {f2(match[('innerHF', 'HLT')][1])}, "
         f"scouting {f2(match[('innerHF', 'scouting')][0])} / {f2(match[('innerHF', 'scouting')][1])}, "
         f"L1 {f2(match[('innerHF', 'L1')][0])} / {f2(match[('innerHF', 'L1')][1])}"],
        ["L1 turn-on plateau vs offline, 3&ndash;4, thresholds 100 / 200 GeV",
         "seeded cone 0.88 / 0.63, calo 0.76 / 0.33",
         f"{f2(thr[('innerHF', 100, 'L1')][1], 3)} / {f2(thr[('innerHF', 200, 'L1')][1], 3)}"],
        ["L1 response (median), gen 100&ndash;300 GeV, ~3.1&ndash;3.4", "seeded cone 0.38&ndash;0.83",
         f"{f2(cm('3.0-3.2', 'l1', 'pt'))} (3.0&ndash;3.2), {f2(cm('3.2-3.5', 'l1', 'pt'))} (3.2&ndash;3.5)"],
        ["charged energy fraction of offline jets at ~3.1&ndash;3.4", "0.81&ndash;0.84 (tracker to |&eta;| 4)",
         f"{f2(cm('3.0-3.2', 'off', 'chf'))} (no tracks beyond 2.5)"],
        ["L1 inputs in the cone / gen p<sub>T</sub> at 3.1&ndash;3.3", "0.14&ndash;0.19 (energy missing: HGCAL dead material)",
         "not measurable (no trigger primitives in the nano)"],
    ]
    sec.append(("phase2", "Comparison with Phase 2", f"""<p class="kt-note">Phase-2 numbers from the
<a href="{PHASE2_PAGE}">Phase-2 page</a> (t&#773;t PU 200, Spring24 CMSSW_17_0_0_pre6 v2 L1+HLT nano with the offline tables;
L1 seeded-cone PUPPI and calo jets); Run 3 from this page. The Run-3 L1 jets are the Stage-2 calo-layer-2 jets.</p>"""
                + table(["quantity", "Phase 2", "Run 3"], p2rows)
                + """<p>In Run 3 there is no L1 jet hole at the HE&ndash;HF boundary: the L1 jet efficiency in HF is as high as
offline and HLT, with sharp turn-ons, and the L1 response in HF is &asymp; 1. Since the Run-3 offline / HLT jets have no
tracks beyond |&eta;| = 2.5 either, the Phase-2 hole is not a generic feature of calorimeter-only jets at |&eta;| &asymp; 3:
it matches the missing calorimeter energy in the Phase-2 L1 inputs at 3.1&ndash;3.3 (HGCAL&ndash;HF transition), which the
Phase-2 offline / HLT jets bridge with tracks up to |&eta;| = 4. The Run-3 L1 jets are weaker at 2.6&ndash;3.0 (end of HE,
low response, low p<sub>T</sub> only).</p>"""))

    sec.append(("scan", "Occupancy and matching vs |&eta;|", '<p class="kt-note">Top: jets with p<sub>T</sub> &gt; 30 GeV per '
                "event and unit |&eta;| (L1 jet &eta; is quantised to tower-pair positions, hence the spikes; scouting jets are "
                "uncorrected and not pileup-subtracted, hence the many pileup jets). Bottom: matching efficiency (&Delta;R &lt; 0.35, "
                "nearest jet, any p<sub>T</sub>, as in the Phase-2 plot) of gen jets vs gen |&eta;|; offline: tight ID (blue) and "
                "no ID (grey). Dashed: tracker edge (2.5) and HE&ndash;HF boundary (3.0). Script: "
                "<code>scripts/run3/jet_hf_transition_run3.py</code>.</p>"
                + table(["gen |&eta;|", "gen jets", "offline tight ID", "offline no ID", "HLT", "scouting", "L1"],
                        [[r.replace("-", "&ndash;"), f"{g(m1, r, 'n_gen'):,} / {g(m2, r, 'n_gen'):,}"]
                         + [f"{f2(g(m1, r, p), 3)} / {f2(g(m2, r, p), 3)}" for p in ("offT", "off", "hlt", "sc", "l1")]
                         for r in m1 if r != "4.5-5.0"])
                + '<p class="kt-note">Matching efficiency, gen p<sub>T</sub> 100&ndash;300 / 50&ndash;100 GeV. The offline tight ID '
                "loses jets at 2.9&ndash;3.1 (down to 0.74 / 0.65 at 2.95&ndash;3.0, no ID 0.98 / 0.88) and 3&ndash;11% of 50&ndash;100 GeV jets in HF; only 268 gen jets of 100&ndash;300 GeV "
                "are at 4&ndash;5 in t&#773;t.</p>"
                + grid([fig(vdir, p, c) for p, c in (
                    (f"{hf}/jet_hf_transition_TT_pt100to300.png", "gen jets 100&ndash;300 GeV"),
                    (f"{hf}/jet_hf_transition_TT_pt50to100.png", "gen jets 50&ndash;100 GeV")) if ex(p)])))

    body = ('<p class="kt-note">Menu tools, config <code>configs/R3nano/object_performance/r3_hf_jets.yaml</code> (the Run-3 '
            "analogue of the Phase-2 <code>OfflineJetMatching_*</code> / <code>OfflineRefJetTrigger_*</code> blocks): matching to gen "
            "jets (&Delta;R &lt; 0.3) vs gen p<sub>T</sub>, and L1 / HLT / scouting jets with p<sub>T</sub> &ge; 50 / 100 / 200 GeV "
            "(online p<sub>T</sub>) matched to the tight-ID offline jets of the region, vs offline p<sub>T</sub> (matching &times; "
            "threshold efficiency).</p>"
            + table(["matching, gen p<sub>T</sub> 100&ndash;200 / 200&ndash;400 / 50&ndash;100 GeV", "offline (tight ID)", "HLT",
                     "scouting", "L1"],
                    [[lab] + [" / ".join(f2(x) for x in match[(reg, t)]) for t in ("offline", "HLT", "scouting", "L1")]
                     for reg, lab in REGIONS])
            + table(["turn-on vs offline: p<sub>T</sub> at 50% (GeV) / plateau (2&times;thr to 2&times;thr + 100)", "threshold",
                     "L1", "HLT (corrected)", "scouting (uncorrected)"],
                    [[lab, str(t)] + [pl(reg, t, x) for x in ("L1", "HLT", "scouting")]
                     for reg, lab in REGIONS for t in (50, 100, 200)]))
    for reg, lab in REGIONS:
        figs = [fig(vdir, p, lab) for p in [f"{tu}/R3HFJetMatching_{reg}_-999_{v}.png"]
                + [f"{tu}/R3HFOffRefJetThresholds_{reg}_{t}_{v}.png" for t in (50, 100, 200)] if ex(p)]
        body += f"<h3>{lab}</h3>" + grid(figs)
    sec.append(("regions", "Matching and turn-ons by region", body))

    srows = []
    for reg, lab in REGIONS[1:]:
        for h, l1 in ((80, 60), (140, 90), (200, 120)):
            srows.append([lab, f"PFJetFwd{h} / L1_SingleJet{l1}_FWD2p5"]
                         + [f"{f2(seeds[(reg, h, k)][0], 0)} / {f2(seeds[(reg, h, k)][1], 3)}" for k in ("L1", "HLT", "both")])
    erows = [[b, f2((fp.get(b) or {}).get("x50"), 0), f2((fp.get(b) or {}).get("plateau_2thr_to_2thr+100"), 3),
              f"{(fp.get(b) or {}).get('n_plateau', 0):,}"] for b in fp]
    body = ("""<p class="kt-note">The 2026 GRun forward single-jet paths (CMSSW_16_1_2): HLT_PFJetFwd80 / 140 / 200 are
seeded by L1_SingleJet60 / 90 / 120_FWD2p5 (L1 jet p<sub>T</sub> &ge; 60 / 90 / 120 GeV, |&eta;| &gt; 2.5) and require a
calo jet (hltSingleCaloFwdJet50 / 110 / 170) and an hltAK4PFJetsCorrected jet above 80 / 140 / 200 GeV at 2.7 &lt; |&eta;|
&lt; 5 (the forward L1 seeds L1_SingleJet35 / 120_FWD3p0 and L1_SingleJet60er3p0to5p0 also exist in the menu; the lower
PFJetFwd40 / 60 are ZeroBias-seeded). Object level (menu tools, <code>R3HFOffRefJetFwd&lt;X&gt;_*</code> with the
<code>l1_seed</code> option): L1 seed leg, HLT PF leg (calo pre-filter not emulated) and both, vs the tight-ID offline jet of
the region. Event level: the 2026 L1 seed and HLT re-run bits vs the leading tight-ID offline jet at 3 &lt; |&eta;| &lt; 5
(an event can also fire on another jet).</p>"""
            + table(["region", "path / seed", "L1 seed leg: 50% / plateau", "HLT PF leg", "L1 seed &and; HLT"], srows)
            + table(["event level (bits)", "50% (GeV, 10 GeV window)", "efficiency at 2&times;thr to 2&times;thr + 100",
                     "events there"], erows))
    for reg, lab in REGIONS[1:3]:
        body += f"<h3>{lab}</h3>" + grid([fig(vdir, p, lab) for p in
                                          [f"{tu}/R3HFOffRefJetFwd{h}_{reg}_{h}_{v}.png" for h in (80, 140, 200)] if ex(p)])
    body += "<h3>3.0&ndash;5.0 and event level</h3>" + grid(
        [fig(vdir, p, "3.0&ndash;5.0") for p in [f"{tu}/R3HFOffRefJetFwd{h}_HF_{h}_{v}.png" for h in (80, 140, 200)] if ex(p)]
        + [fig(vdir, p, "event level: 2026 bits vs leading offline jet in 3&ndash;5")
           for p in [f"{hf}/jet_hf_fwdpaths_TT.png"] if ex(p)])
    sec.append(("seeds", "2026 forward-jet seeds and paths", body))

    crow = lambda r: [r.replace("-", "&ndash;")] + [  # noqa: E731
        " / ".join(f2(cm(r, p, k)) for k in ("chf", "nhf", "nemf", "hfh", "hfem")) for p in ("off", "hlt")] + [
        f"{f2(cm(r, 'off', 'raw'))} / {f2(cm(r, 'off', 'pt'))}", f"{f2(cm(r, 'hlt', 'raw'))} / {f2(cm(r, 'hlt', 'pt'))}",
        f2(cm(r, "sc", "pt")), f2(cm(r, "l1", "pt"))]
    sec.append(("composition", "What the jets are made of", '<p class="kt-note">Jets matched to gen jets (&Delta;R &lt; 0.3 '
                "offline / HLT / scouting, 0.35 L1), medians vs gen |&eta;| (markers shifted slightly in x per level): charged, "
                "non-HF neutral hadron and non-HF neutral EM energy fractions; HF hadronic and HF EM fractions; neutral constituents "
                "(offline: PUPPI jet neMultiplicity; HLT / scouting: neutral hadrons + photons + HF hadrons + HF EM); p<sub>T</sub> "
                "response: offline raw (rawFactor) and corrected, HLT raw and corrected, scouting (uncorrected), L1. The HLT table "
                "has no raw p<sub>T</sub>: its energy fractions are energies over the <i>corrected</i> energy, so their sum is "
                "raw / corrected and gives the HLT raw p<sub>T</sub> (the charged-EM energy is not in the table and is missed; "
                "negligible beyond the tracker). The HLT and scouting jets are the same PF jets (identical fractions; HLT raw = "
                "scouting).</p>"
                + table(["gen |&eta;|", "offline: charged / neutral had. / neutral EM / HF had. / HF EM", "HLT: same",
                         "offline raw / corr. response", "HLT raw / corr.", "scouting", "L1"],
                        [crow(r) for r in c1 if cm(r, "off", "pt") is not None])
                + '<p class="kt-note">Gen jets 100&ndash;300 GeV. The second plot: 50&ndash;100 GeV.</p>'
                + grid([fig(vdir, p, c) for p, c in (
                    (f"{hf}/jet_hf_composition_TT_pt100to300.png", "composition and response, gen jets 100&ndash;300 GeV"),
                    (f"{hf}/jet_hf_composition_TT_pt50to100.png", "composition and response, gen jets 50&ndash;100 GeV"))
                        if ex(p)])))

    sec.append(("inputs", "No trigger primitives in the Run-3 nano; L1 rawEt / puEt", f"""<p>The Phase-2 page checks how much
of the gen-jet energy reaches the L1 calorimeter inputs (HF trigger primitives and HGCAL towers). The Run-3 nano of this
production has no calorimeter towers or trigger primitives (only CaloMET), so this cannot be done here.</p>
<p>The substitute proposed for this study, the L1 jet energy before calibration (<code>L1Jet_rawEt</code>) and its pileup
subtraction (<code>L1Jet_puEt</code>), is not available either: <b>both are 0 for every L1 jet</b> (6.9M jets in t&#773;t,
1.8M in HH&rarr;bbWW, 6.0M in HH&rarr;bb&tau;&tau;), as are <code>seedEt</code>, <code>puDonutEt0&ndash;3</code>, <code>towerIEta</code> and <code>towerIPhi</code> (checked on the nano).
The nano L1 jets are the unpacked uGT inputs (the production runs <code>L1REPACK:uGT</code>), which carry the
calibrated p<sub>T</sub>, &eta; and &phi; but not the calo-layer-2 internals; these internals would need the full Stage-2 emulation (<code>L1REPACK:Full</code>
or the calo emulator) and its output in the nano. The only L1 handle is the calibrated p<sub>T</sub>: its median response
(composition plot, gen jets 100&ndash;300 GeV) is {f2(cm('3.0-3.2', 'l1', 'pt'))} at 3.0&ndash;3.2, {f2(cm('3.2-3.5', 'l1', 'pt'))} at 3.2&ndash;3.5, {f2(cm('3.5-4.0', 'l1', 'pt'))} at 3.5&ndash;4.0, and {f2(cm('2.5-2.8', 'l1', 'pt'))} / {f2(cm('2.8-3.0', 'l1', 'pt'))} at 2.5&ndash;2.8 / 2.8&ndash;3.0.</p>"""))

    sec.append(("caveats", "Caveats", """<ul>
<li>The per-gen-jet records (eta scan, composition, event-level bits) are read from the nano (the cache lacks the HF fractions)
by <code>scripts/run3/hf_jets_extract_run3.py</code>, file by file in the cache order; (run, lumi, event) agree with the cache
for all 1,032,903 events.</li>
<li>Offline jets: AK4 PUPPI with the Run-3 tight ID evaluated from the fractions (no <code>Jet_jetId</code> in this nano). The
tight ID is inefficient at 2.9&ndash;3.1; the no-ID curve shows the reconstruction alone.</li>
<li>Scouting jets: uncorrected, no pileup subtraction (hence the occupancy and the high response in HF); in MC the scouting
collections exist in every event (DST_PFScouting_ZeroBias).</li>
<li>HLT raw p<sub>T</sub> from the sum of the table's energy fractions (no electron / charged-EM fraction in the table).</li>
<li>The PFJetFwd object-level emulation omits the calo pre-filter and the |&eta;| &gt; 2.7 cut of the HLT PF filter (irrelevant
for the HF regions); the L1 seed leg is the matched L1 jet with p<sub>T</sub> &gt; X &minus; 0.1 GeV (= &ge; X on the 0.5 GeV
LSB; |&eta;| &gt; 2.5 is implied by the matching).</li>
<li>L1 saturation (2.2% of the t&#773;t events have an L1 jet at 1023.5 GeV, see the Run-3 index page) affects only high
p<sub>T</sub>.</li>
<li>Gen jets at 4&ndash;5 with p<sub>T</sub> &gt; 100 GeV are rare in t&#773;t (268), so the 4&ndash;5 numbers above 100 GeV have
large statistical errors.</li></ul>"""))

    toc = "".join(f'<li><a href="#{i}">{t}</a></li>' for i, t, _ in sec)
    body = "".join(f'<section id="{i}"><h2>{t}</h2>{b}</section>' for i, t, b in sec)
    now = datetime.datetime.now().astimezone().strftime("%Y-%m-%d %H:%M %Z")
    page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta name="color-scheme" content="light dark">
<title>Run-3 jets in HF</title>
<link rel="preconnect" href="https://fonts.googleapis.com">
<link href="https://fonts.googleapis.com/css2?family=Source+Sans+3:wght@400;600;700&display=swap" rel="stylesheet">
<style>{CSS}{EXTRA_CSS}</style></head><body>
<header class="top"><h1>Run-3 L1 jets at the HE&ndash;HF transition</h1>
<div class="intro"><p>Do the Run-3 L1 jets have the hole at |&eta;| &asymp; 3.1&ndash;3.4 seen for the
<a href="{PHASE2_PAGE}">Phase-2 L1 jets at the HGCAL&ndash;HF transition</a>? The same study on the Run-3 t&#773;t sample of the
<a href="index_run3.html">Run-3 offline vs L1 vs HLT object performance</a> page.
Click a plot for the full PNG with links; &larr;/&rarr; browse, Esc closes.</p></div></header>
<div class="layout">
<nav class="toc"><details open><summary>Contents</summary><ul>{toc}</ul></details></nav>
<main>{body}</main></div>
<footer><p>Last generated {now}. Plots: <code>{esc(op)}</code>. Reproduce (menu tools, branch <code>ar26_s16_run3</code>):
<code>condor_submit scripts/run3/hf_jets_run3.sub</code>, <code>python3 scripts/run3/hf_jets_extract_run3.py --merge</code>,
<code>python3 scripts/run3/jet_hf_transition_run3.py</code>; <code>object_performance
configs/R3nano/object_performance/r3_hf_jets.yaml --version {esc(v)}</code> (condor: <code>condor_submit
scripts/run3/plots_run3.sub joblist=scripts/run3/hf_jets_plots_jobs.txt</code>). Regenerate:
<code>nice python3 scripts/run3/make_hf_jets_page_run3.py</code></p></footer>
<div id="lb" role="dialog" aria-modal="true"><button class="x" aria-label="Close">&times;</button>
<button class="prev" aria-label="Previous">&lsaquo;</button><button class="next" aria-label="Next">&rsaquo;</button>
<div class="frame"><img alt=""></div><div class="cap"></div></div>
<script>{JS}</script>
</body></html>
"""
    page = page.replace("document.querySelector('nav.toc')", "document.querySelector('nav.toc details')")
    out = os.path.join(vdir, OUT_NAME)
    with open(out, "w") as f:
        f.write(page)
    nfig = page.count('<figure class="th"')
    print(f"wrote {out}: {nfig} plots")
    bad = []
    for m in re.finditer(r'(?:src|href|data-png)="([^"#:]+)"', page):
        p = urllib.parse.unquote(_html.unescape(m.group(1)))
        if not os.path.exists(os.path.join(os.path.dirname(out), p)):
            bad.append(p)
    print(f"link check: {len(bad)} broken" + (":" if bad else ""), *bad[:20], sep="\n  ")
    print(f"URL: {DEFAULT_URL}/{v}/{OUT_NAME}")


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--version", default=VERSION)
    ap.add_argument("--www", default=DEFAULT_WWW)
    build(ap.parse_args())


if __name__ == "__main__":
    main()
