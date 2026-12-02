"""Dump the filter chain of every HLT_75e33 path of the v2 nano production (CMSSW_17_0_0_pre6), in path order.

Needs the CMSSW environment of the production release (not the LCG view):
    cd /afs/cern.ch/work/a/alobanov/L1T/phase2/prodP2Nano/v2/CMSSW_17_0_0_pre6/src && cmsenv && cd -
    python3 scripts/hlt/dump_menu.py scripts/hlt/menu_filters.json > scripts/hlt/menu_filters.txt

For each path: every EDFilter in execution order with its C++ type and its parameters (long LUT-like vectors and
the GT scales are dropped). hlt_menu_to_yaml.py turns this dump into menu-tools YAML (the standalone emulation of the hackathon repo,
projects/hlt-path-emulation/hltemu.py, was written from the same dump).
"""
import FWCore.ParameterSet.Config as cms

process = cms.Process("DUMP")
process.load("HLTrigger.Configuration.HLT_75e33_cff")

SKIP = {"saveTags", "mightGet", "scales", "cos_phi_lut", "cosh_eta_lut", "cosh_eta_lut2", "primVertTag",
        "l1GTAlgoBlockTag", "sanity_checks", "inv_mass_checks"}


class Collect:
    def __init__(self):
        self.mods = []

    def enter(self, v):
        if isinstance(v, (cms.EDFilter, cms.EDProducer)) and v not in self.mods:
            self.mods.append(v)

    def leave(self, v):
        pass


def short(p, depth=0):
    """Compact one-line rendering of a parameter."""
    if isinstance(p, cms.PSet):
        items = [f"{k}={short(getattr(p, k), depth + 1)}" for k in p.parameterNames_() if k not in SKIP]
        return "{" + ", ".join(items) + "}"
    if isinstance(p, cms.VPSet):
        return "[" + ", ".join(short(x, depth + 1) for x in p) + "]"
    v = p.value() if hasattr(p, "value") else p
    if isinstance(v, (list, tuple)) and len(v) > 12:
        return f"<{len(v)} values>"
    if isinstance(p, cms.InputTag):
        return p.configValue()
    if isinstance(p, cms.VInputTag):
        return "[" + ",".join(x.configValue() if hasattr(x, "configValue") else str(x) for x in v) + "]"
    return repr(v)


def plain(p):
    """JSON-able value of a parameter (InputTags as 'label:instance')."""
    if isinstance(p, cms.PSet):
        return {k: plain(getattr(p, k)) for k in p.parameterNames_() if k not in SKIP}
    if isinstance(p, cms.VPSet):
        return [plain(x) for x in p]
    if isinstance(p, cms.InputTag):
        return p.configValue()
    if isinstance(p, cms.VInputTag):
        return [x.configValue() if hasattr(x, "configValue") else str(x) for x in p.value()]
    v = p.value() if hasattr(p, "value") else p
    return list(v) if isinstance(v, (list, tuple)) else v


import json, sys
paths = sorted(n for n in process.paths_() if n.startswith("HLT_"))
out = {}
for name in paths:
    c = Collect()
    getattr(process, name).visit(c)
    print(f"#### {name}")
    out[name] = []
    for m in c.mods:
        if not isinstance(m, cms.EDFilter):
            continue
        pars = ", ".join(f"{k}={short(getattr(m, k))}" for k in m.parameterNames_() if k not in SKIP)
        print(f"  {m.label_()} [{m.type_()}]: {pars}")
        out[name].append({"label": m.label_(), "type": m.type_(),
                          **{k: plain(getattr(m, k)) for k in m.parameterNames_() if k not in SKIP}})
    print()
if len(sys.argv) > 1:                       # optional: JSON copy of the chains for hltemu.py
    with open(sys.argv[1], "w") as f:
        json.dump(out, f, indent=1)
