"""Dump the conditions of every P2GT algorithm (L1 seed) of a Phase-2 GT menu to JSON, for hlt_menu_to_yaml.py.

Needs the CMSSW environment of the release the nano was produced with (not the LCG view). Run it outside any
directory that holds python files (python3 -I), e.g. for the v2 nano (CMSSW_17_0_0_pre6, menu step1_2024):
    cd /afs/cern.ch/work/a/alobanov/L1T/phase2/prodP2Nano/v2/CMSSW_17_0_0_pre6/src && cmsenv && cd -
    python3 -I scripts/hlt/dump_gt_menu.py scripts/hlt/gt_menu.json \
        [--menu L1Trigger.Configuration.Phase2GTMenus.SeedDefinitions.step1_2024.l1tGTMenu_cff]

Output: {"menu": <cff>, "scales": {...LSBs...}, "algos": {<algo path>: [{"label", "type", <parameters>}, ...]}},
one entry per condition filter of the algo path (cms.Path p<name>), in path order. Lookup tables and the per-filter
copy of the scales are dropped; InputTags are written as "label:instance". The GT thresholds in the files are the
offline-scaled ones already converted to online pT (get_object_thrs), i.e. what the emulator cuts on.
"""
import argparse
import json
import sys

import FWCore.ParameterSet.Config as cms

SKIP = {"scales", "cos_phi_lut", "cosh_eta_lut", "cosh_eta_lut2", "mightGet", "sanity_checks", "inv_mass_checks"}


def plain(p):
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


class Collect:
    def __init__(self):
        self.mods = []

    def enter(self, v):
        if isinstance(v, cms.EDFilter) and v not in self.mods:
            self.mods.append(v)

    def leave(self, v):
        pass


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("out")
    ap.add_argument("--menu", default="L1Trigger.Configuration.Phase2GTMenus.SeedDefinitions.step1_2024.l1tGTMenu_cff")
    args = ap.parse_args()
    process = cms.Process("DUMPGT")
    process.load(args.menu)
    out = {"menu": args.menu, "scales": None, "algos": {}}
    for name in sorted(process.paths_()):
        c = Collect()
        process.paths_()[name].visit(c)
        out["algos"][name] = []
        for m in c.mods:
            if out["scales"] is None and "scales" in m.parameterNames_():
                out["scales"] = plain(m.scales)
            out["algos"][name].append({"label": m.label_(), "type": m.type_(),
                                       **{k: plain(getattr(m, k)) for k in m.parameterNames_() if k not in SKIP}})
    with open(args.out, "w") as f:
        json.dump(out, f, indent=1)
    print(f"{len(out['algos'])} algorithms of {args.menu} -> {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
