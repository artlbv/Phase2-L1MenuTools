#!/usr/bin/env python3
"""Event-by-event closure of the generated HLT seeds: HLT_<path>_emu against HLT_<path>_bit.

Reads the seed masks dumped by the rate table (outputs/<version>/rate_tables/<table>_<version>_masks.parquet, one bool
per seed and event), counts per path the events of the bit, of the emulation and of both, and compares with the
standalone emulation (results/hlt_path_emulation/closure.csv of the hackathon repo, sample mb) if given.

    python3 scripts/hlt/hlt_menu_closure.py outputs/V50nano_170pre6HLTv2mu/rate_tables/hlt_menu_generated_V50nano_170pre6HLTv2mu_masks.parquet \
        --standalone <hackathon repo>/results/hlt_path_emulation/closure.csv --out <csv>
"""
import argparse
import csv

import awkward as ak
import numpy as np


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("masks")
    ap.add_argument("--standalone", default=None, help="closure.csv of the standalone emulation (sample mb rows)")
    ap.add_argument("--out", default=None, help="csv with the per-path counts")
    ap.add_argument("--events", type=int, default=0, help="print the run indices of up to N disagreeing events")
    args = ap.parse_args()

    m = ak.from_parquet(args.masks)
    ref = {}
    if args.standalone:
        for r in csv.DictReader(open(args.standalone)):
            if r.get("sample") == "mb":
                ref[r["path"]] = r
    rows = []
    paths = sorted({f[: -len("_bit")] for f in m.fields if f.endswith("_bit")})
    for p in paths:
        b = ak.to_numpy(m[p + "_bit"]).astype(bool)
        row = dict(path=p, n_events=len(b), bit=int(b.sum()))
        if p + "_emu" in m.fields:
            e = ak.to_numpy(m[p + "_emu"]).astype(bool)
            row.update(emu=int(e.sum()), both=int((b & e).sum()), bit_only=int((b & ~e).sum()),
                       emu_only=int((e & ~b).sum()))
            if args.events and (row["bit_only"] or row["emu_only"]):
                row["events_bit_only"] = " ".join(map(str, np.nonzero(b & ~e)[0][: args.events]))
                row["events_emu_only"] = " ".join(map(str, np.nonzero(e & ~b)[0][: args.events]))
        else:
            row.update(emu="", both="", bit_only="", emu_only="")
        r = ref.get(p)
        if r:
            row.update(standalone_bit=r.get("bit", ""), standalone_emu=r.get("emu", r.get("emulated", "")),
                       standalone_both=r.get("both", ""))
        rows.append(row)

    cols = ["path", "bit", "emu", "both", "bit_only", "emu_only", "standalone_bit", "standalone_emu",
            "standalone_both"]
    w = max(len(r["path"]) for r in rows)
    print(f"{'path':{w}s} " + " ".join(f"{c:>8s}" for c in cols[1:6]) + "   standalone bit/emu/both")
    for r in rows:
        st = "/".join(str(r.get(k, "")) for k in cols[6:]) if "standalone_bit" in r else ""
        flag = "" if r["emu"] == "" or (r["bit_only"] == 0 and r["emu_only"] == 0) else "  <-- differs"
        print(f"{r['path']:{w}s} " + " ".join(f"{str(r.get(c, '')):>8s}" for c in cols[1:6]) + f"   {st}{flag}")
        for k in ("events_bit_only", "events_emu_only"):
            if r.get(k):
                print(f"    {k}: {r[k]}")
    print(f"events: {rows[0]['n_events']}")
    if args.out:
        with open(args.out, "w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=cols + ["n_events"], extrasaction="ignore")
            wr.writeheader()
            wr.writerows(rows)


if __name__ == "__main__":
    main()
