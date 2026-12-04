# HLT in the menu tools

Entry point for the Phase-2 HLT part of the menu tools: what it can do, where it is documented, and the rate-table
features it added. Input: the L1+HLT nanos (`V50nano_170pre6HLT*`, Spring24 / CMSSW_17_0_0_pre6), which carry the L1
objects, the HLT objects, and the per-event L1 seed (`L1_p*_final`) and HLT path (`HLT_*`) decisions.

## Overview

| Task | Tool | Documentation |
|---|---|---|
| HLT objects (muons, e/γ, jets with JEC, taus, HT/MHT, b-tag working points) | `configs/V50nano/objects/hlt.yaml`, post-caching `menu_tools/caching/make_hlt_*.py` | [objects: HLT objects](objects.md#hlt-objects) |
| HLT object matching efficiency, turn-ons, resolution, scalings | `object_performance configs/V50nano/object_performance/hlt_*.yaml` | [object-performance](object-performance.md) |
| L1 × HLT object efficiency (HLT object and its L1 seed object both matched) | `l1_seed` block | [object-performance: `l1_seed`](object-performance.md#combined-l1-x-hlt-object-efficiency-l1_seed) |
| L1 seed / HLT path efficiency from the trigger bits | `path_efficiency` block | [object-performance: path efficiencies](object-performance.md#l1-seed-and-hlt-path-efficiencies) |
| HLT and L1 bit rate tables (with event counts and Garwood intervals) | `rate_table configs/V50nano/rate_table/hlt_bits_cfg.yml` | [rate_table: HLT objects and trigger bits](rate_table.md#scalings-hlt-objects-and-trigger-bits) |
| Per HLT path: L1, HLT and L1·HLT rate / efficiency | `hlt_paths configs/V50nano/rate_table/hlt_paths.yml` | [rate_table: HLT paths](rate_table.md#hlt-paths-l1-hlt-and-l1hlt) |
| L1 vs HLT MET / HT: rates vs online and offline-equivalent threshold, L1 AND HLT, rate vs efficiency with independent L1 and HLT thresholds | `scripts/hlt/plot_met_*.py`, `scripts/hlt/plot_ht_rate_vs_eff_2d.py` | [below](#l1-vs-hlt-met-and-ht) |
| **HLT path emulation**: HLT paths as rate-table seeds built from the nano objects, so thresholds and IDs can be changed | `scripts/hlt/` and the generated configs | below and [README_hlt_menu_generated](../configs/V50nano/rate_table/README_hlt_menu_generated.md) |

Conventions: quote HLT rates with their event count (one minimum-bias event of the 2M Spring24 sample = 15.5 Hz),
and show HLT efficiencies against HLT rates, L1 against L1.

## HLT path emulation

The HLT paths of the menu are written as ordinary rate-table seeds: one leg per HLT object requirement (an object id
holding all single-object cuts of the path's filters), the L1 seed as a bit leg, and the L1 matching / pair cuts as
`cross_masks`. Emulated seeds (`HLT_<path>_emu`) sit next to the stored decision (`HLT_<path>_bit`), so the closure is
part of every table.

**Hand-written example** (`configs/V50nano/objects/hlt_emu.yaml`, `rate_table/hlt_emu_menu_cfg.yml`):

```yaml
IsoMu24_emu:
  cross_masks:
    - leg1.deltaR(leg2) < 0.3                      # L3 muon matched to an object of the fired GT seed
  leg1: {obj: "hltMuonCand:IsoMu24:inclusive", threshold_cut: "pt >= 24"}
  leg2: {obj: "L1GTgmtTkMuon:pSingleTkMuon22:inclusive", threshold_cut: "pt >= 0"}
  leg3: {obj: "L1:default", threshold_cut: "leg3.pSingleTkMuon22_final"}
```

**Generated from the menu** (all paths). The chain is:

| Step | Script | Output |
|---|---|---|
| 1. Dump the HLT filters of every path (in `cmsenv` of the production release) | `scripts/hlt/dump_menu.py` | `scripts/hlt/menu_filters.json` (+ `.txt`) |
| 2. Dump the P2GT algorithm conditions (same release) | `scripts/hlt/dump_gt_menu.py` | `scripts/hlt/gt_menu.json` |
| 3. Convert (LCG environment) | `scripts/hlt/hlt_menu_to_yaml.py` | `configs/V50nano/objects/hlt_menu_generated.yaml`, `configs/V50nano/rate_table/hlt_menu_generated_menu_cfg.yml` |
| 4. Cache the extra objects, run the table | caching config `caching_170pre6_HLTv2mu_hltmenu.yaml`, `make_hlt_emu_ht.py`, `rate_table hlt_menu_generated_cfg.yml` | `outputs/<version>/rate_tables/` (with `*_masks.parquet`) |
| 5. Closure vs the bits | `scripts/hlt/hlt_menu_closure.py` | per-path counts bit / emu / both |

Closure on the 2M Spring24 minimum-bias events: 26 of the 29 generated paths agree with the bit in every event, 3
differ by one event; two paths cannot be generated from the v2 nano content. Details, approximations and commands:
[README_hlt_menu_generated](../configs/V50nano/rate_table/README_hlt_menu_generated.md). For another release or menu,
rerun steps 1–2 there and regenerate.

**Limitation:** the HLT L1-matching filters match to the trigger objects of the fired P2GT algorithm, which the nano
does not store; the emulation rebuilds them from `L1GTgmtTkMuon` with the algorithm's cuts (from `gt_menu.json`).

## L1 vs HLT MET and HT

Minimum-bias rate (Spring24, 2M events) against tt efficiency for the L1 and HLT MET / HT, alone and as L1 AND HLT. The
offline-equivalent thresholds use 90% scalings vs gen on the same tt events:
`object_performance configs/V50nano/object_performance/{met,ht}_l1_hlt_scalings.yaml --version V50nano_170pre6HLTv2offFull`.

| Script | Plot |
|---|---|
| `scripts/hlt/plot_met_rates_l1_hlt.py` | MET rate vs online and offline-equivalent threshold |
| `scripts/hlt/plot_met_rates_l1_and_hlt.py` | L1 AND HLT MET at the same offline-equivalent threshold |
| `scripts/hlt/plot_met_rate_vs_eff.py` | rate vs efficiency, common offline-equivalent threshold |
| `scripts/hlt/plot_met_rate_vs_eff_2d.py` | rate vs efficiency, L1 and HLT thresholds scanned independently (best pair at each rate) |
| `scripts/hlt/plot_ht_rate_vs_eff_2d.py [--gen-cuts 300] [--inverted]` | the same for HT (L1 seeded-cone HT, HLT HT of HLT_PFPuppiHT1070) |

Outputs: `outputs/V50nano_170pre6HLTv2mu/object_performance/rates/`. Results and the diagnosis of the large HLT
minimum-bias tails: hackathon repo, `results/hlt_met_ht/README.md`.

## Rate-table features added for HLT

- **`allow_missing_scalings: true`** (config) / `--allow-missing-scalings`: objects without a scaling file (HLT
  objects) use the online pT.
- **Bit records**: `HLT:default` and `L1:default` legs cut on a path / seed decision field
  (`leg1.IsoMu24_FromL1TkMuon`, `leg1.pSingleTkMuon22_final`).
- **`unique: false` on a leg**: by default the legs of a seed must be different objects; a leg with `unique: false`
  may share its object with another leg, e.g. two HLT muons matched to the same GT object.
- **Object ids from several files merge**: ids of the same object defined in more than one file of `objects/` are
  combined (before, the last file replaced the others); an id defined twice is taken from the later file. This
  lets a generated file add ids to an object defined by hand elsewhere.
- **`np` in cut strings**: numpy is available in object-id cuts, e.g. `{energy} / np.cosh({eta}) > 30` (E_T).
- **Leg numbers ≥ 10** work in `threshold_cut` and `cross_masks`.
- **`rho` fields are renamed `rho_` on load**: the `vector` library reads a field `rho` as the transverse momentum,
  so for objects with an event-density field (`hltEg*_rho`) `leg.pt` returned ρ. Use `{rho_}` in cuts.
- **Shared arrays**: ids without scalings of the same object are loaded once.
