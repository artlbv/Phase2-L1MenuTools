# HLT paths in the rate table, generated from the HLT menu

The 31 re-run paths of the Phase-2 HLT menu `HLT_75e33` (CMSSW_17_0_0_pre6) as rate-table seeds, written by a converter
from the menu's own filter parameters (no cut is typed by hand). Each path is a seed `HLT_<path>_emu`, evaluated from the
nano objects like an L1 seed, next to `HLT_<path>_bit`, the decision stored in the nano. Thresholds can be edited in the
YAML and the rate of the modified path read from minimum bias.

## Files

| file | content |
|---|---|
| `scripts/hlt/dump_menu.py` | dumps every filter of every `HLT_75e33` path with its parameters (needs `cmsenv` of CMSSW_17_0_0_pre6) |
| `scripts/hlt/menu_filters.json`, `.txt` | that dump (json for the converter, txt to read) |
| `scripts/hlt/dump_gt_menu.py` | dumps the conditions of every P2GT algorithm of the L1 menu (`step1_2024`, same release; `python3 -I`) |
| `scripts/hlt/gt_menu.json` | that dump: the converter takes the GT tkMuon leg cuts (eta, quality, regional pT thresholds, PV dz, pair dz / dR) of the L1 seeds the HLT muon filters match to from it |
| `scripts/hlt/hlt_menu_to_yaml.py` | the converter: `menu_filters.json` -> the two YAML files below |
| `scripts/hlt/*_200p2.*`, `*_200p2*.y*ml` | the same for the CMSSW_20_0_0_patch2 (Fall26) menu (section below) |
| `configs/V50nano/objects/hlt_menu_generated.yaml` | object ids: one per (path, HLT leg), all single-candidate cuts of that leg's filter chain; GT-object ids (P2GT algo legs) |
| `configs/V50nano/rate_table/hlt_menu_generated_menu_cfg.yml` | the seeds: `HLT_<path>_emu`, `HLT_<path>_bit` |
| `configs/V50nano/rate_table/hlt_menu_generated_cfg.yml` | rate-table run config (v2 minimum bias, `V50nano_170pre6HLTv2mu`) |
| `configs/V50nano/cache_objects/caching_170pre6_HLTv2mu_hltmenu.yaml` | caching of the extra objects (e/gamma candidates, jets, MET/MHT, HPS taus, hltMuon dZ, L1GTPV, L1tkPhoton, L1GTtkPhoton) |
| `scripts/condor/caching_170pre6HLTv2mu_hltmenu_minbias.sub` | chunked caching on HTCondor (140 jobs of 15 files) |
| `menu_tools/caching/make_hlt_emu_ht.py` | event record `hltPuppiHTemu`: the HT of the HLT HT filters (not in the nano) |
| `scripts/condor/rate_table_hlt_menu_generated.sub` | the rate table on HTCondor (1 core, 12 GB) |
| `scripts/hlt/hlt_menu_closure.py` | event-by-event closure from the dumped seed masks |
| `menu_tools/rate_table/tests/test_hlt_menu_generated.py` | unit tests of the menu-tools additions and of the converter logic |

The standalone emulation that serves as reference (`hltemu.py`, plain python on the nano, not the menu tools) is in the
hackathon repo, `projects/hlt-path-emulation/`; its report is `results/hlt_path_emulation/README.md` there.

## Regenerate, cache, run

```bash
source ../../env.sh; export PYTHONPATH=$PWD:$PYTHONPATH          # from this worktree
HX=/eos/home-a/alobanov/SWAN_projects/L1TML/topo-hackathon-2026
# 1. YAML from the menu dump (seconds)
python3 scripts/hlt/hlt_menu_to_yaml.py                  # reads scripts/hlt/menu_filters.json
# 2. cache the extra objects (once): 140 condor jobs of ~1 min, then merge (~3 min) and the HT record (~15 s)
export _myschedd_POOL=eossubmit _condor_CONDOR_HOST="tweetybird04.cern.ch, tweetybird03.cern.ch"
condor_submit scripts/condor/caching_170pre6HLTv2mu_hltmenu_minbias.sub          # (first=0 last=0 for a test chunk)
python3 menu_tools/caching/merge_chunks.py configs/V50nano/cache_objects/caching_170pre6_HLTv2mu_hltmenu.yaml --files-per-job 15 --samples MinBias
python3 menu_tools/caching/make_hlt_emu_ht.py --version V50nano_170pre6HLTv2mu --sample MinBias
# 3. rate table on the 2M minimum-bias events (condor: ~10 GB memory; the unseeded e/gamma candidates are ~3 GB)
condor_submit scripts/condor/rate_table_hlt_menu_generated.sub
#    or locally: rate_table configs/V50nano/rate_table/hlt_menu_generated_cfg.yml --version V50nano_170pre6HLTv2mu
# 4. event-level closure emu vs bit, next to the standalone emulation
python3 scripts/hlt/hlt_menu_closure.py outputs/V50nano_170pre6HLTv2mu/rate_tables/hlt_menu_generated_V50nano_170pre6HLTv2mu_masks.parquet \
    --standalone $HX/results/hlt_path_emulation/closure.csv
```

## How a path becomes a seed

Every counting filter of a path is a requirement "at least N candidates pass all cuts of the filters it reads from"
(its `candTag` / `inputTag` chain), exactly as in the HLT. The converter

1. drops requirements implied by another one (its filters a subset, N not larger): for a linear e/gamma chain only the
   last filter is left;
2. turns each remaining requirement into N legs of one object id; legs of the same object id are distinct candidates
   (menu-tools convention). Requirements with the same cuts apart from the pT threshold are merged into one id with
   distinct legs (Mu37_Mu27: one leg above 37, one above 27; quad jets: 75 / 60 / 45 / 40);
3. keeps other requirements independent (their own id, so no distinctness): e.g. Diphoton30_23 is ">= 1 candidate with
   E_T > 30 (no ID)" AND ">= 2 candidates with E_T > 23 passing the ID", as in the menu;
4. puts the pT / E_T cut in the leg's `threshold_cut` and every other cut in the object id, each with the filter label as
   a comment. e/gamma E_T cuts with different barrel / endcap values use `ak.where(abs(legN.eta) < 1.479, ...)`
   (Photon108EB: barrel only);
5. adds the L1 requirement: `PathStatusFilter` / `HLTP2GTTauFilter` = a leg on the `L1` bit record (OR of the seeds;
   the nano stores `a and b` as one bit). L3 muons are matched (dR < 0.3, cross mask) to the objects of the fired P2GT
   algo, rebuilt from `L1GTgmtTkMuon` with the algo's leg cuts (ids `L1GTgmtTkMuon:<algo>_leg<k>`: region-wise
   `pt * 32 > floor(thr * 32)`, |eta|, quality mask). For a double-muon algo each L3 leg gets its own pair of GT legs
   with the pair conditions (|dz| <= 1 cm, dR > 0) as cross masks, so an L3 muon is matched to any object of any valid
   pair; GT legs carry `unique: false` (two L3 muons may match the same L1 object);
6. writes pair filters as cross masks: `HLT2MuonMuonDZ` (dR, |dz| with `hltMuon_dZ` / `nPixelHits` joined to the
   `hltMuonCand` leg by index), `HLT2PFJetPFJet` (|delta eta|); event-level filters as one-entry legs: MET
   (`hltPFPuppiMET.pt`), MHT (`hltPFPuppiHT.mhtPt`), HT (`hltPuppiHTemu.ht` / `.htQuad`).

Variable definitions are those of the C++ filters (checked in the standalone study): e/gamma `var <= A + B*E + C*E^2`
with E = SC energy or E_T = `scEnergy / cosh(eta)` per |eta| region of the candidate, no rho correction in this menu;
muon calo isolation `iso / (energy / cosh(eta)) <= thrOverE`; corrected jet pT = `pt * jecFactor`; HPS-tau DeepTau WP
piecewise linear in pT; ParT on raw jets.

**Editing.** Change a threshold in the seed (e.g. `leg1.pt >= 24` -> `27` in `HLT_IsoMu24_FromL1TkMuon_emu`) or a cut in
the id, rerun step 3 and read the rate of the modified path. For a variant next to the original, copy the seed (and the
id) under a new name. Regenerating overwrites both files.

## Closure on the v2 minimum bias (1,998,400 events)

Counts of events: `bit` = stored decision, `emu` = generated seed, `both`. Standalone = `hltemu.py` (hackathon repo,
`results/hlt_path_emulation/closure.csv`). Rate: 15.5 Hz per event (31,038 kHz / 1,998,400); quote the counts with Garwood
intervals (the rate table's `rateLo68` / `rateHi68`).

| path | bit | emu | both | standalone bit / emu / both |
|---|---|---|---|---|
| AK4PFPuppiJet520 | 5 | 5 | 5 | 5 / 5 / 5 |
| Diphoton30_23_IsoCaloId_L1Seeded | 22 | 22 | 22 | 22 / 22 / 22 |
| Diphoton30_23_IsoCaloId_Unseeded | 20 | 20 | 20 | 20 / 20 / 20 |
| DoubleEle23_12_Iso_L1Seeded | 21 | 21 | 21 | 21 / 21 / 21 |
| DoubleEle25_CaloIdL_PMS2_L1Seeded | 4 | 4 | 4 | 4 / 4 / 4 |
| DoubleEle25_CaloIdL_PMS2_Unseeded | 6 | 6 | 6 | 6 / 6 / 6 |
| DoubleMediumChargedIsoPFTauHPS40_eta2p1 | 16 | not generated | - | 16 / - / - |
| DoubleMediumDeepTauPFTauHPS35_eta2p1 | 66 | 65 | 65 | 66 / 65 / 65 |
| DoubleMediumPFPuppiParTTauh30_eta2p1 | 11 | 11 | 11 | 11 / 11 / 11 |
| DoublePFPuppiJets128_DoublePFPuppiBTagDeepCSV_2p4 | 12 | not generated | - | 12 / - / - |
| DoublePFPuppiJets128_DoublePFPuppiBTagDeepFlavour_2p4 | 0 | 0 | 0 | 0 / 0 / 0 |
| Ele115_NonIso_L1Seeded | 8 | 8 | 8 | 8 / 8 / 8 |
| Ele26_WP70_L1Seeded | 101 | 101 | 101 | 101 / 101 / 101 |
| Ele26_WP70_Unseeded | 110 | 110 | 110 | 110 / 110 / 110 |
| Ele30_WPTight_L1Seeded_LooseDeepTauPFTauHPS30_eta2p1_CrossL1 | 24 | 24 | 24 | 24 / 24 / 24 |
| Ele32_WPTight_L1Seeded | 100 | 100 | 100 | 100 / 100 / 100 |
| Ele32_WPTight_Unseeded | 108 | 108 | 108 | 108 / 108 / 108 |
| IsoMu20_eta2p1_LooseDeepTauPFTauHPS27_eta2p1_CrossL1 | 3 | 3 | 3 | 3 / 3 / 3 |
| IsoMu24_FromL1TkMuon | 50 | 50 | 50 | 50 / 50 / 50 |
| Mu17_TrkIsoVVL_Mu8_TrkIsoVVL_DZ_FromL1TkMuon | 13 | 13 | 13 | 13 / 13 / 13 |
| Mu37_Mu27_FromL1TkMuon | 0 | 0 | 0 | 0 / 0 / 0 |
| Mu50_FromL1TkMuon | 15 | 15 | 15 | 15 / 15 / 15 |
| PFHT200PT30_QuadPFPuppiJet_70_40_30_30_TriplePFPuppiBTagDeepFlavour_2p4 | 3 | 2 | 2 | 3 / 2 / 2 |
| PFHT330PT30_QuadPFPuppiJet_75_60_45_40_TriplePFPuppiBTagDeepFlavour_2p4 | 4 | 4 | 3 | 4 / 4 / 3 |
| PFPuppiHT1070 | 3 | 3 | 3 | 3 / 3 / 3 |
| PFPuppiMETTypeOne140_PFPuppiMHT140 | 134 | 134 | 134 | 134 / 134 / 134 |
| Photon108EB_TightID_TightIso_L1Seeded | 8 | 8 | 8 | 8 / 8 / 8 |
| Photon108EB_TightID_TightIso_Unseeded | 8 | 8 | 8 | 8 / 8 / 8 |
| Photon187_L1Seeded | 11 | 11 | 11 | 11 / 11 / 11 |
| Photon187_Unseeded | 11 | 11 | 11 | 11 / 11 / 11 |
| TriMu_10_5_5_DZ_FromL1TkMuon | 0 | 0 | 0 | 0 / 0 / 0 |

- **Event by event identical to the standalone emulation for all 29 generated paths** (the `emu` masks compared with
  the per-event table of `hltemu.py`, events aligned by file and entry: 0 differing events in every path), so the
  closure is that of the reference: 26 paths reproduce the bit in every event; DeepTau35 misses one bit event (a tau
  at the WP within the 7-bit storage of the DeepTau score); the two quad-jet b-tag paths differ by 1 / 2 events (the
  nano DeepFlavour is not the path's own b-tag instance).
- Also checked on 6,000 tt and 6,000 DY events (first 6 files each, cached to a scratch area): generated seeds and
  `hltemu.py` agree in every event for all 29 paths (tt: e.g. IsoMu24 832, Ele32 L1Seeded 631, Mu17_Mu8_DZ 118, TriMu 45
  events; DY: Mu37_Mu27 565, DoubleEle23_12 730).
- CPU time: ~4 min on one core for 60 seeds and 2M events, plus loading the caches (condor, `scripts/condor/rate_table_hlt_menu_generated.sub`).
- Per-path CSV: `outputs/V50nano_170pre6HLTv2mu/rate_tables/hlt_menu_generated_closure_mb.csv`.

## Approximate and not generated

| path | status | reason |
|---|---|---|
| DoubleMediumChargedIsoPFTauHPS40_eta2p1 | not generated (bit seed only) | HPS medium charged-isolation discriminator not in the nano |
| DoublePFPuppiJets128_DoublePFPuppiBTagDeepCSV_2p4 | not generated (bit seed only) | DeepCSV probb is 0 for every jet in the v2 nano |
| PFHT200PT30 / PFHT330PT30 quad-jet triple b tag, DoublePFPuppiJets128 DeepFlavour | approximate | the nano DeepFlavour is the raw-jet instance; the paths run `hltPfDeepFlavourJetTagsModEta2p4` on corrected jets (72-94% agreement in signal, standalone README) |
| DoubleMediumDeepTauPFTauHPS35, Ele30_..._LooseDeepTauPFTauHPS30, IsoMu20_..._LooseDeepTauPFTauHPS27 | exact for the unmodified path | HPS taus are stored only where a tau path ran the HPS step: a loosened L1 seed or lepton leg is not reachable; track-finding discriminator assumed true |
| Mu17_TrkIsoVVL_Mu8_TrkIsoVVL_DZ, TriMu_10_5_5_DZ | approximate | muon vz from `hltMuon_dZ` (candidate vz not stored); TriMu: the GT triplet filters (3 pairs of algo objects with |dz| <= 1 cm / dR > 0) are one shared triplet with all three pairs passing, and the three L3 legs match to its objects |
| Photon187 (both) | approximate | `L1TTkEmFilter` reads Layer-1 TkEm, the nano has Layer-2 `L1tkPhoton`; the iso eta bins exclude |eta| = 0 / 1.479 exactly (not applied) |
| all | storage precision | nano floats have a 12-bit mantissa (taggers 7-10 bits): values at a cut can round across it (standalone README section 4) |

Filters not checkable and assumed to pass: L3 muon `minMuonStations 1` (not stored), HPS track finding. The
`HLT2L1P2GTCandL1P2GTCandDZ` filters of the double-muon paths are implied by the algo and written as comments.

## CMSSW_20_0_0_patch2 (Fall26) menu

The same chain on the release of the Fall26 test nano (`production/p2nano_fall26/` of the hackathon repo).

- **GT menu: `step1_2024`, as in 17_0.** The production config is the cmsDriver output of `-s ...,L1P2GT,...` without a
  menu argument; `ConfigBuilder.prepare_L1P2GT` then loads `Phase2GTMenus.step1_2024`, i.e.
  `SeedDefinitions.step1_2024.l1tGTMenu_cff` (`p2nano_prod.py` loads exactly that cff). The `step1_2024` seed files
  and `L1Trigger/Phase2L1GT/python` are identical in the two releases; `gt_menu_200p2.json` is byte-identical to
  `gt_menu.json` (41 algos, same scales).
- **HLT menu: 30 `HLT_*` paths** (17_0: 31). Removed: `DoubleMediumPFPuppiParTTauh30_eta2p1`. The filter chains and
  every filter parameter of the other 30 paths are identical (the dump differs only by the removed path); so the
  generated ids and seeds are those of 17_0 minus the ParT path (28 emulated, 2 not generated as in 17_0; the 60 nano
  HLT bits also hold the `_pHLT` copies). The DeepCSV tagger is still 0 for every jet in the Fall26 nano. The Fall26
  test nano has no `hltMuonCand_vz` / `nPixelHits` yet (added for the next production), so the dz paths stay approximate.

```bash
# dumps (cmsenv of CMSSW_20_0_0_patch2, from a directory without python files)
python3 -I scripts/hlt/dump_menu.py scripts/hlt/menu_filters_200p2.json > scripts/hlt/menu_filters_200p2.txt
python3 -I scripts/hlt/dump_gt_menu.py scripts/hlt/gt_menu_200p2.json
# YAML (LCG env); --release / --version / --run-cfg only change the header comments
python3 scripts/hlt/hlt_menu_to_yaml.py scripts/hlt/menu_filters_200p2.json --gt-menu scripts/hlt/gt_menu_200p2.json \
    --objects-out configs/V50nano/objects/hlt_menu_generated_200p2.yaml \
    --menu-out configs/V50nano/rate_table/hlt_menu_generated_200p2_menu_cfg.yml \
    --release CMSSW_20_0_0_patch2 --version V50nano_200p2HLTv2testmenu --run-cfg configs/V50nano/rate_table/hlt_menu_generated_200p2_cfg.yml
# cache (EOS submit pool): 20 jobs of 5 files, then merge and the HT record
condor_submit scripts/condor/caching_200p2HLTv2testmenu.sub
python3 menu_tools/caching/merge_chunks.py configs/V50nano/cache_objects/caching_200p2_HLTv2test_hltmenu.yaml --files-per-job 5
python3 menu_tools/caching/make_hlt_emu_ht.py --version V50nano_200p2HLTv2testmenu --sample DYLL_M50   # and TT
# seed masks (condor; TT ~10 GB, ~10 min), then the closure per sample
condor_submit scripts/condor/rate_table_hlt_menu_generated_200p2.sub
python3 scripts/hlt/hlt_menu_closure.py outputs/V50nano_200p2HLTv2testmenu/rate_tables/hlt_menu_generated_200p2_V50nano_200p2HLTv2testmenu_TT_masks.parquet \
    --out outputs/V50nano_200p2HLTv2testmenu/rate_tables/hlt_menu_generated_200p2_closure_tt.csv
```

Version `V50nano_200p2HLTv2testmenu`: `V50nano_200p2HLTv2test` has `hltPFPuppiHT` with `pt` only (the MHT seed needs
`mhtPt`), so the new objects (e/gamma candidates, MET, MHT, `hltMuonCand`, `L1GTgmtTkMuon`, `L1GTPV`) are cached under
a new version and `HLT`, `L1`, `hltMuon`, `hltAK4PuppiJet`, `hltHpsPFTau`, `L1tkPhoton` are symlinks to the
`V50nano_200p2HLTv2test` parquet (same files, same sorted order; `hltMuon` / `hltMuonCand` multiplicities agree in
every event).

The ids of `hlt_menu_generated_200p2.yaml` have the same names and cuts as those of `hlt_menu_generated.yaml` (both files
are read for V50nano; the merge keeps one copy).

**Closure sanity check** (5 files of the Fall26 test nano, cached to a scratch area with the objects of
`caching_170pre6_HLTv2mu_hltmenu.yaml` + `hltMuonCand`, `L1GTgmtTkMuon`, `HLT`, `L1`, and `make_hlt_emu_ht.py`):
bit = emu in every event for all 28 generated paths except the DeepFlavour b-tag paths (the known approximation).

| sample | events | exact paths (bit = emu = both) | b-tag paths bit / emu / both |
|---|---|---|---|
| DY (`p2nano_00*`, 3 files) | 3,000 | 28 / 28 (e.g. IsoMu24 649, Ele32 L1Seeded 448, Mu17_Mu8_DZ 428, Mu37_Mu27 282, DeepTau35 116) | all 0 |
| tt (`p2nano_03*`, 2 files) | 2,000 | 25 / 25 (e.g. IsoMu24 281, Ele32 200, Mu50 169, MET140 87, HT1070 14, TriMu 13) | DoubleJets128 DeepFlavour 2 / 1 / 1; PFHT200 quad 67 / 65 / 58; PFHT330 quad 107 / 97 / 90 |

**Full closure on the Fall26 test nano** (50 DY + 50 tt files, 50,000 events each; CSVs
`outputs/V50nano_200p2HLTv2testmenu/rate_tables/hlt_menu_generated_200p2_closure_{dy,tt}.csv`). bit / emu / both, and the
events where they differ:

| path | DY | tt | differences |
|---|---|---|---|
| AK4PFPuppiJet520 | 4 / 4 / 4 | 220 / 219 / 219 | tt 1 bit-only: corrected pT `pt * jecFactor` = 519.96 |
| Diphoton30_23 L1Seeded / Unseeded | 4179 / 4243 (exact) | 685 / 651 (exact) | |
| DoubleEle23_12_Iso_L1Seeded | 5984 / 5985 / 5984 | 978 (exact) | DY 1 emu-only: `gsfTrackIso` = 3.5 at `<= 3.5` |
| DoubleEle25_CaloIdL_PMS2 L1Seeded / Unseeded | 4723 / 4755 (exact) | 696 / 742 (exact) | |
| DoubleMediumDeepTauPFTauHPS35 | 1966 (exact) | 2178 / 2173 / 2172 | tt 6 bit-only, 1 emu-only: stored `deepTauVSjet` (steps of 1/256) within 0.002 of the pT-dependent WP |
| DoublePFPuppiJets128 DeepFlavour | 0 | 42 / 41 / 37 | b tag (approximate) |
| Ele115_NonIso_L1Seeded | 70 (exact) | 583 (exact) | |
| Ele26_WP70_L1Seeded | 8622 / 8623 / 8622 | 5151 (exact) | DY 1 emu-only: E_T = 26.000 at `>= 26` |
| Ele26_WP70_Unseeded | 8780 (exact) | 5186 / 5185 / 5185 | tt 1 bit-only: `sigma2vv` 0.663818 vs cut 0.663781 |
| Ele30_WPTight_L1Seeded_LooseDeepTauPFTauHPS30 | 5012 / 5013 / 5012 | 4171 / 4170 / 4170 | DeepTau at the WP (DY 0.5352 vs 0.5345, tt 0.5391 vs 0.5392) |
| Ele32_WPTight L1Seeded / Unseeded | 7700 / 7931 (exact) | 5115 / 5166 (exact) | |
| IsoMu20_eta2p1_LooseDeepTauPFTauHPS27 | 471 (exact) | 2370 / 2372 / 2370 | tt 2 emu-only: DeepTau at the WP (0.5078 vs 0.5065, 0.5391 vs 0.5376) |
| IsoMu24_FromL1TkMuon | 10752 (exact) | 7147 (exact) | |
| Mu17_TrkIsoVVL_Mu8_TrkIsoVVL_DZ | 7292 / 7293 / 7292 | 948 (exact) | DY 1 emu-only: \|Δ`hltMuon_dZ`\| = 0.187 <= 0.2; the filter uses the candidate vz (not in this nano) |
| Mu37_Mu27_FromL1TkMuon | 4636 (exact) | 532 (exact) | |
| Mu50_FromL1TkMuon | 2250 (exact) | 4358 / 4359 / 4358 | tt 1 emu-only: `hltMuonCand_pt` = 50.000 at `>= 50` |
| PFHT200PT30 quad, triple DeepFlavour | 0 | 2161 / 2020 / 1809 | b tag (approximate; 84% of bit events) |
| PFHT330PT30 quad, triple DeepFlavour | 1 / 0 / 0 | 2948 / 2762 / 2552 | b tag (approximate; 87% of bit events) |
| PFPuppiHT1070 | 3 (exact) | 402 (exact) | |
| PFPuppiMETTypeOne140_PFPuppiMHT140 | 49 (exact) | 2418 (exact) | |
| Photon108EB L1Seeded / Unseeded | 59 / 58 (exact) | 559 / 556 (exact) | |
| Photon187_L1Seeded | 10 (exact) | 127 (exact) | |
| Photon187_Unseeded | 11 (exact) | 128 / 129 / 128 | tt 1 emu-only: E_T = 187.000 at `>= 187` |
| TriMu_10_5_5_DZ | 42 (exact) | 336 (exact) | |

Not generated (bit only): DoubleMediumChargedIsoPFTauHPS40 (DY 1343, tt 500), DoubleJets128 DeepCSV (DY 1, tt 1380).
Apart from the DeepFlavour b-tag paths, every difference is a single event with a stored value at a cut (12-bit
mantissa, DeepTau in steps of 1/256) or, for Mu17_Mu8_DZ, the `hltMuon_dZ` stand-in for the candidate vz: 4 events in
DY and 14 in tt over 25 paths (89,602 / 51,403 bit decisions). The b-tag paths agree to 84-87% in tt, as in
v2 signal.

## Menu-tools changes

- `menu_tools/utils/objects.py`: an object defined in several files keeps the ids of all of them (the generated file adds
  ids to `hltMuonCand`, `L1GTgmtTkMuon`, `hltAK4PuppiJet`, ... defined by hand elsewhere); `np` is available in cut
  strings (`np.cosh`).
- `menu_tools/rate_table/menu_table.py`:
  - per-leg `unique: false`: the leg is not required to be a different object from the other legs of its object;
  - leg numbers above 9 (`leg10`, ...): the leg regexes took one digit (`leg10.pt` became `leg_array0.pt`);
  - ids with `apply_scalings: false` share one loaded array per nano object (each generated id would otherwise load
    the e/gamma candidates again);
  - a `rho` field is renamed `rho_` at load: `vector` reads `rho` as the transverse magnitude, so `legN.pt` returned the
    e/gamma event energy density instead of pt (`hltEg*_rho`).
- `menu_tools/caching/make_hlt_emu_ht.py`: the HLT HT (not in the nano).

## TODO

- **GT legs from the stored P2GT algo-block objects.** The L3-muon filters match to `P2GTAlgoBlock::trigObjects` of the
  fired algo. They are not in the nano, so the GT legs rebuild them from `L1GTgmtTkMuon` with the algo's cuts (exact
  for the single-muon algos and, with the per-leg pairs, for `pDoubleTkMuon15_7`; for `pTripleTkMuon5_3_3` one shared
  triplet). With the algo-block objects in the nano (e.g. an index list per algo) the GT ids become "object of algo X"
  and the rebuild goes away.
- Muon candidate vz and pixel hits of the inner track (`HLT2MuonMuonDZ`), the HPS charged isolation, a working DeepCSV
  and the path's own DeepFlavour instance would make the remaining paths exact (standalone README, section 6).
