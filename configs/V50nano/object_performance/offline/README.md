# Offline objects next to L1 and HLT (test, 50k DY events)

Offline (MINIAOD) objects as `off*` nano collections, from the ML@L1 hackathon customisation
`L1TMLHackathon/HLTNanoExtras/python/customiseP2NanoOffline.py` (hackathon repo,
`production/p2nano_v2/`). The Spring24 inputs are GEN-SIM-DIGI-RAW-MINIAOD, so the offline PAT
objects are in the same files as the RAW that the L1 / HLT re-emulation reads. The tables read only
the stored MINIAOD content (IDs, taggers, JECs of the Spring24 production).

## Test sample

- 50 files (50,000 events) of the v2 DY (`DYToLL_M-50`, PU 200), offline tables only (condor,
  0.36 s/event, 1.7 kB/event).
- Cache version `V50nano_170pre6HLTv2off`, sample `DYLL_M50`: the 10 offline collections plus every
  object of `V50nano_170pre6HLTv2/DYLL_M50` (Gen, L1, HLT, bits) sliced to the same events, aligned
  row by row (joined on run, lumi, event; 50,000 / 50,000 found).

Full statistics: cache version `V50nano_170pre6HLTv2offFull` with all existing offline outputs: DY 879,000 events
(880 of 989 files; 109 files failed twice with xrootd open timeouts and were dropped, 1,000 events have no v2
counterpart), ttbar 300,000 events (all 300 files). Built on condor (hackathon repo
`production/p2nano_v2/offline_test/cache_full.sub`, `OFFCACHE_VER=V50nano_170pre6HLTv2offFull`), plots on condor with
`condor_submit scripts/offline/plots_full.sub` (one job per config, `--version V50nano_170pre6HLTv2offFull`). Page:
https://alobanov.web.cern.ch/L1T/Phase2/menu/Validation/MenuTools_AR26/V50nano_170pre6HLTv2offFull/index_offline.html
(test cache: `.../V50nano_170pre6HLTv2off/index_offline.html`). The numbers below are from the test cache; the full
statistics agree within the test's statistical errors (e.g. PV fractions within 0.002; tight muon barrel matching
0.944 -> 0.934, offline DeepTau Medium barrel 0.33 -> 0.40, endcap 0.07 -> 0.06).

Collections and caveats: `configs/V50nano/objects/offline.yaml` (`offMuon`, `offElectron` (barrel),
`offElectronHGC`, `offPhoton`, `offPhotonHGC`, `offTau` (DeepTau 2026v2p5), `offAK4PuppiJet`,
`offAK8PuppiJet`, `offPuppiMET`, `offPV`).

## Plots

```bash
object_performance configs/V50nano/object_performance/offline/offline_matching.yaml --version V50nano_170pre6HLTv2off
object_performance configs/V50nano/object_performance/offline/offline_ref_trigger.yaml --version V50nano_170pre6HLTv2off
object_performance configs/V50nano/object_performance/offline/offline_eta.yaml --version V50nano_170pre6HLTv2off
```

- `offline_matching.yaml`: offline, L1 and HLT objects matched to gen (muons in 3 eta regions,
  electrons barrel / HGCAL endcap / 2.4-3.0, visible taus in barrel / endcap).
- `offline_ref_trigger.yaml`: L1 and HLT turn-ons against offline objects (tight muons, barrel and
  HGCAL electrons, DeepTau 2026 Medium taus), efficiency vs offline pT.

- `offline_eta.yaml`: matching efficiency vs gen eta for all objects above their turn-on (gen pT > 20 GeV muons,
  30 electrons and taus, 50 jets; jets from ttbar, see below). Averages over |eta| bins:

  | | \|eta\| < 1.5 | 1.5-2.4 | 2.4-3.0 | 3.0-5.0 |
  |---|---|---|---|---|
  | muon: offline tight / no ID, L1, HLT | 0.91 / 0.98, 0.96, 0.95 | 0.89 / 0.98, 0.94, 0.94 | | |
  | electron: offline (barrel / HGCAL), L1 tkEle, L1 EG, HLT | 0.94, 0.85, 0.97, 0.95 | 0.93, 0.87, 0.96, 0.92 | 0.83, 0, 0.97, 0.63 | |
  | tau (< 2.1): offline HPS / DeepTau Medium, L1, HLT HPS, ParT Medium | 0.87 / 0.33, 0.72, 0.10, 0.72 | 0.67 / 0.04, 0.61, 0.06, 0.54 | | |
  | jet: offline, HLT, L1 SC4 / ext SC4 | 0.99, 0.98, 1.00 / 1.00 | 0.98, 0.97, 0.99 / 0.99 | 0.95, 0.98, 0.91 / 0.91 | 0.95, 0.93, 0.84 / 0.79 |

Matching efficiency at gen pT 40-60 GeV (dR < 0.1):

| | offline | L1 | HLT |
|---|---|---|---|
| muon, \|eta\| < 0.83 | 0.950 (tight ID) | 0.985 | 0.980 |
| muon, 1.24-2.4 | 0.952 (tight ID) | 0.968 | 0.963 |
| electron, barrel | 0.965 (no ID), 0.882 (Run-3 cut-based loose) | 0.868 | 0.976 |
| electron, 1.48-2.4 (HGCAL) | 0.930 | 0.893 | 0.924 |
| electron, 2.4-3.0 | 0.841 | 0.037 (no tracks) | 0.669 |

- The offline tight muon ID is inefficient below 20 GeV (0.4-0.6): use medium / loose or start the
  turn-ons at 20 GeV.
- The Run-3 electron IDs are not tuned for PU 200; HGCAL e/gamma have no ID, no H/E and no PF
  isolation in the MINIAOD (only the HGCAL shower variables).
- `hltMuon` is stored only in events with an L1 tkMuon, `hltHpsPFTau` only if an L1 tau seed fired.
- Taus, matching to gen visible taus in the barrel (|eta| < 1.5) and endcap (1.5-2.1), efficiency at 40-60 / 70-100 GeV:

  | | barrel | endcap |
  |---|---|---|
  | offline HPS, no ID | 0.88 / 0.92 | 0.71 / 0.89 |
  | offline DeepTau 2026 Medium | 0.33 / 0.44 | 0.07 / 0.14 |
  | L1 NN PUPPI tau | 0.86 / 0.95 | 0.67 / 0.93 |
  | HLT HPS (L1-seeded events only) | 0.17 / 0.33 | 0.06 / 0.33 |
  | HLT ParT, MediumParT (path WP) | 0.81 / 0.96 | 0.63 / 0.96 |
  | HLT ParT, ParT1kHz | 0.84 / 0.97 | 0.65 / 0.96 |

  `hltAK4PuppiJetParT` is computed on every jet (no L1 requirement), with the uncorrected jet pT. The offline DeepTau
  2026 Medium ID is very inefficient, above all in the endcap (not investigated). Against offline DeepTau Medium taus
  (thresholds 30 and 35 GeV on the uncorrected ParT jet pT), ParT reaches 0.94-0.96 at 40-100 GeV, like the HLT HPS
  DeepTau Medium (0.96-1.0); the two ParT WPs differ in only 3 of 21 bins, as nearly every offline Medium tau passes both.
- Rates need minimum bias with the offline tables: not in this test. Jets and energy sums: inclusive ttbar, sections below.

## Jets (inclusive ttbar)

DY has too few jets above ~100 GeV (888 gen jets > 100 GeV, |eta| < 2.4, in the 50k events), so the jets use
100 files (100k events) of the v2 inclusive ttbar (`TT_TuneCP5_14TeV-powheg-pythia8`), sample `TT` of the same cache
version (hackathon repo `production/p2nano_v2/offline_test/off_tt.sub`, `make_offline_test_cache.py --sample TT`;
the v2 TT cache has no EventID object: its rows follow the sorted v2 nano files, whose event IDs are used for the join).

```bash
object_performance configs/V50nano/object_performance/offline/offline_jets_tt.yaml --version V50nano_170pre6HLTv2off
```

Matching to gen jets (dR < 0.3-0.35; offline AK4 PUPPI with the MINIAOD JECs, HLT AK4 PUPPI with the HLT JEC
(`hltAK4PuppiJetCorr`), L1 seeded-cone PUPPI jets), efficiency in gen pT 30-50 / 50-100 / 100-200 GeV:

| | offline | HLT | L1 |
|---|---|---|---|
| \|eta\| < 1.5 | 0.90 / 0.98 / 1.00 | 0.93 / 0.98 / 0.99 | 0.92 / 0.99 / 1.00 |
| 1.5-2.4 | 0.89 / 0.97 / 1.00 | 0.90 / 0.95 / 0.98 | 0.96 / 0.99 / 1.00 |
| 2.4-3.0 | 0.86 / 0.94 / 0.99 | 0.92 / 0.97 / 1.00 | 0.41 / 0.82 / 0.98 |
| 3.0-5.0 | 0.74 / 0.94 / 0.99 | 0.81 / 0.93 / 0.99 | 0.29 / 0.52 / 0.71 |

- The offline jets start at pT 15 GeV (table cut) and reach 50% at gen pT ~25 GeV (35 in HF).
- L1 forward jets (`L1puppiExtJetSC4`) are inefficient in HF (0.87 even above 200 GeV) and turn on late in 2.4-3.0.
- HF split (full statistics, `OfflineJetMatching_innerHF` / `_veryForward`, `OfflineRefJetTrigger_innerHF` /
  `_veryForward`): the L1 HF losses are in 3 < |eta| < 4. Matching at gen pT 100-200 / 200-400 GeV there: offline
  0.99 / 1.00, HLT 0.99 / 1.00, L1 extended SC4 0.70 / 0.86, L1 calo 0.60 / 0.71; against offline jets the L1 turn-on
  at 100 GeV reaches only 0.88 (SC4) and 0.76 (calo) above 200 GeV, at 200 GeV 0.63 and 0.33 (HLT 0.99-1.00). In
  4 < |eta| < 5 all L1 jets are fully efficient above 100 GeV (matching 1.00; 0.25-0.44 at 20-50 GeV) and turn on as
  fast as HLT at 50 / 100 GeV; there are no offline jets above 200 GeV there (no turn-on for the 200 GeV threshold).
- Why L1 is worse in 3 < |eta| < 4: an L1 jet hole at |eta| ~ 3.1-3.4, not tracking. Jets with pT > 30 per 0.1 in
  |eta| (ttbar 300k), 3.0-3.1 / 3.1-3.2 / 3.2-3.3 / 3.3-3.4 / 3.4-3.5: gen 9,113 / 7,686 / 6,815 / 5,816 / 4,870;
  L1 SC4 1,318 / 84 / 126 / 79 / 269; L1 calo 684 / 0 / 34 / 0 / 704 (calo-jet eta is quantised to tower positions).
  Matching (gen pT 100-300, dR < 0.35) per bin 3.0-3.4: L1 SC4 0.84 / 0.26 / 0.25 / 0.74, L1 calo 0.63 / 0.19 / 0.26 /
  0.73, HLT 0.97-1.00; above 3.4 L1 is 0.98-1.00 like HLT. So the HGCAL-HF transition in the L1 emulation produces
  (almost) no jets at 3.1-3.4 (not investigated further: trigger-primitive / PF-region boundaries).
  Tracking does matter for offline / HLT: the Phase-2 tracker reaches |eta| = 4 (L1 tracks only 2.4), and beyond it
  the offline / HLT PUPPI jets lose response (gen pT 100-300: offline 0.85 -> 0.56, HLT 1.08 -> 0.86 from 3.5-4 to
  4-5) and low-pT efficiency (offline matching at 20-50 GeV 0.68 in 3-4, 0.53 in 4-5), while L1 (calo only in all of
  HF) is unchanged.
- Offline / HLT jets in the hole are track-driven (gen pT 100-300, matched jets, medians; |eta| 2.6-3.0 / 3.1-3.25 /
  3.25-3.4 / 3.4-3.7 / 4.0-4.5): charged energy fraction offline 0.39 / 0.85 / 0.89 / 0.65 / 0.00, HLT 0.19 / 0.60 /
  0.80 / 0.72 / 0.20; neutral multiplicity offline 9.1 / 2.7 / 1.6 / 2.1 / 1.8. The calorimeter part collapses at
  3.1-3.4 (raw offline response 1.04 / 0.70 / 0.63 / 0.80 / 0.48), consistent with the dead material in front of the
  calorimeters at |eta| ~ 3-3.5 in the current HGCAL geometry; the tracks (to |eta| = 4) keep the jets found and the
  HLT JEC largely restores the scale (corrected response 1.49 / 1.12 / 0.88 / 1.09 / 0.86; offline MINIAOD JECs 1.24 /
  0.80 / 0.70 / 0.87 / 0.56). L1 is calorimeter-only there (L1 tracks to 2.4) and apparently uncorrected for the loss:
  the few matched L1 jets have response 0.38-0.83 (SC4) at 3.1-3.4, against 1.0-1.16 above 3.4.
- Turn-ons against the leading offline jet in the region, thresholds 50 / 100 / 200 GeV on the L1 (online, unscaled)
  and HLT (corrected) jet pT: 50% at an offline pT of 45 / 95 / 175-185 GeV in the barrel for both levels; in the endcap
  HLT 65 / 135 / 235, L1 75 / 155 / 305; in 2.4-3.0 HLT 45 / 85 / 195, L1 95 / 175 / 305 GeV.
- Lepton-jet overlap is not removed (gen jets include the
  leptons of semi- / dileptonic ttbar).

## Energy sums: HT, MHT, MET (inclusive ttbar)

```bash
python3 menu_tools/caching/make_hlt_sums.py --version V50nano_170pre6HLTv2off --sample TT --src offAK4PuppiJet --target offPuppiJetSums
object_performance configs/V50nano/object_performance/offline/offline_sums_tt.yaml --version V50nano_170pre6HLTv2off
```

Offline HT / MHT (`offPuppiJetSums`): AK4 PUPPI jets with the MINIAOD JECs, pT > 30 GeV, |eta| < 2.4 (as the gen and
L1 definitions); offline MET: the MINIAOD type-1 PUPPI MET (`offPuppiMET`). HLT: `hltPuppiJetCorrSums` (no HLT MET:
HLT MET: `hltPFPuppiMET`, see below). L1: online values, no offline scaling. Gen / offline value at 50% / 90% efficiency (GeV):

| | offline | HLT | L1 |
|---|---|---|---|
| HT > 300 vs gen HT | 314 / 401 | 294 / 381 | 290 / 362 |
| HT > 500 vs gen HT | 531 / 626 | 499 / 589 | 485 / 572 |
| HT > 300 vs offline HT | | 285 / 435 | 281 / 428 |
| MHT > 100 vs gen MHT | 106 / 174 | 109 / 389 (plateau 0.85) | 100 / 158 |
| MET > 100 vs gen MET | 97 / 169 | | 118 / 205 (PUPPI), 111 / 190 (ML) |
| MET > 200 vs gen MET | 210 / 294 | | 224 / 321 (PUPPI), 223 / 289 (ML) |
| MET > 100 vs offline MET | | | 209 / never (plateau 0.65) |

- The HLT MHT (`hltPuppiJetCorrSums:MHT`: E_T > 30, |eta| < 5) has a different definition from the gen MHT (pT > 30,
  |eta| < 2.4) and reaches only 0.85 / 0.77 above 200 / 280 GeV.
- MET as a reference (ttbar, events with the measured MET in a bin):

  | | offline | HLT type-1 | HLT raw | L1 PUPPI |
  |---|---|---|---|---|
  | 100-200 GeV: share with gen MET < 50 GeV | 0.46 | 0.45 | 0.41 | 0.40 |
  | 200-300 GeV: share with gen MET < 50 GeV | 0.24 | 0.19 | 0.18 | 0.20 |
  | > 500 GeV: events, median gen MET | 73, 41 GeV | 33, 408 GeV | 8, 381 GeV | 26, 435 GeV |

  Up to ~300 GeV every measured MET is resolution-dominated at PU 200 (30-40%), and the fluctuations are uncorrelated
  between levels (offline vs HLT MET: correlation 0.08 for gen MET < 50 GeV). So a turn-on against any measured MET
  never reaches a plateau: L1 vs offline MET 0.46-0.66, L1 vs HLT MET (`OfflineRefMETTrigger_hltRef`) 0.67-0.77,
  offline vs HLT 0.85-0.92 above twice the threshold. Use gen MET as the reference. On top, the offline MET has a
  mismeasured tail above 500 GeV (73 events with median gen MET 41 GeV, where HLT MET is 106 GeV) that HLT MET does not
  have; for gen MET > 100 GeV offline MET is unbiased (offline / gen median 0.98).

## Response and resolution, photons, eta vs offline

```bash
object_performance configs/V50nano/object_performance/offline/offline_resolution.yaml --version V50nano_170pre6HLTv2off
object_performance configs/V50nano/object_performance/offline/offline_photons.yaml --version V50nano_170pre6HLTv2off
object_performance configs/V50nano/object_performance/offline/offline_ref_eta.yaml --version V50nano_170pre6HLTv2off
```

- `offline_resolution.yaml`: pT / eta / phi response and resolution (half 16-84% / median) vs gen pT and vs nPU for
  muons, electrons, photons, taus (DY), jets and HT / MHT / MET (ttbar). Median response / resolution:

  | | offline | HLT | L1 |
  |---|---|---|---|
  | muon barrel, 40-50 GeV | 1.00 / 1.1% | 1.00 / 1.0% | 1.00 / 1.5% |
  | electron barrel, 50-70 GeV | 1.00 / 3.1% | 1.00 / 4.0% | tkEle 1.00 / 4.4%, EG 0.95 / 5.4% |
  | electron HGCAL 1.48-2.4, 50-70 GeV | 0.99 / 5.6% | 0.94 / 8.3% | tkEle 1.01 / 6.6% |
  | jet barrel, 200-300 GeV | **0.90** / 11.9% | 1.00 / 13.5% | SC4 1.05 / 15.0%, calo 1.05 / 19.5% |
  | jet HF, 200-300 GeV | 0.82 / 33.6% | 1.06 / 35.2% | ext SC4 0.69 / 48.8%, calo 0.60 / 45.5% |
  | MET, gen 200-250 GeV | 0.97 / 30.1% | type-1 1.01 / 30.0%, raw 0.80 / 33.0% | PUPPI 0.90 / 31.6%, ML 0.89 / 28.7% |

  The offline AK4 PUPPI jets (MINIAOD L2L3 JECs) are ~10% low against gen (0.89-0.90 in the barrel, 0.82-0.84 in HF):
  the stored Phase-2 JECs are not closing for PU 200 PUPPI jets (or the table's pT is not the fully corrected one); not
  investigated.
- `offline_photons.yaml`: offline barrel / HGCAL photons next to HLT and L1 photons, with DY gen electrons as the
  reference (no photon sample with the offline tables; the v2 production has no Hgg). The offline photon collections
  keep the electrons, so this measures the e/gamma cluster reconstruction, not photon performance.
- `offline_ref_eta.yaml`: L1 / HLT efficiency (matching + threshold) vs offline eta, above the turn-on: muons (tight,
  pT > 30, threshold 24), barrel and HGCAL electrons (pT > 40, threshold 32), DeepTau Medium taus (pT > 50, 35), jets
  (ttbar, pT > 150, 100).
- L1 calo jets (`L1caloJet`) are in all jet plots next to the seeded-cone PUPPI jets: matching 0.84 / 0.94 at gen pT
  50-100 / 100-200 GeV in the barrel (SC4: 0.99 / 1.00), 0.50 / 0.62 in HF.
- HLT MET: `hltPFPuppiMET` / `hltPFPuppiMETRaw` from the v2 nano (correct there; v1 stored the sumEt as pT), added to the
  test cache by `add_v2_nano_vertices.py --groups met`. Against gen MET HLT turns on like offline (50% / 90% at
  90 / 170 GeV for a 100 GeV threshold, plateau 0.99); against offline MET it reaches only 0.64-0.84 (MET resolution of both, see the energy-sums section).

## Primary vertex (L1, HLT, offline)

```bash
python3 scripts/offline/pv_performance.py --version V50nano_170pre6HLTv2off --sample DYLL_M50
```

Against the generated hard-scatter vertex (`GenVtx_z`); outputs in `outputs/<version>/object_performance/pv/`
(dz distributions, fraction with |dz| < 1 mm vs nPU and vs gen Z pT, summary CSV / JSON). The cache needs the
v2 nano vertex collections `GenVtx`, `hltPrimaryVertex`, `hltPixelVertex`, `L1GTVertex`, which are not in the
v2 menu cache (hackathon repo `production/p2nano_v2/offline_test/add_v2_nano_vertices.py`).
`L1GTVertex_z0` equals `L1PV_z0` in every event.

DY (50k events, PU 200), fraction of events with the chosen vertex within 1 mm (0.1 mm) of the gen vertex
(the "chance" values for the oracle row come from the same search around points shifted by +-5 and +-10 mm):

| vertex | \|dz\| < 1 mm | \|dz\| < 0.1 mm | core width (half 16-84%, \|dz\| < 1 mm) |
|---|---|---|---|
| L1 PV (track trigger) | 0.265 (0.50 within 5 mm) | 0.030 | 0.63 mm |
| HLT pixel vertex, first | 0.673 | 0.585 | 29 um |
| HLT primary vertex, first | 0.691 | 0.650 | 18 um |
| HLT primary vertex, max sum pT2 | 0.735 | 0.681 | 19 um |
| offline primary vertex (first) | 0.680 | 0.641 | 17 um |
| HLT primary vertex closest to gen (oracle, see below) | 0.994 (chance: 0.660) | 0.944 (chance: 0.098) | (biased) |

- "Closest to gen" is not a vertex choice the trigger can make: of all `hltPrimaryVertex` in the event (78 on
  average) it takes the one nearest to `GenVtx_z`, to separate vertex finding from vertex choosing. With 78
  vertices along the luminous region, one lies near any z by chance: the same search around points 5 and 10 mm
  away from the gen vertex finds a vertex within 1 mm in 66% of the events and within 0.1 mm in 9.8%. So its
  1 mm value (0.994, also in the 1 mm efficiency plots) says little, and its core width is biased low by the
  choice of the nearest vertex. Only the 0.1 mm value is meaningful: corrected for chance,
  (0.944 - 0.098) / (1 - 0.098) = 0.94 of the events have a reconstructed HLT vertex at the gen position.
- Only the first offline vertex is in the nano (`offPV`, `maxLen = 1`), so there is no offline closest-to-gen
  or max-sum-pT2 choice.
- So HLT finds the hard-scatter vertex in about 94% of the DY events, but the first / max-sum-pT2 vertex is
  within 0.1 mm of it in only 65-68%: most of the loss is in the choice. DY has little hard-scatter track
  activity, so a pileup vertex often has the larger sum pT2; the fractions rise with the gen Z pT
  (offline 0.60 below 5 GeV, 0.98 above 100 GeV; L1 0.21 -> 0.58).
- The first stored hltPrimaryVertex is the one with the largest sum pT2 in only 75% of the events (pixel
  vertices: 91%); picking the largest sum pT2 gains 4% in DY.
- The L1 vertex is a histogram-based track-trigger vertex: mm-scale resolution, so the 1 mm window is tight
  for it; it picks the hard scatter within 5 mm in 50% of the DY events.
