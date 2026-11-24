# Run 3: offline vs L1 vs HLT objects (2026 GRun re-run, cache R3nano_2026HLTv5)

The Run-3 version of the Phase-2 offline / L1 / HLT object-performance study
(`configs/V50nano/object_performance/offline/`), made with the same menu tools.

Page: <https://alobanov.web.cern.ch/L1T/Phase2/menu/Validation/MenuTools_AR26/R3nano_2026HLTv5/index_run3.html>
(169 plots, key-number tables, caveats).

## Samples

The input is the Run-3 2026-HLT NANO production `v5_2026HLT_fixL1bits_fixPNet`, with base directory
`/eos/cms/store/group/dpg_trigger/comm_trigger/L1Trigger/alobanov/run3/NANO/2026HLT/MC`.

- **Production**: CMSSW_16_1_2, `-s L1REPACK:uGT,HLT:GRun,L1Reco,NANO:@PHYS+@L1FULL+@ScoutMonitor --era Run3_2026
  --conditions auto:phase1_2026_realistic`. Winter25 premix pileup: nPU 30–100, median 65.
- **Files**: all `out_nano_*.root`, sorted glob.

| sample key | dataset / task | files | events | genWeight |
|---|---|---|---|---|
| `TT` | TT_TuneCP5_13p6TeV_powheg-pythia8 / Winter25_TTbar_v5_.../260812_203859 | every 7th of the 2,936 sorted files = 420 | 1,032,903 | all +1 |
| `HHbbWW` | GluGlutoHHto2B2WtoLNu2Q kl=1 / Winter25_HH2b2W_lnuqq_v5_.../260812_203826 | all 66 | 295,921 | 5.7% < 0 |
| `HHTo2B2Tau` | GluGluToHHTo2B2Tau kl=1 / Winter25_HH2b2tau_full_v5_.../260814_212433 | all 229 | 983,623 | 5.0% < 0 |

- The file lists are in `<cache>/R3nano_2026HLTv5/R3nano_2026HLTv5_<sample>_files.txt`.
- There is no DY, photon or minimum-bias sample. So there are no photons, no rates and no multiplicity-based fake rates.

## Inventory (what the nano contains, checked on 1–2 files per sample)

### HLT bits

There are two sets of HLT bits:

- plain `HLT_*`: the 2026 GRun re-run, 843 paths;
- `HLT_*_pHLT`: the original HLT of the Winter25 input, 683 paths.

### TrigObj comes from the original Winter25 HLT, not the 2026 re-run

The nano TrigObj table is built from `slimmedPatTrigger` and `TriggerResults::HLT` of the input MINIAOD. So the
`hltTrigObj*` objects are path-filter objects of the **original Winter25 HLT menu**.

On 32,895 ttbar events, an event that fired a path without a matching object (filter bit + pT) in TrigObj:

| path | re-run bit | `_pHLT` bit |
|---|---|---|
| IsoMu24 | 163 of 4,644 | 0 of 4,516 |
| Ele32_WPTight_Gsf | 309 of 3,194 | 1 of 3,102 |
| PFJet500 | 15 of 158 | 0 of 144 |
| DoublePNetTauhPFJet30_Medium | 83 of 335 | 0 of 314 |

There are no MET TrigObj (id 2) in these samples.

### TrigObj ids and filterBits

Ids and bits follow PhysicsTools/NanoAOD/python/triggerObjects_cff.py of CMSSW_16_1_2.

| id | object | bits used |
|---|---|---|
| 11 | e | bit 1 = `hltEle*WPTight*TrackIsoFilter*` |
| 13 | μ | bit 1 = Iso; bit 3 = `hltL3crIsoL1*SingleMu*IsoFiltered*` (IsoMu24/27); bit 10 = Mu50 |
| 15 | τ | bit 3 = DeepTau; bit 4 = PNet; bit 11 = di-τ (`hlt*DoublePFTau*L1HLTMatched` or `hltDoublePFJets30PNetTauhTag*WPL2DoubleTau`); bit 28 = HPS |
| 1 | jet | bit 42 = HLT_PFJet* path AND `hltSinglePFJet*` filter |
| 6, 3, 4, 22, 1515 | AK8, HT, MHT, γ, boosted ττ | cached, not used |

Fraction of events with at least one TrigObj of each id:

| sample | jet | τ | e | μ | γ |
|---|---|---|---|---|---|
| ttbar | 0.998 | 0.61 | 0.29 | 0.28 | 0.19 |
| HH→bbττ | 0.997 | 0.73 | 0.33 | 0.31 | 0.28 |

### Scouting

- `DST_PFScouting_ZeroBias` fires in **every** MC event (no prescales in MC), so the scouting collections are filled
  in every event.
- Per event: 42 scouting PF jets (uncorrected, pT > 20), 32 scouting vertices, 0.7 Vtx muons.

### HLT custom tables

These are filled in every event.

- `hltAK4Jet` (hltAK4PFJetsCorrected, pT > 20):
  - HT from these jets (pT > 30, |η| < 2.5) is > 1050 in every HLT_PFHT1050 event and in 4 more (354 vs 350 of
    32,895).
  - Max jet pT > 500 in every HLT_PFJet500 event and in 9 more (167 vs 158). The difference is the L1 seed and the
    calo pre-filter.
- `hltAK4JetPNet` (hltPFJetForBtag, pT > 15, |η| < 2.7): carries the HLT ParticleNet scores.
- Multiplicity (ttbar), jets with pT > 30 per event: offline 4.8, HLT 5.6, scouting 15.2. All jets per event:
  offline 7.0, hltAK4Jet 9.6, hltAK4JetPNet 10.7.

### L1

- Only bx = 0 objects exist in this MC.
- L1EtSum types: 0 ETT, 1 HTT, 2 ETM, 3 HTM, 8 ETMHF, 16 ETTEM, 20 HTMHF, 21 tower count. Types 11–14 and 22–26 are 0.
- The L1 path-leg ids reproduce the 2026 L1 bits **with 0 differences** on 32,895 ttbar events: SingleMu22,
  SingleIsoEG28/30er2p1, SingleIsoEG30er2p5, SingleLooseIsoEG26/30er2p5, SingleEG36er2p5, DoubleIsoTau34er2p1,
  SingleJet180, HTT280er, ETMHF90, ETM150. See `configs/R3nano/objects/l1.yaml`:
  - EG isolation: hwIso bit 0 = Iso, bit 1 = LooseIso.
  - The "er" ranges are asymmetric: −2.1315 ≤ η < 2.1313.

### Jet ID

The nano of this release has no `Jet_jetId`. The tight ID (`jetIdTight`, `jetIdTightLepVeto`) is evaluated in the
cacher with the JME correctionlib file
`/cvmfs/cms-griddata.cern.ch/cat/metadata/JME/Run3-26Prompt-Summer24-NanoAODv15/latest/jetid.json.gz`
(AK4PUPPI_Tight, a copy of the 2025 file).

## Cache

- Script: `scripts/run3/make_run3_cache.py`.
- Output: `$MENU_TOOLS_CACHE/R3nano_2026HLTv5/R3nano_2026HLTv5_<sample>_<object>.parquet`, 42 objects per sample plus
  the sums. The layout is that of the menu-tools cache:
  - collections: one list column of records `<object>_<field>`;
  - singletons: flat columns;
  - `EventID`: run / luminosityBlock / event;
  - bits: records `L1` (269 L1_ bits) and `HLT` (244 HLT_/DST_ bits, re-run and `_pHLT`).
- Alignment: every object is written from the same per-file arrays, merged in job order (one row group per chunk),
  and checked. Every object has the same row groups as EventID. There are no duplicate (run, event).

Collections are renamed to the level prefixes:

- **Offline**: `offMuon`, `offElectron` (+ `scEta`), `offTau`, `offJet` (+ `jetIdTight` / `jetIdTightLepVeto`),
  `offFatJet`, `offOtherPV`; singletons `offPuppiMET`, `offPFMET`, `offRawPuppiMET`, `offPV`; sums `offJetSums`.
- **L1**: `L1Mu`, `L1EG`, `L1Tau`, `L1Jet`, `L1EtSum` (bx = 0). For `L1Mu`, η / φ are the values at the vertex; the
  station values are `etaSt` / `phiSt`.
- **HLT path-filter objects** (TrigObj split by id): `hltTrigObj{Electron,Photon,Muon,Tau,Jet,FatJet,MET,HT,MHT}`
  (filterBits as int64).
- **HLT re-run tables**:
  - `hltAK4Jet`;
  - `hltAK4JetPNet`, with `ptCorr` = pt × btagPNet_ptcorr and `passTauhMedium` / `passTauhTight` (the di-τ WPs, below);
  - `hltJetSums`.
- **Scouting**: `hltScoutMuon` (ScoutingMuonVtx), `hltScoutMuonNoVtx`, `hltScoutElectron`, `hltScoutPFJet`,
  `hltScoutPV`, `hltScoutMET`.
- **Gen and event info**:
  - `GenPart`, pruned to:
    - status-1 e/μ that are prompt or from a prompt τ decay;
    - prompt last-copy τ;
    - hard-process last-copy b, t, Z, W, H.

    It gets `motherPdgId`, the first ancestor with a different pdgId.
  - `GenJet`, `GenVisTau`, `GenMET`, `GenVtx`, `Pileup`, `Generator` (weight).

```bash
cd projects/hlt-extension/wt/<worktree>; source ../../env.sh
export _myschedd_POOL=eossubmit _condor_CONDOR_HOST="tweetybird04.cern.ch, tweetybird03.cern.ch"
condor_submit scripts/run3/cache_run3.sub        # 50 jobs (scripts/run3/cache_run3_jobs.txt), ~1 ms/event
condor_submit scripts/run3/cache_run3_post.sub   # merge + check + offJetSums / hltJetSums, per sample
python3 -m pytest -q scripts/run3/test_make_run3_cache.py
```

## Objects

Defined in `configs/R3nano/objects/{offline,l1,hlt}.yaml`; the comments there give the cut sources.

### Offline

| object | definition |
|---|---|
| muon | medium / tight ID, tight + pfRelIso04 < 0.15 |
| electron | cut-based tight (Winter22 V1), mvaIso WP90; \|η_SC\| < 2.5 |
| τ | DeepTau 2018v2p5 Medium vs jet + VVLoose vs e + VLoose vs μ, new DMs |
| jet | AK4 PUPPI with tight ID |
| MET | PUPPI and PF MET (type-1) |
| HT / MHT | jets with pT > 30, \|η\| < 2.4, no ID |

### L1

| object | definition |
|---|---|
| muon | quality ≥ 12, ΔR 0.3 |
| EG | ΔR 0.2 |
| τ | ΔR 0.3 |
| jet | ΔR 0.3 |
| EtSum | HTT, HTM, HTMHF, ETM, ETMHF |
| seed legs | SingleMu22, LooseIsoEG30er2p5, IsoEG30er2p1, EG36er2p5, IsoTau34er2p1, SingleJet180 |

### HLT

| object | definition |
|---|---|
| TrigObj legs | IsoMu24, Mu50, Ele32 WPTight, PNet di-τ (bits 11 + 4), DeepTau HPS35 di-τ (bits 11 + 3 + 28), PFJet500 |
| `hltAK4Jet` | default / extended; PFJet500 = pT > 500 |
| `hltAK4JetPNet` | TauhMedium / TauhTight, BvsAll0p55 (per-jet proxy of PNet2BTagMean0p55) |
| `hltJetSums` | HT / MHT from hltAK4PFJetsCorrected, pT > 30, \|η\| < 2.5 (= hltPFHTJet30) |
| scouting | muon, electron, PF jet (uncorrected), MET (raw) |

### HLT PNet di-τ working points

The WPs come from `hltDoublePFJets30PNetTauhTag{Medium,Tight}WPL2DoubleTau` in the CMSSW_16_1_2 HLT_GRun:

- The cut is TauhvsAll > t(pT), with pT the PNet-regressed pT.
- t(pT) is piecewise linear through (30, t1), (100, t2), (500, 0.001), (1000, 0).
- Medium: t1 = 0.56, t2 = 0.47. Tight: t1 = 0.60, t2 = 0.50.
- Also required: regressed pT > 30 and |η| < 2.3.

The matching to the L2NN τ seeds is **not** emulated. A "2 jets pass" emulation fires in 1,470 of 32,895 ttbar
events, while the path fires in 335.

### 2026-menu seeds and paths used

From the CMSSW_16_1_2 HLT_GRun:

| path | L1 seed |
|---|---|
| HLT_IsoMu24 | L1_SingleMu22 |
| HLT_Ele32_WPTight_Gsf | hltL1sSingleEGor: SingleLooseIsoEG26–30, SingleIsoEG24–34, SingleEG26–60 |
| HLT_DoublePNetTauhPFJet30_Medium_L2NN_eta2p3 | L1_DoubleIsoTau32/34/35/36er2p1 OR DoubleTau70er2p1 |
| HLT_DoubleMediumDeepTauPFTauHPS35_L2NN_eta2p1 | same as above |
| HLT_PFJet500 | L1_SingleJet160er2p5 OR 180 OR 200 |
| HLT_PFHT1050 | hltL1sAllHTTSeeds |
| HLT_PFMET120_PFMHT120_IDTight | hltL1sAllETMHFSeeds |

## Plots

All configs run with `--version R3nano_2026HLTv5`. The condor submission is `scripts/run3/plots_run3.sub` (11 jobs).

| config | content |
|---|---|
| `r3_matching.yaml` | Matching to gen vs gen pT: e/μ from W (ttbar by region; HH→bbWW), visible τ (HH→bbττ by region; ttbar), gen jets (ttbar, 4 regions), b quarks from H (HH→bbWW) |
| `r3_eta.yaml` | Matching vs gen η above the turn-on (μ 30, e 35, τ 40, jets 50 GeV) |
| `r3_ref_trigger.yaml` | L1 / HLT path-leg turn-ons vs the leading offline object (thresholds in the ids), and jets with plain thresholds 60 / 120 / 200 |
| `r3_path_eff.yaml` | Event-level efficiency of the 2026 L1 seeds and HLT paths (re-run bits) vs offline / gen, with the `_pHLT` curve for IsoMu24 / Ele32 |
| `r3_sums_tt.yaml` | HT / MHT / MET turn-ons vs gen and offline |
| `r3_resolution.yaml` | pT / η / φ response and resolution vs gen pT and nPU |
| `r3_purity.yaml` | Purity vs pT / η / nPU; jet fake rate |

Primary vertex and generator-weight check:

```bash
python3 scripts/run3/pv_performance.py --version R3nano_2026HLTv5 --sample TT   # also HHbbWW, HHTo2B2Tau
python3 scripts/run3/weight_check.py --version R3nano_2026HLTv5
```

The page:

```bash
rsync -a outputs/R3nano_2026HLTv5 /eos/user/a/alobanov/www/L1T/Phase2/menu/Validation/MenuTools_AR26/
python3 scripts/run3/make_run3_gallery.py
```

## Key numbers

All numbers are unweighted bin means from the plot JSONs.

### Matching efficiency to gen

Values are at gen pT 40–60 GeV for e/μ, 50–80 GeV for τ, and 50–100 GeV for jets and b quarks.

| | offline | L1 | HLT TrigObj | HLT scouting / re-run tables |
|---|---|---|---|---|
| μ, ttbar \|η\| < 0.83 | 0.998 (no ID), 0.964 (tight) | 0.971 | 0.963 | scouting 0.969 |
| μ, ttbar 1.24–2.4 | 0.994, 0.972 | 0.921 | 0.928 | 0.962 |
| μ, HH→bbWW | 0.995, 0.968 | 0.959 | 0.954 | 0.971 |
| e, ttbar barrel | 0.942 (no ID), 0.678 (tight) | 0.928 | 0.908 | scouting 0.949 |
| e, ttbar endcap | 0.889, 0.578 | 0.893 | 0.857 | 0.904 |
| τ, HH→bbττ \|η\| < 1.5 | 0.886 (HPS), 0.630 (DeepTau M) | 0.998 (iso: 0.881) | 0.762 | PNet Medium 0.868 |
| τ, HH→bbττ 1.5–2.1 | 0.862, 0.522 | 0.993 (iso: 0.938) | 0.739 | PNet Medium 0.812 |
| jet, \|η\| < 1.3 | 0.968 | 0.942 | – | hltAK4Jet 0.999, scouting 0.999 |
| jet, 1.3–2.5 | 0.966 | 0.927 | – | 0.998, 0.999 |
| jet, 2.5–3.0 | 0.917 | 0.774 | – | 0.976, 0.984 |
| jet, 3–5 | 0.928 | 0.958 | – | 0.986, 0.990 |
| b quark, HH→bbWW | 0.978 | 0.948 | – | hltAK4Jet 0.997, PNet BvsAll > 0.55: 0.703 |

### Turn-ons vs offline

Each cell gives the offline pT at 50% / 90% efficiency (GeV) and the plateau. The id includes the 2026 threshold.

| leg | 50% / 90% (GeV) | plateau |
|---|---|---|
| L1 SingleMu22 (μ tight iso, ttbar) | 18 / 24 | 0.951 (≥ 40) |
| HLT IsoMu24 TrigObj | 24 / 46 | 0.922 (≥ 40) |
| HLT scouting muon, pT > 24 (no iso) | 25 / 25 | 0.982 (≥ 44) |
| HLT scouting muon, pT > 50 (no iso) | 51 / 51 | 0.983 (≥ 70) |
| HLT Mu50 TrigObj | 50 / 51 | 0.95 above 60 GeV |
| L1 LooseIsoEG30er2p5 (e tight, ttbar) | 30 / 45 | 0.968 (≥ 50) |
| L1 EG36er2p5 | 35 / 44 | 0.965 |
| L1 IsoEG30er2p1 | 30 / 60 | 0.923 (0.76 in the endcap: er2p1) |
| HLT Ele32 WPTight TrigObj | 33 / 73 | 0.901 (≥ 50) |
| HLT scouting electron, pT > 32 (no ID) | 33 / 35 | 0.988 (≥ 52) |
| L1 IsoTau34er2p1 (τ DeepTau M, HH→bbττ) | 36 / 61 | 0.992 (≥ 80) |
| HLT PNet τ Medium (2026, no L2 match) | 26 / 35 | 0.991 |
| HLT PNet di-τ TrigObj leg | 93 / – | 0.51 |
| HLT DeepTau HPS35 di-τ TrigObj leg | – / – | 0.48 |
| L1 SingleJet180 (jet tight ID, ttbar) | 181 / 225 | 0.996 (≥ 700) |
| HLT PFJet500, hltAK4Jet pT > 500 | 487 / 519 | 0.997 |
| HLT scouting PF jet, uncorrected pT > 500 | 550 / 570 | 0.988 (≥ 600) |
| HLT PFJet500 TrigObj | 498 / 531 | 0.992 |

Notes:

- The di-τ TrigObj legs exist only where the whole di-τ filter (2 legs) passed. With the leading offline τ as the
  reference (one τ_h in the τ_h e/μ events), their plateau is ~0.5. This is not a per-leg efficiency.
- In the endcap (1.24–2.4), L1 SingleMu22 is 17 / 43 with plateau 0.90, and IsoMu24 is 24 / 84 with plateau 0.88.
- Scouting muons (`hltScoutMuon:Pt24` / `Pt50`) in the muon turn-ons: the 2026 menu has no scouting muon path with
  a pT cut (`DST_PFScouting_SingleMuon`: L3 pT > 0, BMTF seeds; DoubleMuon(No)Vtx: L1 DoubleMu seeds) and in MC
  scouting objects exist in every event (`DST_PFScouting_ZeroBias`), so the IsoMu24 / Mu50 thresholds are applied to
  the scouting muon pT without isolation: an object-level efficiency, not a path efficiency. It is a sharp step
  (50% and 90% in the same 2 GeV bin) with plateau 0.99 / 0.99 / 0.97 in barrel / overlap / endcap, above the L1
  SingleMu22 (0.98 / 0.96 / 0.90) and the isolated IsoMu24 TrigObj leg (0.95 / 0.93 / 0.88).
- Likewise scouting electrons (`hltScoutElectron:Pt32`, Ele32 threshold, no ID / isolation): 33 / 35 GeV, plateau
  0.99 (barrel 0.986, endcap 0.993), against 0.90 for the Ele32 WPTight TrigObj leg (90% only at 73 GeV); and scouting
  jets (`hltScoutPFJet:Pt500`, PFJet500 threshold on the uncorrected pT): 550 / 570 GeV, about 50 GeV later than the
  corrected HLT jets (490 / 530) because the scouting jets are ~4-8% low, plateau 0.99. Scouting MET is already in the
  MET turn-ons vs offline PUPPI MET and vs gen (`r3_sums_tt.yaml`), scouting jets in the plain-threshold jet turn-ons.
- Jets with plain thresholds (barrel; offline pT at 50%):

  | threshold | L1 | HLT | scouting (uncorrected) |
  |---|---|---|---|
  | 60 | 58 | 59 | 62 |
  | 120 | 120 | 119 | 129 |

  In HF the L1 and HLT jets turn on at the threshold, the scouting jets earlier (43 at the 60 GeV threshold).

### 2026 paths vs offline (event level, re-run bits)

| path (reference) | L1 50/90 | HLT 50/90 | HLT plateau | orig. Winter25 HLT |
|---|---|---|---|---|
| IsoMu24 (lead. μ tight iso) | 18 / 24 | 24 / 37 | 0.923 (≥ 30) | 24 / 46, 0.909 |
| Ele32_WPTight (lead. e tight) | 24 / 30 | 33 / 64 | 0.894 (≥ 40) | 33 / 76, 0.882 |
| DoublePNetTauhPFJet30_Medium (sublead. τ DeepTau M) | – / 43 | 38 / 76 | 0.896 (≥ 60; L1 0.989) | |
| DoubleMediumDeepTauHPS35 | | 39 / 110 | 0.833 | |
| PFJet500 (lead. jet) | 161 / 202 | 489 / 528 | 0.985 (≥ 600) | |
| PFHT1050 (offline HT, tight ID) | 90 / 196 | 1006 / 1073 | 0.998 (≥ 1200) | |
| PFMET120_PFMHT120 (gen MET) | 108 / 178 | 154 / 214 | 0.981 (≥ 250) | |
| PFMET120_PFMHT120 (offline PUPPI MET) | 123 / 197 | 172 / 241 | 0.964 | |

The 2026 IsoMu24 and Ele32 turn-ons are sharper than the original Winter25 HLT on the same events: 90% at 37 vs
46 GeV, and at 64 vs 76 GeV.

### Energy sums (ttbar), turn-ons

Values are the gen (or offline) value at 50% / 90% efficiency (GeV).

| threshold | offline | HLT (hltAK4Jet / scouting MET) | L1 |
|---|---|---|---|
| HT > 280 vs gen HT | 275 / 332 | 247 / 301 | HTT 301 / 408 |
| HT > 1050 vs gen HT | 1042 / 1111 | 994 / 1069 | 1066 / 1309 |
| MHT > 100 vs gen MHT | 101 / 143 | 99 / 154 (plateau 0.95) | HTM 96 / 186; HTMHF 111 / 361 |
| MET > 120 vs gen MET | PUPPI 119 / 165, PF 119 / 172 | scouting 133 / 190 | ETMHF 176 / 249, ETM 178 / 256 |
| MET > 120 vs offline PUPPI MET | | scouting 151 / 215 (plateau 0.985) | ETMHF 192 / 265 (0.964) |

- Unlike Phase 2 (PU 200), the turn-ons against the offline MET reach a plateau of 0.95–0.99.
- The L1 sums are online values: L1 MET is about 0.65–0.7 × gen MET for gen MET 100–200 GeV.

### Response and resolution

Each cell gives the median response / resolution, with resolution = half of the 16–84% range divided by the median.

| | offline | HLT | L1 |
|---|---|---|---|
| μ barrel, gen 40–50 | 1.000 / 1.2% | TrigObj 1.000 / 1.1%, scouting 1.000 / 1.2% | **1.18** / 14% |
| μ endcap, gen 40–50 | 1.000 / 2.6% | 0.998 / 2.4%, 0.999 / 2.4% | **1.37** / 30% |
| e barrel, gen 40–50 | 0.998 / 3.1% | TrigObj 0.992 / 3.5%, scouting 0.991 / 3.6% | 1.005 / 5.9% |
| e endcap, gen 40–50 | 0.998 / 5.2% | 0.987 / 5.9%, 0.986 / 6.1% | 1.000 / 7.8% |
| τ, gen vis. 40–50 | 0.977 / 12% | TrigObj 1.13 / 19%, PNet jet 1.26 / 17% | 0.89 / 20% |
| jet barrel, gen 100–150 | 1.019 / 12% | hltAK4Jet 1.045 / 12%, scouting 0.964 / 12% | 1.027 / 18% |
| jet endcap, gen 100–150 | 1.016 / 14% | 1.067 / 13%, scouting 0.969 / 13% | 1.029 / 18% |
| jet HF, gen 100–150 | 0.998 / 15% | 0.995 / 15%, scouting 1.15 / 16% | 0.981 / 18% |
| HT, gen 300–400 | 1.014 / 11% | 1.095 / 12% | 0.921 / 21% |
| MET, gen 150–200 | PUPPI 1.016 / 20%, PF 0.999 / 23% | scouting 0.904 / 25% | ETMHF 0.686 / 40% |

- The L1 muon pT (online) is 18% (barrel) to 37–43% (endcap) above gen.
- The HLT corrected jets are 4–8% high in the central region.
- The scouting jets (no JEC, no pileup subtraction) range from 1.49 at 30–40 GeV in HF to 0.94 at high pT in the
  barrel.

### Purity

Purity = fraction of objects matched to a gen object. The reference is prompt e/μ in ttbar, visible τ in HH→bbττ,
and gen jets (pT > 10) in ttbar.

| | offline | HLT | L1 |
|---|---|---|---|
| μ, pT ≥ 24 | 0.654 no ID, 0.781 tight, 0.975 tight iso | TrigObj 0.776, scouting 0.774 | 0.702 |
| e, pT ≥ 32 | 0.527 no ID, 0.993 tight | TrigObj 0.782, scouting 0.625 | 0.449 (loose iso 0.500) |
| τ, pT ≥ 34 | 0.691 HPS, 0.992 DeepTau M | TrigObj 0.450, PNet di-τ leg 0.806, PNet Medium (no pT cut) 0.710 | 0.354 (iso 0.401) |
| jets, pT ≥ 30 / ≥ 60 | 0.978 / 0.997 | hltAK4Jet 0.893 / 0.992; scouting 0.349 / 0.975 | 0.892 / 0.986 |

In ttbar, non-prompt leptons (b/c decays) count as fakes.

### Primary vertex (fraction of events with the vertex within 1 mm / 0.1 mm of GenVtx_z)

| | ttbar | HH→bbWW | HH→bbττ |
|---|---|---|---|
| offline PV (nano PV) | 0.989 / 0.971 | 0.985 / 0.957 | 0.980 / 0.931 |
| scouting vertex, first | 0.957 / 0.892 | 0.952 / 0.881 | 0.936 / 0.835 |
| scouting vertex, most tracks | 0.543 / 0.524 | 0.491 / 0.472 | 0.388 / 0.364 |
| scouting vertex closest to gen (oracle) | 0.999 / 0.961 | 0.999 / 0.959 | 0.999 / 0.937 |

- Core width (half 16–84%, |Δz| < 1 mm, ttbar): offline 11 μm, scouting first vertex 38 μm.
- Chance level of the oracle (the same search around points shifted by ±5 and ±10 mm): 0.38 within 1 mm (32
  scouting vertices per event), 0.048 within 0.1 mm. So the scouting vertex finding is (0.961 − 0.048) / (1 − 0.048)
  ≈ 0.96 at 0.1 mm.
- "Most tracks" is a bad choice. The first stored scouting vertex has the most tracks in only 53% of the ttbar events.
- The nano keeps only 3 `OtherPV` (z, score), so the offline oracle is limited.

### Generator weights

The menu tools apply no event weights.

- `scripts/run3/weight_check.py` recomputes, with and without genWeight, two sets of efficiencies:
  - the L1 IsoTau34er2p1 leg and the HLT PNet Medium τ, against offline DeepTau-M τ (HH→bbττ);
  - offline / L1 / scouting muon matching to gen muons from W (HH→bbWW).
- The largest bin difference (10 GeV bins) is 0.003 (τ) and 0.007 (μ), 0.9–1.4 times the statistical error of the
  bin.
- So the effect of the negative weights is within the statistical errors, and the unweighted plots are fine for
  these samples.

## Jets at the HE–HF transition (side study)

Run-3 version of the Phase-2 L1-jet / HGCAL–HF study
([Phase-2 page](https://alobanov.web.cern.ch/L1T/Phase2/menu/Validation/MenuTools_AR26/V50nano_170pre6HLTv2offFull/hf_l1jets.html)).
Page: <https://alobanov.web.cern.ch/L1T/Phase2/menu/Validation/MenuTools_AR26/R3nano_2026HLTv5/hf_l1jets_run3.html>.

- **No L1 jet hole in HF.** Matching of ttbar gen jets (ΔR < 0.35) to L1 jets at gen pT 100–300 / 50–100 GeV: 0.980 / 0.909
  at 3.0–3.2, 0.990 / 0.961 at 3.2–3.5, 0.987 / 0.948 in 3–4, 1.000 / 0.990 in 4–5 (offline no ID, HLT, scouting
  0.96–1.00). Phase 2: 0.1–0.3 at 3.1–3.4 (100–300 GeV).
- The Run-3 L1 weak spot is 2.6–3.0 at low pT: median L1 response 0.78 at 2.8–3.0, matching of 50–100 GeV gen jets
  0.65–0.69 at 2.65–2.95 (0.722 for 2.5–3.0).
- Turn-ons vs tight-ID offline jets, L1 pT > 50 / 100 / 200: 50% at 52 / 104 / 191 GeV, plateau 0.996 / 0.999 / 1.000 in
  3–4 (Phase 2 at 100 / 200: 0.88 / 0.63 seeded cone, 0.76 / 0.33 calo); 2026 seeds L1_SingleJet60/90/120_FWD2p5 and the
  HLT_PFJetFwd80/140/200 PF leg turn on at the threshold with plateau ≈ 1.
- In HF all levels use the HF PF candidates (offline HF-hadron fraction 1.00, no charged energy); HLT raw (= scouting)
  response 1.05–1.25, HLT corrected ≈ 1.0, offline raw 0.85–0.97, L1 0.91–1.05.
- `L1Jet_rawEt` / `puEt` (and seedEt, puDonutEt, towerIEta / IPhi) are 0 for every jet (uGT-unpacked L1 jets), and the nano has
  no trigger primitives: the Phase-2 "L1 inputs" check cannot be done.
- The offline tight ID loses jets at 2.9–3.1 (matching down to 0.74 / 0.65 at 2.95–3.0 for gen pT 100–300 / 50–100,
  0.98 / 0.88 without ID).

The HF fractions are not in the cache, so per-gen-jet records are read from the nano (same files and order as the cache,
(run, lumi, event) checked for all 1,032,903 events) into `$MENU_TOOLS_CACHE/R3nano_2026HLTv5/hfjets/`:

```bash
condor_submit scripts/run3/hf_jets_run3.sub                                     # 28 jobs, ~1.5 min each
python3 scripts/run3/hf_jets_extract_run3.py --merge
python3 scripts/run3/jet_hf_transition_run3.py                                  # eta scan, composition, event-level bits
condor_submit scripts/run3/plots_run3.sub joblist=scripts/run3/hf_jets_plots_jobs.txt   # r3_hf_jets.yaml, ~12 min
rsync -a outputs/R3nano_2026HLTv5 /eos/user/a/alobanov/www/L1T/Phase2/menu/Validation/MenuTools_AR26/
python3 scripts/run3/make_hf_jets_page_run3.py
```

`r3_hf_jets.yaml`: matching to gen jets and turn-ons vs offline (thresholds 50 / 100 / 200) in 2.5–3.0, 3–4, 4–5 and 3–5, and
the PFJetFwd80 / 140 / 200 legs with their L1 seeds (`l1_seed`; calo pre-filter not emulated).

## Caveats

- **TrigObj comes from the original Winter25 HLT** (see the inventory above). TrigObj objects are path-filter
  objects: their "matching efficiency" is a filter efficiency, incl. the L1 seed.
  - Example: `hltTrigObjTau:default` is only stored if some τ filter passed.
  - Example: the di-τ legs need both τ to pass.
  - The 2026 decisions are in `r3_path_eff.yaml`.
- **Scouting is present in every MC event** (DST_PFScouting_ZeroBias). In data it exists only in scouting-triggered
  events.
- **L1 saturation.** 2.2% of the ttbar events (HH→bbWW 2.6%, HH→bbττ 4.9%) have an L1 jet at 1023.5 GeV.
  - L1 EG / τ also saturate at 255.5 GeV, the sums at 2047.5 GeV.
  - These are real jets: the matched gen jet has pT 150–530 GeV (median 260), and rawEt is 0. They make up 15% of the
    L1_SingleJet180 events (18% of ETMHF90).
  - They cause the tails of the L1 jet / MET / HT response, e.g. the L1 HF-jet bins above 150 GeV and the L1 MET bins
    above 250 GeV with resolution > 1.
  - Not investigated further: this could come from the MC conditions or the emulator.
- **PNet di-τ (2026, `hltAK4JetPNet`)**: the WP cut on every jet, without the L2NN seed matching.
- **Weights**: none applied; ~5% negative weights in HH (effect within the statistical errors, above).
- **No DY, photon or minimum-bias sample**: no photons, no rates, no multiplicity fake rates. Efficiencies are at one
  level, against offline or gen.
- **Offline IDs**: Run-3 recommendations as stored in the PHYS nano (Winter22 V1 electron IDs, DeepTau 2018v2p5).
  The jet tight ID is evaluated from the fractions.
- **HLT jet / MET definitions**:
  - The HLT MHT uses the HT jets, not the tight-ID jets of PFMHT.
  - The HLT MET is the scouting PF MET (raw).
  - There is no HLT PF MET object in the nano.
