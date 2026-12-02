"""HT of the Phase-2 HLT HT filters, one record per event, from the cached hltAK4PuppiJet.

The HLT HT paths cut on an HT of their own (HLTHtMhtProducer with usePt), which the nano does not
store (its hltPFPuppiHT_pt is the MHT producer's E_T sum over |eta| < 5):
    hltPFPuppiHT                                 (HLT_PFPuppiHT1070):
        sum of corrected jet pT, pT > 30 GeV, |eta| < 2.4
    hltHtMhtPFPuppiCentralJetsQuadC30MaxEta2p4   (HLT_PFHT200PT30 / PFHT330PT30 quad-jet b-tag paths):
        the same, 0 if fewer than 4 such jets
Corrected pT = hltAK4PuppiJet_pt * hltAK4PuppiJet_jecFactor (= hltAK4PFPuppiJetsCorrected), computed in
double precision as in the C++ producer.

Writes <cache>/<version>/<version>_<sample>_hltPuppiHTemu.parquet, one record per event:
    hltPuppiHTemu_ht       HT (pT > pt_min, |eta| < eta_max)
    hltPuppiHTemu_htQuad   HT, 0 if fewer than 4 jets enter it
    hltPuppiHTemu_nJets    number of jets in the HT
Objects config: `hltPuppiHTemu:default` (configs/V50nano/objects/hlt_menu_generated.yaml); a seed leg is e.g.
    leg2: {obj: "hltPuppiHTemu:default", threshold_cut: "leg2.ht > 1070"}

Usage (after caching hltAK4PuppiJet with jecFactor, and after merge_chunks.py for chunked samples):
    python3 menu_tools/caching/make_hlt_emu_ht.py --version V50nano_170pre6HLTv2mu --sample MinBias
"""

import argparse
import os

import awkward as ak
import numpy as np

from menu_tools.utils import constants

SRC = "hltAK4PuppiJet"
TARGET = "hltPuppiHTemu"


def make_ht(jets: ak.Array, pt_min: float = 30.0, eta_max: float = 2.4, src: str = SRC,
            target: str = TARGET, quad_n: int = 4) -> ak.Array:
    """Per-event record {target}_ht / _htQuad / _nJets from jets with fields {src}_pt, _eta, _jecFactor."""
    pt = ak.values_astype(jets[f"{src}_pt"], np.float64) * ak.values_astype(
        jets[f"{src}_jecFactor"], np.float64
    )
    eta = ak.values_astype(jets[f"{src}_eta"], np.float64)
    sel = (pt > pt_min) & (abs(eta) < eta_max)
    ht = ak.to_numpy(ak.sum(ak.where(sel, pt, 0.0), axis=1)).astype(np.float64)
    nj = ak.to_numpy(ak.sum(sel, axis=1)).astype(np.int64)
    return ak.zip(
        {
            f"{target}_ht": ht,
            f"{target}_htQuad": np.where(nj >= quad_n, ht, 0.0),
            f"{target}_nJets": nj,
        }
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    parser.add_argument("--version", required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--pt-min", type=float, default=30.0)
    parser.add_argument("--eta-max", type=float, default=2.4)
    args = parser.parse_args()

    d = os.path.join(constants.CACHE_DIR, args.version)
    src = os.path.join(d, f"{args.version}_{args.sample}_{SRC}.parquet")
    out = os.path.join(d, f"{args.version}_{args.sample}_{TARGET}.parquet")
    if os.path.exists(out):
        raise SystemExit(f"{out} exists")
    jets = ak.from_parquet(src, columns=[f"{SRC}_pt", f"{SRC}_eta", f"{SRC}_jecFactor"])
    rec = make_ht(jets, args.pt_min, args.eta_max)
    ak.to_parquet(rec, out)
    print(f"{out}: {len(rec)} events, HT > 1070 in {int(np.sum(rec[f'{TARGET}_ht'] > 1070))}")


if __name__ == "__main__":
    main()
