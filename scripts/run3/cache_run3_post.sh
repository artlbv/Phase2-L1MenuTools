#!/bin/bash
# Post-processing of the chunked Run-3 caching for one sample: merge the chunks (one row group per chunk), check the
# row alignment of all objects, build the offline (pT > 30, |eta| < 2.4) and HLT (pT > 30, |eta| < 2.5) HT / MHT.
#   cache_run3_post.sh <sample> <files per job> [version]
set -euo pipefail
S=$1; FPJ=$2; V=${3:-R3nano_2026HLTv5}
python3 scripts/run3/make_run3_cache.py --sample "$S" --version "$V" --files-per-job "$FPJ" --merge --check
python3 menu_tools/caching/make_hlt_sums.py --version "$V" --sample "$S" --src offJet --target offJetSums --jet-eta 2.4
python3 menu_tools/caching/make_hlt_sums.py --version "$V" --sample "$S" --src hltAK4Jet --target hltJetSums --jet-eta 2.5
