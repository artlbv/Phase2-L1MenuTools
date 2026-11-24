#!/bin/bash
# HTCondor wrapper for the Phase-2 offline-vs-L1-vs-HLT plots: cd to the checkout, source the hlt-extension environment
# (LCG_109, thread caps, venv pyarrow, PYTHONPATH=checkout, MENU_TOOLS_CACHE) and run the given command there.
#   offline_job.sh <checkout dir> <command> [args...]
CHECKOUT="$1"; shift
cd "$CHECKOUT"
source /eos/home-a/alobanov/SWAN_projects/L1TML/topo-hackathon-2026/projects/hlt-extension/env.sh
set -euo pipefail
echo "$(date) on $(hostname) in $PWD (git $(git rev-parse --short HEAD 2>/dev/null || echo ?)): $*"
"$@"
echo "$(date) done"
