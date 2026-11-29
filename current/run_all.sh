#!/usr/bin/env bash
# Staged reproduction route for the current research preview.
set -euo pipefail
cd "$(dirname "$0")/reproduction/CANDIDATE_A"
bash data/download_data.sh
python3 -m pip install -r requirements.txt
bash run_all.sh
