#!/bin/bash
# EmeraldBay from raw counts on the frozen-HVG basis that produced the committed fixtures, then the
# within-condition covariances of both chemical atlases (pass 7). Streams 116 shards, one at a time.
set -euo pipefail
cd "$(dirname "$0")/../.."
PY=${PY:-python}
export FROZEN_HVG="$PWD/fixtures/emeraldbay_frozen_hvg.json"
SKIP_META=${SKIP_META:-0}
[ "$SKIP_META" = 1 ] || $PY scripts/emeraldbay_recompute/pass0_metadata.py
$PY scripts/emeraldbay_recompute/pass1_basis.py
$PY scripts/emeraldbay_recompute/pass2_project.py
$PY scripts/emeraldbay_recompute/pass2b_project_all.py
$PY scripts/emeraldbay_recompute/pass3_validate.py
$PY scripts/emeraldbay_recompute/pass4_falsification.py
EB_COORDS=${DATA_ROOT:-/mnt/hdd2/loc-tran}/eb_work/out/all_cells.npz \
EB_FIX=fixtures/emeraldbay_falsification_full.json $PY scripts/emeraldbay_recompute/pass4_falsification.py
$PY scripts/emeraldbay_recompute/pass5_gating_full.py
$PY scripts/tahoe_recompute/pass7_within_cov.py
echo EMERALDBAY_DONE
