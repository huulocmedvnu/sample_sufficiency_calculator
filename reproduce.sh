#!/usr/bin/env bash
# Reproduce the whole study, from the public raw atlases to the submitted documents.
#
#   bash reproduce.sh <stage> [<stage> ...]
#
# Stages, in dependency order (docs/PIPELINE.md lists inputs, outputs and resources of each):
#   env         Python environment check and Rust build (rust/quotacheck)
#   tahoe       Tahoe-100M from raw counts: metadata, layout, basis, pseudobulk, per-cell stream, held-out
#               curves and decision tests                                  (streams ~337 GB twice, ~1-2 days)
#   emeraldbay  EmeraldBay from raw counts on the frozen HVG set, then the within-condition covariance of both
#               chemical atlases                                           (needs tahoe; ~3 h)
#   orion       X-Atlas/Orion, both lines: basis, genome-wide pseudobulk, quota, held-out stream  (~1 day)
#   trade       TRADE essential-gene screens (GSE264667), both lines      (~2 h)
#   fixtures    every committed fixture that derives from the stages above: six-screen spectrum, simulation
#               study, applications, held-out summary, revision analyses, figure data, supplementary tables
#   paper       figures, tests, number check against the fixtures, clean and marked documents
#   raw         = tahoe emeraldbay orion trade
#   all         = env raw fixtures paper
#
# Environment:
#   DATA_ROOT   root of raw downloads and intermediate files (default /mnt/hdd2/loc-tran). Layout below it:
#               tahoe_work/ eb_work/ orion_work/ trade_work/ work/cellquota/
#   PY          Python interpreter (default python3)
#   NICE        prefix for heavy commands (default "nice -n 19")
#   RAYON_NUM_THREADS / N_WORKERS   parallelism of the Rust engine and the Tahoe streamer
# Most passes skip finished outputs or resume from their checkpoints. The EmeraldBay stage reruns all its passes.
set -euo pipefail
cd "$(dirname "$0")"
export DATA_ROOT=${DATA_ROOT:-/mnt/hdd2/loc-tran}
export PYTHONPATH="$PWD/src${PYTHONPATH:+:$PYTHONPATH}"
export PY=${PY:-python3}
NICE=${NICE:-nice -n 19}
TW=$DATA_ROOT/tahoe_work
layout(){ mkdir -p "$TW"/{meta,out,out_dose,pass4} "$DATA_ROOT"/{eb_work/meta,eb_work/out,orion_work/pilot,orion_work/full,trade_work/out,work/cellquota}; }
log(){ echo "[$(date '+%F %T')] $*"; }
run(){ log "$*"; $NICE "$@"; }

stage_env(){
  $PY - <<'EOF'
import importlib.util, sys
need = ["numpy", "scipy", "pandas", "pyarrow", "scanpy", "anndata", "sklearn", "huggingface_hub", "lance", "plotly"]
miss = [m for m in need if importlib.util.find_spec(m) is None]
print("python", sys.version.split()[0], "| missing:", miss or "none")
sys.exit(1 if miss else 0)
EOF
  (cd rust/quotacheck && cargo build --release)
  export QUOTACHECK="$PWD/rust/quotacheck/target/release/quotacheck"
}

stage_tahoe(){
  layout
  [ -f "$TW/meta/metadata/obs_metadata.parquet" ] && [ -f "$TW/meta/metadata/sample_metadata.parquet" ] || run $PY scripts/tahoe_recompute/pass00_metadata.py
  run $PY scripts/tahoe_recompute/pass0_layout.py
  [ -f "$TW/out_dose/basis.npz" ] || OUT="$TW/out_dose" run $PY scripts/tahoe_recompute/pass1_basis.py
  [ -f "$TW/out_dose/pseudobulk.npz" ] || OUT="$TW/out_dose" run $PY scripts/tahoe_recompute/pass2_pseudobulk.py
  run $PY scripts/tahoe_recompute/pass4a_stream.py          # per-cell PCA coordinates (~20 GB memmap)
  run $PY scripts/tahoe_recompute/pass4a2_canonical.py      # one cell order, independent of download order
  run $PY scripts/tahoe_recompute/pass4b_curves.py          # -> fixtures/tahoe_direct_curves_full.json
  run $PY scripts/tahoe_recompute/pass4c_gating.py          # per-line-mean decision test
  run $PY scripts/tahoe_recompute/pass4d_gating_vehicle.py  # shared-vehicle decision test (original form)
}

stage_emeraldbay(){
  layout
  run bash scripts/revision/run_emeraldbay.sh               # ends with pass7 (needs the Tahoe per-cell stream)
}

stage_orion(){
  layout
  local P=$DATA_ROOT/orion_work/pilot F=$DATA_ROOT/orion_work/full
  [ -f "$P/HCT116/expr_coo.npz" ] || [ -f "$P/HCT116/basis.npz" ] || \
    OUT="$P" run $PY scripts/orion_recompute/pass0_download_head.py --line HCT116 --max-cells 250000
  [ -f "$P/HCT116/basis.npz" ] || run $PY scripts/orion_recompute/pass1_basis_sigma.py --line HCT116 --dir "$P"
  run bash scripts/orion_recompute/run_full_both_lines.sh
  for L in HCT116 HEK293T; do
    run $PY scripts/orion_recompute/pass4_heldout_stream.py --line $L --basis "$F/$L/basis.npz" \
        --pseudobulk "$F/$L/pseudobulk.npz"
  done
}

stage_trade(){
  layout
  run bash scripts/trade_recompute/run_trade.sh
  for L in hepg2 jurkat; do
    cp "$DATA_ROOT/trade_work/out/$L/quota.csv" "fixtures/trade_${L}_quota.csv"
    cp "$DATA_ROOT/trade_work/out/$L/summary.json" "fixtures/trade_${L}_summary.json"
  done
}

stage_fixtures(){
  layout
  run $PY scripts/run_unified_spectrum.py                   # unified_spectrum.json, tahoe_quota_per_condition.csv, Table 1
  run $PY scripts/make_manuscript_figures.py                # fig3_hist.json, fig4_kde.json
  run $PY scripts/make_heldout_summary.py                   # heldout_summary.json/.md (Tables 4, 5, S14)
  run $PY scripts/simulation_study.py --workers ${SIM_WORKERS:-16}   # simulation_summary.json (blocks A-D)
  run $PY scripts/applications/reliability_and_cost.py      # tahoe_applications.json
  run $PY scripts/applications/moa_recovery.py              # tahoe_moa_recovery.json
  run $PY scripts/revision/tahoe_gate_shared.py             # decision test against the shared vehicle
  run $PY scripts/revision/tahoe_split_sample.py            # split-sample test (Table 6, S11)
  run $PY scripts/revision/tahoe_cross_plate.py             # cross-plate replicates (S12)
  run $PY scripts/revision/tahoe_moa_targets.py             # mechanism-label neighbors (S13)
  run $PY scripts/revision/make_revision_tables.py          # Supplementary Tables S10-S15
  run $PY scripts/applications/tahoe_replicates.py          # between-replicate term on Tahoe-100M (docs/TAHOE_REPLICATES.md)
}

stage_paper(){
  run $PY scripts/make_figures_plotly.py
  [ -f scripts/make_fig1_word.py ] && run $PY scripts/make_fig1_word.py
  $PY -m pytest -q
  [ -f scripts/check_numbers.py ] && run $PY scripts/check_numbers.py      # manuscript text: private repository only
  [ -f scripts/revision/build_revision.sh ] && run bash scripts/revision/build_revision.sh
  true
}

[ $# -ge 1 ] || { sed -n '2,26p' "$0"; exit 1; }
for s in "$@"; do
  case $s in
    env|tahoe|emeraldbay|orion|trade|fixtures|paper) log "=== stage $s"; stage_$s ;;
    raw) for t in tahoe emeraldbay orion trade; do log "=== stage $t"; stage_$t; done ;;
    all) for t in env tahoe emeraldbay orion trade fixtures paper; do log "=== stage $t"; stage_$t; done ;;
    *) echo "unknown stage: $s"; exit 1 ;;
  esac
done
log "done: $*"
