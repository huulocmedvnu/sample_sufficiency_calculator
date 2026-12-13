# Reproducing the study

One command runs the study from the public raw atlases to the submitted documents:

```bash
export DATA_ROOT=/path/with/120GB/free      # raw downloads and intermediate files
bash reproduce.sh all                       # = env raw fixtures paper
```

Each stage can be run on its own (`bash reproduce.sh tahoe`, `bash reproduce.sh fixtures paper`, ...), and most
passes resume where they stopped (the EmeraldBay stage reruns its passes). The committed `fixtures/` hold every result
that the text, tables and figures use, so `bash reproduce.sh paper` regenerates the figures without any raw data. In the
manuscript repository the same stage also checks the numbers of the text against those fixtures
(`scripts/check_numbers.py`, also run by the test suite) and rebuilds the documents. These two steps and the manuscript
sources are not part of the public code mirror.

To check a full rerun against the committed results, run it in a separate clone and compare:

```bash
git clone <repo> rerun && cd rerun && DATA_ROOT=/scratch/rerun bash reproduce.sh all
python scripts/compare_fixtures.py ../sample_sufficiency_calculator/fixtures fixtures
```

## Requirements

- Python 3.13 with `scripts/requirements-recompute.txt` (the environment that produced the fixtures), Rust
  (stable, for `rust/quotacheck`), pandoc 3 and LibreOffice for the documents.
- Disk: about 100 GB under `DATA_ROOT` (shards are streamed one at a time and deleted after use; the canonical ordering of the Tahoe-100M per-cell store needs about 20 GB more while it runs).
- Memory: 32 GB is enough for every stage. The per-cell analyses read memory-mapped coordinates.
- Time on a 96-core server: about 2 to 3 days in total, dominated by the two passes over the 3,388 Tahoe-100M shards
  and the genome-wide X-Atlas/Orion stream. All later stages take hours.

## Stages

| stage | scripts (in order) | main outputs |
|---|---|---|
| `env` | dependency check, `cargo build --release` in `rust/quotacheck` | `quotacheck` binary |
| `tahoe` | `tahoe_recompute/pass00_metadata.py`, `pass0_layout.py`, `pass1_basis.py`, `pass2_pseudobulk.py` (both with `OUT=$DATA_ROOT/tahoe_work/out_dose`), `pass4a_stream.py`, `pass4a2_canonical.py` (one cell order, independent of the shard download order), `pass4b_curves.py`, `pass4c_gating.py`, `pass4d_gating_vehicle.py` | embedding basis, (well × line) pseudobulk, per-cell PCA coordinates (`tahoe_work/pass4`), `fixtures/tahoe_direct_curves_full.json`, `fixtures/verification_over.json` |
| `emeraldbay` | `revision/run_emeraldbay.sh`: `emeraldbay_recompute/pass0_metadata.py` to `pass5_gating_full.py` on the frozen HVG set (`fixtures/emeraldbay_frozen_hvg.json`), then `tahoe_recompute/pass7_within_cov.py` | `fixtures/emeraldbay_calibration.json`, `emeraldbay_falsification.json`, `emeraldbay_falsification_full.json`, `chemical_within_cov.json` |
| `orion` | `orion_recompute/pass0_download_head.py` and `pass1_basis_sigma.py` (HCT116 basis), `run_full_both_lines.sh` (HEK293T basis, `pass2_stream_pseudobulk.py`, `pass3_quota_full.py`), `pass4_heldout_stream.py` per line | `fixtures/orion_<line>_{quota.csv,summary.json,heldout.json}` |
| `trade` | `trade_recompute/run_trade.sh` (`pass0_download.py`, `pass1_qc_basis_quota.py`, `pass2_falsification.py`) | `fixtures/trade_<line>_{quota.csv,summary.json,falsification.json}` |
| `fixtures` | `run_unified_spectrum.py`, `make_manuscript_figures.py`, `make_heldout_summary.py`, `simulation_study.py`, `applications/reliability_and_cost.py`, `applications/moa_recovery.py`, `revision/tahoe_gate_shared.py`, `revision/tahoe_split_sample.py`, `revision/tahoe_cross_plate.py`, `revision/tahoe_moa_targets.py`, `revision/make_revision_tables.py`, `applications/tahoe_replicates.py` | Tables 1 to 6 inputs, `unified_spectrum.json`, `tahoe_quota_per_condition.csv`, `heldout_summary.json`, `simulation_summary.json`, `tahoe_applications.json`, `fixtures/revision/*`, Supplementary Tables S10 to S15, `tahoe_replicates.json` |
| `paper` | `make_figures_plotly.py`, `make_fig1_word.py`, `pytest`, `check_numbers.py`, `revision/build_revision.sh` (the last three steps in the manuscript repository only) | `figures/`, `submission_revision/` (clean and marked manuscript and supplement, response letter, figure files) |

`fixtures/tahoe_same_plate_similarity.json` (`docs/TAHOE_REPLICATES.md`, section 6) is not produced by `reproduce.sh`.
The scripts in `scripts/applications/tahoe_same_plate/` write it from the public pseudobulk differential-expression
table of Tahoe-100M, with about 16 GB of range requests (see the README in that folder).

## Layout under `DATA_ROOT`

```
tahoe_work/  meta/ (metadata tables)  out/ (layout)  out_dose/ (basis, pseudobulk)  pass4/ (per-cell coordinates)
eb_work/     meta/  out/ (basis, pseudobulk, per-cell coordinates)
orion_work/  pilot/HCT116/ (basis)  full/<line>/ (basis, pseudobulk, held-out checkpoint)
trade_work/  GSE264667 h5ad files, out/<line>/
work/cellquota/  condition-sorted Tahoe coordinates and job files of the revision analyses
```

Each script also accepts its historical environment variables (`OUT`, `OUT_EB`, `TAHOE_OUT`, `TAHOE_META`,
`ORION_OUT`, `TRADE_OUT`, `TAHOE_PASS4`, `CQ_WORK`), which override the `DATA_ROOT` layout.

## Fixtures without a generator of their own

- `tahoe_constants.json` summarizes `unified_spectrum.json` and `chemical_within_cov.json` for the calculator and the
  tests, and `tahoe_calibration.json` holds the per-component variances and example vectors of the calibration
  demonstration (`src/calibrate.py`). The number check of the manuscript repository compares both with the fixtures they summarize.
- `tahoe_within_sigma.json` records the within-condition versus marginal variance comparison of the Supplementary
  Methods, and `emeraldbay_frozen_hvg.json` the frozen gene set (from `scripts/confirm_frozen_hvg.py` and
  `emeraldbay_recompute/make_frozen_hvg_fixture.py`).
- `verification_over.json` is the shared-vehicle decision test in its original form. The revised manuscript reports
  `fixtures/revision/tahoe_gate_shared.json`.

## Randomness

Every resampling script draws from a fixed generator, so a rerun on the same data gives the same fixtures. A rerun
with a different library version can change the embedding basis in its last digits, and resampled summaries then
differ within their Monte Carlo error. `scripts/compare_fixtures.py` reports such differences with a tolerance.
