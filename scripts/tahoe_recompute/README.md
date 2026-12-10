# Tahoe-100M recompute (from the raw dataset)

Recomputes every Tahoe-100M input of the study from the raw single-cell counts (`tahoebio/Tahoe-100M` on
Hugging Face, 95.6 million cells passing quality control, 379 drugs at 3 doses in 50 cell lines, 3,388 expression
shards). The embedding follows the theislab workflow
(<https://theislab.github.io/vevo_Tahoe_100m_analysis/vevo_100m_pca.html>) with the deviations listed below.
`bash reproduce.sh tahoe` runs the passes in order; `docs/PIPELINE.md` describes the full pipeline.

| pass | script | output (under `$DATA_ROOT/tahoe_work`) |
|---|---|---|
| 00 | `pass00_metadata.py` | `meta/metadata/*.parquet` (obs, sample, drug and cell-line tables) |
| 0 | `pass0_layout.py` | `out/` plate and well layout, cell counts |
| 1 | `pass1_basis.py` (`OUT=out_dose`) | `out_dose/basis.npz`: 2,000 HVG, PCA(50), per-component variances |
| 2 | `pass2_pseudobulk.py` (`OUT=out_dose`) | `out_dose/pseudobulk.npz`: per (well × line) sums and counts |
| 4a | `pass4a_stream.py` | `pass4/`: per-cell PCA coordinates (about 20 GB memmap) and condition ids |
| 4a2 | `pass4a2_canonical.py` | `pass4/` rewritten in one canonical order (conditions by key, cells by coordinates), so that every resampling analysis after it does not depend on the shard download order. Run before 4b, 4c, 4d and the revision analyses |
| 4b | `pass4b_curves.py` | `fixtures/tahoe_direct_curves_full.json` (held-out test, per-line-mean reference) |
| 4c | `pass4c_gating.py` | decision test under the per-line-mean reference |
| 4d | `pass4d_gating_vehicle.py` | `fixtures/verification_over.json` (decision test against the shared vehicle) |
| 7 | `pass7_within_cov.py` | `fixtures/chemical_within_cov.json` (run after EmeraldBay, in `reproduce.sh emeraldbay`) |

The quota spectrum itself (`fixtures/unified_spectrum.json`, `fixtures/tahoe_quota_per_condition.csv`) is computed
by `scripts/run_unified_spectrum.py` from `out_dose/` through the single engine (`src/engine.py`), and the
revision analyses (`scripts/revision/`) read the per-cell coordinates of pass 4a.

## Documented deviations from the theislab recipe

* `normalize_total` with a fixed target of 1e4 (CP10K), so that the same transform applies shard by shard without
  a global median pass.
* PCA dimension d = 50, the embedding dimension of the study (the tutorial uses 300 components for UMAP).
* 2,000 HVG computed on 14 shards spread across the plates (the tutorial selects HVG per plate and keeps genes
  found in more than 2 plates). Special gene tokens (id < 3) are dropped. Centroids use the linear PCA projection
  of the per-condition mean, which is exact because PCA is affine.
