"""
Unified per-dataset held-out falsification summary, each dataset INDEPENDENTLY, on ALL its eligible
groups with N >= 400 cells (no shared-cell-line restriction). One row per dataset:

  n(N>=400) | median slope ratio (all) | in-regime n (rho^2>=3) | median ratio (in-regime) | median R^2
  (in-regime) | Spearman[1-ratio vs 1/rho^2]  (the predicted low-SNR breakdown: deficit grows with 1/rho^2)

The held-out test itself (downsample -> realized theta^2(n) vs (1/n - 1/N), through-origin slope vs the
a-priori tr(PSP)/m^2) is run per group by each atlas's own recompute pass; here we only read the committed
per-group fixtures and aggregate at the N>=400 cut. Sources:
  Tahoe      fixtures/tahoe_direct_curves_full.json   (per_group; min_cells already 400)
  EmeraldBay fixtures/emeraldbay_falsification_full.json (per_group_slope)
  TRADE      fixtures/trade_{jurkat,hepg2}_falsification.json (rows)
  Orion      fixtures/orion_{HCT116,HEK293T}_heldout.json (per_group; from the pass4 re-stream)

Emits fixtures/heldout_summary.json + fixtures/heldout_summary.md.
"""
import os, json, numpy as np
from scipy.stats import spearmanr
FX = os.path.join(os.path.dirname(__file__), "..", "fixtures")
NMIN = 400
# signal-to-noise bins for the observed/predicted slope ratio, fixed before tabulation
# Sensitivity criterion: signal-to-noise at the smallest subsample depth of every test (N_MIN_GRID = 20 cells,
# the start of the geometric grid in all six screens), with the finite-population factor of that depth:
#   rho2_test = rho2 / (1/20 - 1/N)
N_MIN_GRID = 20
RHO2_BINS = [(0.0, 0.1), (0.1, 0.3), (0.3, 1.0), (1.0, 3.0), (3.0, float("inf"))]
RHO2_TEST_BINS = [(0.0, 3.0), (3.0, 10.0), (10.0, 30.0), (30.0, 100.0), (100.0, float("inf"))]


def agg(rows, label):
    """rows: list of dicts with N, rho2, ratio, r2. Filter N>=NMIN, summarize."""
    rows = [r for r in rows if r.get("N", 0) >= NMIN]
    if not rows:
        return dict(dataset=label, n=0)
    ratio = np.array([r["ratio"] for r in rows], float)
    rho2 = np.array([r["rho2"] for r in rows], float)
    r2 = np.array([r["r2"] for r in rows], float)
    inr = rho2 >= 3
    N = np.array([r["N"] for r in rows], float)
    rho2_test = rho2 / (1.0 / N_MIN_GRID - 1.0 / N)
    int_ = rho2_test >= 3
    test_bins = []
    for lo, hi in RHO2_TEST_BINS:
        b = (rho2_test >= lo) & (rho2_test < hi)
        test_bins.append(dict(rho2_test=[lo, hi if np.isfinite(hi) else "inf"], n=int(b.sum()),
                              median=round(float(np.median(ratio[b])), 3) if b.any() else None,
                              p10=round(float(np.percentile(ratio[b], 10)), 3) if b.any() else None,
                              p90=round(float(np.percentile(ratio[b], 90)), 3) if b.any() else None))
    deficit = 1.0 - ratio
    # rho^2 = m^2/(u' Sigma u) with the per-cell condition covariance on every dataset, so one threshold
    # (rho^2 >= 3) and one set of signal-to-noise bins apply to all screens.
    sp = float(spearmanr(1.0 / np.maximum(rho2, 1e-9), deficit).correlation) if len(rows) > 2 else None
    bins = []
    for lo, hi in RHO2_BINS:
        b = (rho2 >= lo) & (rho2 < hi)
        bins.append(dict(rho2=[lo, hi if np.isfinite(hi) else "inf"], n=int(b.sum()),
                         median=round(float(np.median(ratio[b])), 3) if b.any() else None,
                         p10=round(float(np.percentile(ratio[b], 10)), 3) if b.any() else None,
                         p90=round(float(np.percentile(ratio[b], 90)), 3) if b.any() else None))
    return dict(dataset=label, n=len(rows), ratio_by_rho2_bin=bins,
                sensitivity_test_depth=dict(n_rho2_test_ge3=int(int_.sum()),
                                            median_ratio=round(float(np.median(ratio[int_])), 3) if int_.any() else None,
                                            p10_p90=[round(float(np.percentile(ratio[int_], q)), 3) for q in (10, 90)]
                                            if int_.any() else None,
                                            ratio_by_rho2_test_bin=test_bins),
                median_ratio_all=round(float(np.median(ratio)), 3),
                n_in_regime=int(inr.sum()),
                median_ratio_in_regime=round(float(np.median(ratio[inr])), 3) if inr.any() else None,
                median_r2_in_regime=round(float(np.median(r2[inr])), 4) if inr.any() else None,
                spearman_deficit_vs_inv_rho2=round(sp, 3) if sp is not None else None)


def load(name):
    p = os.path.join(FX, name)
    return json.load(open(p)) if os.path.exists(p) else None


ROWS = []
# Tahoe
t = load("tahoe_direct_curves_full.json")
if t:
    ROWS.append(agg(t["per_group"], "Tahoe-100M"))
# EmeraldBay
e = load("emeraldbay_falsification_full.json")
if e:
    ROWS.append(agg(e["per_group_slope"], "EmeraldBay"))
# Orion (present only after the pass4 re-stream)
for line in ("HCT116", "HEK293T"):
    o = load(f"orion_{line}_heldout.json")
    ROWS.append(agg(o["per_group"], f"Orion {line}") if o else dict(dataset=f"Orion {line}", n=0, pending=True))
# TRADE
for line, disp in (("jurkat", "TRADE Jurkat"), ("hepg2", "TRADE HepG2")):
    tr = load(f"trade_{line}_falsification.json")
    if tr:
        ROWS.append(agg(tr["rows"], disp))

hdr = ("| dataset | groups (N≥400) | median ratio (all) | n(ρ²≥3) | median ratio (ρ²≥3) | median R² (ρ²≥3) | "
       "Spearman deficit vs 1/ρ² |")
sep = "|" + "|".join(["---"] * 7) + "|"
out = [hdr, sep]
for r in ROWS:
    if r.get("pending"):
        out.append(f"| {r['dataset']} | *(re-stream running)* | | | | | |")
    elif r["n"] == 0:
        out.append(f"| {r['dataset']} | 0 (none eligible) | | | | | |")
    else:
        out.append(f"| {r['dataset']} | {r['n']:,} | {r['median_ratio_all']} | {r['n_in_regime']} | "
                   f"{r['median_ratio_in_regime']} | {r['median_r2_in_regime']} | "
                   f"{r['spearman_deficit_vs_inv_rho2']} |")
out += ["", "| dataset | " + " | ".join(f"ρ² {a:g}–{b:g}" if np.isfinite(b) else f"ρ² ≥ {a:g}" for a, b in RHO2_BINS) + " |",
        "|" + "|".join(["---"] * (len(RHO2_BINS) + 1)) + "|"]
for r in ROWS:
    if r.get("n", 0) == 0:
        continue
    cells = [(f"{b['median']} ({b['p10']}–{b['p90']}), n={b['n']}" if b["n"] else "–") for b in r["ratio_by_rho2_bin"]]
    out.append(f"| {r['dataset']} | " + " | ".join(cells) + " |")
out += ["", "Sensitivity: signal-to-noise at the smallest test depth (20 cells)", "",
        "| dataset | n(ρ²₂₀≥3) | median ratio (P10–P90) | " + " | ".join(
            f"ρ²₂₀ {a:g}–{b:g}" if np.isfinite(b) else f"ρ²₂₀ ≥ {a:g}" for a, b in RHO2_TEST_BINS) + " |",
        "|" + "|".join(["---"] * (len(RHO2_TEST_BINS) + 3)) + "|"]
for r in ROWS:
    if r.get("n", 0) == 0:
        continue
    st = r["sensitivity_test_depth"]
    cells = [(f"{b['median']} ({b['p10']}–{b['p90']}), n={b['n']}" if b["n"] else "–") for b in st["ratio_by_rho2_test_bin"]]
    pp = f"{st['median_ratio']} ({st['p10_p90'][0]}–{st['p10_p90'][1]})" if st["median_ratio"] is not None else "–"
    out.append(f"| {r['dataset']} | {st['n_rho2_test_ge3']} | {pp} | " + " | ".join(cells) + " |")
md = "\n".join(out)
print(md)
open(os.path.join(FX, "heldout_summary.md"), "w").write(md + "\n")
json.dump(dict(min_cells=NMIN, rows=ROWS), open(os.path.join(FX, "heldout_summary.json"), "w"), indent=1)
print("\nwrote fixtures/heldout_summary.{md,json}")
