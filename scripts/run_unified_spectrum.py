"""
Run the unified engine over all six screens and write the canonical fixtures + Table 5.

ONE engine (src/engine.py), TWO data pipelines (src/pipelines/{chemical,genetic}.py). Fixes audit
findings #1-#9: single computation, real n_c, bias-correction + snr>1.5 detection for every dataset,
full two-arm quota (no hardcoded arm factor), spectrum over all conditions (no cell-count filter).

Chemical HEADLINE control = per-line mean (large pool), the same reference the held-out test uses.
Tahoe's real vehicle-matched shared DMSO control is reported separately (finding #9).

Writes:
  fixtures/unified_spectrum.json   aggregate summary for all six screens (+ Tahoe shared-DMSO finding)
  fixtures/unified_spectrum_per_condition.npz   per-condition m_raw/m_corr/n_t/n_c/n_star/regime
  fixtures/spectrum_summary.md     Table 5 (two blocks)
"""
import os, sys, json, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from engine import compute, summarize
from pipelines import chemical, genetic

FX = os.path.join(os.path.dirname(__file__), "..", "fixtures")
UNIT = {"Tahoe-100M": "drug × dose × line", "EmeraldBay": "sample × line (= drug × dose × line)",
        "Orion HCT116": "gene × line", "Orion HEK293T": "gene × line",
        "TRADE Jurkat": "gene × line", "TRADE HepG2": "gene × line"}


def run(d):
    r = compute(d["mu_t"], d["mu_c"], d["n_t"], d["n_c"], d["Sigma"])
    s = summarize(r); s["name"] = d["dataset"]; s["modality"] = d["modality"]
    s["control_type"] = d["control_type"]; s["unit"] = UNIT.get(d["dataset"], "")
    return s, r


def genetic_table(r):
    """Table 3 quantities for a genetic screen (engine output): detectable share, over/under, median quota and
    median deficit (quota / acquired depth) among detectable knockdowns, and the share with no finite quota
    (n* = infinity) among detectable and among all knockdowns."""
    det = r["detectable"]; fin = np.isfinite(r["n_star"]); reg = r["regime"]
    nd = int(det.sum())
    df = det & fin
    return dict(detectable_pct=round(100.0 * nd / len(det), 1),
                det_pct_over=round(100.0 * np.count_nonzero(det & (reg == "OVER")) / nd, 1),
                det_pct_under=round(100.0 - 100.0 * np.count_nonzero(det & (reg == "OVER")) / nd, 1),
                det_median_n_star=round(float(np.median(r["n_star"][df]))),
                det_median_deficit=round(float(np.median(r["n_star"][df] / r["n_t"][df])), 1),
                pct_infinite_among_detectable=round(100.0 * np.count_nonzero(det & ~fin) / nd, 1),
                pct_infinite_among_all=round(100.0 * np.count_nonzero(~fin) / len(det), 1),
                median_m_min=round(float(np.median(r["m_min"])), 2))


def main():
    # HEADLINE: Tahoe references its REAL vehicle-matched shared DMSO pool (gap 2 decision).
    specs = [chemical.load("Tahoe-100M", control="shared-dmso"), chemical.load("EmeraldBay"),
             genetic.load("orion_HCT116"), genetic.load("orion_HEK293T"),
             genetic.load("trade_jurkat"), genetic.load("trade_hepg2")]
    summaries = []; percond = {}; tahoe = None
    for d in specs:
        s, r = run(d); summaries.append(s)
        key = s["name"].replace(" ", "_")
        percond[f"{key}_m_raw"] = r["m_raw"]; percond[f"{key}_m_corr"] = r["m_corr"]
        percond[f"{key}_n_t"] = r["n_t"]; percond[f"{key}_n_c"] = r["n_c"]
        percond[f"{key}_n_star"] = np.where(np.isfinite(r["n_star"]), r["n_star"], -1.0)
        percond[f"{key}_regime"] = np.array([str(x) for x in r["regime"]])
        if d["dataset"] == "Tahoe-100M":
            tahoe = (d["cond_id"], r)
        if d["modality"] == "genetic":
            s["table3"] = genetic_table(r)

    # per-dose breakdown for Tahoe (Supplementary Table S2). median_m is the bias-corrected magnitude,
    # matching Table 5 (median_m_raw is emitted alongside for transparency); regime over ALL conditions.
    cond_id, r = tahoe
    dose = np.array([c.split("|")[1] for c in cond_id], float); reg = r["regime"]
    pd_rows = ["dose_uM,n,pct_OVER,pct_UNDER,pct_GHOST,pct_POOL,pct_NOTDET,median_m,median_m_raw"]
    for dz in sorted(set(dose)):
        mask = dose == dz; N = int(mask.sum())
        pc = lambda k: round(100.0 * np.count_nonzero(reg[mask] == k) / N, 1)
        pd_rows.append(f"{dz},{N},{pc('OVER')},{pc('UNDER')},{pc('GHOST')},{pc('POOL-LIMITED')},"
                       f"{pc('NOT-DETECTABLE')},{round(float(np.median(r['m_corr'][mask])),3)},"
                       f"{round(float(np.median(r['m_raw'][mask])),3)}")
    open(os.path.join(FX, "tahoe_per_dose.csv"), "w").write("\n".join(pd_rows) + "\n")

    # per-condition table of the headline spectrum (pooled shared vehicle), one row per (drug, dose, line)
    import pandas as pd
    cl = pd.read_parquet(os.path.join(chemical.TAHOE_META, "cell_line_metadata.parquet"))
    cname = dict(zip(cl.Cell_ID_Cellosaur, cl.cell_name))
    parts = [c.split("|") for c in cond_id]
    pd.DataFrame(dict(drug=[p[0] for p in parts], dose_uM=[float(p[1]) for p in parts], cvcl=[p[2] for p in parts],
                      cell_line=[cname.get(p[2], "") for p in parts], N0=r["n_t"].astype(int),
                      n_c=np.round(r["n_c"], 1), m_raw=np.round(r["m_raw"], 4), m_corr=np.round(r["m_corr"], 4),
                      m_min=np.round(r["m_min"], 4), n_star=np.round(r["n_star"], 1), regime=r["regime"])
                 ).to_csv(os.path.join(FX, "tahoe_quota_per_condition.csv"), index=False)

    # sensitivity: Tahoe referenced to the per-line mean (large pool) instead of the true vehicle
    ssens, _ = run(chemical.load("Tahoe-100M", control="per-line-mean"))
    ssens["name"] = "Tahoe-100M (per-line-mean sensitivity)"

    out = dict(headline=summaries, sensitivity=ssens,
               note="Unified engine, REAL diagonal within-Sigma. HEADLINE Tahoe control = real shared "
                    "DMSO vehicle (n_c~1,500, control-pool-limited); sensitivity = per-line mean (large pool).")
    json.dump(out, open(os.path.join(FX, "unified_spectrum.json"), "w"), indent=1)
    np.savez_compressed(os.path.join(FX, "unified_spectrum_per_condition.npz"), **percond)

    # ---- Table 5: two blocks (detectability sums to 100; sufficiency over the denominator) ----
    hdr = ("| screen | unit | n | det. % | not-det. % | over % | under % | ghost % | pool-lim % | denom. | "
           "\\(\\sigma^2\\) | med. \\(m\\) | med. depth | C bound |")
    sep = "|" + "|".join("-" * w for w in [13, 11, 6, 6, 7, 6, 6, 6, 7, 9, 6, 6, 8, 6]) + "|"
    lines = [hdr, sep]
    for s in summaries:
        denom = "all conditions"
        lines.append(f"| {s['name']} | {s['unit']} | {s['n_conditions']:,} | {s['detectable_pct']} | "
                     f"{s['not_detectable_pct']} | {s['pct_over']} | {s['pct_under']} | {s['pct_ghost']} | "
                     f"{s['pct_pool_limited']} | {denom} | {s['sigma2']} | {s['median_m_corr']} | "
                     f"{s['median_n_t']:,} | {s['C_largepool']:,} |")
    md = "\n".join(lines)
    open(os.path.join(FX, "spectrum_summary.md"), "w").write(md + "\n")
    print(md)
    print("\n=== Tahoe per-line-mean sensitivity ===")
    print(f"  det {ssens['detectable_pct']}%  over {ssens['pct_over']}  under {ssens['pct_under']}  "
          f"ghost {ssens['pct_ghost']}  pool {ssens['pct_pool_limited']}")
    print("\n=== per-dose (Table S2), median_m = bias-corrected (median_m_raw alongside) ===")
    print("\n".join(pd_rows))


if __name__ == "__main__":
    main()
