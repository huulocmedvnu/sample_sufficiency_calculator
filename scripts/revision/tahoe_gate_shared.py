#!/usr/bin/env python
"""Decision test on Tahoe-100M against the shared DMSO_TF vehicle, with the exact-target count.

Every (drug x dose x line) condition that the engine classifies OVER at theta* = 0.1 rad against its real
pooled vehicle is downsampled to its quota n* (REPS draws without replacement from its own cells); the
root-mean-square angle to its full-depth direction (both against the same pooled vehicle centroid) is
compared with theta* and with 1.05 theta*. This is the shared-control check of the original submission,
now reporting how many conditions meet theta* itself. Because truth and subsample share the control
centroid and the subsample is drawn from the cells that define the reference, it exercises only the
treated-arm term; the split-sample analysis (tahoe_split_sample.py) removes both overlaps.

Writes fixtures/revision/tahoe_gate_shared.json and tahoe_gate_shared.csv.
"""
import os, sys, json, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src")); sys.path.insert(0, HERE)
from engine import compute
from pipelines import chemical
import tahoe_cells as tc

THETA = float(os.environ.get("THETA", "0.1")); REPS = int(os.environ.get("REPS", "200"))
OUT = os.path.join(tc.FIX, "revision"); os.makedirs(OUT, exist_ok=True)


def main():
    d = chemical.load("Tahoe-100M", control="shared-dmso")
    res = compute(d["mu_t"], d["mu_c"], d["n_t"], d["n_c"], d["Sigma"], theta=THETA)
    t, sums = tc.cond_table()
    cond, _ = tc.treated_and_controls(t, sums)
    cond["key"] = [f"{a}|{b}|{c}" for a, b, c in zip(cond.drug, cond.dose, cond.line)]
    pos = {k: i for i, k in enumerate(cond.key)}
    over = np.where(res["regime"] == "OVER")[0]
    units, jobs, refs, rows = [], [], [], []
    for i in over:
        key = str(d["cond_id"][i]); j = pos.get(key)
        if j is None:
            continue
        c = cond.iloc[j]
        assert c.N0 == int(d["n_t"][i]), key
        assert np.allclose(c.mu_t, d["mu_t"][i], atol=1e-3), key        # memmap centroid == pipeline centroid
        N = int(c.N0); n = int(min(max(np.ceil(res["n_star"][i]), 5), N - 1))
        u = tc.unit_dir(c.mu_t - d["mu_c"][i])
        jobs.append((len(units), "ALL", n, REPS, 1)); units.append(c.cids)
        refs.append(np.stack([d["mu_c"][i], u]))
        rows.append(dict(condition=key, N0=N, n_star=float(res["n_star"][i]), n_drawn=n,
                         m_corr=float(res["m_corr"][i]), n_c=float(d["n_c"][i])))
    up = os.path.join(tc.WORK, "gate_units.tsv"); tc.write_units(up, units)
    th2, _ = tc.draw(up, jobs, refs=np.array(refs), tag="gate")
    rms = np.array([np.sqrt(np.nanmean(x)) for x in th2])
    df = pd.DataFrame(rows); df["rms_rad"] = rms; df["rms_deg"] = np.degrees(rms)
    df.to_csv(os.path.join(OUT, "tahoe_gate_shared.csv"), index=False)
    k = len(df)
    out = dict(theta=THETA, reps=REPS, predicted_over=int(k),
               met_theta=int((rms <= THETA).sum()), met_1p05_theta=int((rms <= 1.05 * THETA).sum()),
               pct_met_theta=round(100 * float((rms <= THETA).mean()), 2),
               pct_met_1p05_theta=round(100 * float((rms <= 1.05 * THETA).mean()), 2),
               median_rms_deg=round(float(np.degrees(np.median(rms))), 3),
               p95_rms_deg=round(float(np.degrees(np.percentile(rms, 95))), 3),
               max_rms_deg=round(float(np.degrees(rms.max())), 3),
               generator="scripts/revision/tahoe_gate_shared.py")
    json.dump(out, open(os.path.join(OUT, "tahoe_gate_shared.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
