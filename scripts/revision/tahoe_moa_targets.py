#!/usr/bin/env python
"""Worked example for the choice of angular target: mechanism-of-action neighbours at 5.7 versus 17.2 degrees.

Design (fixed before the run):
  * Nodes: (drug, line) conditions at the top dose (5 uM) of Tahoe-100M against the pooled DMSO_TF vehicle
    of their plate(s), restricted to drugs with a fine mechanism label (drug_metadata `moa-fine`, excluding
    unclear/none) that is shared by at least two drugs.
  * For each target theta* in {0.1, 0.3} rad the engine gives each node's quota against its real vehicle.
    The node is sampled at its quota (at least 5 cells) when the quota is finite and below the acquired
    depth N0, and at N0 otherwise.
  * REPS repeated subsamples of the treated cells (real cells, Rust engine); direction = subsample centroid
    minus the vehicle centroid.
  * Outcome: within each cell line, the nearest other-drug node by cosine similarity carries the same
    mechanism label (top-1 hit). Reported for all nodes and for nodes resolved at the loose target.
  * Chance level: labels permuted across drugs (a drug keeps one label in every line), PERM permutations
    on the full-depth directions.
  * Cells: treated cells used at each target; for nodes the tight target leaves unresolved, the vehicle
    pool that would make the acquired treated depth sufficient (the two-arm quota with the roles of the
    arms exchanged).

Writes fixtures/revision/tahoe_moa_targets.json.
"""
import os, sys, json, ast, numpy as np, pandas as pd, pyarrow.parquet as pq
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src")); sys.path.insert(0, HERE)
from engine import compute, quota_two_arm
import tahoe_cells as tc

DOSE = 5.0; TARGETS = (0.1, 0.3); REPS = int(os.environ.get("REPS", "50")); PERM = int(os.environ.get("PERM", "1000"))
OUT = os.path.join(tc.FIX, "revision"); os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(20261209)


def top1_hit(U, lines, drugs, labels):
    """Per-node top-1 same-label indicator for nearest other-drug node in the same line."""
    hit = np.zeros(len(U), bool)
    for l in np.unique(lines):
        ix = np.where(lines == l)[0]
        S = U[ix] @ U[ix].T
        S[drugs[ix][:, None] == drugs[ix][None, :]] = -np.inf
        nn = ix[np.argmax(S, axis=1)]
        hit[ix] = labels[nn] == labels[ix]
    return hit


def main():
    ell = tc.ell_tahoe()
    t, sums = tc.cond_table()
    cond, ctrl = tc.treated_and_controls(t, sums)
    dm = pq.read_table(os.path.join(tc.META, "drug_metadata.parquet")).to_pandas().set_index("drug")
    moa = dm["moa-fine"].fillna("unclear").astype(str)
    c = cond[np.isclose(cond.dose, DOSE)].copy()
    c["label"] = c.drug.map(moa).fillna("unclear")
    c = c[~c.label.str.lower().isin(["unclear", "none", "", "nan"])]
    shared = c.groupby("label").drug.nunique(); c = c[c.label.isin(shared[shared >= 2].index)]
    c = c[[all((p, l) in ctrl for p in ps) for ps, l in zip(c.plates, c.line)]].reset_index(drop=True)
    # treated-weighted matched vehicle and effective pool, as in src/pipelines/chemical.py
    mu_c, n_c = [], []
    for _, r in c.iterrows():
        g = t[(t.drug == r.drug) & np.isclose(t.dose, r.dose) & (t.line == r.line)]
        w = g.groupby("plate").n.sum()
        mu_c.append(sum(w[p] * ctrl[(p, r.line)]["mu"] for p in w.index) / w.sum())
        n_c.append(w.sum() ** 2 / sum(w[p] ** 2 / ctrl[(p, r.line)]["n"] for p in w.index))
    mu_c = np.array(mu_c); n_c = np.array(n_c); N0 = c.N0.values.astype(float); mu_t = np.stack(c.mu_t)
    lines = c.line.values; drugs = c.drug.values; labels = c.label.values
    U_full = tc.unit_dir(mu_t - mu_c)
    full_hit = top1_hit(U_full, lines, drugs, labels)

    # chance level: permute labels across drugs
    udr = np.unique(drugs); lab_of = dict(zip(drugs, labels)); base = np.array([lab_of[x] for x in udr])
    perm = []
    for _ in range(PERM):
        mp = dict(zip(udr, rng.permutation(base)))
        perm.append(top1_hit(U_full, lines, drugs, np.array([mp[x] for x in drugs])).mean())
    perm = np.array(perm)

    up = os.path.join(tc.WORK, "moa_units.tsv"); tc.write_units(up, list(c.cids))
    res, per_target = {}, {}
    for th in TARGETS:
        r = compute(mu_t, mu_c, N0, n_c, np.diag(ell), theta=th)
        q = r["n_star"]; resolved = r["regime"] == "OVER"
        n_use = np.where(np.isfinite(q) & (q < N0), np.maximum(np.ceil(np.nan_to_num(q, posinf=0)), 5), N0).astype(int)
        jobs = [(i, "ALL", int(n_use[i]), REPS, 3) for i in range(len(c))]
        _, cen = tc.draw(up, jobs, centroids=True, tag=f"moa{th}")
        C = np.stack(cen, 1)                                    # (REPS, nodes, D)
        hits = np.array([top1_hit(tc.unit_dir(C[k] - mu_c), lines, drugs, labels) for k in range(REPS)])
        res[th] = dict(r=r, resolved=resolved, n_use=n_use, hits=hits)
    loose = res[TARGETS[1]]["resolved"]
    for th in TARGETS:
        x = res[th]; h = x["hits"].mean(1); hl = x["hits"][:, loose].mean(1)
        rq = x["r"]
        per_target[f"{th:g}"] = dict(
            theta_deg=round(float(np.degrees(th)), 1),
            nodes_resolved=int(x["resolved"].sum()), nodes_pool_limited=int((rq["regime"] == "POOL-LIMITED").sum()),
            treated_cells_used=int(x["n_use"].sum()),
            treated_cells_used_loose_resolved_nodes=int(x["n_use"][loose].sum()),
            top1_hit_all=[round(float(h.mean()), 4), round(float(h.std()), 4)],
            top1_hit_loose_resolved=[round(float(hl.mean()), 4), round(float(hl.std()), 4)])
    tight = res[TARGETS[0]]["r"]
    unresolved = tight["regime"] != "OVER"
    need_c = quota_two_arm(tight["trPSP"], tight["m_corr"] ** 2, N0, TARGETS[0])   # vehicle pool that makes N0 enough
    fin = unresolved & np.isfinite(need_c) & tight["detectable"]
    out = dict(
        generator="scripts/revision/tahoe_moa_targets.py", dose_uM=DOSE, reps=REPS, permutations=PERM,
        nodes=int(len(c)), drugs=int(len(udr)), labels=int(len(set(labels))), lines=int(len(set(lines))),
        full_depth_top1_hit=round(float(full_hit.mean()), 4),
        full_depth_top1_hit_loose_resolved=round(float(full_hit[loose].mean()), 4),
        chance_top1=dict(mean=round(float(perm.mean()), 4), p2p5_p97p5=[round(float(np.percentile(perm, q)), 4) for q in (2.5, 97.5)]),
        targets=per_target,
        tight_target_unresolved=int(unresolved.sum()),
        tight_target_fixable_by_larger_vehicle=int(fin.sum()),
        tight_target_not_fixable_with_acquired_treated_depth=int((unresolved & tight["detectable"] & ~np.isfinite(need_c)).sum()),
        vehicle_pool_needed_median=round(float(np.median(need_c[fin])), 0) if fin.any() else None,
        vehicle_pool_actual_median=round(float(np.median(n_c[fin])), 0) if fin.any() else None,
        vehicle_pool_fold_median=round(float(np.median(need_c[fin] / n_c[fin])), 2) if fin.any() else None)
    json.dump(out, open(os.path.join(OUT, "tahoe_moa_targets.json"), "w"), indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
