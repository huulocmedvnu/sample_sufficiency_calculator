#!/usr/bin/env python
"""Direct measurement: are two different conditions more similar when they were measured on the same plate?

Data: the public pseudobulk differential-expression table of Tahoe-100M (Hugging Face dataset tahoebio/Tahoe-100M,
metadata/pseudobulk_differential_expression), restricted to plate 6 and plate 14, which share their drugs. Each
comparison is one drug at one concentration in one cell line on one plate, against the vehicle of that plate. Its
effect vector is the log2 fold change over genes.

For every cell line and every pair of different conditions i and j measured on both plates:
    same plate        cos(plate 6 i, plate 6 j)  and  cos(plate 14 i, plate 14 j)
    different plates  cos(plate 6 i, plate 14 j) and  cos(plate 14 i, plate 6 j)
The conditions are the same in both rows, so the difference isolates what a shared plate and vehicle add.

Usage: python same_plate_similarity.py <directory with lfc.npy, se.npy, basemean.npy, comparisons.json> [output.json]
"""
import json, os, sys
import numpy as np

D = sys.argv[1]
comps = json.load(open(os.path.join(D, "comparisons.json")))
lfc = np.load(os.path.join(D, "lfc.npy"), mmap_mode="r")
se = np.load(os.path.join(D, "se.npy"), mmap_mode="r")
bm = np.load(os.path.join(D, "basemean.npy"), mmap_mode="r")
lines = list(dict.fromkeys(c["line"] for c in comps))
MIN_CELLS = int(os.environ.get("MIN_CELLS", "100"))      # treated cells required on both plates
MIN_CONDITIONS = 20                                      # conditions required per cell line


def unit(x):
    return x / np.linalg.norm(x, axis=1, keepdims=True)


def line_stats(line, n_genes, use_z=False):
    """Cosine similarities of one cell line, on its `n_genes` most expressed genes with a finite fold change everywhere."""
    idx = {p: {(c["drug"], c["conc"]): j for j, c in enumerate(comps) if c["line"] == line and c["plate"] == p} for p in ("6", "14")}
    keys = sorted(k for k in set(idx["6"]) & set(idx["14"])               # at least MIN_CELLS treated cells on both plates
                  if min(comps[idx["6"][k]]["n_cells_trt"], comps[idx["14"][k]]["n_cells_trt"]) >= MIN_CELLS)
    if len(keys) < MIN_CONDITIONS:
        return None                                   # cell line with too few cells on these plates
    ia, ib = np.array([idx["6"][k] for k in keys], dtype=int), np.array([idx["14"][k] for k in keys], dtype=int)
    rows = np.concatenate([ia, ib])
    L, S, B = np.asarray(lfc[rows]), np.asarray(se[rows]), np.asarray(bm[rows])
    ok = np.isfinite(L).all(0) & np.isfinite(S).all(0) & (S > 0).all(0)
    med = np.where(ok, np.median(B, axis=0), -1.0)
    genes = np.argsort(-med)[:n_genes]
    assert ok[genes].all(), "fewer usable genes than requested"
    X = (L[:, genes] / S[:, genes]) if use_z else L[:, genes]
    n = len(keys); A, Bm = X[:n], X[n:]
    ua, ub = unit(A), unit(Bm)
    caa, cbb, cab = ua @ ua.T, ub @ ub.T, ua @ ub.T
    off = ~np.eye(n, dtype=bool); iu = np.triu_indices(n, 1)
    same = (caa[iu] + cbb[iu]) / 2.0                         # same plate, different conditions
    cross = (cab[iu] + cab.T[iu]) / 2.0                      # different plates, different conditions
    # inner products: the excess is the variance of the component common to all conditions of a plate
    gaa, gbb, gab = A @ A.T, Bm @ Bm.T, A @ Bm.T
    excess_inner = (gaa[off].mean() + gbb[off].mean()) / 2.0 - gab[off].mean()
    sq_len = (np.diag(gaa).mean() + np.diag(gbb).mean()) / 2.0
    dd = A - Bm; gdd = dd @ dd.T
    # nearest other vector among the 2n - 1 others: is it on the same plate, and is it the same condition?
    full = np.block([[caa, cab], [cab.T, cbb]]); np.fill_diagonal(full, -np.inf)
    nn = full.argmax(1); plate_of = np.repeat([0, 1], n)
    nn_same_plate = float(np.mean(plate_of[nn] == plate_of)); nn_replicate = float(np.mean(nn == (np.arange(2 * n) + n) % (2 * n)))
    length = np.sqrt(np.concatenate([np.diag(gaa), np.diag(gbb)]))
    cells = np.array([[comps[j]["n_cells_trt"], comps[j]["n_cells_ctrl"]] for j in rows])
    return dict(line=line, conditions=n, genes=int(len(genes)), same=same, cross=cross, replicate=np.diag(cab).copy(),
                excess_inner=float(excess_inner), sq_len=float(sq_len),
                shared_share_of_plate_difference=float(gdd[off].mean() / np.diag(gdd).mean()),
                nn_same_plate=nn_same_plate, nn_replicate=nn_replicate,
                pair_len=np.sqrt(((np.diag(gaa)[iu[0]] * np.diag(gaa)[iu[1]]) ** 0.5 + (np.diag(gbb)[iu[0]] * np.diag(gbb)[iu[1]]) ** 0.5) / 2.0),
                median_len=float(np.median(length)), vehicle_cells=float(np.median(cells[:, 1])), treated_cells=float(np.median(cells[:, 0])))


def summarize(n_genes, use_z=False):
    R = [r for r in (line_stats(l, n_genes, use_z) for l in lines) if r is not None]
    same, cross, rep = (np.concatenate([r[k] for r in R]) for k in ("same", "cross", "replicate"))
    ex = same - cross; plen = np.concatenate([r["pair_len"] for r in R])
    q = np.quantile(plen, [1 / 3, 2 / 3]); ter = np.digitize(plen, q)
    per_line_excess = np.array([float(np.mean(r["same"] - r["cross"])) for r in R])
    inv_nc = np.array([1.0 / r["vehicle_cells"] for r in R])
    vc = np.array([r["vehicle_cells"] for r in R]); tv = np.digitize(vc, np.quantile(vc, [1 / 3, 2 / 3]))
    return dict(
        vectors="log2 fold change / standard error" if use_z else "log2 fold change", genes_per_cell_line=n_genes,
        cell_lines=len(R), conditions_per_cell_line=int(np.median([r["conditions"] for r in R])), conditions=int(sum(r["conditions"] for r in R)), pairs_of_different_conditions=int(len(same)),
        cosine_same_plate_different_conditions=dict(mean=round(float(same.mean()), 3), median=round(float(np.median(same)), 3)),
        cosine_different_plates_different_conditions=dict(mean=round(float(cross.mean()), 3), median=round(float(np.median(cross)), 3)),
        cosine_same_condition_different_plates=dict(mean=round(float(rep.mean()), 3), median=round(float(np.median(rep)), 3)),
        excess_same_plate=dict(mean=round(float(ex.mean()), 3), median=round(float(np.median(ex)), 3),
                               pct_pairs_positive=round(100 * float(np.mean(ex > 0)), 1),
                               per_cell_line_min_median_max=[round(float(v), 3) for v in (per_line_excess.min(), np.median(per_line_excess), per_line_excess.max())],
                               cell_lines_positive=int((per_line_excess > 0).sum())),
        same_condition_minus_different_conditions_on_different_plates=round(float(rep.mean() - cross.mean()), 3),
        excess_by_vehicle_cells_of_the_cell_line=[dict(vehicle_cells=[int(vc[tv == t].min()), int(vc[tv == t].max())], cell_lines=int((tv == t).sum()),
                                                       excess=round(float(per_line_excess[tv == t].mean()), 3)) for t in range(3)],
        excess_by_length_of_the_pair={name: round(float(ex[ter == t].mean()), 3) for t, name in enumerate(("shortest third", "middle third", "longest third"))},
        pct_same_condition_cosine_below_median_same_plate_cosine=round(100 * float(np.mean(rep < np.median(same))), 1),
        shared_variance_over_squared_length=round(float(np.mean([r["excess_inner"] / r["sq_len"] for r in R])), 3),
        shared_share_of_plate_difference=round(float(np.mean([r["shared_share_of_plate_difference"] for r in R])), 3),
        pct_nearest_other_vector_on_same_plate=round(100 * float(np.mean([r["nn_same_plate"] for r in R])), 1),
        pct_nearest_other_vector_is_same_condition_on_other_plate=round(100 * float(np.mean([r["nn_replicate"] for r in R])), 1),
        correlation_of_per_line_excess_with_inverse_vehicle_cells=round(float(np.corrcoef(per_line_excess, inv_nc)[0, 1]), 2),
        median_cells_per_comparison=dict(treated=round(float(np.median([r["treated_cells"] for r in R]))), vehicle=round(float(np.median([r["vehicle_cells"] for r in R])))))


if __name__ == "__main__":
    out = dict(source="tahoebio/Tahoe-100M, metadata/pseudobulk_differential_expression, plates 6 and 14",
               comparisons=len(comps), cell_lines=len(lines), min_treated_cells_on_both_plates=MIN_CELLS,
               min_conditions_per_cell_line=MIN_CONDITIONS,
               primary=summarize(5000),
               sensitivity=[summarize(2000), summarize(10000), summarize(5000, use_z=True)])
    print(json.dumps(out, indent=1))
    if len(sys.argv) > 2:
        json.dump(out, open(sys.argv[2], "w"), indent=1)
