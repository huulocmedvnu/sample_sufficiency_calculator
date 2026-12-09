"""
Pass 2 (TRADE): parameter-free downsample-and-measure test, with the same definitions as the chemical and
Orion screens (scripts/tahoe_recompute/pass4b_curves.py, scripts/emeraldbay_recompute/pass4_falsification.py,
scripts/orion_recompute/pass4_heldout_stream.py).

For each knockdown with N >= 120 cells (summaries are reported at the common threshold N >= 400 and,
as a sensitivity analysis, at N >= 120):
  * reference direction u from ALL N cells against the NTC centroid, m = ||mu_N - mu_NTC||;
  * Sigma = the knockdown's own per-cell covariance; signal-to-noise rho^2 = m^2 / (u' Sigma u), a per-cell
    quantity identical to the other screens (no division by the group size);
  * for a geometric depth grid n <= N/2, R subsamples WITHOUT replacement (Rust engine rust/quotacheck),
    realized theta^2(n) = mean squared angle to u;
  * prediction theta^2(n) = tr(P Sigma P)/m^2 * (1/n - 1/N), slope through the origin with no fitted parameter.

Outputs -> fixtures/trade_<line>_falsification.json (+ per-knockdown rows).
"""
import os, sys, json, argparse, subprocess, numpy as np
from scipy.stats import spearmanr
DATA_ROOT = os.environ.get("DATA_ROOT", "/mnt/hdd2/loc-tran")  # root of the raw and intermediate data (see docs/PIPELINE.md)

ROOT = os.path.normpath(os.path.join(os.path.dirname(__file__), "..", ".."))
BIN = os.environ.get("QUOTACHECK", os.path.join(ROOT, "rust", "quotacheck", "target", "release", "quotacheck"))


def rust(*a):
    subprocess.run([BIN, *map(str, a)], check=True)


def summarize(R, min_N, rho2_min):
    R = [r for r in R if r["N"] >= min_N]
    inreg = [r for r in R if r["rho2"] >= rho2_min]
    strong = [r for r in R if r["m"] > 4.0]
    med = lambda xs: float(np.median(xs)) if xs else None
    sp = (float(spearmanr([1 - r["ratio"] for r in R], [1.0 / r["rho2"] for r in R]).correlation)
          if len(R) > 5 else None)
    return dict(min_N=min_N, n_knockdowns_tested=len(R), rho2_min=rho2_min, n_in_regime=len(inreg),
                median_ratio_all=med([r["ratio"] for r in R]),
                median_ratio_in_regime=med([r["ratio"] for r in inreg]),
                median_r2_in_regime=med([r["r2"] for r in inreg]),
                n_strong=len(strong), median_ratio_strong=med([r["ratio"] for r in strong]),
                median_r2_strong=med([r["r2"] for r in strong]),
                max_rho2=max([r["rho2"] for r in R]) if R else None,
                spearman_deficit_vs_inv_rho2=sp)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--line", required=True)
    ap.add_argument("--dir", default=os.path.join(DATA_ROOT, "trade_work/out"))
    ap.add_argument("--out-fixtures", default="fixtures")
    ap.add_argument("--min-N", type=int, default=120)
    ap.add_argument("--reps", type=int, default=200)
    ap.add_argument("--ngrid", type=int, default=8)
    ap.add_argument("--rho2-min", type=float, default=3.0)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    b = np.load(os.path.join(args.dir, args.line, "basis.npz"), allow_pickle=True)
    coords = b["coords"].astype(np.float32); gene = b["gene"].astype(str); ntc = str(b["ntc_label"])
    d = coords.shape[1]
    genes, gid = np.unique(gene, return_inverse=True)
    work = os.path.join(args.dir, args.line, "quotacheck"); os.makedirs(work, exist_ok=True)
    coords.tofile(os.path.join(work, "coords.f32")); gid.astype(np.int32).tofile(os.path.join(work, "condid.i32"))
    rust("sort", "--coords", os.path.join(work, "coords.f32"), "--condid", os.path.join(work, "condid.i32"),
         "--rows", len(gid), "--d", d, "--nconds", len(genes), "--out", os.path.join(work, "sorted"))
    order = np.argsort(gid, kind="stable"); X = coords[order].astype(np.float64)
    bnd = np.searchsorted(gid[order], np.arange(len(genes) + 1))
    ni = int(np.where(genes == ntc)[0][0]); mu_ntc = X[bnd[ni]:bnd[ni + 1]].mean(0)

    groups, jobs, refs = [], [], []
    for k, g in enumerate(genes):
        N = int(bnd[k + 1] - bnd[k])
        if k == ni or N < args.min_N:
            continue
        C = X[bnd[k]:bnd[k + 1]]; v = C.mean(0) - mu_ntc; m = float(np.linalg.norm(v))
        if m == 0:
            continue
        u = v / m; Sig = np.cov(C.T); uSu = float(u @ Sig @ u); trPSP = float(np.trace(Sig)) - uSu
        grid = np.unique(np.geomspace(20, max(21, N // 2), args.ngrid).astype(int)); grid = grid[grid < N]
        groups.append(dict(gene_target=g, N=N, m=m, rho2=m * m / uSu, pred_slope=trPSP / m ** 2, grid=grid,
                           j0=len(jobs)))
        for n in grid:
            jobs.append((k, "ALL", int(n), args.reps, args.seed)); refs.append(np.stack([mu_ntc, u]))
    up = os.path.join(work, "units.tsv")
    with open(up, "w") as f:
        f.write("\n".join(str(k) for k in range(len(genes))) + "\n")
    jp = os.path.join(work, "jobs.tsv")
    with open(jp, "w") as f:
        f.write("\n".join(" ".join(map(str, j)) for j in jobs) + "\n")
    np.asarray(refs, dtype=np.float64).tofile(os.path.join(work, "refs.f64"))
    rust("draw", "--sorted", os.path.join(work, "sorted"), "--d", d, "--units", up, "--jobs", jp,
         "--refs", os.path.join(work, "refs.f64"), "--out-theta2", os.path.join(work, "theta2.f64"))
    th2 = np.fromfile(os.path.join(work, "theta2.f64")).reshape(len(jobs), args.reps).mean(1)

    rows = []
    for g in groups:
        xs = 1.0 / g["grid"] - 1.0 / g["N"]; ys = th2[g["j0"]:g["j0"] + len(g["grid"])]
        fit = float((xs @ ys) / (xs @ xs))
        ss_res = float(((ys - fit * xs) ** 2).sum()); ss_tot = float(((ys - ys.mean()) ** 2).sum())
        rows.append(dict(gene_target=g["gene_target"], N=g["N"], m=round(g["m"], 4), rho2=round(g["rho2"], 4),
                         pred_slope=g["pred_slope"], fit_slope=fit, ratio=fit / g["pred_slope"],
                         r2=1 - ss_res / ss_tot if ss_tot > 0 else float("nan")))
    out = dict(line=args.line, reps=args.reps, rho2_definition="m^2 / (u' Sigma u), per-cell condition covariance",
               summary_N400=summarize(rows, 400, args.rho2_min), summary_N120=summarize(rows, 120, args.rho2_min),
               rows=rows)
    os.makedirs(args.out_fixtures, exist_ok=True)
    json.dump(out, open(os.path.join(args.out_fixtures, f"trade_{args.line}_falsification.json"), "w"), indent=1)
    for k in ("summary_N400", "summary_N120"):
        print(f"[{args.line}] {k}: {json.dumps(out[k])}")


if __name__ == "__main__":
    main()
