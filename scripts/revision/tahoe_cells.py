"""Shared access layer for the per-cell Tahoe-100M analyses of the revision.

The per-cell PCA(50) coordinates written by scripts/tahoe_recompute/pass4a_stream.py are sorted once by
condition with the Rust engine (rust/quotacheck, subcommand `sort`), so that every resampling analysis
reads each condition as one contiguous block. This module builds the condition tables (treated
drug x dose x line conditions, DMSO_TF vehicle pools per plate x line) and wraps the Rust subcommands.

Environment:
  TAHOE_PASS4   directory with coords.f32, condid.i32, ckpt.npz        (default below)
  CQ_WORK       working directory on fast local disk (sorted copy, job files, outputs)
  QUOTACHECK    path of the quotacheck binary
"""
import os, ast, json, subprocess, numpy as np, pandas as pd, pyarrow.parquet as pq
DATA_ROOT = os.environ.get("DATA_ROOT", "/mnt/hdd2/loc-tran")  # root of the raw and intermediate data (see docs/PIPELINE.md)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
FIX = os.path.join(ROOT, "fixtures")
PASS4 = os.environ.get("TAHOE_PASS4", os.path.join(DATA_ROOT, "tahoe_work/pass4"))
META = os.environ.get("TAHOE_META", os.path.join(DATA_ROOT, "tahoe_work/meta/metadata"))
WORK = os.environ.get("CQ_WORK", os.path.join(DATA_ROOT, "work/cellquota"))
BIN = os.environ.get("QUOTACHECK", os.path.join(ROOT, "rust", "quotacheck", "target", "release", "quotacheck"))
SORTED = os.path.join(WORK, "sorted")
D = 50
CTRL = "DMSO_TF"


def ell_tahoe():
    """Atlas-pooled within-condition per-PC variances (the operational diagonal Sigma)."""
    return np.array(json.load(open(os.path.join(FIX, "chemical_within_cov.json")))["tahoe"]["ell"])


def ensure_sorted():
    z = np.load(os.path.join(PASS4, "ckpt.npz"), allow_pickle=True)
    rows, K = int(z["cursor"]), len(z["cond_keys"])
    if not os.path.exists(os.path.join(SORTED, "offsets.u64")):
        run("sort", "--coords", os.path.join(PASS4, "coords.f32"), "--condid", os.path.join(PASS4, "condid.i32"),
            "--rows", rows, "--d", D, "--nconds", K, "--out", SORTED)
    if not os.path.exists(os.path.join(WORK, "stats", "counts.u64")):
        run("stats", "--sorted", SORTED, "--d", D, "--out", os.path.join(WORK, "stats"))


def run(*args):
    subprocess.run([BIN, *map(str, args)], check=True)


def cond_table():
    """One row per memmap condition id (sample x line): sample, plate, drug, dose, line, n, centroid."""
    ensure_sorted()
    z = np.load(os.path.join(PASS4, "ckpt.npz"), allow_pickle=True)
    keys = [str(k) for k in z["cond_keys"]]
    sm = pq.read_table(os.path.join(META, "sample_metadata.parquet")).to_pandas()
    sm["dose"] = sm.drugname_drugconc.map(lambda s: float(ast.literal_eval(s)[0][1]) if s else np.nan)
    meta = sm.set_index("sample")[["plate", "drug", "dose"]]
    t = pd.DataFrame({"cid": np.arange(len(keys)), "sample": [k.rsplit("|", 1)[0] for k in keys],
                      "line": [k.rsplit("|", 1)[1] for k in keys]})
    t = t.join(meta, on="sample")
    cnt = np.fromfile(os.path.join(WORK, "stats", "counts.u64"), dtype=np.uint64).astype(np.int64)
    sums = np.fromfile(os.path.join(WORK, "stats", "sums.f64")).reshape(-1, D)
    t["n"] = cnt
    return t, sums


def treated_and_controls(t, sums):
    """Treated conditions (drug, dose, line) and vehicle pools (plate, line), as in src/pipelines/chemical.py.

    Returns (cond, ctrl): cond has one row per (drug, dose, line) with its memmap ids, plates, N0 and
    centroid; ctrl maps (plate, line) to its DMSO_TF memmap ids, pool size and pooled centroid."""
    t = t[t.drug.notna() & (t.n > 0)]
    c = t[t.drug == CTRL]
    ctrl = {}
    for (p, l), g in c.groupby(["plate", "line"]):
        n = int(g.n.sum())
        ctrl[(p, l)] = dict(cids=g.cid.tolist(), n=n, mu=sums[g.cid.values].sum(0) / n, wells=len(g))
    rows = []
    for (dr, ds, l), g in t[t.drug != CTRL].groupby(["drug", "dose", "line"]):
        n = int(g.n.sum())
        rows.append(dict(drug=dr, dose=ds, line=l, cids=g.cid.tolist(), plates=sorted(set(g.plate)),
                         N0=n, mu_t=sums[g.cid.values].sum(0) / n))
    return pd.DataFrame(rows), ctrl


def write_units(path, units):
    with open(path, "w") as f:
        for u in units:
            f.write(",".join(map(str, u)) + "\n")


def split(units_path, out, frac="1,1,1", seed=20261209):
    run("split", "--sorted", SORTED, "--d", D, "--units", units_path, "--frac", frac, "--seed", seed, "--out", out)
    cen = np.fromfile(os.path.join(out, "parts.f64")).reshape(-1, 3, D)
    cnt = np.fromfile(os.path.join(out, "counts.u64"), dtype=np.uint64).reshape(-1, 3).astype(np.int64)
    return cen, cnt


def draw(units_path, jobs, refs=None, frac="1,1,1", seed=20261209, tag="draw", centroids=False):
    """jobs: list of (unit, part, n, reps, seed). refs: (len(jobs), 2, D) control centroid and unit direction.
    Returns squared angles (list of arrays, one per job) and/or draw centroids."""
    jp = os.path.join(WORK, f"{tag}_jobs.tsv")
    with open(jp, "w") as f:
        for j in jobs:
            f.write(" ".join(map(str, j)) + "\n")
    args = ["draw", "--sorted", SORTED, "--d", D, "--units", units_path, "--frac", frac, "--seed", seed, "--jobs", jp]
    out_t = os.path.join(WORK, f"{tag}_theta2.f64"); out_c = os.path.join(WORK, f"{tag}_cent.f32")
    if refs is not None:
        rp = os.path.join(WORK, f"{tag}_refs.f64")
        np.ascontiguousarray(refs, dtype=np.float64).tofile(rp)
        args += ["--refs", rp, "--out-theta2", out_t]
    if centroids:
        args += ["--out-centroids", out_c]
    run(*args)
    reps = np.array([j[3] for j in jobs]); edges = np.concatenate([[0], np.cumsum(reps)])
    th = cen = None
    if refs is not None:
        a = np.fromfile(out_t); th = [a[edges[i]:edges[i + 1]] for i in range(len(jobs))]
    if centroids:
        a = np.fromfile(out_c, dtype=np.float32).reshape(-1, D); cen = [a[edges[i]:edges[i + 1]] for i in range(len(jobs))]
    return th, cen


def unit_dir(v):
    v = np.asarray(v, float)
    return v / np.linalg.norm(v, axis=-1, keepdims=True)
