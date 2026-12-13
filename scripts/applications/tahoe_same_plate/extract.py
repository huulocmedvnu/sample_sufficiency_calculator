"""Fetch the byte ranges of plates 6 and 14 and store baseMean, log2FoldChange and lfcSE per comparison and gene."""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pyarrow.parquet as pq, pyarrow.compute as pc
from concurrent.futures import ThreadPoolExecutor, as_completed
from parquet_ranges import *
tails, cache, segf, outdir, tmpdir = sys.argv[1:6]
os.makedirs(outdir, exist_ok=True); os.makedirs(tmpdir, exist_ok=True)
res = json.load(open(segf))

comps, intervals = [], []                 # target comparisons in order, and their row intervals
for r in res:
    for pl, key in (("6", "plate6"), ("14", "plate14")):
        a, b = r[key]; intervals.append((a, b, pl))
        comps += [dict(k=k, line=r["line"], plate=pl) for k in range(a // G, b // G)]
index = {c["k"]: j for j, c in enumerate(comps)}; N = len(comps)

_sum = {}
def summ(f):
    if f not in _sum: _sum[f] = summary(f, tails, cache)
    return _sum[f]
runs = {}                                  # file -> list of [g0, g1, R0, R1, b0, b1]
for r in res:
    for f, g, r0, r1, b0, b1 in r["segments"]:
        L = runs.setdefault(f, [])
        if L and L[-1][1] == g - 1: L[-1][1], L[-1][3], L[-1][5] = g, r1, b1
        else: L.append([g, g, r0, r1, b0, b1])
        s = summ(f)
        if s["drug"][g][0] == s["drug"][g][1] and r0 // G == (r1 - 1) // G and r0 // G in index:
            c = comps[index[r0 // G]]; c["drug"], c["conc"] = s["drug"][g][0], float(s["conc"][g][0])
assert all("drug" in c for c in comps), "a comparison has no pure row group"
print(f"{N} comparisons in {len(runs)} files; identities resolved", flush=True)

# reference gene order: the first comparison of the table (file 0, rows 0 .. G-1)
size0, fb0 = footer(0, tails); s0 = summary(0, tails, cache)
tmp = os.path.join(tmpdir, "genes.bin"); curl_range(0, f"{s0['start'][0]}-{s0['end'][62] - 1}", tmp)
pf0 = pq.ParquetFile(SegFile(size0, [(size0 - len(fb0), fb0), (s0["start"][0], open(tmp, "rb").read())])); os.remove(tmp)
genes = pf0.read_row_groups(list(range(63)), columns=["gene_name"], use_threads=False).column(0).to_pylist()[:G]
assert len(genes) == G and len(set(genes)) > 0.9 * G
open(os.path.join(outdir, "genes.txt"), "w").write("\n".join(genes))

names = {"log2FoldChange": "lfc.npy", "lfcSE": "se.npy", "baseMean": "basemean.npy"}
mm = {k: np.lib.format.open_memmap(os.path.join(outdir, v), mode="w+", dtype=np.float32, shape=(N, G)) for k, v in names.items()}
cells = np.zeros((N, 2), dtype=np.int64); written = np.zeros(N, dtype=np.int64)

def work(f):
    size, fb = footer(f, tails); segs = [(size - len(fb), fb)]; nbytes = len(fb)
    for g0, g1, R0, R1, b0, b1 in runs[f]:
        t = os.path.join(tmpdir, f"d_{f:05d}_{g0}"); curl_range(f, f"{b0}-{b1 - 1}", t)
        d = open(t, "rb").read(); os.remove(t); assert len(d) == b1 - b0, (f, len(d), b1 - b0)
        segs.append((b0, d)); nbytes += len(d)
    pf = pq.ParquetFile(SegFile(size, segs)); out = []
    for g0, g1, R0, R1, b0, b1 in runs[f]:
        a, b, pl = max(intervals, key=lambda iv: min(iv[1], R1) - max(iv[0], R0))
        tb = pf.read_row_groups(list(range(g0, g1 + 1)), columns=["baseMean", "log2FoldChange", "lfcSE", "plate", "n_cells_trt", "n_cells_ctrl"], use_threads=False)
        assert tb.num_rows == R1 - R0
        lo, hi = max(R0, a), min(R1, b); sl = slice(lo - R0, hi - R0)
        is_pl = pc.equal(tb.column("plate"), pl).combine_chunks().to_numpy(zero_copy_only=False)
        assert is_pl[sl].all() and is_pl.sum() == hi - lo, (f, g0, "plate column disagrees with the row arithmetic")
        gn = pf.read_row_group(g0, columns=["gene_name"], use_threads=False).column(0).to_pylist()
        assert all(gn[q] == genes[(R0 + q) % G] for q in (0, len(gn) // 2, len(gn) - 1)), (f, g0, "gene order differs")
        flat = index[lo // G] * G + lo % G
        for k in names:
            mm[k].reshape(-1)[flat: flat + hi - lo] = tb.column(k).combine_chunks().to_numpy(zero_copy_only=False)[sl]
        trt = tb.column("n_cells_trt").combine_chunks().to_numpy(zero_copy_only=False); ctl = tb.column("n_cells_ctrl").combine_chunks().to_numpy(zero_copy_only=False)
        for r in range(-(-lo // G) * G, hi, G):
            cells[index[r // G]] = (trt[r - R0], ctl[r - R0])
        out.append((lo, hi))
    return f, out, nbytes

t0 = time.time(); done = 0; total_bytes = len(fb0)
with ThreadPoolExecutor(int(os.environ.get("WORKERS", "8"))) as ex:
    futs = [ex.submit(work, f) for f in sorted(runs)]
    for fu in as_completed(futs):
        f, out, nb = fu.result(); total_bytes += nb; done += 1
        for lo, hi in out:
            for k in range(lo // G, (hi - 1) // G + 1):
                written[index[k]] += min(hi, (k + 1) * G) - max(lo, k * G)
        if done % 20 == 0 or done == len(futs):
            print(f"{done}/{len(futs)} files, {total_bytes / 1e9:.2f} GB fetched, {time.time() - t0:.0f} s", flush=True)
for m in mm.values(): m.flush()
assert (written == G).all(), ("incomplete comparisons", int((written != G).sum()))
for c, (nt, nc) in zip(comps, cells): c["n_cells_trt"], c["n_cells_ctrl"] = int(nt), int(nc)
json.dump(comps, open(os.path.join(outdir, "comparisons.json"), "w"))
print(f"DONE: {N} comparisons x {G} genes; every comparison complete; {total_bytes / 1e9:.2f} GB fetched in {time.time() - t0:.0f} s")
