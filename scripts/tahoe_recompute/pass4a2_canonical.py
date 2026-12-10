#!/usr/bin/env python
"""Put the Tahoe-100M per-cell store of pass 4a into one canonical order.

Pass 4a writes cells in the order the shards finish downloading and numbers the conditions in the order
they are first met, so two runs hold the same cells in different orders. Every resampling analysis draws
cell indices, so the order has to be fixed before them. This pass
  * renumbers the conditions by their sorted key (sample|line),
  * orders the cells by condition, then by their coordinates,
  * recomputes the per-line sums in that order,
and rewrites coords.f32, condid.i32 and ckpt.npz. It is idempotent (a canonical store is left as is) and
removes the caches built from the old order.

Env: DATA_ROOT; TAHOE_PASS4 (store, default $DATA_ROOT/tahoe_work/pass4); CANON_OUT (write the canonical
store to this directory instead of in place); CQ_WORK (cache directory of scripts/revision/tahoe_cells.py).
"""
import os, shutil, numpy as np

DATA_ROOT = os.environ.get("DATA_ROOT", "/mnt/hdd2/loc-tran")
SRC = os.environ.get("TAHOE_PASS4", os.path.join(DATA_ROOT, "tahoe_work/pass4"))
DST = os.environ.get("CANON_OUT", SRC)
WORK = os.environ.get("CQ_WORK", os.path.join(DATA_ROOT, "work/cellquota"))
NC = 50
CHUNK = 2_000_000

MARK = os.path.join(DST, "canon_in_progress")
if os.path.exists(MARK):
    raise SystemExit(f"[canon] {MARK} exists: an earlier run stopped while replacing the store files; rerun pass 4a")
z = np.load(os.path.join(SRC, "ckpt.npz"), allow_pickle=True)
if "canonical" in z.files and bool(z["canonical"]) and DST == SRC:
    print("[canon] store already canonical", flush=True); raise SystemExit(0)
cursor = int(z["cursor"]); keys = np.array([str(k) for k in z["cond_keys"]])
maxn = os.path.getsize(os.path.join(SRC, "condid.i32")) // 4
coords = np.memmap(os.path.join(SRC, "coords.f32"), dtype=np.float32, mode="r", shape=(maxn, NC))[:cursor]
condid = np.memmap(os.path.join(SRC, "condid.i32"), dtype=np.int32, mode="r", shape=(maxn,))[:cursor]

perm = np.argsort(keys, kind="stable")                    # new id -> old id
new_of_old = np.empty(len(keys), np.int32); new_of_old[perm] = np.arange(len(keys), dtype=np.int32)
newcid = new_of_old[np.asarray(condid)]
cols = [np.ascontiguousarray(coords[:, j]) for j in (2, 1, 0)]
order = np.lexsort((*cols, newcid))                       # condition first, then coordinates 0, 1, 2
del cols
print(f"[canon] {cursor:,} cells, {len(keys):,} conditions ordered", flush=True)

os.makedirs(DST, exist_ok=True)
tmp_c, tmp_i = os.path.join(DST, "coords.canon.f32"), os.path.join(DST, "condid.canon.i32")
oc = np.memmap(tmp_c, dtype=np.float32, mode="w+", shape=(maxn, NC))
oi = np.memmap(tmp_i, dtype=np.int32, mode="w+", shape=(maxn,))
skeys = keys[perm]; line_of = np.array([k.rsplit("|", 1)[1] for k in skeys])
lines = np.unique(line_of); lidx = np.searchsorted(lines, line_of).astype(np.int64)
lsum = np.zeros((len(lines), NC)); lcnt = np.zeros(len(lines), np.int64)
for a in range(0, cursor, CHUNK):
    o = order[a:a + CHUNK]
    blk = np.asarray(coords[o]); ids = newcid[o]
    oc[a:a + len(ids)] = blk; oi[a:a + len(ids)] = ids
    li = lidx[ids]
    for j in range(NC):
        lsum[:, j] += np.bincount(li, weights=blk[:, j].astype(np.float64), minlength=len(lines))
    lcnt += np.bincount(li, minlength=len(lines))
    print(f"[canon] wrote {min(a + CHUNK, cursor):,}/{cursor:,}", flush=True)
oc.flush(); oi.flush(); del oc, oi, coords, condid

cond_drug = dict(z["cond_drug"].item()) if "cond_drug" in z.files else {}
np.savez(os.path.join(DST, "ckpt.canon.npz"), cursor=cursor, done=z["done"], cond_keys=skeys,
         cond_drug=np.array(cond_drug, dtype=object),
         line_sum=np.array({l: lsum[i] for i, l in enumerate(lines)}, dtype=object),
         line_cnt=np.array({l: int(lcnt[i]) for i, l in enumerate(lines)}, dtype=object), canonical=True)
open(MARK, "w").close()                                   # the 3 files below change together
os.replace(tmp_c, os.path.join(DST, "coords.f32")); os.replace(tmp_i, os.path.join(DST, "condid.i32"))
os.replace(os.path.join(DST, "ckpt.canon.npz"), os.path.join(DST, "ckpt.npz"))
os.remove(MARK)
if DST == SRC:                                            # caches built from the old order
    for p in [os.path.join(SRC, "curves_progress.json")] + [os.path.join(WORK, d) for d in ("sorted", "stats", "split")]:
        if os.path.isdir(p):
            shutil.rmtree(p)
        elif os.path.exists(p):
            os.remove(p)
print(f"[canon] DONE -> {DST}", flush=True)
