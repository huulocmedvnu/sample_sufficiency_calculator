"""Cross-check of the Rust resampling engine (rust/quotacheck) against numpy on a synthetic embedding.

Skipped when the binary has not been built (cargo build --release in rust/quotacheck)."""
import os, subprocess, numpy as np, pytest

ROOT = os.path.join(os.path.dirname(__file__), "..")
BIN = os.path.join(ROOT, "rust", "quotacheck", "target", "release", "quotacheck")
pytestmark = pytest.mark.skipif(not os.path.exists(BIN), reason="quotacheck binary not built")


def run(*a):
    subprocess.run([BIN, *map(str, a)], check=True, capture_output=True)


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    t = tmp_path_factory.mktemp("qc")
    rng = np.random.default_rng(1)
    d, K = 6, 5
    sizes = np.array([300, 50, 1200, 7, 640])
    cid = rng.permutation(np.repeat(np.arange(K), sizes)).astype(np.int32)
    X = (rng.standard_normal((cid.size, d)) + cid[:, None] * 0.3).astype(np.float32)
    X.tofile(t / "coords.f32"); cid.tofile(t / "condid.i32")
    run("sort", "--coords", t / "coords.f32", "--condid", t / "condid.i32", "--rows", cid.size, "--d", d,
        "--nconds", K, "--out", t / "s")
    return t, X, cid, d, K, sizes


def test_sort_and_stats(data):
    t, X, cid, d, K, sizes = data
    off = np.fromfile(t / "s" / "offsets.u64", dtype=np.uint64)
    assert np.array_equal(np.diff(off), sizes)
    S = np.fromfile(t / "s" / "coords_sorted.f32", dtype=np.float32).reshape(-1, d)
    for k in range(K):                               # same multiset of rows, original order kept
        assert np.array_equal(S[off[k]:off[k + 1]], X[cid == k])
    run("stats", "--sorted", t / "s", "--d", d, "--out", t / "st")
    sums = np.fromfile(t / "st" / "sums.f64").reshape(K, d)
    sq = np.fromfile(t / "st" / "sumsq.f64").reshape(K, d)
    for k in range(K):
        Xk = X[cid == k].astype(np.float64)
        assert np.allclose(sums[k], Xk.sum(0)) and np.allclose(sq[k], (Xk ** 2).sum(0))


def test_split_partitions_cells(data):
    t, X, cid, d, K, sizes = data
    (t / "units.tsv").write_text("0,2\n4\n")
    run("split", "--sorted", t / "s", "--d", d, "--units", t / "units.tsv", "--frac", "1,1,1", "--seed", 7,
        "--out", t / "sp")
    cen = np.fromfile(t / "sp" / "parts.f64").reshape(2, 3, d)
    cnt = np.fromfile(t / "sp" / "counts.u64", dtype=np.uint64).reshape(2, 3)
    for u, members in enumerate([[0, 2], [4]]):
        Xu = X[np.isin(cid, members)].astype(np.float64)
        assert cnt[u].sum() == len(Xu)
        assert cnt[u][0] == len(Xu) // 3 and cnt[u][1] == len(Xu) // 3
        # the three parts are disjoint and exhaustive: their weighted centroids give the unit centroid
        assert np.allclose((cen[u] * cnt[u][:, None]).sum(0) / cnt[u].sum(), Xu.mean(0))


def test_draw_angles_match_centroids(data):
    t, X, cid, d, K, sizes = data
    (t / "units.tsv").write_text("0,2\n4\n")
    (t / "jobs.tsv").write_text("0 B 40 25 3\n1 ALL 100 25 3\n1 A 1000 2 3\n")
    rng = np.random.default_rng(2)
    c0 = rng.standard_normal((3, d)); u = rng.standard_normal((3, d)); u /= np.linalg.norm(u, axis=1, keepdims=True)
    np.stack([c0, u], 1).astype(np.float64).tofile(t / "refs.f64")
    run("draw", "--sorted", t / "s", "--d", d, "--units", t / "units.tsv", "--frac", "1,1,1", "--seed", 7,
        "--jobs", t / "jobs.tsv", "--refs", t / "refs.f64", "--out-theta2", t / "th.f64",
        "--out-centroids", t / "ce.f32")
    th = np.fromfile(t / "th.f64"); ce = np.fromfile(t / "ce.f32", dtype=np.float32).reshape(-1, d)
    reps = [25, 25, 2]
    assert th.size == sum(reps) and ce.shape[0] == sum(reps)
    s = 0
    for j, r in enumerate(reps):
        for i in range(s, s + r):
            v = ce[i].astype(np.float64) - c0[j]
            ang = np.arccos(np.clip(v @ u[j] / np.linalg.norm(v), -1, 1))
            assert abs(ang ** 2 - th[i]) < 1e-5
        s += r
    # job 3 asks for more cells than part A holds: the whole part is used, so both draws coincide
    assert np.allclose(ce[-1], ce[-2])
    cen = np.fromfile(t / "sp" / "parts.f64").reshape(2, 3, d) if (t / "sp").exists() else None
    if cen is not None:
        assert np.allclose(ce[-1], cen[1, 0], atol=1e-5)
