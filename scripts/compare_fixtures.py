#!/usr/bin/env python
"""Compare the fixtures of a full rerun with the committed fixtures.

    python scripts/compare_fixtures.py COMMITTED_DIR RERUN_DIR [--rtol 1e-6]

JSON files are compared value by value (numbers with a relative tolerance), CSV files column by column and
Markdown files line by line. For each file the script prints IDENTICAL, EQUAL within the tolerance, or DIFFERENT
with the largest relative difference and the first differing entries. Files present in only one directory are
listed. The exit status is 1 when any file differs beyond the tolerance.
"""
import argparse, csv, gzip, json, math, os, sys


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) or math.isinf(v) else None
    except (TypeError, ValueError):
        return None


def rel(a, b):
    if a == b:
        return 0.0
    if math.isinf(a) or math.isinf(b):
        return math.inf
    return abs(a - b) / max(abs(a), abs(b), 1e-12)


def walk(a, b, path, out):
    if isinstance(a, dict) and isinstance(b, dict):
        for k in sorted(set(a) | set(b)):
            if k not in a or k not in b:
                out.append((math.inf, f"{path}/{k}: only in {'rerun' if k not in a else 'committed'}"))
            else:
                walk(a[k], b[k], f"{path}/{k}", out)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            out.append((math.inf, f"{path}: length {len(a)} vs {len(b)}"))
        for i, (x, y) in enumerate(zip(a, b)):
            walk(x, y, f"{path}[{i}]", out)
    else:
        x, y = num(a), num(b)
        if x is not None and y is not None and not isinstance(a, bool):
            d = rel(x, y)
            if d > 0:
                out.append((d, f"{path}: {a} vs {b}"))
        elif a != b:
            out.append((math.inf, f"{path}: {a!r} vs {b!r}"))


def read_csv(p):
    op = gzip.open if p.endswith(".gz") else open
    with op(p, "rt", newline="") as f:
        return list(csv.reader(f))


def compare(pa, pb):
    out = []
    if pa.endswith(".json"):
        walk(json.load(open(pa)), json.load(open(pb)), "", out)
    elif pa.endswith((".csv", ".csv.gz")):
        A, B = read_csv(pa), read_csv(pb)
        if len(A) != len(B):
            out.append((math.inf, f"rows {len(A)} vs {len(B)}"))
        for i, (ra, rb) in enumerate(zip(A, B)):
            for j, (x, y) in enumerate(zip(ra, rb)):
                fx, fy = num(x), num(y)
                if fx is not None and fy is not None:
                    d = rel(fx, fy)
                    if d > 0:
                        out.append((d, f"row {i} col {A[0][j] if A else j}: {x} vs {y}"))
                elif x != y:
                    out.append((math.inf, f"row {i} col {j}: {x!r} vs {y!r}"))
    elif open(pa, "rb").read() != open(pb, "rb").read():
        la, lb = open(pa, encoding="utf-8").read().split("\n"), open(pb, encoding="utf-8").read().split("\n")
        for i, (x, y) in enumerate(zip(la, lb)):
            if x != y:
                out.append((math.inf, f"line {i + 1}: {x[:80]!r} vs {y[:80]!r}"))
        if len(la) != len(lb):
            out.append((math.inf, f"lines {len(la)} vs {len(lb)}"))
    return out


def files(root):
    res = set()
    for d, _, fs in os.walk(root):
        for f in fs:
            if f.endswith((".json", ".csv", ".csv.gz", ".md")):
                res.add(os.path.relpath(os.path.join(d, f), root))
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("committed"); ap.add_argument("rerun")
    ap.add_argument("--rtol", type=float, default=1e-6)
    a = ap.parse_args()
    A, B = files(a.committed), files(a.rerun)
    bad = 0
    for f in sorted(A - B):
        print(f"MISSING in rerun   {f}")
    for f in sorted(B - A):
        print(f"NEW in rerun       {f}")
    for f in sorted(A & B):
        pa, pb = os.path.join(a.committed, f), os.path.join(a.rerun, f)
        if open(pa, "rb").read() == open(pb, "rb").read():
            print(f"IDENTICAL          {f}"); continue
        diffs = compare(pa, pb)
        worst = max((d for d, _ in diffs), default=0.0)
        if worst <= a.rtol:
            print(f"EQUAL (rtol {a.rtol:g}) {f}")
        else:
            bad += 1
            print(f"DIFFERENT          {f}  ({len(diffs)} entries, max relative difference {worst:.3g})")
            for d, msg in sorted(diffs, key=lambda t: -t[0])[:5]:
                print(f"    {msg}")
    print(f"\n{len(A & B)} files compared, {bad} different beyond rtol {a.rtol:g}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
