"""Locate, for every cell line, the row groups that hold plate 6 and plate 14. Reads only parquet footers."""
import sys, os, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from parquet_ranges import *
tails, cache, out = sys.argv[1], sys.argv[2], sys.argv[3]
os.makedirs(cache, exist_ok=True)
TOTAL = 4089820780

def groups(i):
    s = summary(i, tails, cache); r = file_start(i); g = []
    for k, n in enumerate(s["rows"]):
        g.append(dict(file=i, g=k, r0=r, r1=r + n, plate=s["plate"][k], line=s["line"][k], drug=s["drug"][k], conc=s["conc"][k],
                      b0=s["start"][k], b1=s["end"][k])); r += n
    return g

def find_run(target, lo_row, hi_row):
    """Row groups containing plate `target` near [lo_row, hi_row). Extends the window until the run is closed on both sides."""
    fa, fb = file_of_row(max(lo_row, 0)), file_of_row(min(hi_row, TOTAL - 1))
    while True:
        gs = [x for i in range(fa, fb + 1) for x in groups(i)]
        hit = [j for j, x in enumerate(gs) if target in x["plate"]]
        if not hit:                                   # window missed the run: widen both ways
            fa, fb = max(fa - 1, 0), min(fb + 1, NFILES - 1); continue
        if hit[0] == 0 and fa > 0: fa -= 1; continue
        if hit[-1] == len(gs) - 1 and fb < NFILES - 1: fb += 1; continue
        assert hit == list(range(hit[0], hit[-1] + 1)), "run of the target plate is not contiguous"
        run = gs[hit[0]: hit[-1] + 1]
        r0 = -(-run[0]["r0"] // G) * G; r1 = (run[-1]["r1"] // G) * G          # comparison boundaries are multiples of G
        return run, r0, r1

res = []; s = 0                                         # s: first row of the current cell line
off6, len6, off14 = 462 * G, 94 * G, 1212 * G           # first guesses, from the first cell line
line_no = 0
while s < TOTAL:
    run6, a6, b6 = find_run("6", s + off6 - 20 * G, s + off6 + len6 + 20 * G)
    run14, a14, b14 = find_run("14", s + off14 - 30 * G, s + off14 + 94 * G + 30 * G)
    pure = [x for x in run6 if x["line"][0] == x["line"][1] and x["plate"] == ("6", "6")]
    line = pure[0]["line"][0]
    assert all(x["line"] == (line, line) for x in pure), "plate 6 run spans two cell lines"
    assert a6 >= s and b14 > a14 > b6 > a6, (line, s, a6, b6, a14, b14)
    res.append(dict(line=line, line_start=s, plate6=[a6, b6], plate14=[a14, b14],
                    segments=[[x["file"], x["g"], x["r0"], x["r1"], x["b0"], x["b1"]] for x in run6 + run14]))
    print(f"line {line_no:2d} {line}: starts at comparison {s // G:6d}; plate 6 = {(b6 - a6) // G} comparisons from {(a6 - s) // G}; plate 14 = {(b14 - a14) // G} from {(a14 - s) // G}; line has {(b14 - s) // G}", flush=True)
    off6, len6, off14 = a6 - s, b6 - a6, a14 - s
    s = b14; line_no += 1
json.dump(res, open(out, "w"))
nb = sum(x[5] - x[4] for r in res for x in r["segments"]); ncmp = sum((r["plate6"][1] - r["plate6"][0] + r["plate14"][1] - r["plate14"][0]) // G for r in res)
files = sorted({x[0] for r in res for x in r["segments"]})
print(f"{len(res)} cell lines; {ncmp} comparisons on plates 6 and 14; {len(files)} files touched; data bytes to fetch {nb / 1e9:.2f} GB; footers read so far: {len(os.listdir(cache))} ({len(os.listdir(cache)) * 5.8 / 1e3:.2f} GB)")
