"""Shared helpers: remote parquet footers and byte ranges of tahoebio/Tahoe-100M pseudobulk differential expression."""
import os, io, re, struct, subprocess, pickle
import pyarrow.parquet as pq
BASE = "https://huggingface.co/datasets/tahoebio/Tahoe-100M/resolve/main/metadata/pseudobulk_differential_expression/train-%05d-of-01026.parquet"
G = 62710                      # gene rows per comparison (4,089,820,780 rows = 65,218 comparisons x 62,710)
ROWS = 3986180                 # rows per file; the first 100 files hold one more
NFILES = 1026
TARGETS = ("6", "14")

def file_start(i): return i * ROWS + min(i, 100)
def file_of_row(r):
    return r // (ROWS + 1) if r < 100 * (ROWS + 1) else 100 + (r - 100 * (ROWS + 1)) // ROWS

class SegFile(io.RawIOBase):
    """Read-only view of a remote file of which some byte segments are held locally: [(start, bytes), ...]."""
    def __init__(self, size, segs): self.size, self.segs, self.pos = size, segs, 0
    def readable(self): return True
    def seekable(self): return True
    def tell(self): return self.pos
    def seek(self, off, whence=0):
        self.pos = off if whence == 0 else (self.pos + off if whence == 1 else self.size + off); return self.pos
    def read(self, n=-1):
        if n is None or n < 0: n = self.size - self.pos
        for start, b in self.segs:
            if start <= self.pos and self.pos + n <= start + len(b):
                out = b[self.pos - start: self.pos - start + n]; self.pos += len(out); return bytes(out)
        raise IOError(f"read of {n} bytes at {self.pos} is outside the fetched segments")
    def readinto(self, buf):
        b = self.read(len(buf)); buf[:len(b)] = b; return len(b)

def curl_range(i, spec, out):
    subprocess.run(["curl", "-sL", "--retry", "5", "--retry-delay", "2", "--max-time", "900", "-r", spec, "-o", out, BASE % i], check=True)

def footer(i, tails, keep=False):
    """(file size, footer bytes) of file i. The last 128 KB of every file are already in `tails`."""
    t = open(os.path.join(tails, f"t_{i:05d}"), "rb").read()
    size = int(re.findall(r"(?i)content-range:\s*bytes\s+\d+-\d+/(\d+)", open(os.path.join(tails, f"h_{i:05d}"), errors="ignore").read())[-1])
    need = struct.unpack("<I", t[-8:-4])[0] + 8
    f = os.path.join(tails, f"f_{i:05d}")
    if not (os.path.exists(f) and os.path.getsize(f) == need):
        curl_range(i, f"-{need}", f)
    b = open(f, "rb").read(); assert len(b) == need, (i, len(b), need)
    if not keep: os.remove(f)
    return size, b

def summary(i, tails, cache_dir):
    """Per row group of file i: rows, byte range, and min/max of plate, cell line, drug, concentration."""
    c = os.path.join(cache_dir, f"s_{i:05d}.pkl")
    if os.path.exists(c): return pickle.load(open(c, "rb"))
    size, b = footer(i, tails)
    md = pq.ParquetFile(SegFile(size, [(size - len(b), b)])).metadata
    names = [md.schema.column(j).name for j in range(md.num_columns)]
    cols = {k: names.index(k) for k in ("plate", "Cell_ID_Cellosaur", "drug", "concentration")}
    out = dict(size=size, footer_bytes=len(b), rows=[], start=[], end=[], plate=[], line=[], drug=[], conc=[])
    for g in range(md.num_row_groups):
        rg = md.row_group(g); lo, hi = None, 0
        for j in range(md.num_columns):
            cc = rg.column(j); s = cc.dictionary_page_offset if cc.has_dictionary_page and cc.dictionary_page_offset else cc.data_page_offset
            lo = s if lo is None else min(lo, s); hi = max(hi, s + cc.total_compressed_size)
        out["rows"].append(rg.num_rows); out["start"].append(lo); out["end"].append(hi)
        for k, key in (("plate", "plate"), ("Cell_ID_Cellosaur", "line"), ("drug", "drug"), ("concentration", "conc")):
            st = rg.column(cols[k]).statistics; out[key].append((st.min, st.max))
    assert sum(out["rows"]) == ROWS + (1 if i < 100 else 0), (i, sum(out["rows"]))
    pickle.dump(out, open(c, "wb")); return out
