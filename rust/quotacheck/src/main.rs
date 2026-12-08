//! quotacheck: per-cell resampling engine for the cell-quota validation analyses.
//!
//! Works on a per-cell embedding stored as a raw little-endian f32 matrix (rows x d) and a raw i32
//! condition id per row (the Tahoe-100M memmap written by scripts/tahoe_recompute/pass4a_stream.py,
//! or any other screen exported in the same layout). The quota itself is NOT computed here: it lives
//! only in src/engine.py. This binary only gathers cells, splits them and draws subsamples.
//!
//! Subcommands
//!   sort    --coords F --condid F --rows N --d D --nconds K --out DIR
//!           Counting-sort rows by condition id: DIR/coords_sorted.f32, DIR/offsets.u64 (K+1).
//!   stats   --sorted DIR --d D --out DIR2
//!           Per-condition sums, diagonal sums of squares and counts (f64/f64/u64) for verification.
//!   split   --sorted DIR --d D --units units.tsv --frac a,b,c --seed S --out DIR2
//!           Each unit (a list of condition ids) is permuted with a seeded generator and cut into three
//!           disjoint parts A, B, C. Writes parts.f64 (units x 3 x d centroids) and counts.u64 (units x 3).
//!   draw    --sorted DIR --d D --units units.tsv --frac a,b,c --seed S --jobs jobs.tsv
//!           [--refs refs.f64 --out-theta2 F] [--out-centroids F]
//!           A job is `unit part n reps seed`; part is A, B, C or ALL. For each of `reps` draws, n cells
//!           are taken without replacement from that part (same split as `split`). With --refs (jobs x 2 x d:
//!           control centroid c0, reference unit direction u) it writes the squared angle between
//!           (centroid - c0) and u per draw (jobs x reps f64). With --out-centroids it writes the draw
//!           centroids (jobs x reps x d f32).
//!   curves  --sorted DIR --d D --units units.tsv --refs refs.f64 --grid n1,n2,.. --reps R --seed S
//!           --out F
//!           Downsample-and-measure curve per unit against a fixed control centroid c0 (refs: units x d):
//!           reference direction = full-unit centroid - c0; for every grid depth n < N the mean squared
//!           angle over R draws. Writes units x len(grid) f64 (NaN where n >= N).

use anyhow::{bail, Context, Result};
use memmap2::{Mmap, MmapMut};
use rand::seq::SliceRandom;
use rand::SeedableRng;
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;
use std::collections::HashMap;
use std::fs::{File, OpenOptions};
use std::io::{BufRead, BufReader, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

// ---------------------------------------------------------------- argument handling
fn args_map() -> (String, HashMap<String, String>) {
    let a: Vec<String> = std::env::args().collect();
    let cmd = a.get(1).cloned().unwrap_or_default();
    let mut m = HashMap::new();
    let mut i = 2;
    while i < a.len() {
        if let Some(k) = a[i].strip_prefix("--") {
            let v = a.get(i + 1).cloned().unwrap_or_default();
            m.insert(k.to_string(), v);
            i += 2;
        } else {
            i += 1;
        }
    }
    (cmd, m)
}
fn req<'a>(m: &'a HashMap<String, String>, k: &str) -> Result<&'a str> {
    m.get(k).map(|s| s.as_str()).with_context(|| format!("missing --{k}"))
}
fn req_usize(m: &HashMap<String, String>, k: &str) -> Result<usize> {
    Ok(req(m, k)?.parse()?)
}

// ---------------------------------------------------------------- binary helpers
fn map_ro(p: &Path) -> Result<Mmap> {
    let f = File::open(p).with_context(|| format!("open {}", p.display()))?;
    Ok(unsafe { Mmap::map(&f)? })
}
fn write_f64(p: &Path, v: &[f64]) -> Result<()> {
    let mut f = File::create(p)?;
    f.write_all(bytemuck::cast_slice(v))?;
    Ok(())
}
fn write_f32(p: &Path, v: &[f32]) -> Result<()> {
    let mut f = File::create(p)?;
    f.write_all(bytemuck::cast_slice(v))?;
    Ok(())
}
fn write_u64(p: &Path, v: &[u64]) -> Result<()> {
    let mut f = File::create(p)?;
    f.write_all(bytemuck::cast_slice(v))?;
    Ok(())
}
fn read_f64(p: &Path) -> Result<Vec<f64>> {
    let b = std::fs::read(p).with_context(|| format!("read {}", p.display()))?;
    Ok(bytemuck::pod_collect_to_vec::<u8, f64>(&b))
}

/// Condition-sorted embedding: rows of condition k are coords[off[k]..off[k+1]].
struct Sorted {
    _mm: Mmap,
    off: Vec<u64>,
    d: usize,
}
impl Sorted {
    fn open(dir: &Path, d: usize) -> Result<Self> {
        let mm = map_ro(&dir.join("coords_sorted.f32"))?;
        let ob = std::fs::read(dir.join("offsets.u64"))?;
        let off = bytemuck::pod_collect_to_vec::<u8, u64>(&ob);
        Ok(Sorted { _mm: mm, off, d })
    }
    #[inline]
    fn data(&self) -> &[f32] {
        bytemuck::cast_slice(&self._mm[..])
    }
    #[inline]
    fn row(&self, r: u64) -> &[f32] {
        let s = r as usize * self.d;
        &self.data()[s..s + self.d]
    }
    /// Global row indices of the cells of a unit (concatenation of its conditions, in condition order).
    fn unit_rows(&self, conds: &[u32]) -> Vec<u64> {
        let mut v = Vec::new();
        for &c in conds {
            let (a, b) = (self.off[c as usize], self.off[c as usize + 1]);
            v.extend(a..b);
        }
        v
    }
}

fn read_units(p: &Path) -> Result<Vec<Vec<u32>>> {
    let f = BufReader::new(File::open(p)?);
    let mut u = Vec::new();
    for line in f.lines() {
        let line = line?;
        let t = line.trim();
        if t.is_empty() {
            u.push(Vec::new());
            continue;
        }
        u.push(t.split(',').map(|s| s.trim().parse::<u32>()).collect::<Result<Vec<_>, _>>()?);
    }
    Ok(u)
}

fn parse_frac(s: &str) -> Result<[f64; 3]> {
    let v: Vec<f64> = s.split(',').map(|x| x.parse()).collect::<Result<_, _>>()?;
    if v.len() != 3 {
        bail!("--frac needs three numbers");
    }
    let t = v[0] + v[1] + v[2];
    Ok([v[0] / t, v[1] / t, v[2] / t])
}

/// Deterministic permutation of a unit's cells, cut into parts A, B, C (sizes floor(N fa), floor(N fb), rest).
fn split_unit(rows: &mut Vec<u64>, frac: &[f64; 3], seed: u64, unit: usize) -> [(usize, usize); 3] {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    rng.set_stream(unit as u64);
    rows.shuffle(&mut rng);
    let n = rows.len();
    let na = (n as f64 * frac[0]).floor() as usize;
    let nb = (n as f64 * frac[1]).floor() as usize;
    [(0, na), (na, na + nb), (na + nb, n)]
}

fn centroid(s: &Sorted, rows: &[u64], out: &mut [f64]) {
    out.iter_mut().for_each(|x| *x = 0.0);
    for &r in rows {
        for (o, &x) in out.iter_mut().zip(s.row(r)) {
            *o += x as f64;
        }
    }
    let n = rows.len().max(1) as f64;
    out.iter_mut().for_each(|x| *x /= n);
}

fn sq_angle(c: &[f64], c0: &[f64], u: &[f64]) -> f64 {
    let mut dot = 0.0;
    let mut nn = 0.0;
    for k in 0..c.len() {
        let v = c[k] - c0[k];
        dot += v * u[k];
        nn += v * v;
    }
    if nn <= 0.0 {
        return f64::NAN;
    }
    let cs = (dot / nn.sqrt()).clamp(-1.0, 1.0);
    let a = cs.acos();
    a * a
}

// ---------------------------------------------------------------- sort
fn cmd_sort(m: &HashMap<String, String>) -> Result<()> {
    let d = req_usize(m, "d")?;
    let rows = req_usize(m, "rows")?;
    let k = req_usize(m, "nconds")?;
    let out = PathBuf::from(req(m, "out")?);
    std::fs::create_dir_all(&out)?;
    let t0 = Instant::now();
    let cm = map_ro(Path::new(req(m, "condid")?))?;
    let cid: &[i32] = bytemuck::cast_slice(&cm[..rows * 4]);
    let mut cnt = vec![0u64; k];
    for &c in cid {
        if c < 0 || c as usize >= k {
            bail!("condition id {c} out of range");
        }
        cnt[c as usize] += 1;
    }
    let mut off = vec![0u64; k + 1];
    for i in 0..k {
        off[i + 1] = off[i] + cnt[i];
    }
    write_u64(&out.join("offsets.u64"), &off)?;
    eprintln!("[sort] counted {rows} rows in {k} conditions ({:.1}s)", t0.elapsed().as_secs_f64());

    let src = map_ro(Path::new(req(m, "coords")?))?;
    let srcf: &[f32] = bytemuck::cast_slice(&src[..rows * d * 4]);
    let f = OpenOptions::new().read(true).write(true).create(true).truncate(true).open(out.join("coords_sorted.f32"))?;
    f.set_len((rows * d * 4) as u64)?;
    let mut dst = unsafe { MmapMut::map_mut(&f)? };
    let dstf: &mut [f32] = bytemuck::cast_slice_mut(&mut dst[..]);
    let mut fill = off[..k].to_vec();
    for (r, &c) in cid.iter().enumerate() {
        let p = fill[c as usize] as usize;
        fill[c as usize] += 1;
        dstf[p * d..(p + 1) * d].copy_from_slice(&srcf[r * d..(r + 1) * d]);
        if r % 10_000_000 == 0 && r > 0 {
            eprintln!("[sort] {r} rows ({:.0}s)", t0.elapsed().as_secs_f64());
        }
    }
    dst.flush()?;
    eprintln!("[sort] done ({:.0}s)", t0.elapsed().as_secs_f64());
    Ok(())
}

// ---------------------------------------------------------------- stats
fn cmd_stats(m: &HashMap<String, String>) -> Result<()> {
    let d = req_usize(m, "d")?;
    let s = Sorted::open(Path::new(req(m, "sorted")?), d)?;
    let out = PathBuf::from(req(m, "out")?);
    std::fs::create_dir_all(&out)?;
    let k = s.off.len() - 1;
    let res: Vec<(Vec<f64>, Vec<f64>)> = (0..k)
        .into_par_iter()
        .map(|c| {
            let mut su = vec![0.0; d];
            let mut sq = vec![0.0; d];
            for r in s.off[c]..s.off[c + 1] {
                for (j, &x) in s.row(r).iter().enumerate() {
                    let x = x as f64;
                    su[j] += x;
                    sq[j] += x * x;
                }
            }
            (su, sq)
        })
        .collect();
    let sums: Vec<f64> = res.iter().flat_map(|r| r.0.iter().copied()).collect();
    let sqs: Vec<f64> = res.iter().flat_map(|r| r.1.iter().copied()).collect();
    let cnt: Vec<u64> = (0..k).map(|c| s.off[c + 1] - s.off[c]).collect();
    write_f64(&out.join("sums.f64"), &sums)?;
    write_f64(&out.join("sumsq.f64"), &sqs)?;
    write_u64(&out.join("counts.u64"), &cnt)?;
    eprintln!("[stats] {k} conditions");
    Ok(())
}

// ---------------------------------------------------------------- split
fn cmd_split(m: &HashMap<String, String>) -> Result<()> {
    let d = req_usize(m, "d")?;
    let s = Sorted::open(Path::new(req(m, "sorted")?), d)?;
    let units = read_units(Path::new(req(m, "units")?))?;
    let frac = parse_frac(req(m, "frac")?)?;
    let seed: u64 = req(m, "seed")?.parse()?;
    let out = PathBuf::from(req(m, "out")?);
    std::fs::create_dir_all(&out)?;
    let res: Vec<(Vec<f64>, [u64; 3])> = units
        .par_iter()
        .enumerate()
        .map(|(ui, conds)| {
            let mut rows = s.unit_rows(conds);
            let parts = split_unit(&mut rows, &frac, seed, ui);
            let mut cen = vec![0.0; 3 * d];
            let mut cnt = [0u64; 3];
            for (p, &(a, b)) in parts.iter().enumerate() {
                centroid(&s, &rows[a..b], &mut cen[p * d..(p + 1) * d]);
                cnt[p] = (b - a) as u64;
            }
            (cen, cnt)
        })
        .collect();
    let cen: Vec<f64> = res.iter().flat_map(|r| r.0.iter().copied()).collect();
    let cnt: Vec<u64> = res.iter().flat_map(|r| r.1.iter().copied()).collect();
    write_f64(&out.join("parts.f64"), &cen)?;
    write_u64(&out.join("counts.u64"), &cnt)?;
    eprintln!("[split] {} units", units.len());
    Ok(())
}

// ---------------------------------------------------------------- draw
struct Job {
    unit: usize,
    part: i32, // 0 A, 1 B, 2 C, -1 ALL
    n: usize,
    reps: usize,
    seed: u64,
}
fn read_jobs(p: &Path) -> Result<Vec<Job>> {
    let f = BufReader::new(File::open(p)?);
    let mut v = Vec::new();
    for line in f.lines() {
        let line = line?;
        let t: Vec<&str> = line.split_whitespace().collect();
        if t.is_empty() {
            continue;
        }
        if t.len() != 5 {
            bail!("job line needs 5 fields: {line}");
        }
        let part = match t[1] {
            "A" => 0,
            "B" => 1,
            "C" => 2,
            "ALL" => -1,
            x => bail!("bad part {x}"),
        };
        v.push(Job { unit: t[0].parse()?, part, n: t[2].parse()?, reps: t[3].parse()?, seed: t[4].parse()? });
    }
    Ok(v)
}

fn cmd_draw(m: &HashMap<String, String>) -> Result<()> {
    let d = req_usize(m, "d")?;
    let s = Sorted::open(Path::new(req(m, "sorted")?), d)?;
    let units = read_units(Path::new(req(m, "units")?))?;
    let frac = parse_frac(m.get("frac").map(|x| x.as_str()).unwrap_or("1,1,1"))?;
    let seed: u64 = m.get("seed").map(|x| x.parse()).transpose()?.unwrap_or(0);
    let jobs = read_jobs(Path::new(req(m, "jobs")?))?;
    let refs = match m.get("refs") {
        Some(p) => Some(read_f64(Path::new(p))?),
        None => None,
    };
    if let Some(r) = &refs {
        if r.len() != jobs.len() * 2 * d {
            bail!("refs has {} values, expected {}", r.len(), jobs.len() * 2 * d);
        }
    }
    let want_cent = m.contains_key("out-centroids");
    let t0 = Instant::now();
    let res: Vec<(Vec<f64>, Vec<f32>)> = jobs
        .par_iter()
        .enumerate()
        .map(|(ji, j)| {
            let mut rows = s.unit_rows(&units[j.unit]);
            let pool: &[u64] = if j.part < 0 {
                &rows[..]
            } else {
                let parts = split_unit(&mut rows, &frac, seed, j.unit);
                let (a, b) = parts[j.part as usize];
                &rows[a..b]
            };
            let pool = pool.to_vec();
            let n = j.n.min(pool.len());
            let mut rng = ChaCha8Rng::seed_from_u64(j.seed);
            rng.set_stream(ji as u64);
            let mut th = Vec::with_capacity(j.reps);
            let mut cents = Vec::new();
            let mut c = vec![0.0; d];
            let mut pick: Vec<u64> = Vec::with_capacity(n);
            for _ in 0..j.reps {
                pick.clear();
                if n == pool.len() {
                    pick.extend_from_slice(&pool);
                } else {
                    for i in rand::seq::index::sample(&mut rng, pool.len(), n).into_iter() {
                        pick.push(pool[i]);
                    }
                }
                centroid(&s, &pick, &mut c);
                if let Some(r) = &refs {
                    let base = ji * 2 * d;
                    th.push(sq_angle(&c, &r[base..base + d], &r[base + d..base + 2 * d]));
                }
                if want_cent {
                    cents.extend(c.iter().map(|&x| x as f32));
                }
            }
            (th, cents)
        })
        .collect();
    if let Some(p) = m.get("out-theta2") {
        let v: Vec<f64> = res.iter().flat_map(|r| r.0.iter().copied()).collect();
        write_f64(Path::new(p), &v)?;
    }
    if let Some(p) = m.get("out-centroids") {
        let v: Vec<f32> = res.iter().flat_map(|r| r.1.iter().copied()).collect();
        write_f32(Path::new(p), &v)?;
    }
    eprintln!("[draw] {} jobs in {:.1}s", jobs.len(), t0.elapsed().as_secs_f64());
    Ok(())
}

// ---------------------------------------------------------------- curves
fn cmd_curves(m: &HashMap<String, String>) -> Result<()> {
    let d = req_usize(m, "d")?;
    let s = Sorted::open(Path::new(req(m, "sorted")?), d)?;
    let units = read_units(Path::new(req(m, "units")?))?;
    let refs = read_f64(Path::new(req(m, "refs")?))?;
    if refs.len() != units.len() * d {
        bail!("refs must hold units x d control centroids");
    }
    let grid: Vec<usize> = req(m, "grid")?.split(',').map(|x| x.parse()).collect::<Result<_, _>>()?;
    let reps = req_usize(m, "reps")?;
    let seed: u64 = req(m, "seed")?.parse()?;
    let t0 = Instant::now();
    let res: Vec<Vec<f64>> = units
        .par_iter()
        .enumerate()
        .map(|(ui, conds)| {
            let rows = s.unit_rows(conds);
            let c0 = &refs[ui * d..(ui + 1) * d];
            let mut full = vec![0.0; d];
            centroid(&s, &rows, &mut full);
            let mut u: Vec<f64> = full.iter().zip(c0).map(|(a, b)| a - b).collect();
            let nu = u.iter().map(|x| x * x).sum::<f64>().sqrt();
            u.iter_mut().for_each(|x| *x /= nu);
            let mut rng = ChaCha8Rng::seed_from_u64(seed);
            rng.set_stream(ui as u64);
            let mut c = vec![0.0; d];
            let mut pick = Vec::new();
            grid.iter()
                .map(|&n| {
                    if n >= rows.len() {
                        return f64::NAN;
                    }
                    let mut acc = 0.0;
                    for _ in 0..reps {
                        pick.clear();
                        for i in rand::seq::index::sample(&mut rng, rows.len(), n).into_iter() {
                            pick.push(rows[i]);
                        }
                        centroid(&s, &pick, &mut c);
                        acc += sq_angle(&c, c0, &u);
                    }
                    acc / reps as f64
                })
                .collect()
        })
        .collect();
    let v: Vec<f64> = res.into_iter().flatten().collect();
    write_f64(Path::new(req(m, "out")?), &v)?;
    eprintln!("[curves] {} units in {:.1}s", units.len(), t0.elapsed().as_secs_f64());
    Ok(())
}

fn main() -> Result<()> {
    let (cmd, m) = args_map();
    match cmd.as_str() {
        "sort" => cmd_sort(&m),
        "stats" => cmd_stats(&m),
        "split" => cmd_split(&m),
        "draw" => cmd_draw(&m),
        "curves" => cmd_curves(&m),
        _ => bail!("usage: quotacheck <sort|stats|split|draw|curves> --key value ..."),
    }
}
