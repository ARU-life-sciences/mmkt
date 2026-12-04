//! Counts spilled to disk. When the counts so far would pass their share of
//! a count's memory, every bucket's distinct k-mers and counts are written,
//! in order, to one temporary file as a run, and counting goes on from
//! empty. At the end each bucket's runs are merged with what is still in
//! memory ([`merge`]).
//!
//! In a run, a bucket is its (k-mer, count) pairs in increasing k-mer
//! order, each as two LEB128 varints: the k-mer's bits below the bucket
//! minus the previous k-mer's (the first minus 0), and the count. The file
//! is removed as soon as it is made, so its space is freed however the
//! count ends.

use std::fs::File;
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};

use crate::radix::Word;
use crate::{Error, Result};

/// Where one bucket of one run is in the file.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct Seg {
    off: u64,
    bytes: u64,
    /// Distinct k-mers.
    pub(super) n: u64,
}

/// The runs written so far.
pub(super) struct Spill {
    file: File,
    /// The file's name (for messages; the file has no name once made).
    path: PathBuf,
    end: AtomicU64,
    /// `runs[r][b]`: bucket `b` of run `r`.
    runs: Vec<Vec<Seg>>,
}

impl Spill {
    /// A new, empty spill file in `dir`.
    pub(super) fn create(dir: &Path) -> Result<Spill> {
        let pid = std::process::id();
        for i in 0..1000 {
            let path = dir.join(format!(".mmkt-spill.{pid}.{i}"));
            match std::fs::OpenOptions::new().read(true).write(true).create_new(true).open(&path) {
                Ok(file) => {
                    // the open file keeps its space until it is closed
                    let _ = std::fs::remove_file(&path);
                    return Ok(Spill { file, path, end: AtomicU64::new(0), runs: Vec::new() });
                }
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(spill_error(&path, e)),
            }
        }
        Err(Error::Invalid(format!("cannot make a spill file in {}: too many there already", dir.display())))
    }

    /// Writes `data`, encoding `n` k-mers, at the end of the file (from any
    /// thread); returns where, for [`Spill::add_run`].
    pub(super) fn write(&self, data: &[u8], n: u64) -> Result<Seg> {
        let off = self.end.fetch_add(data.len() as u64, Ordering::Relaxed);
        self.file.write_all_at(data, off).map_err(|e| spill_error(&self.path, e))?;
        Ok(Seg { off, bytes: data.len() as u64, n })
    }

    /// Adds a run: bucket `b` of it is `segs[b]`.
    pub(super) fn add_run(&mut self, segs: Vec<Seg>) {
        self.runs.push(segs);
    }

    /// Bucket `b` of every run.
    pub(super) fn segments(&self, b: usize) -> impl Iterator<Item = Seg> + '_ {
        self.runs.iter().map(move |r| r[b])
    }

    /// Reads a bucket of a run into `out` (replacing what it held).
    pub(super) fn read(&self, s: Seg, out: &mut Vec<u8>) -> Result<()> {
        out.clear();
        out.resize(s.bytes as usize, 0);
        self.file.read_exact_at(out, s.off).map_err(|e| spill_error(&self.path, e))
    }
}

fn spill_error(path: &Path, e: std::io::Error) -> Error {
    let dir = path.parent().unwrap_or(Path::new("."));
    Error::Invalid(format!(
        "the counts spilled to disk (in {}; set the directory with --tmp, or more --mem): {e}",
        dir.display()
    ))
}

#[inline]
fn put(out: &mut Vec<u8>, mut v: u64) {
    while v >= 0x80 {
        out.push(v as u8 | 0x80);
        v >>= 7;
    }
    out.push(v as u8);
}

/// Appends sorted distinct k-mers `ks` and their counts `cs` to `out`.
pub(super) fn encode<W: Word>(ks: &[W], cs: &[u32], out: &mut Vec<u8>) {
    let mut last = 0u64;
    for (&x, &c) in ks.iter().zip(cs) {
        let x = x.to_u64();
        put(out, x - last);
        put(out, c as u64);
        last = x;
    }
}

/// The (k-mer, count) pairs of an encoded bucket, in order.
pub(super) struct Decoder<'a> {
    b: &'a [u8],
    i: usize,
    last: u64,
}

impl<'a> Decoder<'a> {
    pub(super) fn new(b: &'a [u8]) -> Decoder<'a> {
        Decoder { b, i: 0, last: 0 }
    }

    #[inline]
    fn get(&mut self) -> u64 {
        let (mut v, mut sh) = (0u64, 0u32);
        loop {
            let byte = self.b[self.i];
            self.i += 1;
            v |= ((byte & 0x7f) as u64) << sh;
            if byte < 0x80 {
                return v;
            }
            sh += 7;
        }
    }
}

impl Iterator for Decoder<'_> {
    type Item = (u64, u64);
    #[inline]
    fn next(&mut self) -> Option<(u64, u64)> {
        if self.i >= self.b.len() {
            return None;
        }
        self.last += self.get();
        Some((self.last, self.get()))
    }
}

/// Merges a bucket's k-mers still in memory (`ks`, `cs`, sorted) with its
/// runs (`runs`, encoded) into `out_k` and `out_c`, summing the counts of a
/// k-mer and clipping them as `tally` does. Returns the distinct k-mers and
/// the true total of the clipped counts. `out_k` and `out_c` have room for
/// every k-mer of every source.
pub(super) fn merge<W: Word, C: Copy>(
    ks: &[W],
    cs: &[u32],
    runs: &[Vec<u8>],
    out_k: &mut [W],
    out_c: &mut [C],
    tally: impl Fn(usize) -> (C, u64),
) -> (usize, u64) {
    let (mut u, mut clipped) = (0usize, 0u64);
    merge_with(ks, cs, runs, |m, c| {
        out_k[u] = W::from_u64(m);
        let (v, x) = tally(c.min(usize::MAX as u64) as usize);
        out_c[u] = v;
        clipped += x;
        u += 1;
    });
    (u, clipped)
}

/// Merges as [`merge`] does, giving each distinct k-mer and its summed
/// count to `emit`, in order. The sources' next k-mers are kept in a heap,
/// so each k-mer costs a few comparisons however many runs there are.
pub(super) fn merge_with<W: Word>(ks: &[W], cs: &[u32], runs: &[Vec<u8>], mut emit: impl FnMut(u64, u64)) {
    use std::cmp::Reverse;
    if runs.is_empty() {
        for (&x, &c) in ks.iter().zip(cs) {
            emit(x.to_u64(), c as u64);
        }
        return;
    }
    let mut decs: Vec<Decoder> = runs.iter().map(|r| Decoder::new(r)).collect();
    // source `mem` is the k-mers in memory; entries are (k-mer, source, count)
    let mem = decs.len();
    let mut heap = std::collections::BinaryHeap::with_capacity(mem + 1);
    let mut j = 0usize;
    let mut advance = |i: usize, heap: &mut std::collections::BinaryHeap<Reverse<(u64, usize, u64)>>| {
        let x = if i == mem {
            let x = ks.get(j).map(|&x| (x.to_u64(), cs[j] as u64));
            j += 1;
            x
        } else {
            decs[i].next()
        };
        if let Some((x, n)) = x {
            heap.push(Reverse((x, i, n)));
        }
    };
    for i in 0..=mem {
        advance(i, &mut heap);
    }
    while let Some(Reverse((m, i, n))) = heap.pop() {
        let mut c = n;
        // a source's next k-mer is bigger, so never this one again
        advance(i, &mut heap);
        while let Some(&Reverse((x, i, n))) = heap.peek() {
            if x != m {
                break;
            }
            heap.pop();
            c += n;
            advance(i, &mut heap);
        }
        emit(m, c);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;

    #[test]
    fn encodes_and_merges() {
        let mut seed = 9u64;
        let mut next = |m: u64| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 11) % m
        };
        for round in 0..50 {
            let mut want: BTreeMap<u64, u64> = BTreeMap::new();
            let mut runs = Vec::new();
            let range = 1 + next(if round % 2 == 0 { 300 } else { 1 << 50 });
            let parts = 1 + next(if round % 5 == 0 { 40 } else { 5 }) as usize;
            let mut mem = (Vec::new(), Vec::new());
            for p in 0..parts {
                let mut m: BTreeMap<u64, u32> = BTreeMap::new();
                for _ in 0..next(200) {
                    *m.entry(next(range)).or_insert(0) += 1 + next(70_000) as u32;
                }
                for (&k, &c) in &m {
                    *want.entry(k).or_insert(0) += c as u64;
                }
                let (ks, cs): (Vec<u64>, Vec<u32>) = m.into_iter().unzip();
                if p == 0 {
                    mem = (ks, cs);
                } else {
                    let mut out = Vec::new();
                    encode(&ks, &cs, &mut out);
                    assert_eq!(Decoder::new(&out).collect::<Vec<_>>(), ks.iter().zip(&cs).map(|(&k, &c)| (k, c as u64)).collect::<Vec<_>>());
                    runs.push(out);
                }
            }
            let room = want.len().max(1) * parts;
            let (mut ok, mut oc) = (vec![0u64; room], vec![0u64; room]);
            let (u, _) = merge(&mem.0, &mem.1, &runs, &mut ok, &mut oc, |n| (n as u64, 0));
            let got: Vec<(u64, u64)> = ok[..u].iter().copied().zip(oc[..u].iter().copied()).collect();
            assert_eq!(got, want.into_iter().collect::<Vec<_>>(), "round {round}");
        }
    }

    #[test]
    fn spill_file_round_trips() {
        let dir = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("target/tmp/spill-round-trip");
        std::fs::create_dir_all(&dir).unwrap();
        let mut s = Spill::create(&dir).unwrap();
        for r in 0..3u64 {
            // buckets written from several threads, in no order
            let segs: Vec<Seg> = std::thread::scope(|sc| {
                let s = &s;
                let hs: Vec<_> = (0..4usize)
                    .rev()
                    .map(|b| {
                        sc.spawn(move || {
                            let ks: Vec<u64> = (0..b as u64 * 10).map(|i| i * 7 + r).collect();
                            let cs: Vec<u32> = ks.iter().map(|&k| k as u32 + 1).collect();
                            let mut out = Vec::new();
                            encode(&ks, &cs, &mut out);
                            s.write(&out, ks.len() as u64).unwrap()
                        })
                    })
                    .collect();
                let mut v: Vec<Seg> = hs.into_iter().map(|h| h.join().unwrap()).collect();
                v.reverse();
                v
            });
            s.add_run(segs);
        }
        assert_eq!(s.runs.len(), 3);
        let mut buf = Vec::new();
        for (r, seg) in s.segments(3).enumerate() {
            s.read(seg, &mut buf).unwrap();
            let got: Vec<(u64, u64)> = Decoder::new(&buf).collect();
            assert_eq!(got.len(), 30);
            assert_eq!(got[1], (7 + r as u64, 8 + r as u64));
        }
        // the file has no name left in the directory
        let left = std::fs::read_dir(&dir).unwrap().filter(|e| e.as_ref().unwrap().file_name().to_string_lossy().starts_with(".mmkt-spill")).count();
        assert_eq!(left, 0);
    }
}
