//! Counts spilled to disk. When the counts so far would pass their share of
//! a count's memory, every bucket's distinct k-mers and counts are written,
//! in order, to one temporary file as a run, and counting goes on from
//! empty. At the end each bucket's runs are merged with what is still in
//! memory ([`merge`]).
//!
//! In a run, a bucket is its (k-mer, count) pairs in increasing k-mer
//! order, each as two LEB128 varints: the k-mer's bits below the bucket
//! (its word) minus the previous k-mer's (the first minus 0), and the
//! count. The file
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
    /// Bytes encoded.
    pub(super) bytes: u64,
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

    /// Writes a bucket's sorted distinct k-mers and their counts, `pairs`,
    /// at the end of the file (from any thread), each as the gap from the
    /// last and the count, LEB128, through `buf` a piece at a time (so a big
    /// bucket takes no more memory); returns where, for [`Spill::add_run`].
    pub(super) fn write_pairs<W: Word>(&self, pairs: impl Iterator<Item = (W, u64)> + Clone, buf: &mut Vec<u8>) -> Result<Seg> {
        let (mut bytes, mut n, mut last) = (0u64, 0u64, W::default());
        for (x, c) in pairs.clone() {
            bytes += (varint_len(x - last) + varint_len(c)) as u64;
            n += 1;
            last = x;
        }
        let off = self.end.fetch_add(bytes, Ordering::Relaxed);
        let (mut at, mut last) = (off, W::default());
        buf.clear();
        for (x, c) in pairs {
            put(buf, x - last);
            put(buf, c);
            last = x;
            if buf.len() >= PIECE {
                self.file.write_all_at(buf, at).map_err(|e| spill_error(&self.path, e))?;
                at += buf.len() as u64;
                buf.clear();
            }
        }
        self.file.write_all_at(buf, at).map_err(|e| spill_error(&self.path, e))?;
        debug_assert_eq!(at + buf.len() as u64, off + bytes);
        Ok(Seg { off, bytes, n })
    }

    /// Adds a run: bucket `b` of it is `segs[b]`.
    pub(super) fn add_run(&mut self, segs: Vec<Seg>) {
        self.runs.push(segs);
    }

    /// Bucket `b` of every run.
    pub(super) fn segments(&self, b: usize) -> impl Iterator<Item = Seg> + '_ {
        self.runs.iter().map(move |r| r[b])
    }

    /// Bytes the runs' index takes (a [`Seg`] per run and bucket: 24 MB
    /// for 242 runs of 4096 buckets).
    pub(super) fn index_bytes(&self) -> usize {
        self.runs.iter().map(|r| r.capacity() * std::mem::size_of::<Seg>()).sum()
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

/// Bytes a run is written and read in at a time ([`Spill::write_pairs`],
/// [`RunReader`]).
pub(super) const PIECE: usize = 1 << 16;

/// Bytes of `v` as a LEB128 varint.
#[inline]
fn varint_len<W: Word>(v: W) -> usize {
    let bits = if W::BITS <= 64 { 64 - (v.to_u64() | 1).leading_zeros() } else { 128 - (v.to_u128() | 1).leading_zeros() };
    (bits as usize).div_ceil(7)
}

#[inline]
fn put<W: Word>(out: &mut Vec<u8>, mut v: W) {
    let top = W::from_u64(0x80);
    while v >= top {
        out.push(v.to_u64() as u8 | 0x80);
        v = v >> 7;
    }
    out.push(v.to_u64() as u8);
}

/// The LEB128 varint at `b[*i]`, moving `*i` past it.
#[inline]
fn get<W: Word>(b: &[u8], i: &mut usize) -> W {
    let (mut v, mut sh) = (W::default(), 0u32);
    loop {
        let byte = b[*i];
        *i += 1;
        v = v | W::from_u64((byte & 0x7f) as u64) << sh;
        if byte < 0x80 {
            return v;
        }
        sh += 7;
    }
}

/// Appends sorted distinct k-mers `ks` and their counts `cs` to `out`, as
/// [`Spill::write_pairs`] writes them.
#[cfg(test)]
fn encode<W: Word>(ks: &[W], cs: &[u32], out: &mut Vec<u8>) {
    let mut last = W::default();
    for (&x, &c) in ks.iter().zip(cs) {
        put(out, x - last);
        put(out, c as u64);
        last = x;
    }
}

/// The (k-mer, count) pairs of an encoded bucket, in order.
pub(super) struct Decoder<'a, W> {
    b: &'a [u8],
    i: usize,
    last: W,
}

impl<'a, W: Word> Decoder<'a, W> {
    pub(super) fn new(b: &'a [u8]) -> Decoder<'a, W> {
        Decoder { b, i: 0, last: W::default() }
    }
}

impl<W: Word> Iterator for Decoder<'_, W> {
    type Item = (W, u64);
    #[inline]
    fn next(&mut self) -> Option<(W, u64)> {
        if self.i >= self.b.len() {
            return None;
        }
        self.last = self.last + get::<W>(self.b, &mut self.i);
        Some((self.last, get::<u64>(self.b, &mut self.i)))
    }
}

/// A bucket of a run, read [`PIECE`] bytes at a time as it is decoded, so
/// that merging a big bucket's runs takes no more memory than a small one's.
pub(super) struct RunReader<'a, W> {
    spill: &'a Spill,
    /// file offset of the next bytes to read, and the end of the bucket
    off: u64,
    end: u64,
    buf: Vec<u8>,
    /// next byte of `buf` to decode
    i: usize,
    last: W,
    /// the first read error, which ends the run early
    err: Option<Error>,
}

impl<'a, W: Word> RunReader<'a, W> {
    /// Bucket `seg` of a run, read into `buf` (its memory used again).
    pub(super) fn new(spill: &'a Spill, seg: Seg, mut buf: Vec<u8>) -> RunReader<'a, W> {
        buf.clear();
        // a piece and the part of a pair kept before it, at most: room made
        // for that once, as `fill` would otherwise double it (128 KiB a run)
        buf.reserve_exact(PIECE + 32);
        RunReader { spill, off: seg.off, end: seg.off + seg.bytes, buf, i: 0, last: W::default(), err: None }
    }

    /// The buffer, for the next reader; the read error, if any.
    pub(super) fn finish(self) -> (Vec<u8>, Option<Error>) {
        (self.buf, self.err)
    }

    /// Keeps at least one whole pair (at most 29 bytes: a gap of up to 128
    /// bits and a count of up to 64) ahead of `i`, unless the bucket ends
    /// sooner.
    #[inline]
    fn fill(&mut self) {
        if self.buf.len() - self.i >= 32 || self.off == self.end || self.err.is_some() {
            return;
        }
        self.buf.drain(..self.i);
        self.i = 0;
        let have = self.buf.len();
        let n = (self.end - self.off).min(PIECE as u64) as usize;
        self.buf.resize(have + n, 0);
        match self.spill.file.read_exact_at(&mut self.buf[have..], self.off) {
            Ok(()) => self.off += n as u64,
            Err(e) => {
                // ends the run here, not part-way through a pair
                (self.buf, self.i) = (Vec::new(), 0);
                self.err = Some(spill_error(&self.spill.path, e));
            }
        }
    }

}

impl<W: Word> Iterator for RunReader<'_, W> {
    type Item = (W, u64);
    #[inline]
    fn next(&mut self) -> Option<(W, u64)> {
        self.fill();
        if self.i >= self.buf.len() {
            return None;
        }
        self.last = self.last + get::<W>(&self.buf, &mut self.i);
        Some((self.last, get::<u64>(&self.buf, &mut self.i)))
    }
}

/// Merges as [`merge_with`] does, from sorted (k-mer, count) pairs in
/// memory, `mem`, and runs read as they are merged.
pub(super) fn merge_streams<W: Word>(mem: impl Iterator<Item = (W, u64)>, runs: &mut [RunReader<W>], mut emit: impl FnMut(W, u64)) {
    use std::cmp::Reverse;
    if runs.is_empty() {
        for (x, c) in mem {
            emit(x, c);
        }
        return;
    }
    // source `src` is the k-mers in memory; entries are (k-mer, source, count)
    let src = runs.len();
    let mut mem = mem;
    let mut heap = std::collections::BinaryHeap::with_capacity(src + 1);
    let mut advance = |i: usize, heap: &mut std::collections::BinaryHeap<Reverse<(W, usize, u64)>>| {
        let x = if i == src { mem.next() } else { runs[i].next() };
        if let Some((x, n)) = x {
            heap.push(Reverse((x, i, n)));
        }
    };
    for i in 0..=src {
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

/// Merges a bucket's k-mers still in memory (`ks`, `cs`, sorted) with its
/// runs (`runs`, encoded) into `out_k` and `out_c`, summing the counts of a
/// k-mer and clipping them as `tally` does. Returns the distinct k-mers and
/// the true total of the clipped counts. `out_k` and `out_c` have room for
/// every k-mer of every source.
pub(super) fn merge<W: Word, T: Copy>(
    ks: &[W],
    cs: &[u32],
    runs: &[Vec<u8>],
    out_k: &mut [W],
    out_c: &mut [T],
    tally: impl Fn(usize) -> (T, u64),
) -> (usize, u64) {
    let (mut u, mut clipped) = (0usize, 0u64);
    merge_with(ks, cs, runs, |m, c| {
        out_k[u] = m;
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
pub(super) fn merge_with<W: Word>(ks: &[W], cs: &[u32], runs: &[Vec<u8>], mut emit: impl FnMut(W, u64)) {
    use std::cmp::Reverse;
    if runs.is_empty() {
        for (&x, &c) in ks.iter().zip(cs) {
            emit(x, c as u64);
        }
        return;
    }
    let mut decs: Vec<Decoder<W>> = runs.iter().map(|r| Decoder::new(r)).collect();
    // source `mem` is the k-mers in memory; entries are (k-mer, source, count)
    let mem = decs.len();
    let mut heap = std::collections::BinaryHeap::with_capacity(mem + 1);
    let mut j = 0usize;
    let mut advance = |i: usize, heap: &mut std::collections::BinaryHeap<Reverse<(W, usize, u64)>>| {
        let x = if i == mem {
            let x = ks.get(j).map(|&x| (x, cs[j] as u64));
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
                            // bucket 0 big enough to be written and read in pieces
                            let n = if b == 0 { 50_000 } else { b as u64 * 10 };
                            let ks: Vec<u64> = (0..n).map(|i| i * 7 + r).collect();
                            let cs: Vec<u32> = ks.iter().map(|&k| k as u32 + 1).collect();
                            let mut want = Vec::new();
                            encode(&ks, &cs, &mut want);
                            let mut buf = Vec::new();
                            let seg = s.write_pairs(ks.iter().zip(&cs).map(|(&k, &c)| (k, c as u64)), &mut buf).unwrap();
                            assert_eq!((seg.bytes, seg.n), (want.len() as u64, n));
                            seg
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
        // a bucket's runs read a piece at a time, as a whole, and merged
        // with k-mers in memory either way
        let mem: (Vec<u64>, Vec<u32>) = ((0..1000u64).map(|i| i * 50).collect(), (0..1000u32).collect());
        let (mut whole, mut bufs) = (Vec::new(), Vec::new());
        for seg in s.segments(0) {
            s.read(seg, &mut buf).unwrap();
            let all: Vec<(u64, u64)> = Decoder::new(&buf).collect();
            let (got, e) = {
                let mut r = RunReader::new(&s, seg, Vec::new());
                let got: Vec<(u64, u64)> = r.by_ref().collect();
                (got, r.finish().1)
            };
            assert!(e.is_none());
            assert_eq!((got.len(), &got), (50_000, &all));
            whole.push(buf.clone());
            bufs.push(Vec::new());
        }
        let mut want = Vec::new();
        merge_with(&mem.0, &mem.1, &whole, |m, c| want.push((m, c)));
        let mut readers: Vec<RunReader<u64>> = s.segments(0).zip(bufs).map(|(g, b)| RunReader::new(&s, g, b)).collect();
        let mut got = Vec::new();
        merge_streams(mem.0.iter().zip(&mem.1).map(|(&k, &c)| (k, c as u64)), &mut readers, |m, c| got.push((m, c)));
        assert_eq!(got, want);
        assert!(got.len() > 100_000);
        // the file has no name left in the directory
        let left = std::fs::read_dir(&dir).unwrap().filter(|e| e.as_ref().unwrap().file_name().to_string_lossy().starts_with(".mmkt-spill")).count();
        assert_eq!(left, 0);
    }
}
