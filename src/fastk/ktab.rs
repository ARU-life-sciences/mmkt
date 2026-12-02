//! FastK `.ktab` tables: a stub with a prefix index plus T hidden parts.
//!
//! Stub: `k, parts, min_count, ibyte : i32`, then `2^(8 ibyte)` cumulative
//! `i64` counts (entry `p` = number of k-mers whose first `4 ibyte` bases
//! are `<= p`). Part: `k : i32, n : i64`, then `n` entries of the k-mer's
//! 2-bit big-endian bytes without the first `ibyte` bytes, and a `u16`
//! count. Parts split only at first-byte boundaries.

use std::fs::File;
use std::path::{Path, PathBuf};

use memmap2::Mmap;
use rayon::prelude::*;

use super::{begin_output, ktab_paths, remove_stale_parts, split_name, write_atomic};
use crate::error::IoContext;
use crate::{Error, Result};

const PART_HEADER: usize = 12;

/// Bytes in the 2-bit encoding of a k-mer.
#[inline]
pub(crate) fn kmer_bytes(k: usize) -> usize {
    k.div_ceil(4)
}

/// FastK's choice of index prefix bytes for a table of `n` k-mers.
pub(crate) fn index_bytes(n: u64, k: usize) -> usize {
    if n > 0x400_0000 && k >= 12 {
        3
    } else if n >= 0x4_0000 && k >= 8 {
        2
    } else {
        1
    }
}

/// A FastK k-mer table on disk, memory-mapped, with k-mers as 2-bit codes
/// ([`Kmer::bits`](crate::Kmer::bits)). See the [module docs](super) for
/// the layout and an example.
pub struct FastkTable {
    path: PathBuf,
    k: usize,
    min_count: u32,
    ibyte: usize,
    kbyte: usize,
    hbyte: usize,
    ebyte: usize,
    /// Cumulative index, one entry per prefix.
    index: Vec<u64>,
    parts: Vec<Mmap>,
    /// `starts[p]` = ordinal of the first entry of part p; last = total.
    starts: Vec<u64>,
}

impl FastkTable {
    /// Opens `<path>.ktab` (the `.ktab` may be left off) and its hidden
    /// parts, checking their sizes and the index.
    pub fn open(path: impl AsRef<Path>) -> Result<FastkTable> {
        let (dir, root) = split_name(path.as_ref(), "ktab");
        let stub = dir.join(format!("{root}.ktab"));
        let data = std::fs::read(&stub).at(&stub)?;
        if data.len() < 16 {
            return Err(Error::format(&stub, "too short for a FastK table stub"));
        }
        let int = |i: usize| i32::from_le_bytes(data[4 * i..4 * i + 4].try_into().unwrap());
        let (k, nparts, min_count, ibyte) = (int(0), int(1), int(2), int(3));
        if !(1..=64).contains(&k) || nparts < 1 || !(1..=3).contains(&ibyte) {
            return Err(Error::format(
                &stub,
                format!("bad stub header (k={k}, parts={nparts}, ibyte={ibyte})"),
            ));
        }
        let (k, ibyte) = (k as usize, ibyte as usize);
        if k > crate::kmer::MAX_K {
            return Err(Error::BadK {
                k,
                min: crate::kmer::MIN_K,
                max: crate::kmer::MAX_K,
            });
        }
        let ixlen = 1usize << (8 * ibyte);
        if data.len() != 16 + 8 * ixlen {
            return Err(Error::format(
                &stub,
                "stub length does not match its index size",
            ));
        }
        let index: Vec<u64> = data[16..]
            .chunks_exact(8)
            .map(|c| i64::from_le_bytes(c.try_into().unwrap()) as u64)
            .collect();
        let kbyte = kmer_bytes(k);
        let hbyte = kbyte.saturating_sub(ibyte);
        let ebyte = hbyte + 2;
        let mut parts = Vec::with_capacity(nparts as usize);
        let mut starts = vec![0u64];
        for p in 1..=nparts as usize {
            let pp = dir.join(format!(".{root}.ktab.{p}"));
            let f = File::open(&pp).at(&pp)?;
            let m = unsafe { Mmap::map(&f) }.at(&pp)?;
            if m.len() < PART_HEADER {
                return Err(Error::format(&pp, "table part is too short"));
            }
            let pk = i32::from_le_bytes(m[0..4].try_into().unwrap());
            let n = i64::from_le_bytes(m[4..12].try_into().unwrap()) as u64;
            if pk as usize != k {
                return Err(Error::format(
                    &pp,
                    format!("part has k = {pk}, stub has k = {k}"),
                ));
            }
            if n > i64::MAX as u64 || (n as u128) * ebyte as u128 != (m.len() - PART_HEADER) as u128
            {
                return Err(Error::format(
                    &pp,
                    format!("part should hold {n} entries of {ebyte} bytes"),
                ));
            }
            #[cfg(unix)]
            let _ = m.advise(memmap2::Advice::Sequential);
            starts.push(starts.last().unwrap() + n);
            parts.push(m);
        }
        if index.last().copied() != starts.last().copied() {
            return Err(Error::format(
                &stub,
                "index total does not match the parts' entry counts",
            ));
        }
        // lookups binary-search a prefix's entries between its index values
        // (which may span parts: Fastmerge -# splits inside a prefix), so
        // the index must not decrease nor pass the total
        let total = *starts.last().unwrap();
        if index.windows(2).any(|w| w[1] < w[0]) || index.iter().any(|&x| x > total) {
            return Err(Error::format(&stub, "index is not monotone"));
        }
        Ok(FastkTable {
            path: stub,
            k,
            min_count: min_count.max(0) as u32,
            ibyte,
            kbyte,
            hbyte,
            ebyte,
            index,
            parts,
            starts,
        })
    }

    /// Stub path.
    pub fn path(&self) -> &Path {
        &self.path
    }
    /// K-mer length.
    pub fn k(&self) -> usize {
        self.k
    }
    /// Smallest count the table was made to keep (FastK `-t`).
    pub fn min_count(&self) -> u32 {
        self.min_count
    }
    /// Number of k-mers.
    pub fn len(&self) -> u64 {
        *self.starts.last().unwrap()
    }
    /// Whether it has no k-mers.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
    /// Bytes of each k-mer's prefix held in the stub's index.
    pub fn index_bytes(&self) -> usize {
        self.ibyte
    }

    #[inline]
    fn pad(&self) -> u32 {
        (8 * self.kbyte - 2 * self.k) as u32
    }

    #[inline]
    fn suffix_at(&self, part: usize, local: u64) -> (u64, u16) {
        let off = PART_HEADER + local as usize * self.ebyte;
        let e = &self.parts[part][off..off + self.ebyte];
        let mut s = 0u64;
        for &b in &e[..self.hbyte] {
            s = (s << 8) | b as u64;
        }
        (s, u16::from_le_bytes([e[self.hbyte], e[self.hbyte + 1]]))
    }

    /// Entry `i`'s suffix and count, in whatever part it is.
    fn suffix_global(&self, i: u64) -> (u64, u16) {
        let part = self.starts.partition_point(|&s| s <= i) - 1;
        self.suffix_at(part, i - self.starts[part])
    }

    /// Index in `lo..hi` (entries of one prefix) of the first suffix `>=
    /// suffix`, and its suffix and count if any. Usually all in one part,
    /// but Fastmerge `-#` cuts parts inside a prefix.
    #[inline]
    fn search(&self, lo: u64, hi: u64, suffix: u64) -> (u64, Option<(u64, u16)>) {
        let part = self.starts.partition_point(|&s| s <= lo) - 1;
        let base = self.starts[part];
        let (mut a, mut b) = (lo, hi);
        if hi <= self.starts[part + 1] {
            while a < b {
                let m = (a + b) / 2;
                if self.suffix_at(part, m - base).0 < suffix {
                    a = m + 1;
                } else {
                    b = m;
                }
            }
            (a, (a < hi).then(|| self.suffix_at(part, a - base)))
        } else {
            while a < b {
                let m = (a + b) / 2;
                if self.suffix_global(m).0 < suffix {
                    a = m + 1;
                } else {
                    b = m;
                }
            }
            (a, (a < hi).then(|| self.suffix_global(a)))
        }
    }

    #[inline]
    fn assemble(&self, prefix: u64, suffix: u64) -> u64 {
        ((prefix << (8 * self.hbyte)) | suffix) >> self.pad()
    }

    /// The `i`th entry (0-based) as 2-bit k-mer bits and count.
    pub fn entry(&self, i: u64) -> (u64, u16) {
        assert!(i < self.len(), "entry {i} out of range");
        let part = self.starts.partition_point(|&s| s <= i) - 1;
        let prefix = self.index.partition_point(|&c| c <= i) as u64;
        let (s, c) = self.suffix_at(part, i - self.starts[part]);
        (self.assemble(prefix, s), c)
    }

    /// Index of the first entry `>= kmer` (bits of a canonical k-mer).
    pub fn lower_bound(&self, kmer: u64) -> u64 {
        let left = kmer << self.pad();
        let shift = 8 * self.hbyte;
        let prefix = if shift >= 64 {
            0
        } else {
            (left >> shift) as usize
        };
        let suffix = if shift == 0 {
            0
        } else {
            left & (u64::MAX >> (64 - shift))
        };
        let lo = if prefix == 0 {
            0
        } else {
            self.index[prefix - 1]
        };
        let hi = self.index[prefix];
        if lo == hi {
            return lo;
        }
        self.search(lo, hi, suffix).0
    }

    /// Appends entries `from..to` (k-mer codes, counts) to `ks` and `cs`.
    pub(crate) fn decode_into(&self, from: u64, to: u64, ks: &mut Vec<u64>, cs: &mut Vec<u16>) {
        let to = to.min(self.len());
        let (hb, pad) = (self.hbyte, self.pad());
        let shift = 8 * hb as u32;
        let mut i = from;
        let mut prefix = self.index.partition_point(|&c| c <= i) as u64;
        while i < to {
            let part = self.starts.partition_point(|&s| s <= i) - 1;
            let base = self.starts[part];
            let end = to.min(self.starts[part + 1]);
            let data = &self.parts[part][PART_HEADER + (i - base) as usize * self.ebyte
                ..PART_HEADER + (end - base) as usize * self.ebyte];
            ks.reserve((end - i) as usize);
            cs.reserve((end - i) as usize);
            for e in data.chunks_exact(self.ebyte) {
                while self.index[prefix as usize] <= i {
                    prefix += 1;
                }
                let mut s = 0u64;
                for &b in &e[..hb] {
                    s = (s << 8) | b as u64;
                }
                let full = if shift >= 64 {
                    s
                } else {
                    (prefix << shift) | s
                };
                ks.push(full >> pad);
                cs.push(u16::from_le_bytes([e[hb], e[hb + 1]]));
                i += 1;
            }
        }
    }

    /// Drops the pages holding entries `from..to` from this process (they
    /// stay in the page cache, so reading them again costs a page fault):
    /// streaming readers call it on what they have decoded, so the
    /// process's resident memory does not grow with the tables it reads.
    pub(crate) fn release(&self, from: u64, to: u64) {
        const PAGE: usize = 4096;
        let mut i = from;
        while i < to.min(self.len()) {
            let part = self.starts.partition_point(|&s| s <= i) - 1;
            let base = self.starts[part];
            let end = to.min(self.starts[part + 1]);
            let m = &self.parts[part];
            let p0 = m.as_ptr() as usize;
            let a = (p0 + PART_HEADER + (i - base) as usize * self.ebyte).next_multiple_of(PAGE);
            let b = (p0 + PART_HEADER + (end - base) as usize * self.ebyte) & !(PAGE - 1);
            if b > a {
                // SAFETY: whole pages inside this read-only file mapping;
                // they are re-read from the file if touched again.
                unsafe { libc::madvise(a as *mut libc::c_void, b - a, libc::MADV_DONTNEED) };
            }
            i = end;
        }
    }

    /// Count of a k-mer given as its 2-bit code; 0 if it is not in the table.
    #[inline]
    pub fn count_bits(&self, kmer: u64) -> u16 {
        let left = kmer << self.pad();
        let shift = 8 * self.hbyte;
        let prefix = if shift >= 64 {
            0
        } else {
            (left >> shift) as usize
        };
        let suffix = if shift == 0 {
            0
        } else {
            left & (u64::MAX >> (64 - shift))
        };
        let lo = if prefix == 0 {
            0
        } else {
            self.index[prefix - 1]
        };
        let hi = self.index[prefix];
        if lo == hi {
            return 0;
        }
        match self.search(lo, hi, suffix).1 {
            Some((s, c)) if s == suffix => c,
            _ => 0,
        }
    }

    /// Count of `kmer` (the 2-bit code of a canonical k-mer), if present.
    pub fn get(&self, kmer: u64) -> Option<u16> {
        let i = self.lower_bound(kmer);
        if i < self.len() {
            let (x, c) = self.entry(i);
            if x == kmer {
                return Some(c);
            }
        }
        None
    }

    /// Entries `from..to` in order, as `(bits, count)`.
    pub fn range(&self, from: u64, to: u64) -> impl Iterator<Item = (u64, u16)> + '_ {
        let to = to.min(self.len());
        let from = from.min(to);
        let mut prefix = self.index.partition_point(|&c| c <= from) as u64;
        let mut part = self
            .starts
            .partition_point(|&s| s <= from)
            .saturating_sub(1);
        (from..to).map(move |i| {
            while self.index[prefix as usize] <= i {
                prefix += 1;
            }
            while self.starts[part + 1] <= i {
                part += 1;
            }
            let (s, c) = self.suffix_at(part, i - self.starts[part]);
            (self.assemble(prefix, s), c)
        })
    }
}

/// A table's entries `idx..end` in order, decoded a block at a time (and
/// the decoded pages released): the reader for merges.
pub(crate) struct Stream<'a> {
    tab: &'a FastkTable,
    ks: Vec<u64>,
    cs: Vec<u16>,
    pos: usize,
    /// Index of the head entry.
    pub idx: u64,
    end: u64,
    block: u64,
}

impl<'a> Stream<'a> {
    const BLOCK: u64 = 1 << 14;

    pub fn new(tab: &'a FastkTable, from: u64, to: u64) -> Stream<'a> {
        Stream::with_block(tab, from, to, Self::BLOCK)
    }

    /// As `new`, decoding `block` entries at a time (smaller blocks for
    /// merges of many tables keep the buffers in cache).
    pub fn with_block(tab: &'a FastkTable, from: u64, to: u64, block: u64) -> Stream<'a> {
        let to = to.min(tab.len());
        let mut c = Stream {
            tab,
            ks: Vec::new(),
            cs: Vec::new(),
            pos: 0,
            idx: from.min(to),
            end: to,
            block: block.max(1),
        };
        c.refill();
        c
    }

    fn refill(&mut self) {
        self.ks.clear();
        self.cs.clear();
        self.pos = 0;
        let to = (self.idx + self.block).min(self.end);
        if self.idx < to {
            self.tab
                .decode_into(self.idx, to, &mut self.ks, &mut self.cs);
            self.tab.release(self.idx, to);
        }
    }

    /// Whether entries remain.
    #[inline]
    pub fn live(&self) -> bool {
        self.idx < self.end
    }

    /// The head entry (k-mer code, count); only while `live`.
    #[inline]
    pub fn head(&self) -> (u64, u16) {
        (self.ks[self.pos], self.cs[self.pos])
    }

    #[inline]
    pub fn advance(&mut self) {
        self.pos += 1;
        self.idx += 1;
        if self.pos == self.ks.len() && self.idx < self.end {
            self.refill();
        }
    }
}

/// Splits 256 first-byte bins into `parts` contiguous ranges as FastK's
/// `msd_sort` does: part n ends at the first bin where the running total
/// reaches `total * (n+1) / parts`. Returns each part's `[beg, end)` bins.
pub(crate) fn split_first_bytes(bins: &[u64; 256], parts: usize) -> Vec<(usize, usize)> {
    let total: u64 = bins.iter().sum();
    let mut out = Vec::with_capacity(parts);
    let mut thr = total / parts as u64;
    let (mut sum, mut beg) = (0u64, 0usize);
    for (x, &b) in bins.iter().enumerate() {
        sum += b;
        if sum >= thr && out.len() < parts {
            out.push((beg, x + 1));
            thr = (total as u128 * (out.len() as u128 + 1) / parts as u128) as u64;
            beg = x + 1;
        }
    }
    while out.len() < parts {
        out.push((256, 256));
    }
    out
}

/// A run of a sorted table: k-mers `base | keys[i]` with counts `counts[i]`.
pub(crate) struct Piece<'a> {
    pub base: u64,
    pub keys: Keys<'a>,
    pub counts: &'a [u16],
}

/// A piece's k-mers (or their bits below `base`), in either word size.
#[derive(Clone, Copy)]
pub(crate) enum Keys<'a> {
    U32(&'a [u32]),
    U64(&'a [u64]),
}

impl<'a> Piece<'a> {
    fn len(&self) -> usize {
        self.counts.len()
    }
    #[inline]
    fn kmer(&self, i: usize) -> u64 {
        self.base
            | match self.keys {
                Keys::U32(ks) => ks[i] as u64,
                Keys::U64(ks) => ks[i],
            }
    }
    fn slice(&self, a: usize, b: usize) -> Piece<'a> {
        let keys = match self.keys {
            Keys::U32(ks) => Keys::U32(&ks[a..b]),
            Keys::U64(ks) => Keys::U64(&ks[a..b]),
        };
        Piece {
            base: self.base,
            keys,
            counts: &self.counts[a..b],
        }
    }
    /// First index whose k-mer is `>= x`.
    fn lower_bound(&self, x: u64) -> usize {
        let (mut lo, mut hi) = (0, self.len());
        while lo < hi {
            let m = (lo + hi) / 2;
            if self.kmer(m) < x { lo = m + 1 } else { hi = m }
        }
        lo
    }
}

/// Appends the FastK part entries of the k-mers of `p` with count >= `keep`:
/// the low `hbyte` bytes of the k-mer (left-aligned in `kbyte` bytes by
/// `pad` bits) big-endian, then the count little-endian.
fn encode_piece(p: &Piece, keep: u16, pad: u32, hbyte: usize, out: &mut Vec<u8>) {
    fn go<W: crate::radix::Word>(
        ks: &[W],
        cs: &[u16],
        base: u64,
        keep: u16,
        pad: u32,
        hbyte: usize,
        out: &mut Vec<u8>,
    ) {
        let eb = hbyte + 2;
        out.clear();
        out.reserve(ks.len() * eb + 8);
        let sh = 64 - 8 * hbyte as u32;
        // SAFETY: at most ks.len() entries of eb bytes are written, each by
        // an 8-byte store that may run up to 8 bytes past it: within the
        // reserved ks.len() * eb + 8.
        unsafe {
            let p0 = out.as_mut_ptr();
            let mut p = p0;
            for (w, &c) in ks.iter().zip(cs) {
                let v = ((base | w.to_u64()) << pad) << sh;
                (p as *mut [u8; 8]).write_unaligned(v.to_be_bytes());
                (p.add(hbyte) as *mut [u8; 2]).write_unaligned(c.to_le_bytes());
                p = p.add(if c >= keep { eb } else { 0 });
            }
            out.set_len(p.offset_from(p0) as usize);
        }
    }
    match p.keys {
        Keys::U32(ks) => go(ks, p.counts, p.base, keep, pad, hbyte, out),
        Keys::U64(ks) => go(ks, p.counts, p.base, keep, pad, hbyte, out),
    }
}

/// Writes a sorted, distinct k-mer table in FastK's layout: stub at
/// `<prefix>.ktab`, `parts` hidden parts. The table is given as consecutive
/// sorted pieces. Only k-mers with count `>= min_count` are written;
/// `min_count` is recorded in the stub. Encodes and writes in parallel on
/// the current rayon pool; the stub is written last.
pub(crate) fn write_ktab(
    prefix: &Path,
    k: usize,
    pieces: &[Piece],
    min_count: u16,
    parts: usize,
) -> Result<()> {
    use std::os::unix::fs::FileExt;
    let parts = parts.max(1);
    let mut ph = crate::scatter::Phases::new();
    let kbyte = kmer_bytes(k);
    let fb_shift = 2 * k - 8;
    let keep = min_count;

    // Sub-pieces of at most PIECE entries, each within one first byte (so
    // within one part); then work units of consecutive sub-pieces of one
    // first byte, of about PIECE entries (one write each).
    const PIECE: usize = 1 << 18;
    let mut subs: Vec<Piece> = Vec::new();
    for p in pieces {
        let mut a = 0;
        while a < p.len() {
            let fb = p.kmer(a) >> fb_shift;
            let next = if fb >= 255 {
                p.len()
            } else {
                p.lower_bound((fb + 1) << fb_shift)
            };
            let b = next.min(a + PIECE);
            subs.push(p.slice(a, b));
            a = b;
        }
    }
    let fbyte = |u: &Piece| (u.kmer(0) >> fb_shift) as usize;
    let mut units: Vec<std::ops::Range<usize>> = Vec::new();
    let (mut u0, mut size) = (0usize, 0usize);
    for i in 0..subs.len() {
        if i > u0 && (size + subs[i].len() > PIECE || fbyte(&subs[i]) != fbyte(&subs[u0])) {
            units.push(u0..i);
            u0 = i;
            size = 0;
        }
        size += subs[i].len();
    }
    if u0 < subs.len() {
        units.push(u0..subs.len());
    }
    let kept: Vec<u64> = units
        .par_iter()
        .map(|r| {
            subs[r.clone()]
                .iter()
                .map(|u| u.counts.iter().filter(|&&c| c >= keep).count() as u64)
                .sum()
        })
        .collect();
    let mut bins = [0u64; 256];
    for (r, &n) in units.iter().zip(&kept) {
        bins[fbyte(&subs[r.start])] += n;
    }
    let total: u64 = kept.iter().sum();
    let ibyte = index_bytes(total, k);
    let hbyte = kbyte - ibyte;
    let ebyte = hbyte + 2;
    let pad = (8 * kbyte - 2 * k) as u32;
    let ix_shift = 2 * k - 8 * ibyte;

    // Prefix index: each unit's runs of equal prefixes, then accumulated.
    let ixlen = 1usize << (8 * ibyte);
    let runs: Vec<Vec<(usize, u64)>> = subs
        .par_iter()
        .map(|u| {
            let mut r: Vec<(usize, u64)> = Vec::new();
            for i in 0..u.len() {
                if u.counts[i] >= keep {
                    let x = (u.kmer(i) >> ix_shift) as usize;
                    match r.last_mut() {
                        Some(l) if l.0 == x => l.1 += 1,
                        _ => r.push((x, 1)),
                    }
                }
            }
            r
        })
        .collect();
    let mut index = vec![0u64; ixlen];
    for (x, n) in runs.into_iter().flatten() {
        index[x] += n;
    }
    let mut acc = 0u64;
    for v in index.iter_mut() {
        acc += *v;
        *v = acc;
    }
    ph.mark("w:index");

    let (stub, hidden) = ktab_paths(prefix, parts);
    begin_output(&stub)?;
    remove_stale_parts(prefix, "ktab", parts);

    // Parts: each takes the entries whose first byte is in its range; every
    // unit gets its part and its entry offset there.
    let split = split_first_bytes(&bins, parts);
    let mut part_of = [0usize; 256];
    for (p, &(beg, end)) in split.iter().enumerate() {
        for fb in beg.min(256)..end.min(256) {
            part_of[fb] = p;
        }
    }
    let mut fill = vec![0u64; parts];
    let place: Vec<(usize, u64)> = units
        .iter()
        .zip(&kept)
        .map(|(u, &n)| {
            let p = part_of[fbyte(&subs[u.start])];
            let at = fill[p];
            fill[p] += n;
            (p, at)
        })
        .collect();
    let files: Vec<File> = hidden
        .iter()
        .map(|path| File::create(path).at(path))
        .collect::<Result<_>>()?;
    // one output buffer per thread, reused
    let bufs: Vec<std::sync::Mutex<(Vec<u8>, Vec<u8>)>> = (0..rayon::current_num_threads().max(1))
        .map(|_| Default::default())
        .collect();
    units
        .par_iter()
        .zip(&place)
        .zip(&kept)
        .with_max_len(1)
        .try_for_each(|((r, &(p, at)), &n)| -> Result<()> {
            if n == 0 {
                return Ok(());
            }
            let t = rayon::current_thread_index().unwrap_or(0) % bufs.len();
            let mut g = bufs[t].lock().unwrap();
            let (out, one) = &mut *g;
            out.clear();
            for u in &subs[r.clone()] {
                encode_piece(u, keep, pad, hbyte, one);
                out.extend_from_slice(one);
            }
            let off = PART_HEADER as u64 + at * ebyte as u64;
            files[p].write_all_at(out, off).at(&hidden[p])
        })?;
    for (p, f) in files.iter().enumerate() {
        let mut head = [0u8; PART_HEADER];
        head[..4].copy_from_slice(&(k as i32).to_le_bytes());
        head[4..].copy_from_slice(&(fill[p] as i64).to_le_bytes());
        f.write_all_at(&head, 0).at(&hidden[p])?;
    }
    drop(files);
    ph.mark("w:parts");

    let mut s = Vec::with_capacity(16 + 8 * ixlen);
    for v in [k as i32, parts as i32, min_count as i32, ibyte as i32] {
        s.extend_from_slice(&v.to_le_bytes());
    }
    for v in &index {
        s.extend_from_slice(&(*v as i64).to_le_bytes());
    }
    write_atomic(&stub, &s)?;
    ph.mark("w:stub");
    Ok(())
}
