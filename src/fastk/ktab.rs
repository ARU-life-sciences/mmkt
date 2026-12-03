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

use super::{begin_output, ktab_paths, remove_stale_parts, split_name, u64s_le, write_atomic_parts};
use crate::error::IoContext;
use crate::{Error, Result};

pub(crate) const PART_HEADER: usize = 12;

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
    /// Cumulative index, one entry per prefix (the stub's, mapped).
    index: Index,
    parts: Vec<Mmap>,
    /// The parts' files, for streaming readers ([`Stream`]), which read
    /// them with `pread` rather than through the mappings.
    files: Vec<File>,
    part_paths: Vec<PathBuf>,
    /// `starts[p]` = ordinal of the first entry of part p; last = total.
    starts: Vec<u64>,
}

/// The stub, mapped: 16 header bytes, then the cumulative index as
/// little-endian `i64`s, used in place (a mapping is page-aligned, so the
/// index at byte 16 is aligned for `u64`). Where the host is big-endian, a
/// converted copy in anonymous memory instead.
struct Index {
    map: Mmap,
    len: usize,
}

impl Index {
    fn new(map: Mmap, len: usize) -> std::io::Result<Index> {
        debug_assert_eq!(map.len(), 16 + 8 * len);
        if cfg!(target_endian = "little") {
            return Ok(Index { map, len });
        }
        let mut copy = memmap2::MmapMut::map_anon(map.len())?;
        copy[..16].copy_from_slice(&map[..16]);
        for (d, s) in copy[16..].chunks_exact_mut(8).zip(map[16..].chunks_exact(8)) {
            d.copy_from_slice(&u64::from_le_bytes(s.try_into().unwrap()).to_ne_bytes());
        }
        Ok(Index { map: copy.make_read_only()?, len })
    }

    #[inline]
    fn get(&self) -> &[u64] {
        // SAFETY: the mapping holds 16 + 8 len bytes and is page-aligned,
        // so the len native-endian words from byte 16 are in it, aligned,
        // and live (read-only) as long as self.
        unsafe { std::slice::from_raw_parts(self.map.as_ptr().add(16) as *const u64, self.len) }
    }
}

/// Whether `ix` never decreases: one pass without early exits inside a
/// block, which the compiler vectorises.
fn non_decreasing(ix: &[u64]) -> bool {
    if ix.len() < 2 {
        return true;
    }
    let (a, b) = (&ix[..ix.len() - 1], &ix[1..]);
    a.chunks(1 << 14).zip(b.chunks(1 << 14)).all(|(a, b)| !a.iter().zip(b).fold(false, |bad, (x, y)| bad | (y < x)))
}

impl FastkTable {
    /// Opens `<path>.ktab` (the `.ktab` may be left off) and its hidden
    /// parts, checking their sizes and the index.
    pub fn open(path: impl AsRef<Path>) -> Result<FastkTable> {
        let mut ph = crate::scatter::Phases::new();
        let (dir, root) = split_name(path.as_ref(), "ktab");
        let stub = dir.join(format!("{root}.ktab"));
        let sf = File::open(&stub).at(&stub)?;
        let slen = sf.metadata().at(&stub)?.len();
        if slen < 16 {
            return Err(Error::format(&stub, "too short for a FastK table stub"));
        }
        // the whole index is read by the check below: map it populated
        let data = unsafe { memmap2::MmapOptions::new().populate().map(&sf) }.at(&stub)?;
        drop(sf);
        ph.mark("o:map");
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
        let index = Index::new(data, ixlen).at(&stub)?;
        let kbyte = kmer_bytes(k);
        let hbyte = kbyte.saturating_sub(ibyte);
        let ebyte = hbyte + 2;
        let mut parts = Vec::with_capacity(nparts as usize);
        let mut files = Vec::with_capacity(nparts as usize);
        let mut part_paths = Vec::with_capacity(nparts as usize);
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
            files.push(f);
            part_paths.push(pp);
        }
        if index.get().last().copied() != starts.last().copied() {
            return Err(Error::format(
                &stub,
                "index total does not match the parts' entry counts",
            ));
        }
        // lookups binary-search a prefix's entries between its index values
        // (which may span parts: Fastmerge -# splits inside a prefix), so
        // the index must not decrease nor pass the total (the last value,
        // checked above, so a non-decreasing index never does)
        if !non_decreasing(index.get()) {
            return Err(Error::format(&stub, "index is not monotone"));
        }
        ph.mark("o:check");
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
            files,
            part_paths,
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
        let prefix = self.index.get().partition_point(|&c| c <= i) as u64;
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
            self.index.get()[prefix - 1]
        };
        let hi = self.index.get()[prefix];
        if lo == hi || suffix == 0 {
            // (every entry of the prefix is >= a zero suffix: no search,
            // so no read of the parts)
            return lo;
        }
        self.search(lo, hi, suffix).0
    }

    /// The prefix (index bytes) of the `i`th entry, from the index alone.
    pub(crate) fn prefix_at(&self, i: u64) -> usize {
        self.index.get().partition_point(|&c| c <= i)
    }

    /// Appends entries `from..to` (k-mer codes, counts) to `ks` and `cs`.
    pub(crate) fn decode_into(&self, from: u64, to: u64, ks: &mut Vec<u64>, cs: &mut Vec<u16>) {
        let to = to.min(self.len());
        let mut i = from;
        let mut prefix = self.index.get().partition_point(|&c| c <= i);
        while i < to {
            let (part, a, b, end) = self.span(i, to);
            let map = &self.parts[part];
            // with the bytes after the range, if any, the decoder can load
            // 8 bytes at a time up to the last entry
            self.decode_entries(&map[a..map.len().min(b + 8)], (end - i) as usize, i, &mut prefix, ks, cs);
            i = end;
        }
    }

    /// The part holding entry `i`, and the byte range in it of entries
    /// `i..end`, where `end` is `to` or the end of the part if sooner.
    #[inline]
    fn span(&self, i: u64, to: u64) -> (usize, usize, usize, u64) {
        let part = self.starts.partition_point(|&s| s <= i) - 1;
        let base = self.starts[part];
        let end = to.min(self.starts[part + 1]);
        let at = |j: u64| PART_HEADER + (j - base) as usize * self.ebyte;
        (part, at(i), at(end), end)
    }

    /// Appends the `n` entries at the start of `bytes`, the first being
    /// entry `i`, to `ks` and `cs`. `*prefix` is entry `i`'s prefix or
    /// less, and is left at the last entry's. Entries are decoded in runs
    /// of one prefix, each with one 8-byte load where `bytes` holds 8 bytes
    /// from its start.
    #[inline]
    fn decode_entries(&self, bytes: &[u8], n: usize, mut i: u64, prefix: &mut usize, ks: &mut Vec<u64>, cs: &mut Vec<u16>) {
        let index = self.index.get();
        let (hb, eb, pad) = (self.hbyte, self.ebyte, self.pad());
        let shift = 8 * hb as u32; // hb <= 7
        let fast = if bytes.len() >= 8 { ((bytes.len() - 8) / eb + 1).min(n) } else { 0 };
        ks.reserve(n);
        cs.reserve(n);
        let mut e = 0;
        while e < n {
            while index[*prefix] <= i {
                *prefix += 1;
            }
            let run = (e as u64 + (index[*prefix] - i)).min(n as u64) as usize;
            let high = (*prefix as u64) << shift;
            let f = run.min(fast).max(e);
            let mut o = e * eb;
            while o < f * eb {
                let w = u64::from_be_bytes(bytes[o..o + 8].try_into().unwrap());
                ks.push((high | w.checked_shr(64 - shift).unwrap_or(0)) >> pad);
                cs.push(u16::from_le_bytes([bytes[o + hb], bytes[o + hb + 1]]));
                o += eb;
            }
            while o < run * eb {
                let mut s = 0u64;
                for &b in &bytes[o..o + hb] {
                    s = (s << 8) | b as u64;
                }
                ks.push((high | s) >> pad);
                cs.push(u16::from_le_bytes([bytes[o + hb], bytes[o + hb + 1]]));
                o += eb;
            }
            i += (run - e) as u64;
            e = run;
        }
    }

    /// Bits of a k-mer's code below its index prefix, if the suffix
    /// stored per entry is 1 to 8 bytes: the k-mers whose codes agree above
    /// these bits are entries [`prefix_entries`](Self::prefix_entries)`(code
    /// >> bits)`, and [`search_raw`](Self::search_raw) finds one among them.
    pub(crate) fn prefix_shift(&self) -> Option<u32> {
        let g = (2 * self.k).checked_sub(8 * self.ibyte)?;
        (1..=8).contains(&self.hbyte).then_some(g as u32)
    }

    /// The entries of index prefix `p` ([`prefix_shift`](Self::prefix_shift)).
    #[inline]
    pub(crate) fn prefix_entries(&self, p: usize) -> (u64, u64) {
        (if p == 0 { 0 } else { self.index.get()[p - 1] }, self.index.get()[p])
    }

    /// Whether the pages holding the entries of every run (`(from, to)`,
    /// in order, within `i..j`) are in the page cache, by one `mincore` of
    /// the pages of `i..j` (into `vec`). False if `i..j` spans parts.
    pub(crate) fn runs_cached(&self, i: u64, j: u64, runs: &[(u64, u64)], vec: &mut Vec<u8>) -> bool {
        const PAGE: usize = 4096;
        let part = self.starts.partition_point(|&s| s <= i) - 1;
        if j > self.starts[part + 1] || i >= j {
            return false;
        }
        let m = &self.parts[part];
        let base = m.as_ptr() as usize;
        let byte = |e: u64| PART_HEADER + (e - self.starts[part]) as usize * self.ebyte;
        let first = (base + byte(i)) & !(PAGE - 1);
        let end = base + byte(j);
        let pages = (end - first).div_ceil(PAGE);
        vec.clear();
        vec.resize(pages, 0);
        // SAFETY: the pages are within the mapping (rounded down to its
        // page-aligned start at most); mincore only reports on them.
        if unsafe { libc::mincore(first as *mut libc::c_void, end - first, vec.as_mut_ptr()) } != 0 {
            return false;
        }
        runs.iter().all(|&(a, b)| {
            let (pa, pb) = ((base + byte(a) - first) / PAGE, (base + byte(b) - 1 - first) / PAGE);
            vec[pa..=pb].iter().all(|&v| v & 1 == 1)
        })
    }

    /// Bytes per entry in the parts.
    pub(crate) fn entry_bytes(&self) -> usize {
        self.ebyte
    }

    /// The count of the k-mer with code `x` among `raw`, the bytes of the
    /// entries of its index prefix (sorted), followed by at least 8 more
    /// readable bytes; 0 if absent. Needs [`prefix_shift`](Self::prefix_shift).
    #[inline]
    pub(crate) fn search_raw(&self, raw: &[u8], x: u64) -> u16 {
        self.search_raw_many(raw, [x])[0]
    }

    /// [`search_raw`](Self::search_raw) for `L` k-mers of the same index
    /// prefix at once: their binary searches take the same steps, so they
    /// run in lockstep and their loads overlap (a search is a chain of
    /// dependent loads).
    #[inline]
    pub(crate) fn search_raw_many<const L: usize>(&self, raw: &[u8], xs: [u64; L]) -> [u16; L] {
        let (hb, eb) = (self.hbyte, self.ebyte);
        let n = (raw.len() - 8) / eb;
        if n == 0 {
            return [0; L];
        }
        let rsh = 64 - 8 * hb as u32;
        let pad = self.pad();
        let s = xs.map(|x| (x << pad) & (u64::MAX >> rsh));
        // SAFETY: entry i < n starts at i * eb, and 8 bytes from there are
        // inside `raw` (the 8 bytes past the entries).
        let sfx = |i: usize| unsafe { u64::from_be_bytes(raw.as_ptr().add(i * eb).cast::<[u8; 8]>().read_unaligned()) >> rsh };
        // branch-free lower bounds
        let (mut base, mut len) = ([0usize; L], n);
        while len > 1 {
            let half = len / 2;
            for l in 0..L {
                base[l] = if sfx(base[l] + half) < s[l] { base[l] + half } else { base[l] };
            }
            len -= half;
        }
        let mut out = [0u16; L];
        for l in 0..L {
            let i = base[l] + (sfx(base[l]) < s[l]) as usize;
            if i < n && sfx(i) == s[l] {
                out[l] = u16::from_le_bytes([raw[i * eb + hb], raw[i * eb + hb + 1]]);
            }
        }
        out
    }

    /// Decodes entries `from..from + n` from `raw` (their bytes, then at
    /// least 8 more readable bytes), appending their k-mer codes and
    /// counts. Needs [`prefix_shift`](Self::prefix_shift).
    pub(crate) fn decode_raw(&self, from: u64, raw: &[u8], ks: &mut Vec<u64>, cs: &mut Vec<u16>) {
        let (hb, eb, pad) = (self.hbyte, self.ebyte, self.pad());
        let n = (raw.len() - 8) / eb;
        let to = from + n as u64;
        let rsh = 64 - 8 * hb as u32;
        let shift = 8 * hb as u32;
        ks.reserve(n);
        cs.reserve(n);
        let mut i = from;
        let mut p = self.index.get().partition_point(|&c| c <= from);
        while i < to {
            let end = self.index.get()[p].min(to);
            let high = if shift >= 64 { 0 } else { (p as u64) << shift };
            for e in (i - from) as usize..(end - from) as usize {
                // SAFETY: as in search_raw.
                let s = unsafe { u64::from_be_bytes(raw.as_ptr().add(e * eb).cast::<[u8; 8]>().read_unaligned()) >> rsh };
                ks.push((high | s) >> pad);
                cs.push(u16::from_le_bytes([raw[e * eb + hb], raw[e * eb + hb + 1]]));
            }
            i = end;
            p += 1;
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
            self.index.get()[prefix - 1]
        };
        let hi = self.index.get()[prefix];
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
        let mut prefix = self.index.get().partition_point(|&c| c <= from) as u64;
        let mut part = self
            .starts
            .partition_point(|&s| s <= from)
            .saturating_sub(1);
        (from..to).map(move |i| {
            while self.index.get()[prefix as usize] <= i {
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

/// Reads a table's raw entries with positioned reads (`pread`) of its part
/// files rather than through its memory map. On Lustre every 4 KB page of
/// a mapping costs a page fault, even from the page cache: profiling 2,000
/// HiFi reads against a 6.2 GB table (1.55 M pages) at 4 threads, decoding
/// it through the map took 12 s of thread time from the page cache (1.9 M
/// minor faults), and paging it in from Lustre added 5-23 s of wall time,
/// where `cat` of the parts takes 0.7 s and 2.5 s (2026-12).
pub(crate) struct EntryReader<'a> {
    t: &'a FastkTable,
    files: Vec<File>,
}

impl<'a> EntryReader<'a> {
    /// Opens the table's parts again for reading; `None` if one cannot be
    /// opened or its size is not that of the part mapped.
    pub(crate) fn new(t: &'a FastkTable) -> Option<EntryReader<'a>> {
        let (_, hidden) = ktab_paths(&t.path, t.parts.len());
        let files = hidden
            .iter()
            .zip(&t.parts)
            .map(|(p, m)| {
                let f = File::open(p).ok()?;
                (f.metadata().ok()?.len() == m.len() as u64).then_some(f)
            })
            .collect::<Option<Vec<File>>>()?;
        Some(EntryReader { t, files })
    }

    /// The table read.
    pub(crate) fn table(&self) -> &'a FastkTable {
        self.t
    }

    /// Copies the bytes of entries `from..to` to `dst` (`(to - from) *`
    /// [`entry_bytes`](FastkTable::entry_bytes) bytes). Where a read
    /// fails, the bytes are copied from the mapping instead.
    pub(crate) fn read(&self, from: u64, to: u64, dst: &mut [u8]) {
        use std::os::unix::fs::FileExt;
        let t = self.t;
        let eb = t.ebyte;
        let (mut i, mut at) = (from, 0usize);
        while i < to {
            let part = t.starts.partition_point(|&s| s <= i) - 1;
            let end = to.min(t.starts[part + 1]);
            let off = PART_HEADER + (i - t.starts[part]) as usize * eb;
            let len = (end - i) as usize * eb;
            let d = &mut dst[at..at + len];
            if self.files[part].read_exact_at(d, off as u64).is_err() {
                d.copy_from_slice(&t.parts[part][off..off + len]);
            }
            at += len;
            i = end;
        }
    }
}

/// A table's entries `idx..end` in order, decoded a block at a time: the
/// reader for merges. Blocks are read from the part files with `pread`
/// into a buffer of the stream's own, as FastK's streams read them: unlike
/// reading through the mappings, that takes no page faults, leaves no
/// table pages in the process (so its resident memory does not grow with
/// the tables) and needs no `madvise` to drop them, whose TLB shootdowns
/// stall every thread of the process.
pub(crate) struct Stream<'a> {
    tab: &'a FastkTable,
    ks: Vec<u64>,
    cs: Vec<u16>,
    pos: usize,
    /// Index of the head entry.
    pub idx: u64,
    end: u64,
    block: u64,
    /// Prefix of the next entry to decode, or less.
    prefix: usize,
    /// Read buffer: a block's bytes and 8 more (empty: read the mappings).
    buf: Vec<u8>,
    /// With [`Stream::own_files`], the stream's own descriptors of the
    /// parts, opened when first read (else empty: the table's are read)
    own: Vec<Option<File>>,
}

/// Whether streams read the mappings (`MMKT_STREAM=mmap`) instead of
/// using `pread`, for comparing the two.
fn stream_mapped() -> bool {
    static MAPPED: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *MAPPED.get_or_init(|| std::env::var("MMKT_STREAM").is_ok_and(|v| v == "mmap"))
}

/// Fills `buf` from `file` at `offset`; false on an error or a short file
/// (the caller then reads the mapping instead).
fn read_at(file: &File, buf: &mut [u8], offset: u64) -> bool {
    use std::os::unix::fs::FileExt;
    file.read_exact_at(buf, offset).is_ok()
}

impl<'a> Stream<'a> {
    const BLOCK: u64 = 1 << 14;

    pub fn new(tab: &'a FastkTable, from: u64, to: u64) -> Stream<'a> {
        Stream::with_block(tab, from, to, Self::BLOCK)
    }

    /// As `new`, decoding `block` entries at a time (smaller blocks for
    /// merges of many tables keep the buffers in cache).
    pub fn with_block(tab: &'a FastkTable, from: u64, to: u64, block: u64) -> Stream<'a> {
        let mut c = Stream {
            tab,
            ks: Vec::new(),
            cs: Vec::new(),
            pos: 0,
            idx: 0,
            end: 0,
            block: block.max(1),
            prefix: 0,
            buf: Vec::new(),
            own: Vec::new(),
        };
        c.reset(from, to);
        c
    }

    /// Reads the parts through descriptors of the stream's own, as FastK's
    /// threads do: a file system keeps one readahead state per open file,
    /// which streams reading other places of the same part would upset.
    /// For long-lived streams (each part is opened once, when first read).
    pub fn own_files(mut self) -> Stream<'a> {
        self.own = (0..self.tab.files.len()).map(|_| None).collect();
        self
    }

    /// Restarts the stream on entries `from..to`, keeping its buffers.
    pub fn reset(&mut self, from: u64, to: u64) {
        let t = self.tab;
        let to = to.min(t.len());
        self.idx = from.min(to);
        self.end = to;
        self.prefix = t.index.get().partition_point(|&c| c <= self.idx);
        // a read is at most a block, or the whole range if less
        let need = self.block.min(to - self.idx) as usize * t.ebyte + 8;
        if self.idx < to && !stream_mapped() && self.buf.len() < need {
            self.buf = vec![0u8; need];
        }
        self.refill();
    }

    fn refill(&mut self) {
        self.ks.clear();
        self.cs.clear();
        self.pos = 0;
        let t = self.tab;
        let to = (self.idx + self.block).min(self.end);
        let mut i = self.idx;
        while i < to {
            let (part, a, b, end) = t.span(i, to);
            let n = (end - i) as usize;
            let file = match self.own.get_mut(part) {
                Some(o) => {
                    if o.is_none() {
                        *o = File::open(&t.part_paths[part]).ok();
                    }
                    o.as_ref().unwrap_or(&t.files[part])
                }
                None => &t.files[part],
            };
            if !self.buf.is_empty() && read_at(file, &mut self.buf[..b - a], a as u64) {
                // the 8 bytes after the block's may be stale: the decoder
                // only shifts them out
                t.decode_entries(&self.buf[..b - a + 8], n, i, &mut self.prefix, &mut self.ks, &mut self.cs);
            } else {
                let map = &t.parts[part];
                t.decode_entries(&map[a..map.len().min(b + 8)], n, i, &mut self.prefix, &mut self.ks, &mut self.cs);
                t.release(i, end);
            }
            i = end;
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
    let sub_kept: Vec<u64> = subs.par_iter().map(|u| u.counts.iter().filter(|&&c| c >= keep).count() as u64).collect();
    let kept: Vec<u64> = units.iter().map(|r| sub_kept[r.clone()].iter().sum()).collect();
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

    // Prefix index: index[x] = kept entries whose top 8 * ibyte bits are
    // <= x. Each sub-piece sets the running total at the prefixes it holds
    // (its first and last may be shared with its neighbours, so those take
    // the larger value), then a running maximum fills the prefixes with no
    // k-mers. All in parallel.
    let ixlen = 1usize << (8 * ibyte);
    let mut index = vec![0u64; ixlen];
    {
        use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
        // SAFETY: AtomicU64 has u64's size and alignment, and `index` is
        // only reached through `ix` in this block.
        let ix: &[AtomicU64] = unsafe { &*(index.as_mut_slice() as *mut [u64] as *const [AtomicU64]) };
        let mut base = Vec::with_capacity(subs.len());
        let mut acc = 0u64;
        for &n in &sub_kept {
            base.push(acc);
            acc += n;
        }
        subs.par_iter().zip(&base).for_each(|(u, &b)| {
            let set = |x: usize, v: u64, shared: bool| {
                if shared {
                    ix[x].fetch_max(v, Relaxed);
                } else {
                    ix[x].store(v, Relaxed);
                }
            };
            let (mut c, mut cur, mut first) = (b, usize::MAX, true);
            for i in 0..u.len() {
                if u.counts[i] >= keep {
                    let x = (u.kmer(i) >> ix_shift) as usize;
                    if x != cur {
                        if cur != usize::MAX {
                            set(cur, c, first);
                            first = false;
                        }
                        cur = x;
                    }
                    c += 1;
                }
            }
            if cur != usize::MAX {
                set(cur, c, true);
            }
        });
    }
    let chunk = (ixlen / (4 * rayon::current_num_threads().max(1))).max(1 << 12);
    let maxes: Vec<u64> = index.par_chunks(chunk).map(|c| c.iter().copied().max().unwrap_or(0)).collect();
    let mut carry = Vec::with_capacity(maxes.len());
    let mut m = 0u64;
    for &x in &maxes {
        carry.push(m);
        m = m.max(x);
    }
    index.par_chunks_mut(chunk).zip(carry).for_each(|(c, mut m)| {
        for v in c {
            m = m.max(*v);
            *v = m;
        }
    });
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
    // Each thread writes one run of consecutive units (about equal entries),
    // in pieces of at least 8 MB: on Lustre, threads writing interleaved
    // pieces of one file contend for its locks.
    let runs = {
        let total: u64 = kept.iter().sum();
        let t = rayon::current_num_threads().max(1) as u64;
        let mut runs = Vec::new();
        let (mut beg, mut acc) = (0usize, 0u64);
        for (i, &n) in kept.iter().enumerate() {
            acc += n;
            if acc * t >= total * (runs.len() as u64 + 1) && i + 1 > beg {
                runs.push(beg..i + 1);
                beg = i + 1;
            }
        }
        if beg < units.len() {
            runs.push(beg..units.len());
        }
        runs
    };
    const WRITE: usize = 8 << 20;
    runs.into_par_iter().with_max_len(1).try_for_each(|run| -> Result<()> {
        let (mut out, mut one) = (Vec::with_capacity(WRITE + (1 << 16)), Vec::new());
        // the part and file offset where `out` starts
        let mut at: Option<(usize, u64)> = None;
        for i in run {
            if kept[i] == 0 {
                continue;
            }
            let (p, e) = place[i];
            let off = PART_HEADER as u64 + e * ebyte as u64;
            if let Some((q, o)) = at {
                if q != p || o + out.len() as u64 != off || out.len() >= WRITE {
                    files[q].write_all_at(&out, o).at(&hidden[q])?;
                    out.clear();
                    at = None;
                }
            }
            if at.is_none() {
                at = Some((p, off));
            }
            for u in &subs[units[i].clone()] {
                encode_piece(u, keep, pad, hbyte, &mut one);
                out.extend_from_slice(&one);
            }
        }
        if let Some((q, o)) = at {
            files[q].write_all_at(&out, o).at(&hidden[q])?;
        }
        Ok(())
    })?;
    for (p, f) in files.iter().enumerate() {
        let mut head = [0u8; PART_HEADER];
        head[..4].copy_from_slice(&(k as i32).to_le_bytes());
        head[4..].copy_from_slice(&(fill[p] as i64).to_le_bytes());
        f.write_all_at(&head, 0).at(&hidden[p])?;
    }
    drop(files);
    ph.mark("w:parts");

    let mut head = Vec::with_capacity(16);
    for v in [k as i32, parts as i32, min_count as i32, ibyte as i32] {
        head.extend_from_slice(&v.to_le_bytes());
    }
    write_atomic_parts(&stub, &[&head, &u64s_le(&index)])?;
    ph.mark("w:stub");
    Ok(())
}
