//! FastK `.ktab` tables: a stub with a prefix index plus T hidden parts.
//!
//! Stub: `k, parts, min_count, ibyte : i32`, then `2^(8 ibyte)` cumulative
//! `i64` counts (entry `p` = number of k-mers whose first `4 ibyte` bases
//! are `<= p`). Part: `k : i32, n : i64`, then `n` entries of the k-mer's
//! 2-bit big-endian bytes without the first `ibyte` bytes, and a `u16`
//! count. Parts split only at first-byte boundaries.
//!
//! Some tables FastK wrote hold a k-mer in more than one entry: FastK's
//! count before April 2021 split k-mers over consecutive entries, each with
//! part of the count (FastK bug FK-50), and Fastmerge with 2 or 3 sources
//! starts each part with an entry out of order, which may be the first part
//! of a k-mer split in two (FK-34). [`FastkTable::open`] puts misplaced
//! entries in their places, and every reader takes equal neighbouring
//! entries as one k-mer, their counts added (capped at 32767): a k-mer is
//! read in the range holding its first entry, whole (a reader may read past
//! the range's end for the rest of it, and skips the entries of one the
//! range before holds). Positions count entries. (FastK before April 2021
//! also counted a few low-complexity k-mers in the entry of the k-mer before
//! them: those are lost, and no reader can undo it.)

use std::fs::File;
use std::path::{Path, PathBuf};

use memmap2::Mmap;
use rayon::prelude::*;

use super::{begin_output, ktab_paths, remove_stale_parts, split_name, u64s_le, write_atomic_parts};
use crate::error::IoContext;
use crate::kmer::{with_code, Code};
use crate::radix::Word;
use crate::{Error, Result};

pub(crate) const PART_HEADER: usize = 12;

/// Readable bytes a buffer of raw entries has past its last entry, so that
/// a decoder loads any entry with one load of a whole code (16 bytes for
/// k > 32).
pub(crate) const TAIL: usize = 16;

/// The lower bounds of `L` values `s` among `n >= 1` sorted ones `f(0..n)`
/// (for each, the first `i` with `f(i) >= s[l]`, or `n`), found in lockstep
/// without branches: without the hint, LLVM turns the selects into
/// conditional jumps, which mispredict half the time (2.2x the time a
/// search, 2026-12).
#[inline(always)]
fn lower_bounds<T: Ord + Copy, const L: usize>(n: usize, f: impl Fn(usize) -> T, s: [T; L]) -> [usize; L] {
    let (mut base, mut len) = ([0usize; L], n);
    while len > 1 {
        let half = len / 2;
        for l in 0..L {
            base[l] = std::hint::select_unpredictable(f(base[l] + half) < s[l], base[l] + half, base[l]);
        }
        len -= half;
    }
    std::array::from_fn(|l| base[l] + (f(base[l]) < s[l]) as usize)
}

/// `x >> s`, or 0 when `s` is the whole width (an entry with no bytes of
/// k-mer beside its index prefix).
#[inline(always)]
fn shr_or_zero<C: Code>(x: C, s: u32) -> C {
    if s >= C::BITS { C::default() } else { x >> s }
}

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
/// ([`Kmer::bits`](crate::Kmer::bits)) of a [`Code`] type that holds the
/// table's k (`u64` for k <= 32, `u128` above; [`with_code!`]). See the
/// [module docs](super) for the layout and an example.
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
    /// Entries Fastmerge misplaced (FastK bug FK-34), moved to their places
    /// in memory (see [`FastkTable::find_misplaced`]); empty for a sound table.
    mends: Vec<Mend>,
    /// How many entries Fastmerge misplaced, or split at a part's start
    /// (FK-34).
    misplaced: usize,
    /// Where Fastmerge split a k-mer in two (FK-34), the second entry's
    /// position: it reads as one with the entry before.
    seconds: Vec<u64>,
    /// Whether readers take equal neighbouring entries as one k-mer, their
    /// counts added: a k-mer split over entries, in two by Fastmerge (FK-34)
    /// or in several by FastK's count before April 2021 (FK-50). True but
    /// for a table opened as stored.
    merges: bool,
    /// Whether the first entries of its parts showed a k-mer split over
    /// neighbouring entries (FK-50).
    split: bool,
    /// The entries that go on with the k-mer of the entry before, found
    /// when first asked for ([`dropped_before`](Self::dropped_before)).
    continued: std::sync::OnceLock<Vec<u64>>,
}

/// Entries that read otherwise than the files hold them: entries `at..`
/// are `bytes` (whole entries).
#[derive(Debug)]
struct Mend {
    at: u64,
    bytes: Vec<u8>,
}

/// What [`FastkTable::find_misplaced`] finds.
#[derive(Debug, Default)]
struct Misplaced {
    /// The bytes to read in place of the files'.
    mends: Vec<Mend>,
    /// Entries out of order or split at a part's start (FK-34).
    count: usize,
    /// Second entries of k-mers split in two (FK-34), once mended.
    seconds: Vec<u64>,
    /// Whether a k-mer is split over neighbouring entries elsewhere
    /// than at a part's start (FK-50).
    split: bool,
}

/// Two counts of one k-mer added, capped at [`MAX_COUNT`](crate::MAX_COUNT)
/// as FastK caps a count.
#[inline]
fn add_counts(a: u16, b: u16) -> u16 {
    (a as u32 + b as u32).min(crate::MAX_COUNT as u32) as u16
}

/// Merges each run of equal codes in `ks[base..]` (a k-mer split over
/// neighbouring entries) into its first, adding their counts in `cs`
/// ([`add_counts`]). With `lens`, if any run was merged, sets it to the
/// entries each code left stands for (else leaves it empty: one each).
fn merge_runs<C: Code>(base: usize, ks: &mut Vec<C>, cs: &mut Vec<u16>, lens: Option<&mut Vec<u32>>) {
    if !ks[base.min(ks.len())..].windows(2).any(|w| w[0] == w[1]) {
        return;
    }
    let mut lens = lens;
    if let Some(l) = lens.as_deref_mut() {
        l.clear();
        l.resize(base, 1);
    }
    let mut w = base;
    for r in base..ks.len() {
        if w > base && ks[r] == ks[w - 1] {
            cs[w - 1] = add_counts(cs[w - 1], cs[r]);
            if let Some(l) = lens.as_deref_mut() {
                l[w - 1] += 1;
            }
        } else {
            ks[w] = ks[r];
            cs[w] = cs[r];
            if let Some(l) = lens.as_deref_mut() {
                l.push(1);
            }
            w += 1;
        }
    }
    ks.truncate(w);
    cs.truncate(w);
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
    ///
    /// A table FastK's Fastmerge made from 2 or 3 tables starts each part
    /// with an entry out of order (FastK bug FK-34): it is moved to its
    /// place in memory, so the table reads as it should
    /// ([`FastkTable::find_misplaced`]). A k-mer split over neighbouring
    /// entries, there or in a table FastK counted before April 2021 (FK-50,
    /// [`FastkTable::split_kmers`]), reads as one entry, its counts added.
    pub fn open(path: impl AsRef<Path>) -> Result<FastkTable> {
        Self::open_with(path.as_ref(), true)
    }

    /// Opens a table as its files hold it, without mending entries
    /// Fastmerge misplaced or reading split k-mers as one
    /// ([`FastkTable::open`]): for printing it as Tabex does.
    pub fn open_as_stored(path: impl AsRef<Path>) -> Result<FastkTable> {
        Self::open_with(path.as_ref(), false)
    }

    fn open_with(path: &Path, mend: bool) -> Result<FastkTable> {
        let mut ph = crate::scatter::Phases::new();
        let (dir, root) = split_name(path, "ktab");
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
        let mut t = FastkTable {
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
            mends: Vec::new(),
            misplaced: 0,
            seconds: Vec::new(),
            merges: mend,
            split: false,
            continued: std::sync::OnceLock::new(),
        };
        if mend {
            t.mend_misplaced()?;
        }
        Ok(t)
    }

    /// How many entries were out of order in the files, and are read in
    /// their places, or split in two at a part's start, and read as one
    /// (FK-34, [`FastkTable::open`]).
    pub fn mended(&self) -> usize {
        self.misplaced
    }

    /// Whether the first entries of its parts showed a k-mer split over
    /// neighbouring entries, as FastK's count wrote them before April 2021
    /// (FastK bug FK-50): such k-mers read as one, their counts added. (A
    /// table so made may hold them further on only; they read as one there
    /// too.)
    pub fn split_kmers(&self) -> bool {
        self.split
    }

    /// The part holding entry `i`.
    #[inline]
    fn part_of(&self, i: u64) -> usize {
        self.starts.partition_point(|&s| s <= i) - 1
    }

    /// Finds the entries Fastmerge misplaced, and how they read in their
    /// places. With 2 or 3 source tables, FastK's Fastmerge (whose heap is
    /// built only for more, Fastmerge.c:303) starts each thread's output, a
    /// part of the table, with X, the first k-mer of the first source in the
    /// thread's range, whatever the others hold before it, and without adding
    /// it to an equal k-mer of theirs, which follows in its place as a second
    /// entry. The index counts X in its own prefix, so the entries from X's
    /// to its place are one place late: X shows out of order if it is not
    /// below the next entry, and where its place is in a later prefix, so
    /// may the first entry of each prefix up to it (which holds the last of
    /// the prefix before).
    ///
    /// X's place is where the entries before it read in order one place
    /// earlier, and those after it where they are: after the last entry out
    /// of order where it is, before the first one out of order one place
    /// earlier, where X's bits below the prefix fit; at its second entry if
    /// it has one, which then follows it, the two read as one, their counts
    /// added (capped at 32767). Of ToL's 7,094 read tables (scanned
    /// 2026-12-30), 1,063 hold such X's, 6,438 in all, usually at a part's
    /// start, its place a few entries on, in one part 131 entries and three
    /// prefixes on. An X whose place is in a later prefix may show only
    /// where a prefix's first two entries are out of order, or not at all;
    /// a part whose first 4096 entries rise is read as it is (and a few
    /// k-mers there with the wrong prefix, as FastK reads them).
    ///
    /// Equal neighbouring entries but X and its second are a k-mer FastK's
    /// count split over entries before April 2021 (FK-50), looked for in
    /// the first 4096 entries of each part (in such a table, an X at its
    /// place followed by an equal entry is taken for one of those, not
    /// counted). Errors where entries are out of order otherwise, and where
    /// they are out of order in the last 256 entries of a part's first index
    /// prefix, if that runs past the entries read at the part's start: the
    /// index is then ahead of the entries.
    fn find_misplaced<C: Code>(&self) -> Result<Misplaced> {
        // entries read at a part's start to look for k-mers split over
        // entries; to look for X; then to place it
        const LOOK: u64 = 4096;
        const PEEK: u64 = 256;
        const WINDOW: u64 = 1 << 16;
        let (eb, hb) = (self.ebyte, self.hbyte);
        // a code's bits below its index prefix
        let sb = 8 * hb as u32 - self.pad();
        let low = |x: C| if sb >= C::BITS { x } else { x & !(!C::default() << sb) };
        let mut found = Misplaced::default();
        let (mut ks, mut cs) = (Vec::new(), Vec::new());
        for p in 0..self.parts.len() {
            let (s, e) = (self.starts[p], self.starts[p + 1]);
            ks.clear();
            cs.clear();
            self.decode_stored_into::<C>(s, e.min(s + LOOK), &mut ks, &mut cs);
            // (but the first two, which may be X and its second)
            if ks.windows(2).skip(1).any(|w| w[0] == w[1]) {
                found.split = true;
                break;
            }
        }
        // the end of each part's first index prefix, where that is past the
        // entries read at its start: an index ahead of the entries (ToL's
        // fDanRer4: entries of zeros stored in a later part but counted in
        // the first prefix) shows there as entries out of order, that many
        // entries before the end (a part's first prefix may hold millions)
        for p in 0..self.parts.len() {
            let (s, e) = (self.starts[p], self.starts[p + 1]);
            // (an empty part has no prefix)
            if e <= s + WINDOW || self.prefix_entries(self.prefix_at(s)).1.min(e) <= s + WINDOW {
                continue;
            }
            let end = self.prefix_entries(self.prefix_at(s)).1.min(e);
            let a = end - PEEK;
            ks.clear();
            cs.clear();
            self.decode_stored_into::<C>(a, end, &mut ks, &mut cs);
            if let Some(t) = (0..ks.len() - 1).find(|&t| ks[t] > ks[t + 1]) {
                let (i, d) = (a + t as u64, end - (a + t as u64 + 1));
                return Err(Error::format(
                    &self.path,
                    format!("entries {i} and {} are out of order, {d} entries before their index prefix ends: the index is {d} entries ahead of the entries there (entries missing, or extra ones further on), so the table is damaged and cannot be read reliably", i + 1),
                ));
            }
        }
        for p in 0..self.parts.len() {
            let (s, e) = (self.starts[p], self.starts[p + 1]);
            ks.clear();
            cs.clear();
            // (4096, not 256: ToL's idAnoFune12 10x table, its index 70
            // entries ahead, shows it only past a part's first 256 entries)
            self.decode_stored_into::<C>(s, e.min(s + LOOK), &mut ks, &mut cs);
            if ks.windows(2).all(|w| w[0] < w[1]) {
                continue;
            }
            ks.clear();
            cs.clear();
            self.decode_stored_into::<C>(s, e.min(s + WINDOW), &mut ks, &mut cs);
            if ks.windows(2).all(|w| w[0] <= w[1]) {
                // in order: X is in its place, if anywhere (an X placed
                // further on shows out of order); split in two if its
                // second follows (unless the table splits k-mers anyway)
                if ks[0] == ks[1] && !found.split {
                    found.count += 1;
                    found.seconds.push(s + 1);
                }
                continue;
            }
            let n = ks.len();
            let high = |t: usize| ks[t] ^ low(ks[t]);
            // entry s + t if those from s + 1 on are one place late
            let late = |t: usize| high(t) | low(ks[t + 1]);
            // X at s + j
            let at = |j: usize| high(j) | low(ks[0]);
            // after the last entry out of order where it is (which, but X,
            // must be the first of its prefix; equal ones are a split k-mer)
            let mut first = 0;
            for t in (0..n - 1).filter(|&t| ks[t] > ks[t + 1]) {
                if t > 0 && high(t) == high(t - 1) {
                    return Err(self.disorder(s, t, &ks));
                }
                first = t;
            }
            // before the first out of order one place earlier
            let last = (0..n.saturating_sub(2)).find(|&t| late(t) >= late(t + 1)).map_or(n - 1, |t| t + 1);
            let last = last.min(if s + n as u64 == e { n - 1 } else { n - 2 });
            let fits = |j: usize| (j == 0 || late(j - 1) < at(j)) && (j + 1 == n || at(j) <= ks[j + 1]);
            let second = |j: usize| j + 1 < n && ks[j + 1] == at(j);
            let mut place = None;
            for j in (first..=last).filter(|&j| fits(j)) {
                if second(j) {
                    place = Some(j);
                    break;
                }
                place.get_or_insert(j);
            }
            let Some(j) = place else {
                return Err(Error::format(&self.path, format!("entry {s} is out of order, with no place, {}", Self::UNREADABLE)));
            };
            if j == 0 && (!second(0) || found.split) {
                continue;
            }
            found.count += 1;
            if second(j) {
                found.seconds.push(s + j as u64 + 1);
            }
            if j == 0 {
                // in its place, its second after it
                continue;
            }
            // entries s+1..=s+j one place earlier, then X
            let raw = |t: usize| {
                let off = PART_HEADER + t * eb;
                &self.parts[p][off..off + eb]
            };
            let mut bytes = Vec::with_capacity((j + 1) * eb);
            for t in 1..=j {
                bytes.extend_from_slice(raw(t));
            }
            bytes.extend_from_slice(raw(0));
            found.mends.push(Mend { at: s, bytes });
        }
        Ok(found)
    }

    /// The end of the message for entries out of order otherwise than FastK
    /// leaves them.
    const UNREADABLE: &str = "not as FastK's Fastmerge misplaces entries (bug FK-34): the table cannot be read reliably";

    /// The error for entries `s + t` and `s + t + 1` out of order, `ks`
    /// holding the entries from `s` on, as stored. Says so where the index
    /// is some entries ahead of the entries: in every whole prefix of the
    /// window holding one entry out of order, that one is as many entries
    /// before the prefix's end (in ToL's fDanRer4 table, 144 entries of
    /// zeros, inside a later part, are counted in the first prefix).
    fn disorder<C: Code>(&self, s: u64, t: usize, ks: &[C]) -> Error {
        let pair = format!("entries {} and {} are out of order", s + t as u64, s + t as u64 + 1);
        let to = s + ks.len() as u64;
        let mut ahead = std::collections::HashMap::<usize, usize>::new();
        let mut p = self.prefix_at(s);
        loop {
            let (a, b) = self.prefix_entries(p);
            if b > to || p + 1 >= self.index.len {
                break;
            }
            p += 1;
            if a < s || b - a < 2 {
                continue;
            }
            let r = &ks[(a - s) as usize..(b - s) as usize];
            let mut at = (0..r.len() - 1).filter(|&i| r[i] > r[i + 1]);
            if let (Some(i), None) = (at.next(), at.next()) {
                *ahead.entry(r.len() - 1 - i).or_default() += 1;
            }
        }
        match ahead.into_iter().max_by_key(|&(_, n)| n) {
            Some((d, n)) if n >= 3 => Error::format(
                &self.path,
                format!("{pair}: the index is {d} entries ahead of the entries there (entries missing, or extra ones further on), so the table is damaged and cannot be read reliably"),
            ),
            _ => Error::format(&self.path, format!("{pair}, {}", Self::UNREADABLE)),
        }
    }

    /// Mends the entries Fastmerge misplaced ([`find_misplaced`](Self::find_misplaced)):
    /// each part holding one is mapped privately (copy on write) with the
    /// mended bytes written in, so every reader of the mappings sees them,
    /// and `pread` readers write them over what they read ([`patch`](Self::patch)).
    fn mend_misplaced(&mut self) -> Result<()> {
        let found = with_code!(self.k, C => self.find_misplaced::<C>())?;
        let mends = found.mends;
        for p in 0..self.parts.len() {
            let mine: Vec<&Mend> = mends.iter().filter(|m| self.part_of(m.at) == p).collect();
            if mine.is_empty() {
                continue;
            }
            let pp = &self.part_paths[p];
            // SAFETY: a private mapping of the part, as the read-only one;
            // writes to it stay in this process
            let mut m = unsafe { memmap2::MmapOptions::new().map_copy(&self.files[p]) }.at(pp)?;
            for d in mine {
                let off = PART_HEADER + (d.at - self.starts[p]) as usize * self.ebyte;
                m[off..off + d.bytes.len()].copy_from_slice(&d.bytes);
            }
            let m = m.make_read_only().at(pp)?;
            #[cfg(unix)]
            let _ = m.advise(memmap2::Advice::Sequential);
            self.parts[p] = m;
        }
        if found.count > 0 {
            crate::runlog::detail!("{}: {} entries out of order (FastK bug FK-34), read in their places", self.path.display(), found.count);
        }
        if found.split {
            crate::runlog::detail!("{}: k-mers split over neighbouring entries (FastK bug FK-50), each read as one", self.path.display());
        }
        self.mends = mends;
        self.misplaced = found.count;
        self.seconds = found.seconds;
        self.split = found.split;
        Ok(())
    }

    /// Writes the mended bytes over `dst`, the bytes of entries `from..` as
    /// the files hold them.
    #[inline]
    fn patch(&self, from: u64, dst: &mut [u8]) {
        if self.mends.is_empty() {
            return;
        }
        let eb = self.ebyte as u64;
        let to = from + dst.len() as u64 / eb;
        for m in &self.mends {
            let (ma, mb) = (m.at, m.at + m.bytes.len() as u64 / eb);
            let (a, b) = (ma.max(from), mb.min(to));
            if a < b {
                dst[((a - from) * eb) as usize..((b - from) * eb) as usize]
                    .copy_from_slice(&m.bytes[((a - ma) * eb) as usize..((b - ma) * eb) as usize]);
            }
        }
    }

    /// The entries that go on with the k-mer of the entry before (read as
    /// one with it), in order: the second entries of k-mers Fastmerge split
    /// in two (FK-34), or, in a table showing k-mers split over entries
    /// (FK-50, [`split_kmers`](Self::split_kmers)), every one, found by reading the
    /// whole table once.
    fn continued(&self) -> &[u64] {
        self.continued.get_or_init(|| {
            if !self.merges {
                Vec::new()
            } else if self.split {
                with_code!(self.k, C => self.find_continued::<C>())
            } else {
                self.seconds.clone()
            }
        })
    }

    /// Every entry equal to the one before, in order: a read of the whole
    /// table on as many threads as rayon's current pool has. (Threads of
    /// its own, not the pool's: a pool thread waiting for its tasks may
    /// take on another that asks for these too, while they are found.)
    fn find_continued<C: Code>(&self) -> Vec<u64> {
        const CHUNK: u64 = 1 << 20;
        let n = self.len();
        let chunks = n.div_ceil(CHUNK);
        let threads = (rayon::current_num_threads() as u64).clamp(1, chunks.max(1));
        std::thread::scope(|sc| {
            let work: Vec<_> = (0..threads)
                .map(|w| {
                    sc.spawn(move || {
                        let (mut ks, mut cs, mut v) = (Vec::new(), Vec::new(), Vec::new());
                        for c in chunks * w / threads..chunks * (w + 1) / threads {
                            // (from the entry before the chunk's)
                            let (a, b) = (c * CHUNK, ((c + 1) * CHUNK).min(n));
                            let from = a.saturating_sub(1);
                            ks.clear();
                            cs.clear();
                            self.decode_stored_into::<C>(from, b, &mut ks, &mut cs);
                            self.release(from, b);
                            v.extend((1..ks.len()).filter(|&t| ks[t] == ks[t - 1]).map(|t| from + t as u64));
                        }
                        v
                    })
                })
                .collect();
            work.into_iter().flat_map(|h| h.join().expect("a thread finding split k-mers panicked")).collect()
        })
    }

    /// How many entries before entry `i` go on with the k-mer of the entry
    /// before, and so are no k-mers of their own (see [`FastkTable::open`]).
    /// In a table showing k-mers split over entries (FK-50), the first call
    /// reads the whole table.
    pub(crate) fn dropped_before(&self, i: u64) -> u64 {
        self.continued().partition_point(|&d| d < i) as u64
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
    fn suffix_at<C: Code>(&self, part: usize, local: u64) -> (C, u16) {
        let off = PART_HEADER + local as usize * self.ebyte;
        let e = &self.parts[part][off..off + self.ebyte];
        let mut s = C::default();
        for &b in &e[..self.hbyte] {
            s = (s << 8) | C::from_u64(b as u64);
        }
        (s, u16::from_le_bytes([e[self.hbyte], e[self.hbyte + 1]]))
    }

    /// Entry `i`'s suffix and count, in whatever part it is.
    fn suffix_global<C: Code>(&self, i: u64) -> (C, u16) {
        let part = self.starts.partition_point(|&s| s <= i) - 1;
        self.suffix_at(part, i - self.starts[part])
    }

    /// Index in `lo..hi` (entries of one prefix) of the first suffix `>=
    /// suffix`, and its suffix and count if any. Usually all in one part,
    /// but Fastmerge `-#` cuts parts inside a prefix.
    #[inline]
    fn search<C: Code>(&self, lo: u64, hi: u64, suffix: C) -> (u64, Option<(C, u16)>) {
        let part = self.starts.partition_point(|&s| s <= lo) - 1;
        let base = self.starts[part];
        let (mut a, mut b) = (lo, hi);
        if hi <= self.starts[part + 1] {
            while a < b {
                let m = (a + b) / 2;
                if self.suffix_at::<C>(part, m - base).0 < suffix {
                    a = m + 1;
                } else {
                    b = m;
                }
            }
            (a, (a < hi).then(|| self.suffix_at(part, a - base)))
        } else {
            while a < b {
                let m = (a + b) / 2;
                if self.suffix_global::<C>(m).0 < suffix {
                    a = m + 1;
                } else {
                    b = m;
                }
            }
            (a, (a < hi).then(|| self.suffix_global(a)))
        }
    }

    #[inline]
    fn assemble<C: Code>(&self, prefix: u64, suffix: C) -> C {
        ((C::from_u64(prefix) << (8 * self.hbyte as u32)) | suffix) >> self.pad()
    }

    /// The k-mer at entry `i` (0-based) as 2-bit k-mer bits, and its count:
    /// that of all its entries, where it is split over neighbouring ones
    /// ([`FastkTable::open`]).
    pub(crate) fn entry<C: Code>(&self, i: u64) -> (C, u16) {
        let (x, mut c) = self.entry_stored::<C>(i);
        if self.merges {
            let mut j = i;
            while j > 0 && self.entry_stored::<C>(j - 1).0 == x {
                j -= 1;
                c = add_counts(c, self.entry_stored::<C>(j).1);
            }
            j = i + 1;
            while j < self.len() && self.entry_stored::<C>(j).0 == x {
                c = add_counts(c, self.entry_stored::<C>(j).1);
                j += 1;
            }
        }
        (x, c)
    }

    /// Entry `i` as it reads (in a mended table, in its place), as k-mer
    /// bits and count.
    fn entry_stored<C: Code>(&self, i: u64) -> (C, u16) {
        assert!(i < self.len(), "entry {i} out of range");
        let part = self.starts.partition_point(|&s| s <= i) - 1;
        let prefix = self.index.get().partition_point(|&c| c <= i) as u64;
        let (s, c) = self.suffix_at::<C>(part, i - self.starts[part]);
        (self.assemble(prefix, s), c)
    }

    /// [`entry_stored`](Self::entry_stored) read from the part file with
    /// `pread` (or from the mapping where the read fails), for streams,
    /// which keep off the mappings ([`Stream`]).
    fn pread_entry<C: Code>(&self, i: u64) -> (C, u16) {
        use std::os::unix::fs::FileExt;
        let (hb, eb) = (self.hbyte, self.ebyte);
        let part = self.part_of(i);
        let off = PART_HEADER + (i - self.starts[part]) as usize * eb;
        // (an entry is at most 16 k-mer bytes and a count)
        let mut b = [0u8; 18];
        let e = &mut b[..eb];
        if self.files[part].read_exact_at(e, off as u64).is_err() {
            e.copy_from_slice(&self.parts[part][off..off + eb]);
        }
        self.patch(i, e);
        let mut s = C::default();
        for &x in &e[..hb] {
            s = (s << 8) | C::from_u64(x as u64);
        }
        (self.assemble(self.prefix_at(i) as u64, s), u16::from_le_bytes([e[hb], e[hb + 1]]))
    }

    /// A k-mer's index prefix and the bits of it below that, as its entry
    /// holds them.
    #[inline]
    fn split<C: Code>(&self, kmer: C) -> (usize, C) {
        let left = kmer << self.pad();
        let shift = 8 * self.hbyte as u32;
        let prefix = if shift >= C::BITS { 0 } else { (left >> shift).index() };
        let suffix = if shift == 0 { C::default() } else { left & (!C::default() >> (C::BITS - shift)) };
        (prefix, suffix)
    }

    /// Index of the first entry `>= kmer` (bits of a canonical k-mer).
    pub(crate) fn lower_bound<C: Code>(&self, kmer: C) -> u64 {
        let (prefix, suffix) = self.split(kmer);
        let lo = if prefix == 0 {
            0
        } else {
            self.index.get()[prefix - 1]
        };
        let hi = self.index.get()[prefix];
        if lo == hi || suffix == C::default() {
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

    /// Appends the k-mers of entries `from..to` (codes, counts) to `ks` and
    /// `cs`. A k-mer split over neighbouring entries ([`FastkTable::open`])
    /// is one, with the count of all its entries, among the k-mers of the
    /// range holding its first entry.
    pub(crate) fn decode_into<C: Code>(&self, from: u64, to: u64, ks: &mut Vec<C>, cs: &mut Vec<u16>) {
        let to = to.min(self.len());
        let base = ks.len();
        self.decode_stored_into(from, to, ks, cs);
        if !self.merges || base == ks.len() {
            return;
        }
        // the entries going on with a k-mer of the range before
        if from > 0 {
            let x = self.entry_stored::<C>(from - 1).0;
            let n = ks[base..].iter().take_while(|&&k| k == x).count();
            if n > 0 {
                ks.drain(base..base + n);
                cs.drain(base..base + n);
            }
        }
        merge_runs(base, ks, cs, None);
        // the last k-mer's entries after the range
        if ks.len() > base {
            let (x, c) = (ks[ks.len() - 1], cs.last_mut().unwrap());
            let mut j = to;
            while j < self.len() && self.entry_stored::<C>(j).0 == x {
                *c = add_counts(*c, self.entry_stored::<C>(j).1);
                j += 1;
            }
        }
    }

    /// Appends entries `from..to` (k-mer codes, counts) to `ks` and `cs`,
    /// one for each entry, as they read (in a mended table, in their places).
    pub(crate) fn decode_stored_into<C: Code>(&self, from: u64, to: u64, ks: &mut Vec<C>, cs: &mut Vec<u16>) {
        let to = to.min(self.len());
        let mut i = from;
        let mut prefix = self.index.get().partition_point(|&c| c <= i);
        while i < to {
            let (part, a, b, end) = self.span(i, to);
            let map = &self.parts[part];
            // with the bytes after the range, if any, the decoder can load
            // a whole code at a time up to the last entry
            self.decode_entries(&map[a..map.len().min(b + C::BYTES)], (end - i) as usize, i, &mut prefix, ks, cs);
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
    /// of one prefix, each with one load of a whole code where `bytes`
    /// holds that many bytes from its start.
    #[inline]
    fn decode_entries<C: Code>(&self, bytes: &[u8], n: usize, mut i: u64, prefix: &mut usize, ks: &mut Vec<C>, cs: &mut Vec<u16>) {
        let index = self.index.get();
        let (hb, eb, pad) = (self.hbyte, self.ebyte, self.pad());
        let shift = 8 * hb as u32; // hb < C::BYTES
        let fast = if bytes.len() >= C::BYTES { ((bytes.len() - C::BYTES) / eb + 1).min(n) } else { 0 };
        ks.reserve(n);
        cs.reserve(n);
        let mut e = 0;
        while e < n {
            while index[*prefix] <= i {
                *prefix += 1;
            }
            let run = (e as u64 + (index[*prefix] - i)).min(n as u64) as usize;
            let high = C::from_u64(*prefix as u64) << shift;
            let f = run.min(fast).max(e);
            let mut o = e * eb;
            while o < f * eb {
                // SAFETY: entry o / eb < fast, so C::BYTES bytes from o are
                // in `bytes`
                let w = unsafe { C::load_be(bytes.as_ptr().add(o)) };
                ks.push((high | shr_or_zero(w, C::BITS - shift)) >> pad);
                cs.push(u16::from_le_bytes([bytes[o + hb], bytes[o + hb + 1]]));
                o += eb;
            }
            while o < run * eb {
                let mut s = C::default();
                for &b in &bytes[o..o + hb] {
                    s = (s << 8) | C::from_u64(b as u64);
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
    /// stored per entry is 1 byte to a whole `C`: the k-mers whose codes
    /// agree above these bits are entries
    /// [`prefix_entries`](Self::prefix_entries)`(code >> bits)`, and
    /// [`search_keys`](Self::search_keys) finds one among them.
    pub(crate) fn prefix_shift<C: Code>(&self) -> Option<u32> {
        let g = (2 * self.k).checked_sub(8 * self.ibyte)?;
        (1..=C::BYTES).contains(&self.hbyte).then_some(g as u32)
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
        // page-aligned start at most); mincore only reports on them. (Its
        // vector is of u8 on Linux, i8 on macOS.)
        if unsafe { libc::mincore(first as *mut libc::c_void, end - first, vec.as_mut_ptr().cast()) } != 0 {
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
    /// entries of its index prefix (sorted), followed by [`TAIL`] more
    /// readable bytes; 0 if absent. Needs [`prefix_shift`](Self::prefix_shift).
    #[cfg(test)]
    pub(crate) fn search_raw<C: Code>(&self, raw: &[u8], x: C) -> u16 {
        self.search_raw_many(raw, [x])[0]
    }

    /// [`search_raw`](Self::search_raw) for `L` k-mers of the same index
    /// prefix at once: their binary searches take the same steps, so they
    /// run in lockstep and their loads overlap (a search is a chain of
    /// dependent loads).
    #[cfg(test)]
    pub(crate) fn search_raw_many<C: Code, const L: usize>(&self, raw: &[u8], xs: [C; L]) -> [u16; L] {
        let rsh = C::BITS - 8 * self.hbyte as u32;
        let pad = self.pad();
        self.search_keys(raw, xs.map(|x| (x << pad) & (!C::default() >> rsh)))
    }

    /// The search key of a k-mer whose code's bits below its index prefix
    /// ([`prefix_shift`](Self::prefix_shift)) are `x`: those bits as its
    /// entry stores them, for [`search_keys`](Self::search_keys). `K` is
    /// `u64` where the stored bits fit one ([`keys_fit_u64`](Self::keys_fit_u64)),
    /// else the code's type.
    #[inline(always)]
    pub(crate) fn key<K: Code>(&self, x: K) -> K {
        x << self.pad()
    }

    /// Whether the k-mer bytes an entry stores fit a `u64` (k <= 44 in a
    /// big table): its search keys may then be `u64`s whatever the code.
    pub(crate) fn keys_fit_u64(&self) -> bool {
        self.hbyte <= 8
    }

    /// The counts of `L` k-mers of one index prefix, given as their
    /// [`key`](Self::key)s, among `raw`, the bytes of the prefix's entries
    /// (sorted), followed by [`TAIL`] more readable bytes; 0 if absent.
    /// `K` holds at least the bytes an entry stores of a k-mer. The
    /// binary searches take the same steps, so they run in lockstep and
    /// their loads overlap (a search is a chain of dependent loads).
    #[cfg(test)]
    pub(crate) fn search_keys<K: Code, const L: usize>(&self, raw: &[u8], s: [K; L]) -> [u16; L] {
        self.search_keys_n(raw, (raw.len() - TAIL) / self.ebyte, s)
    }

    /// [`search_keys`](Self::search_keys) given the number of entries,
    /// `n` (`raw` holds at least `n` and the [`TAIL`] bytes past them).
    #[inline]
    pub(crate) fn search_keys_n<K: Code, const L: usize>(&self, raw: &[u8], n: usize, s: [K; L]) -> [u16; L] {
        let (hb, eb) = (self.hbyte, self.ebyte);
        assert!(hb <= K::BYTES && n * eb + TAIL <= raw.len());
        if n == 0 {
            return [0; L];
        }
        let rsh = K::BITS - 8 * hb as u32;
        // SAFETY: entry i < n starts at i * eb, and K::BYTES bytes from
        // there are inside `raw` (the TAIL bytes past the entries).
        let sfx = |i: usize| unsafe { K::load_be(raw.as_ptr().add(i * eb)) >> rsh };
        let at = if hb <= 8 {
            lower_bounds(n, sfx, s)
        } else {
            // keys of more than 8 bytes (u128s): the bounds of their first
            // 8 bytes, as u64s (LLVM branches on u128 comparisons whatever
            // the hint in lower_bounds: 2.3x the time a search, 2026-12),
            // then on past the entries that share those bytes but are
            // smaller (rare)
            // SAFETY: as for sfx (an entry has more than 8 bytes)
            let top = |i: usize| unsafe { <u64 as Code>::load_be(raw.as_ptr().add(i * eb)) };
            let mut at = lower_bounds(n, top, s.map(|x| x.digit(8 * hb as u32 - 64)));
            for (a, &x) in at.iter_mut().zip(&s) {
                if *a < n && sfx(*a) < x {
                    let (mut lo, mut hi) = (*a + 1, n);
                    while lo < hi {
                        let m = (lo + hi) / 2;
                        if sfx(m) < x {
                            lo = m + 1;
                        } else {
                            hi = m;
                        }
                    }
                    *a = lo;
                }
            }
            at
        };
        let mut out = [0u16; L];
        let count = |i: usize| u16::from_le_bytes([raw[i * eb + hb], raw[i * eb + hb + 1]]);
        for l in 0..L {
            let mut i = at[l];
            if i < n && sfx(i) == s[l] {
                out[l] = count(i);
                // a k-mer split over entries ([`FastkTable::open`])
                while self.merges && i + 1 < n && sfx(i + 1) == s[l] {
                    i += 1;
                    out[l] = add_counts(out[l], count(i));
                }
            }
        }
        out
    }

    /// Decodes entries `from..from + n` from `raw` (their bytes, then
    /// [`TAIL`] more readable bytes), appending their k-mers' codes and
    /// counts (a k-mer split over entries as one, [`FastkTable::open`]:
    /// the entries are of whole k-mers, as those of index prefixes or
    /// between [`lower_bound`](Self::lower_bound)s are). Needs
    /// [`prefix_shift`](Self::prefix_shift).
    pub(crate) fn decode_raw<C: Code>(&self, from: u64, raw: &[u8], ks: &mut Vec<C>, cs: &mut Vec<u16>) {
        let (hb, eb, pad) = (self.hbyte, self.ebyte, self.pad());
        let n = (raw.len() - TAIL) / eb;
        let to = from + n as u64;
        let rsh = C::BITS - 8 * hb as u32;
        let shift = 8 * hb as u32;
        let base = ks.len();
        ks.reserve(n);
        cs.reserve(n);
        let mut i = from;
        let mut p = self.index.get().partition_point(|&c| c <= from);
        while i < to {
            let end = self.index.get()[p].min(to);
            let high = if shift >= C::BITS { C::default() } else { C::from_u64(p as u64) << shift };
            for e in (i - from) as usize..(end - from) as usize {
                // SAFETY: as in search_keys.
                let s = unsafe { C::load_be(raw.as_ptr().add(e * eb)) >> rsh };
                ks.push((high | s) >> pad);
                cs.push(u16::from_le_bytes([raw[e * eb + hb], raw[e * eb + hb + 1]]));
            }
            i = end;
            p += 1;
        }
        if self.merges {
            merge_runs(base, ks, cs, None);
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
                self.drop_pages(part, a, b);
            }
            i = end;
        }
    }

    /// `madvise(MADV_DONTNEED)` of the pages `a..b` (addresses) of part
    /// `part`, but those holding mended entries: in the part's private
    /// mapping, they would go back to the file's bytes.
    fn drop_pages(&self, part: usize, mut a: usize, b: usize) {
        const PAGE: usize = 4096;
        let advise = |a: usize, b: usize| {
            if b > a {
                // SAFETY: whole pages inside this read-only file mapping;
                // they are re-read from the file if touched again (none
                // written in a private mapping: those are left alone)
                unsafe { libc::madvise(a as *mut libc::c_void, b - a, libc::MADV_DONTNEED) };
            }
        };
        let p0 = self.parts[part].as_ptr() as usize + PART_HEADER;
        for m in self.mends.iter().filter(|m| self.part_of(m.at) == part) {
            let at = p0 + (m.at - self.starts[part]) as usize * self.ebyte;
            let (ma, mb) = (at & !(PAGE - 1), (at + m.bytes.len()).next_multiple_of(PAGE));
            if mb > a && ma < b {
                advise(a, ma);
                a = mb;
            }
        }
        advise(a, b);
    }

    /// Count of a k-mer given as its 2-bit code; 0 if it is not in the table.
    #[inline]
    pub(crate) fn count_bits<C: Code>(&self, kmer: C) -> u16 {
        let (prefix, suffix) = self.split(kmer);
        let lo = if prefix == 0 {
            0
        } else {
            self.index.get()[prefix - 1]
        };
        let hi = self.index.get()[prefix];
        if lo == hi {
            return 0;
        }
        match self.search(lo, hi, suffix) {
            (mut i, Some((s, mut c))) if s == suffix => {
                // a k-mer split over entries ([`FastkTable::open`])
                while self.merges && i + 1 < hi {
                    let (t, d) = self.suffix_global::<C>(i + 1);
                    if t != suffix {
                        break;
                    }
                    c = add_counts(c, d);
                    i += 1;
                }
                c
            }
            _ => 0,
        }
    }

    /// Count of `kmer` (the 2-bit code of a canonical k-mer), if present.
    pub(crate) fn get<C: Code>(&self, kmer: C) -> Option<u16> {
        let i = self.lower_bound(kmer);
        if i < self.len() {
            let (x, c) = self.entry::<C>(i);
            if x == kmer {
                return Some(c);
            }
        }
        None
    }

    /// The k-mers of entries `from..to` in order, as `(bits, count)`: a
    /// k-mer split over neighbouring entries ([`FastkTable::open`]) is one,
    /// with the count of all its entries, in the range holding its first.
    pub(crate) fn range<C: Code>(&self, from: u64, to: u64) -> impl Iterator<Item = (C, u16)> + '_ {
        let n = self.len();
        let to = to.min(n);
        let from = from.min(to);
        let mut prefix = self.index.get().partition_point(|&c| c <= from) as u64;
        let mut part = self.starts.partition_point(|&s| s <= from).saturating_sub(1);
        // entry i, from `from` on in order
        let mut at = move |i: u64| -> (C, u16) {
            while self.index.get()[prefix as usize] <= i {
                prefix += 1;
            }
            while self.starts[part + 1] <= i {
                part += 1;
            }
            let (s, c) = self.suffix_at::<C>(part, i - self.starts[part]);
            (self.assemble(prefix, s), c)
        };
        let mut i = from;
        // the next entry, read ahead
        let mut next = (i < to).then(|| at(i));
        if self.merges && from > 0 && from < to {
            // the entries going on with a k-mer of the range before
            let x = self.entry_stored::<C>(from - 1).0;
            while next.is_some_and(|(y, _)| y == x) {
                i += 1;
                next = (i < n).then(|| at(i));
            }
        }
        std::iter::from_fn(move || {
            if i >= to {
                return None;
            }
            let (x, mut c) = next?;
            i += 1;
            next = (i < n).then(|| at(i));
            while self.merges && next.is_some_and(|(y, _)| y == x) {
                c = add_counts(c, next.unwrap().1);
                i += 1;
                next = (i < n).then(|| at(i));
            }
            Some((x, c))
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
            t.patch(i, d);
            at += len;
            i = end;
        }
    }
}

/// A table's k-mers from entry `idx` up to entry `end` in order, decoded a
/// block at a time: the reader for merges. A k-mer split over neighbouring
/// entries ([`FastkTable::open`]) is one, with the count of all its
/// entries, in the range holding its first (so the stream may read past
/// `end` for the rest of its last k-mer, and skips the entries of one the
/// range before holds). Blocks are read from the part files with `pread`
/// into a buffer of the stream's own, as FastK's streams read them: unlike
/// reading through the mappings, that takes no page faults, leaves no
/// table pages in the process (so its resident memory does not grow with
/// the tables) and needs no `madvise` to drop them, whose TLB shootdowns
/// stall every thread of the process.
pub(crate) struct Stream<'a, C> {
    tab: &'a FastkTable,
    ks: Vec<C>,
    cs: Vec<u16>,
    /// The entries each k-mer of `ks` stands for, where one is split over
    /// several (else empty: one each).
    lens: Vec<u32>,
    pos: usize,
    /// Index of the head k-mer's (first) entry; past the range's end once
    /// all are read (and further past where the last k-mer goes on).
    pub idx: u64,
    end: u64,
    block: u64,
    /// Prefix of the next entry to decode, or less.
    prefix: usize,
    /// Read buffer: a block's bytes, the entry after them and [`TAIL`]
    /// more (empty: read the mappings).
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

impl<'a, C: Code> Stream<'a, C> {
    const BLOCK: u64 = 1 << 14;

    pub fn new(tab: &'a FastkTable, from: u64, to: u64) -> Stream<'a, C> {
        Stream::with_block(tab, from, to, Self::BLOCK)
    }

    /// As `new`, decoding `block` entries at a time (smaller blocks for
    /// merges of many tables keep the buffers in cache).
    pub fn with_block(tab: &'a FastkTable, from: u64, to: u64, block: u64) -> Stream<'a, C> {
        let mut c = Stream {
            tab,
            ks: Vec::new(),
            cs: Vec::new(),
            lens: Vec::new(),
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
    pub fn own_files(mut self) -> Stream<'a, C> {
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
        // a read is at most a block and the entry after, or the whole range
        // if less
        let need = (self.block.min(to - self.idx) + 1) as usize * t.ebyte + TAIL;
        if self.idx < to && !stream_mapped() && self.buf.len() < need {
            self.buf = vec![0u8; need];
        }
        // the entries going on with a k-mer of the range before
        let before = (t.merges && self.idx > 0 && self.idx < to).then(|| t.pread_entry::<C>(self.idx - 1).0);
        self.refill();
        if before.is_some_and(|x| self.ks.first() == Some(&x)) {
            self.step();
        }
    }

    fn refill(&mut self) {
        self.ks.clear();
        self.cs.clear();
        self.lens.clear();
        self.pos = 0;
        let t = self.tab;
        if self.idx >= self.end {
            return;
        }
        let to = (self.idx + self.block).min(self.end);
        // and the entry after, to see whether the last k-mer goes on
        let look = if t.merges && to < t.len() { to + 1 } else { to };
        let mut i = self.idx;
        while i < look {
            let (part, a, b, end) = t.span(i, look);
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
                t.patch(i, &mut self.buf[..b - a]);
                // the TAIL bytes after the block's may be stale: the
                // decoder only shifts them out
                t.decode_entries(&self.buf[..b - a + TAIL], n, i, &mut self.prefix, &mut self.ks, &mut self.cs);
            } else {
                let map = &t.parts[part];
                t.decode_entries(&map[a..map.len().min(b + TAIL)], n, i, &mut self.prefix, &mut self.ks, &mut self.cs);
                t.release(i, end);
            }
            i = end;
        }
        if !t.merges {
            return;
        }
        let after = (look > to).then(|| (self.ks.pop().unwrap(), self.cs.pop().unwrap()));
        merge_runs(0, &mut self.ks, &mut self.cs, Some(&mut self.lens));
        if let Some((y, d)) = after
            && self.ks.last() == Some(&y)
        {
            // the last k-mer goes on past the block
            let last = self.ks.len() - 1;
            self.cs[last] = add_counts(self.cs[last], d);
            let mut j = look;
            while j < t.len() {
                let (z, e) = t.pread_entry::<C>(j);
                if z != y {
                    break;
                }
                self.cs[last] = add_counts(self.cs[last], e);
                j += 1;
            }
            if self.lens.is_empty() {
                self.lens.resize(self.ks.len(), 1);
            }
            self.lens[last] += (j - to) as u32;
        }
    }

    /// Whether k-mers remain.
    #[inline]
    pub fn live(&self) -> bool {
        self.idx < self.end
    }

    /// The head k-mer (code, count); only while `live`.
    #[inline]
    pub fn head(&self) -> (C, u16) {
        (self.ks[self.pos], self.cs[self.pos])
    }

    #[inline]
    pub fn advance(&mut self) {
        self.step();
    }

    #[inline]
    fn step(&mut self) {
        self.idx += if self.lens.is_empty() { 1 } else { self.lens[self.pos] as u64 };
        self.pos += 1;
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
pub(crate) struct Piece<'a, C> {
    pub base: C,
    pub keys: Keys<'a>,
    pub counts: &'a [u16],
}

/// A piece's k-mers (or their bits below `base`), in any word size.
#[derive(Clone, Copy)]
pub(crate) enum Keys<'a> {
    U32(&'a [u32]),
    U64(&'a [u64]),
    U128(&'a [u128]),
}

impl<'a, C: Code> Piece<'a, C> {
    fn len(&self) -> usize {
        self.counts.len()
    }
    #[inline]
    fn kmer(&self, i: usize) -> C {
        self.base
            | match self.keys {
                Keys::U32(ks) => C::of_word(ks[i]),
                Keys::U64(ks) => C::of_word(ks[i]),
                Keys::U128(ks) => C::of_word(ks[i]),
            }
    }
    fn slice(&self, a: usize, b: usize) -> Piece<'a, C> {
        let keys = match self.keys {
            Keys::U32(ks) => Keys::U32(&ks[a..b]),
            Keys::U64(ks) => Keys::U64(&ks[a..b]),
            Keys::U128(ks) => Keys::U128(&ks[a..b]),
        };
        Piece {
            base: self.base,
            keys,
            counts: &self.counts[a..b],
        }
    }
    /// First index whose k-mer is `>= x`.
    fn lower_bound(&self, x: C) -> usize {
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
fn encode_piece<C: Code>(p: &Piece<C>, keep: u16, pad: u32, hbyte: usize, out: &mut Vec<u8>) {
    fn go<C: Code, W: Word>(ks: &[W], cs: &[u16], base: C, keep: u16, pad: u32, hbyte: usize, out: &mut Vec<u8>) {
        let eb = hbyte + 2;
        out.clear();
        out.reserve(ks.len() * eb + C::BYTES);
        let sh = C::BITS - 8 * hbyte as u32;
        // SAFETY: at most ks.len() entries of eb bytes are written, each by
        // a store of a whole code that may run up to C::BYTES bytes past
        // it: within the reserved ks.len() * eb + C::BYTES.
        unsafe {
            let p0 = out.as_mut_ptr();
            let mut p = p0;
            for (&w, &c) in ks.iter().zip(cs) {
                let v = ((base | C::of_word(w)) << pad) << sh;
                v.store_be(p);
                (p.add(hbyte) as *mut [u8; 2]).write_unaligned(c.to_le_bytes());
                p = p.add(if c >= keep { eb } else { 0 });
            }
            out.set_len(p.offset_from(p0) as usize);
        }
    }
    match p.keys {
        Keys::U32(ks) => go(ks, p.counts, p.base, keep, pad, hbyte, out),
        Keys::U64(ks) => go(ks, p.counts, p.base, keep, pad, hbyte, out),
        Keys::U128(ks) => go(ks, p.counts, p.base, keep, pad, hbyte, out),
    }
}

/// Writes a sorted, distinct k-mer table in FastK's layout: stub at
/// `<prefix>.ktab`, `parts` hidden parts. The table is given as consecutive
/// sorted pieces. Only k-mers with count `>= min_count` are written;
/// `min_count` is recorded in the stub. Encodes and writes in parallel on
/// the current rayon pool; the stub is written last.
pub(crate) fn write_ktab<C: Code>(
    prefix: &Path,
    k: usize,
    pieces: &[Piece<C>],
    min_count: u16,
    parts: usize,
) -> Result<()> {
    use std::os::unix::fs::FileExt;
    let parts = parts.max(1);
    let mut ph = crate::scatter::Phases::new();
    let kbyte = kmer_bytes(k);
    let fb_shift = 2 * k as u32 - 8;
    let keep = min_count;

    // Sub-pieces of at most PIECE entries, each within one first byte (so
    // within one part); then work units of consecutive sub-pieces of one
    // first byte, of about PIECE entries (one write each).
    const PIECE: usize = 1 << 18;
    let mut subs: Vec<Piece<C>> = Vec::new();
    for p in pieces {
        let mut a = 0;
        while a < p.len() {
            let fb = (p.kmer(a) >> fb_shift).index();
            let next = if fb >= 255 {
                p.len()
            } else {
                p.lower_bound(C::from_u64(fb as u64 + 1) << fb_shift)
            };
            let b = next.min(a + PIECE);
            subs.push(p.slice(a, b));
            a = b;
        }
    }
    let fbyte = |u: &Piece<C>| (u.kmer(0) >> fb_shift).index();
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
    // parts split at first bytes by every k-mer, kept or not: FastK picks
    // the split before the cutoff
    let mut bins = [0u64; 256];
    for r in &units {
        bins[fbyte(&subs[r.start])] += subs[r.clone()].iter().map(|u| u.len() as u64).sum::<u64>();
    }
    let total: u64 = kept.iter().sum();
    let ibyte = index_bytes(total, k);
    let hbyte = kbyte - ibyte;
    let ebyte = hbyte + 2;
    let pad = (8 * kbyte - 2 * k) as u32;
    let ix_shift = 2 * k as u32 - 8 * ibyte as u32;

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
                    let x = (u.kmer(i) >> ix_shift).index();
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

/// Entries encoded by [`Encoder::put`], with their prefix runs.
pub(crate) type Chunk = (Vec<u8>, Vec<Run>);

/// K-mers given to [`Encoder::put`] with one prefix: (prefix, kept, all).
pub(crate) type Run = (u32, u64, u64);

/// Encodes a [`KtabStream`]'s entries; copied to every thread that encodes.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Encoder {
    k: u32,
    keep: u16,
    pad: u32,
    ibyte: usize,
    hbyte: usize,
    /// Bits of the prefixes entries are counted by (the widest index FastK
    /// gives a table of this k).
    fbits: u32,
}

impl Encoder {
    fn new(k: usize, keep: u16, ibyte: usize) -> Encoder {
        let kbyte = kmer_bytes(k);
        Encoder {
            k: k as u32,
            keep,
            pad: (8 * kbyte - 2 * k) as u32,
            ibyte,
            hbyte: kbyte - ibyte,
            fbits: 8 * index_bytes(u64::MAX, k) as u32,
        }
    }

    /// Bytes per entry.
    pub(crate) fn entry_bytes(&self) -> usize {
        self.hbyte + 2
    }

    /// Appends the entry of k-mer `x` with count `c` to `out` if `c` is
    /// kept, counting it in `runs` (prefix, kept, all), in order.
    #[inline]
    pub(crate) fn put<C: Code>(&self, x: C, c: u16, out: &mut Vec<u8>, runs: &mut Vec<Run>) {
        let p = (x >> (2 * self.k - self.fbits)).index() as u32;
        let kept = (c >= self.keep) as u64;
        match runs.last_mut() {
            Some((q, n, a)) if *q == p => {
                *n += kept;
                *a += 1;
            }
            _ => runs.push((p, kept, 1)),
        }
        if kept == 1 {
            let v = (x << self.pad) << (C::BITS - 8 * self.hbyte as u32);
            let mut b = [0u8; 16];
            // SAFETY: b holds 16 bytes, at least C::BYTES
            unsafe { v.store_be(b.as_mut_ptr()) };
            out.extend_from_slice(&b[..self.hbyte]);
            out.extend_from_slice(&c.to_le_bytes());
        }
    }
}

impl Encoder {
    /// Appends the entries of the sorted k-mers `ks` (counts `cs`) that are
    /// kept to `out`, counting them in `runs`, as [`Encoder::put`] does one
    /// at a time.
    pub(crate) fn encode<C: Code>(&self, ks: &[C], cs: &[u16], out: &mut Vec<u8>, runs: &mut Vec<Run>) {
        let sh = 2 * self.k - self.fbits;
        let (mut i, mut kept) = (0usize, 0usize);
        while i < ks.len() {
            let p = ks[i] >> sh;
            let (mut j, mut n) = (i, 0u64);
            while j < ks.len() && ks[j] >> sh == p {
                n += (cs[j] >= self.keep) as u64;
                j += 1;
            }
            runs.push((p.index() as u32, n, (j - i) as u64));
            kept += n as usize;
            i = j;
        }
        let eb = self.hbyte + 2;
        out.reserve(kept * eb + 2 * C::BYTES);
        let sh = C::BITS - 8 * self.hbyte as u32;
        // SAFETY: each entry is written at the end of the entries kept so
        // far, at most kept * eb bytes past the old length, by a store of a
        // whole code and a 2-byte one less than C::BYTES bytes on: within
        // 2 * C::BYTES bytes of there, inside the reserve.
        unsafe {
            let p0 = out.as_mut_ptr().add(out.len());
            let mut p = p0;
            for (&x, &c) in ks.iter().zip(cs) {
                let v = (x << self.pad) << sh;
                v.store_be(p);
                (p.add(self.hbyte) as *mut [u8; 2]).write_unaligned(c.to_le_bytes());
                p = p.add(if c >= self.keep { eb } else { 0 });
            }
            out.set_len(out.len() + p.offset_from(p0) as usize);
        }
    }
}

/// A FastK table written as its k-mers come, in order, so that it is never
/// held whole (a count's last merge): the entries are encoded by the
/// threads that merge ([`Encoder::encode`]) and written after those so far
/// ([`KtabStream::append`]), all to the first part; [`KtabStream::finish`]
/// moves the later parts' entries to their files and writes the stub last.
/// The entry size depends on the index width, which FastK picks from the
/// number of entries, known only at the end: it is guessed at the start,
/// and the entries are rewritten in the rare case the guess was wrong, so
/// the table is the one [`write_ktab`] writes, byte for byte.
pub(crate) struct KtabStream {
    k: usize,
    stub: PathBuf,
    hidden: Vec<PathBuf>,
    /// The parts being written: the first only, or all of them once split
    /// ([`KtabStream::split_now`]).
    files: Vec<File>,
    /// Entries written to each of `files`.
    fill: Vec<u64>,
    /// Each first byte's part and the k-mers the split was by, once split.
    early: Option<Box<Early>>,
    enc: Encoder,
    /// Entries written.
    n: u64,
    /// Entries per prefix of `enc.fbits` bits.
    fine: Vec<u64>,
    /// K-mers given, kept or not, per first byte (which parts split by).
    firsts: [u64; 256],
}

/// A [`KtabStream`] split into parts before its entries came.
struct Early {
    part_of: [u32; 256],
    firsts: [u64; 256],
}

impl KtabStream {
    /// Starts the table `<prefix>.ktab` (removing the old stub) of the
    /// k-mers seen at least `min_count` times, in `parts` parts, guessing
    /// it will hold `guess` of them.
    pub(crate) fn create(prefix: &Path, k: usize, min_count: u16, parts: usize, guess: u64) -> Result<KtabStream> {
        let (stub, hidden) = ktab_paths(prefix, parts.max(1));
        begin_output(&stub)?;
        remove_stale_parts(prefix, "ktab", hidden.len());
        let file = open_rw(&hidden[0])?;
        let enc = Encoder::new(k, min_count.max(1), index_bytes(guess, k));
        let fine = vec![0u64; 1 << enc.fbits];
        Ok(KtabStream { k, stub, hidden, files: vec![file], fill: vec![0], early: None, enc, n: 0, fine, firsts: [0; 256] })
    }

    /// Splits the table into its parts now, before any entry comes, from
    /// the k-mers yet to come (kept or not) by first byte, which with those
    /// given before are all it is split by: each entry then goes straight
    /// to its part, and [`KtabStream::finish`] has none to copy (and checks
    /// the k-mers that came were those).
    pub(crate) fn split_now(&mut self, coming: &[u64; 256]) -> Result<()> {
        let parts = self.hidden.len();
        if parts == 1 || self.n > 0 || self.early.is_some() {
            return Ok(());
        }
        let mut firsts = self.firsts;
        for (t, &x) in firsts.iter_mut().zip(coming) {
            *t += x;
        }
        let mut part_of = [0u32; 256];
        for (j, &(a, b)) in split_first_bytes(&firsts, parts).iter().enumerate() {
            part_of[a..b].fill(j as u32);
        }
        for path in &self.hidden[1..] {
            self.files.push(open_rw(path)?);
        }
        self.fill = vec![0; parts];
        self.early = Some(Box::new(Early { part_of, firsts }));
        Ok(())
    }

    /// Notes k-mers given before [`KtabStream::append`] saw them (dropped
    /// under the least count), by first byte: parts are split by all.
    pub(crate) fn given_also(&mut self, firsts: &[u64; 256]) {
        for (t, &x) in self.firsts.iter_mut().zip(firsts) {
            *t += x;
        }
    }

    pub(crate) fn encoder(&self) -> Encoder {
        self.enc
    }

    /// Bytes of memory it holds until it is finished.
    pub(crate) fn bytes(&self) -> usize {
        self.fine.len() * std::mem::size_of::<u64>()
    }

    /// Writes `chunks` (entries from [`Encoder::encode`] or
    /// [`Encoder::put`], each with its prefix runs), in order, after the
    /// entries so far, on this thread (a count writes one window of buckets
    /// while the next is merged).
    pub(crate) fn append(&mut self, chunks: &[Chunk]) -> Result<()> {
        let eb = self.enc.entry_bytes();
        let sh = self.enc.fbits - 8;
        for (bytes, runs) in chunks {
            // each part's entries to its file (all to the first if not split)
            let (mut part, mut from, mut at) = (0usize, 0usize, 0usize);
            for &(p, c, a) in runs {
                self.fine[p as usize] += c;
                self.firsts[(p >> sh) as usize] += a;
                let q = self.early.as_ref().map_or(0, |e| e.part_of[(p >> sh) as usize] as usize);
                if q != part {
                    self.put(part, &bytes[from..at])?;
                    (part, from) = (q, at);
                }
                at += c as usize * eb;
            }
            debug_assert_eq!(at, bytes.len());
            self.put(part, &bytes[from..])?;
        }
        self.n = self.fill.iter().sum();
        Ok(())
    }

    /// Writes `bytes` (whole entries) after part `part`'s entries so far.
    fn put(&mut self, part: usize, bytes: &[u8]) -> Result<()> {
        use std::os::unix::fs::FileExt;
        if bytes.is_empty() {
            return Ok(());
        }
        let eb = self.enc.entry_bytes() as u64;
        self.files[part].write_all_at(bytes, PART_HEADER as u64 + self.fill[part] * eb).at(&self.hidden[part])?;
        self.fill[part] += bytes.len() as u64 / eb;
        Ok(())
    }

    /// Ends the table: rewrites the entries if the index width was guessed
    /// wrong, splits them into parts at first bytes as [`write_ktab`] does
    /// (by every k-mer given, kept or not, as FastK),
    /// and writes the parts' headers and then the stub. Returns the number
    /// of entries.
    pub(crate) fn finish(mut self) -> Result<u64> {
        use std::os::unix::fs::FileExt;
        let (k, total) = (self.k, self.n);
        let ibyte = index_bytes(total, k);
        if ibyte != self.enc.ibyte {
            self.reencode(ibyte)?;
        }
        let fbits = self.enc.fbits;
        let eb = self.enc.entry_bytes() as u64;
        let index: Vec<u64> = self
            .fine
            .chunks(1 << (fbits - 8 * ibyte as u32))
            .scan(0u64, |acc, c| {
                *acc += c.iter().sum::<u64>();
                Some(*acc)
            })
            .collect();
        let parts = self.hidden.len();
        if let Some(e) = &self.early {
            if e.firsts != self.firsts {
                return Err(Error::Invalid(format!(
                    "{}: its parts were split by k-mers other than those that came (a bug in mmkt)",
                    self.stub.display()
                )));
            }
            for j in 1..parts {
                self.files[j].write_all_at(&part_header(k, self.fill[j]), 0).at(&self.hidden[j])?;
            }
        } else if parts > 1 {
            let mut kept = [0u64; 256];
            for (b, c) in kept.iter_mut().zip(self.fine.chunks(1 << (fbits - 8))) {
                *b = c.iter().sum();
            }
            let split = split_first_bytes(&self.firsts, parts);
            let first = |x: usize| kept[..x.min(256)].iter().sum::<u64>();
            let fill: Vec<u64> = split.iter().map(|&(a, b)| first(b) - first(a)).collect();
            let from: Vec<u64> = split.iter().map(|&(a, _)| first(a)).collect();
            let src = &self.files[0];
            let hidden = &self.hidden;
            let fl = &fill;
            (1..parts).into_par_iter().try_for_each(|p| -> Result<()> {
                let dst = open_rw(&hidden[p])?;
                dst.write_all_at(&part_header(k, fl[p]), 0).at(&hidden[p])?;
                copy_at(src, &hidden[0], PART_HEADER as u64 + from[p] * eb, fl[p] * eb, &dst, &hidden[p], PART_HEADER as u64)
            })?;
            self.files[0].set_len(PART_HEADER as u64 + fill[0] * eb).at(&self.hidden[0])?;
            self.fill = fill;
        }
        self.files[0].write_all_at(&part_header(k, self.fill[0]), 0).at(&self.hidden[0])?;
        let mut head = Vec::with_capacity(16);
        for v in [k as i32, parts as i32, self.enc.keep as i32, ibyte as i32] {
            head.extend_from_slice(&v.to_le_bytes());
        }
        write_atomic_parts(&self.stub, &[&head, &u64s_le(&index)])?;
        Ok(total)
    }

    /// Rewrites the entries for an index of `ibyte` bytes: each k-mer is
    /// its prefix (from the prefix counts, in order) and its entry's bits.
    fn reencode(&mut self, ibyte: usize) -> Result<()> {
        with_code!(self.k, C => self.reencode_as::<C>(ibyte))
    }

    /// [`KtabStream::reencode`] with k-mers as `C`s.
    fn reencode_as<C: Code>(&mut self, ibyte: usize) -> Result<()> {
        use std::os::unix::fs::FileExt;
        let (old, new) = (self.enc, Encoder::new(self.k, self.enc.keep, ibyte));
        let (oeb, kbits) = (old.entry_bytes(), 8 * kmer_bytes(self.k) as u32);
        let low = kbits - old.fbits; // bits of a padded k-mer below its prefix
        // (the parts' entries in order: a prefix's run may go on into the next)
        let (mut p, mut left) = (0usize, 0u64);
        let (mut buf, mut bytes, mut runs) = (vec![0u8; oeb << 16], Vec::new(), Vec::new());
        for j in 0..self.files.len() {
            let path = self.hidden[j].clone();
            let name = path.file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
            let tmp = path.with_file_name(format!("{name}.re{}", std::process::id()));
            let out = open_rw(&tmp)?;
            let (mut i, mut w) = (0u64, PART_HEADER as u64);
            while i < self.fill[j] {
                let m = (self.fill[j] - i).min(1 << 16) as usize;
                self.files[j].read_exact_at(&mut buf[..m * oeb], PART_HEADER as u64 + i * oeb as u64).at(&path)?;
                bytes.clear();
                for e in buf[..m * oeb].chunks_exact(oeb) {
                    while left == 0 {
                        left = self.fine[p];
                        p += 1;
                    }
                    left -= 1;
                    let mut s = [0u8; 16];
                    s[C::BYTES - old.hbyte..C::BYTES].copy_from_slice(&e[..old.hbyte]);
                    // SAFETY: s holds 16 bytes, at least C::BYTES
                    let low_bits = unsafe { C::load_be(s.as_ptr()) } & !(!C::default() << low);
                    let x = ((C::from_u64((p - 1) as u64) << low) | low_bits) >> old.pad;
                    new.put(x, u16::from_le_bytes([e[old.hbyte], e[old.hbyte + 1]]), &mut bytes, &mut runs);
                }
                runs.clear();
                out.write_all_at(&bytes, w).at(&tmp)?;
                w += bytes.len() as u64;
                i += m as u64;
            }
            // the open file is the part from here on, under its name
            std::fs::rename(&tmp, &path).at(&path)?;
            self.files[j] = out;
        }
        self.enc = new;
        Ok(())
    }
}

/// Writes the entries of `src` (a table of every k-mer) seen at least
/// `min_count` times as the table `<prefix>.ktab` in `parts` parts, the
/// table a count with that cutoff writes, byte for byte (its parts split
/// by every k-mer of `src`, as FastK's are). `kept`: how many entries are
/// kept, if known (it sets the entry size; a wrong guess costs a rewrite).
pub(crate) fn write_kept(src: &FastkTable, prefix: &Path, min_count: u16, parts: usize, kept: u64) -> Result<u64> {
    with_code!(src.k(), C => write_kept_as::<C>(src, prefix, min_count, parts, kept))
}

fn write_kept_as<C: Code>(src: &FastkTable, prefix: &Path, min_count: u16, parts: usize, kept: u64) -> Result<u64> {
    let mut out = KtabStream::create(prefix, src.k(), min_count, parts, kept)?;
    let enc = out.encoder();
    const BLOCK: u64 = 1 << 20;
    let blocks: Vec<u64> = (0..src.len().div_ceil(BLOCK)).collect();
    // a few blocks decoded and encoded in parallel, then written in order
    for group in blocks.chunks(4 * rayon::current_num_threads().max(1)) {
        let chunks: Vec<Chunk> = group
            .par_iter()
            .map(|&b| {
                let (from, to) = (b * BLOCK, ((b + 1) * BLOCK).min(src.len()));
                let mut s = Stream::<C>::new(src, from, to);
                let (mut ks, mut cs) = (Vec::with_capacity((to - from) as usize), Vec::with_capacity((to - from) as usize));
                while s.live() {
                    let (x, c) = s.head();
                    ks.push(x);
                    cs.push(c);
                    s.advance();
                }
                let (mut bytes, mut runs) = (Vec::new(), Vec::new());
                enc.encode(&ks, &cs, &mut bytes, &mut runs);
                (bytes, runs)
            })
            .collect();
        out.append(&chunks)?;
    }
    out.finish()
}

/// The name of a one-part table in a temporary directory, whose files are
/// removed when it is dropped (if the run fails too).
pub(crate) struct TempTable {
    prefix: PathBuf,
}

impl TempTable {
    /// A name in `dir` no other table there has: its stub is made empty,
    /// to claim it.
    pub(crate) fn new(dir: &Path) -> Result<TempTable> {
        let pid = std::process::id();
        for i in 0..1000 {
            let prefix = dir.join(format!("mmkt-prof.{pid}.{i}"));
            let (stub, _) = ktab_paths(&prefix, 1);
            match std::fs::OpenOptions::new().write(true).create_new(true).open(&stub) {
                Ok(_) => return Ok(TempTable { prefix }),
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => continue,
                Err(e) => return Err(Error::io(&stub, e)),
            }
        }
        Err(Error::Invalid(format!("cannot make a table in {}: too many there already", dir.display())))
    }

    pub(crate) fn prefix(&self) -> &Path {
        &self.prefix
    }
}

impl Drop for TempTable {
    fn drop(&mut self) {
        let (stub, hidden) = ktab_paths(&self.prefix, 1);
        // (and the histogram and the side file of true counts, when the
        // table was counted there)
        let hist = super::fastk_path(&self.prefix, "hist");
        let over = crate::over::side_path(&self.prefix);
        for p in hidden.iter().chain([&stub, &hist, &over]) {
            let _ = std::fs::remove_file(p);
        }
    }
}

/// A part's header: `k`, then its `n` entries.
fn part_header(k: usize, n: u64) -> [u8; PART_HEADER] {
    let mut head = [0u8; PART_HEADER];
    head[..4].copy_from_slice(&(k as i32).to_le_bytes());
    head[4..].copy_from_slice(&(n as i64).to_le_bytes());
    head
}

/// Opens `path` to read and write, made empty.
fn open_rw(path: &Path) -> Result<File> {
    std::fs::OpenOptions::new().read(true).write(true).create(true).truncate(true).open(path).at(path)
}

/// Copies `len` bytes at `from` in `src` to `to` in `dst`.
fn copy_at(src: &File, sp: &Path, from: u64, len: u64, dst: &File, dp: &Path, to: u64) -> Result<()> {
    use std::os::unix::fs::FileExt;
    let mut buf = vec![0u8; (len as usize).min(8 << 20)];
    let mut done = 0u64;
    while done < len {
        let n = ((len - done) as usize).min(buf.len());
        src.read_exact_at(&mut buf[..n], from + done).at(sp)?;
        dst.write_all_at(&buf[..n], to + done).at(dp)?;
        done += n as u64;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::kmer::DECODE;

    fn read_all(prefix: &Path, parts: usize) -> Vec<Vec<u8>> {
        let (stub, hidden) = ktab_paths(prefix, parts);
        std::iter::once(stub).chain(hidden).map(|p| std::fs::read(p).unwrap()).collect()
    }

    fn test_dir(name: &str) -> PathBuf {
        let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join(format!("target/tmp/{name}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        dir
    }

    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            self.0 >> 11
        }
        /// A random code of `k` bases, as a `C`.
        fn code<C: Code>(&mut self, k: usize) -> C {
            let x = ((self.next() as u128) << 84) ^ ((self.next() as u128) << 40) ^ self.next() as u128;
            C::from_u128(x) & C::mask(k)
        }
    }

    /// Sorted distinct codes of length k and their counts (some clipped);
    /// every third shares all but its last 4 bases with the one before
    /// (long runs of one index prefix).
    fn table<C: Code>(k: usize, n: usize, r: &mut Lcg) -> (Vec<C>, Vec<u16>) {
        let mut ks: Vec<C> = (0..n).map(|_| r.code(k)).collect();
        for i in (1..ks.len()).step_by(3) {
            ks[i] = (ks[i - 1] & !C::from_u64(0xFF)) | (r.code::<C>(k) & C::from_u64(0xFF));
        }
        ks.sort_unstable();
        ks.dedup();
        let cs: Vec<u16> = ks.iter().map(|_| (r.next() % 6) as u16 + if r.next() % 1000 == 0 { 32760 } else { 1 }).collect();
        (ks, cs)
    }

    fn wide<C: Code>(ks: &[C]) -> Vec<u128> {
        ks.iter().map(|x| x.to_u128()).collect()
    }

    /// A table streamed in chunks, its index width guessed right or wrong
    /// either way, is the table write_ktab writes, byte for byte, from
    /// words of any width below bucket bases; and so is one cut down by
    /// write_kept.
    fn check_stream<C: Code>(dir: &Path, k: usize, n: usize, r: &mut Lcg) {
        let (ks, cs) = table::<C>(k, n, r);
        let all = wide(&ks);
        // as the counter holds them: buckets of the top 6 bits, k-mers as
        // their bits below
        let sh = 2 * k as u32 - 6;
        let lows: Vec<u128> = all.iter().map(|&x| x & !(u128::MAX << sh)).collect();
        let mut pieces = Vec::new();
        let mut a = 0;
        while a < ks.len() {
            let top = ks[a] >> sh;
            let b = a + ks[a..].iter().take_while(|&&x| x >> sh == top).count();
            pieces.push(Piece { base: top << sh, keys: Keys::U128(&lows[a..b]), counts: &cs[a..b] });
            a = b;
        }
        let whole = dir.join("whole");
        for (keep, parts) in [(1u16, 1usize), (2, 3), (1, 7)] {
            write_ktab(&whole, k, &pieces, keep, parts).unwrap();
            let want = read_all(&whole, parts);
            if k <= 32 {
                let narrow: Vec<u64> = all.iter().map(|&x| x as u64).collect();
                write_ktab(&whole, k, &[Piece { base: 0u64, keys: Keys::U64(&narrow), counts: &cs }], keep, parts).unwrap();
                assert!(read_all(&whole, parts) == want, "k={k} u64 words");
            }
            // (split at the end, or before any entry comes by every k-mer's
            // first byte)
            for (guess, early) in [0u64, ks.len() as u64, u64::MAX].into_iter().flat_map(|g| [(g, false), (g, k >= 4)]) {
                let tag = format!("k={k} n={} -t{keep} parts={parts} guess={guess} early={early}", ks.len());
                let streamed = dir.join("streamed");
                let mut s = KtabStream::create(&streamed, k, keep, parts, guess).unwrap();
                if early {
                    let mut coming = [0u64; 256];
                    for &x in &all {
                        coming[(x >> (2 * k - 8)) as usize] += 1;
                    }
                    s.split_now(&coming).unwrap();
                }
                let e = s.encoder();
                let mut chunks = Vec::new();
                for (i, (kc, cc)) in ks.chunks(977).zip(cs.chunks(977)).enumerate() {
                    let (mut bytes, mut runs) = (Vec::new(), Vec::new());
                    if i % 2 == 0 {
                        e.encode(kc, cc, &mut bytes, &mut runs);
                    } else {
                        for (&x, &c) in kc.iter().zip(cc) {
                            e.put(x, c, &mut bytes, &mut runs);
                        }
                    }
                    chunks.push((bytes, runs));
                    if chunks.len() == 5 {
                        s.append(&chunks).unwrap();
                        chunks.clear();
                    }
                }
                s.append(&chunks).unwrap();
                let kept = s.finish().unwrap();
                assert_eq!(kept as usize, cs.iter().filter(|&&c| c >= keep).count(), "{tag}");
                assert!(read_all(&streamed, parts) == want, "{tag}");
            }
            // the table of every k-mer cut to -t, as a count with -p does
            let every = dir.join("every");
            write_ktab(&every, k, &pieces, 1, 1).unwrap();
            let cut = dir.join("cut");
            write_kept(&FastkTable::open(&every).unwrap(), &cut, keep, parts, 0).unwrap();
            assert!(read_all(&cut, parts) == want, "k={k} write_kept -t{keep} parts={parts}");
        }
    }

    #[test]
    fn streams_tables_as_written_whole() {
        let dir = test_dir("ktab-stream");
        let mut r = Lcg(7);
        for (k, n) in [(5usize, 400usize), (9, 1000), (13, 300_000), (16, 0), (16, 1), (21, 5000), (31, 300_000), (32, 2000)] {
            check_stream::<u64>(&dir, k, n, &mut r);
        }
        for (k, n) in [(33usize, 3000usize), (39, 300_000), (40, 1), (40, 5000), (48, 0), (63, 2000), (64, 300_000)] {
            check_stream::<u128>(&dir, k, n, &mut r);
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// Damage to a part as FastK's Fastmerge does it to a table merged from
    /// 2 or 3 (FK-34): its first entry is one from further on, `Move(m)`
    /// moving entry m of the part there, `Split(m, a, b)` putting there a
    /// copy of it with count a and leaving b to the one in place. And
    /// damage Fastmerge does not do: `Swap(m)` swaps entries m and m + 1.
    enum Damage {
        Clean,
        Move(usize),
        Split(usize, u16, u16),
        Swap(usize),
    }

    /// Writes the table `sound` to `out` with each part damaged as `plan`
    /// says; gives the counts it should read with, one per entry of `sound`.
    fn damage(sound: &Path, out: &Path, plan: &[Damage]) -> Vec<u16> {
        let t = FastkTable::open_as_stored(sound).unwrap();
        let (parts, eb) = (t.parts.len(), t.ebyte);
        let files = read_all(sound, parts);
        let mut index: Vec<u64> = files[0][16..].chunks(8).map(|b| u64::from_le_bytes(b.try_into().unwrap())).collect();
        let mut want: Vec<u16> = t.range::<u64>(0, t.len()).map(|(_, c)| c).collect();
        let mut written = Vec::new();
        for (p, d) in plan.iter().enumerate() {
            let body = &files[p + 1][PART_HEADER..];
            let e = |i: usize| &body[i * eb..(i + 1) * eb];
            let s = t.starts[p] as usize;
            let mut new = Vec::with_capacity(body.len() + eb);
            match *d {
                Damage::Clean => new.extend_from_slice(body),
                Damage::Swap(m) => {
                    new.extend_from_slice(&body[..m * eb]);
                    new.extend_from_slice(e(m + 1));
                    new.extend_from_slice(e(m));
                    new.extend_from_slice(&body[(m + 2) * eb..]);
                }
                Damage::Move(m) => {
                    new.extend_from_slice(e(m));
                    new.extend_from_slice(&body[..m * eb]);
                    new.extend_from_slice(&body[(m + 1) * eb..]);
                }
                Damage::Split(m, a, b) => {
                    let with = |c: u16| {
                        let mut x = e(m).to_vec();
                        x[eb - 2..].copy_from_slice(&c.to_le_bytes());
                        x
                    };
                    new.extend_from_slice(&with(a));
                    new.extend_from_slice(&body[..m * eb]);
                    new.extend_from_slice(&with(b));
                    new.extend_from_slice(&body[(m + 1) * eb..]);
                    want[s + m] = (a as u32 + b as u32).min(crate::MAX_COUNT as u32) as u16;
                    // (the index counts the copy in its own prefix)
                    for x in &mut index[t.prefix_at((s + m) as u64)..] {
                        *x += 1;
                    }
                }
            }
            let mut f = files[p + 1][..PART_HEADER].to_vec();
            f[4..12].copy_from_slice(&((new.len() / eb) as i64).to_le_bytes());
            f.extend_from_slice(&new);
            written.push(f);
        }
        let mut stub = files[0][..16].to_vec();
        stub.extend(index.iter().flat_map(|x| x.to_le_bytes()));
        let (sp, hidden) = ktab_paths(out, parts);
        std::fs::write(sp, stub).unwrap();
        for (h, f) in hidden.iter().zip(written) {
            std::fs::write(h, f).unwrap();
        }
        want
    }

    /// A table whose parts start with an entry out of order, as FastK's
    /// Fastmerge writes them from 2 or 3 tables (FK-34; as in ToL's tables
    /// daAchPtar1 and gfRusVeri1, a k-mer split in two at the start of a
    /// part, 32767 + 32767 or 1038 + 1043; as in xbLimBalt2, one whose
    /// place is prefixes on), reads as the sound table with the split counts
    /// added, every way it is read; as stored, as it is.
    #[test]
    fn mends_entries_fastmerge_misplaced() {
        let dir = test_dir("ktab-fk34");
        let mut r = Lcg(34);
        let k = 31;
        let parts = 7;
        // index prefixes of 1 byte (long runs of a prefix), then of 2
        for n in [20_000usize, 300_000] {
            let (ks, cs) = table::<u64>(k, n, &mut r);
            let all = wide(&ks);
            let sound = dir.join("sound");
            write_ktab(&sound, k, &[Piece { base: 0u64, keys: Keys::U128(&all), counts: &cs }], 1, parts).unwrap();
            let st = FastkTable::open(&sound).unwrap();
            assert_eq!(st.mended(), 0);
            // how far on, up to `most`, part p's first prefix runs in it
            let run = |p: usize, most: usize| {
                let s = st.starts[p];
                (1..=most as u64).take_while(|&m| s + m < st.starts[p + 1] && st.prefix_at(s + m) == st.prefix_at(s)).last().map(|m| m as usize)
            };
            // bits below the index prefix
            let suffix = |i: u64| st.entry::<u64>(i).0 & !(u64::MAX << (8 * st.hbyte as u32 - st.pad()));
            // an entry from two prefixes on from part p's first, in it, that
            // shows out of order there (else that may not show at all)
            let later = |p: usize| {
                let next = |i: u64| st.index.get()[st.prefix_at(i)];
                let s = st.starts[p];
                (next(next(s)) + 1..st.starts[p + 1].min(next(next(s)) + 64)).find(|&i| suffix(i) >= suffix(s)).map(|i| (i - s) as usize)
            };
            let plan: Vec<Damage> = (0..parts)
                .map(|p| match p {
                    0 => Damage::Clean,
                    1 => run(p, 3).map_or(Damage::Clean, Damage::Move),
                    2 => Damage::Split(0, 32767, 32767),
                    3 => run(p, 2).map_or(Damage::Split(0, 5, 9), |m| Damage::Split(m, 5, 9)),
                    // to the end of its prefix, or of the part: nothing after
                    // it in its prefix there
                    4 => run(p, 1000).map_or(Damage::Clean, Damage::Move),
                    5 => Damage::Split(0, 1038, 1043),
                    _ => Damage::Split(later(p).expect("an entry prefixes on"), 1, 21),
                })
                .collect();
            let damaged = plan.iter().filter(|d| !matches!(d, Damage::Clean)).count();
            assert!(damaged >= 5);
            let dam = dir.join("damaged");
            let want_cs = damage(&sound, &dam, &plan);
            let want: Vec<(u64, u16)> = ks.iter().copied().zip(want_cs.iter().copied()).collect();
            let tag = format!("n={n}");

            let stored = FastkTable::open_as_stored(&dam).unwrap();
            assert_eq!(stored.mended(), 0, "{tag}");
            assert!(!stored.range::<u64>(0, stored.len()).eq(want.iter().copied()), "{tag}");

            let t = FastkTable::open(&dam).unwrap();
            assert_eq!(t.mended(), damaged, "{tag}");
            assert!(!t.split_kmers(), "{tag}");
            let splits = plan.iter().filter(|d| matches!(d, Damage::Split(..))).count();
            assert_eq!(t.seconds.len(), splits, "{tag}");
            assert_eq!(t.dropped_before(u64::MAX) as usize, t.len() as usize - ks.len(), "{tag}");
            // streams, cut at and around every second entry and part start
            let mut cuts: Vec<u64> = t.seconds.iter().flat_map(|&d| [d - 1, d, d + 1]).chain(t.starts.iter().copied()).collect();
            cuts.push(0);
            cuts.retain(|&c| c <= t.len());
            cuts.sort_unstable();
            cuts.dedup();
            let mut got = Vec::new();
            for w in cuts.windows(2) {
                let mut s = Stream::<u64>::new(&t, w[0], w[1]);
                while s.live() {
                    got.push(s.head());
                    s.advance();
                }
            }
            assert!(got == want, "{tag} streams");
            // through the mappings
            let (mut dk, mut dc) = (Vec::new(), Vec::new());
            for w in cuts.windows(2) {
                t.decode_into::<u64>(w[0], w[1], &mut dk, &mut dc);
            }
            assert!(dk.iter().copied().zip(dc.iter().copied()).eq(want.iter().copied()), "{tag} decode_into");
            assert!(t.range::<u64>(0, t.len()).eq(want.iter().copied()), "{tag} range");
            // pages given back: the mended ones stay mended
            t.release(0, t.len());
            assert!(t.range::<u64>(0, t.len()).eq(want.iter().copied()), "{tag} range after release");
            // searches, through the mappings and with pread
            for &(x, c) in &want {
                assert_eq!(t.count_bits(x), c, "{tag} count_bits");
                assert_eq!(t.get(x), Some(c), "{tag} get");
            }
            // (lookup takes either orientation: the canonical k-mers)
            let (kmers, counts): (Vec<crate::Kmer>, Vec<u16>) = want
                .iter()
                .map(|&(x, c)| (crate::Kmer::from_bits(x as u128, k), c))
                .filter(|(x, _)| x.canonical() == *x)
                .unzip();
            assert!(kmers.len() > n / 4);
            assert!(crate::Table::open(&dam).unwrap().lookup(&kmers).unwrap() == counts, "{tag} lookup");
            // a table written from it is sound: the one of `want`
            let (fixed, good) = (dir.join("fixed"), dir.join("good"));
            write_kept(&t, &fixed, 1, parts, 0).unwrap();
            write_ktab(&good, k, &[Piece { base: 0u64, keys: Keys::U128(&all), counts: &want_cs }], 1, parts).unwrap();
            assert!(read_all(&fixed, parts) == read_all(&good, parts), "{tag} write_kept");

            // an entry of the next prefix at a part's start: the entries of
            // its prefix shift, the first of the next holding the last of
            // its; placed where that shows, that prefix's first two out of
            // order
            let shift = (0..parts).find_map(|p| {
                let s = st.starts[p];
                let pe = st.index.get()[st.prefix_at(s)];
                (pe > s && pe + 1 < st.starts[p + 1] && st.prefix_at(pe) == st.prefix_at(pe + 1) && suffix(pe - 1) >= suffix(pe + 1)).then_some((p, (pe - s) as usize))
            });
            let (p, m) = shift.expect("a part to shift");
            let shifted = dir.join("shifted");
            damage(&sound, &shifted, &(0..parts).map(|q| if q == p { Damage::Move(m) } else { Damage::Clean }).collect::<Vec<_>>());
            let t = FastkTable::open(&shifted).unwrap();
            assert_eq!(t.mended(), 1, "{tag} shifted");
            assert!(t.range::<u64>(0, t.len()).eq(ks.iter().copied().zip(cs.iter().copied())), "{tag} shifted");
            // entries out of order otherwise: refused
            let p = (0..parts).find(|&p| run(p, 2) == Some(2)).expect("a long prefix");
            let bad = dir.join("swapped");
            damage(&sound, &bad, &(0..parts).map(|q| if q == p { Damage::Swap(1) } else { Damage::Clean }).collect::<Vec<_>>());
            let e = FastkTable::open(&bad).err().expect("refused").to_string();
            assert!(e.contains("not as FastK's Fastmerge misplaces entries"), "{tag}: {e}");
            assert!(FastkTable::open_as_stored(&bad).is_ok());
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// Writes to `out` the table of sorted distinct `ks` with k-mers split
    /// over neighbouring entries, as FastK's count wrote them before April
    /// 2021 (FK-50: its shell sort compared records out of step, so the
    /// records of a k-mer in a small radix bucket each made an entry, with
    /// part of its count): `plan[i]` holds the counts of k-mer i's entries
    /// (empty: one, of count `cs[i]`). Gives the k-mer of each entry, and
    /// the counts the k-mers should read with.
    fn write_split<C: Code>(out: &Path, k: usize, ks: &[C], cs: &[u16], parts: usize, plan: &[Vec<u16>]) -> (Vec<usize>, Vec<u16>) {
        let (mut keys, mut counts, mut of, mut want) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        for (i, (&x, &c)) in ks.iter().zip(cs).enumerate() {
            let p = if plan[i].is_empty() { std::slice::from_ref(&c) } else { &plan[i][..] };
            want.push(p.iter().fold(0u16, |a, &b| add_counts(a, b)));
            for &c in p {
                keys.push(x.to_u128());
                counts.push(c);
                of.push(i);
            }
        }
        write_ktab(out, k, &[Piece { base: C::default(), keys: Keys::U128(&keys), counts: &counts }], 1, parts).unwrap();
        (of, want)
    }

    /// A table with k-mers split over neighbouring entries (FK-50) reads as
    /// the sound table, every way it is read: k-mers split in 2 to 5
    /// entries, or 40 (more than a stream's block), some counts adding up
    /// past 32767, at parts' starts and ends and the table's end; `sparse`,
    /// a few, none in the first entries of a part, so that the table does
    /// not show them at open.
    fn check_split<C: Code>(dir: &Path, k: usize, n: usize, parts: usize, r: &mut Lcg, sparse: bool) {
        let (ks, cs) = table::<C>(k, n, r);
        let tag = format!("k={k} n={} parts={parts} sparse={sparse}", ks.len());
        let sound = dir.join("sound");
        write_ktab(&sound, k, &[Piece { base: C::default(), keys: Keys::U128(&wide(&ks)), counts: &cs }], 1, parts).unwrap();
        let st = FastkTable::open(&sound).unwrap();
        // parts start at first-byte bins: none split from a bin before a
        // part's first to 5 bins on (more than the entries looked at)
        let fb = |x: C| (x >> (2 * k as u32 - 8)).index();
        let first: Vec<usize> = st.starts[..parts].iter().filter(|&&s| s < st.len()).map(|&s| fb(ks[s as usize])).collect();
        let mut plan: Vec<Vec<u16>> = vec![Vec::new(); ks.len()];
        for i in 0..ks.len() {
            let pick = if sparse {
                let b = fb(ks[i]);
                !first.iter().any(|&f| b + 1 >= f && b <= f + 5) && r.next() % 500 == 0
            } else {
                let edge = st.starts.iter().any(|&s| s == i as u64 || s == i as u64 + 1);
                edge || r.next() % 4 == 0
            };
            if pick {
                let m = if r.next() % 50 == 0 { 40 } else { 2 + (r.next() % 4) as usize };
                plan[i] = (0..m).map(|_| if r.next() % 200 == 0 { 32000 } else { 1 + (r.next() % 6) as u16 }).collect();
            }
        }
        assert!(plan.iter().any(|p| !p.is_empty()), "{tag}");
        let split = dir.join("split");
        let (of, want_cs) = write_split(&split, k, &ks, &cs, parts, &plan);
        let want: Vec<(C, u16)> = ks.iter().copied().zip(want_cs.iter().copied()).collect();
        let len = of.len() as u64;

        // as stored: an entry each
        let stored = FastkTable::open_as_stored(&split).unwrap();
        assert_eq!(stored.len(), len, "{tag}");
        assert!(stored.range::<C>(0, len).map(|(x, _)| x).eq(of.iter().map(|&i| ks[i])), "{tag} stored");
        assert!(!stored.split_kmers(), "{tag}");

        let t = FastkTable::open(&split).unwrap();
        assert_eq!(t.len(), len, "{tag}");
        assert_eq!(t.mended(), 0, "{tag}");
        assert_eq!(t.split_kmers(), !sparse, "{tag}");
        if !sparse {
            let mut cont = 0;
            for i in 0..=len {
                if i % 89 == 0 || i == len {
                    assert_eq!(t.dropped_before(i), cont, "{tag} dropped_before({i})");
                }
                cont += (i > 0 && i < len && of[i as usize] == of[i as usize - 1]) as u64;
            }
        }
        // cuts at and around the first and last entries of split k-mers,
        // and at parts' starts
        let mut cuts: Vec<u64> = vec![0, len];
        cuts.extend(t.starts.iter().copied());
        let mut e = 0u64;
        for (i, p) in plan.iter().enumerate() {
            let m = p.len().max(1) as u64;
            if m > 1 && (i % 3 == 0 || sparse) {
                cuts.extend([e.saturating_sub(1), e, e + 1, e + m - 1, e + m, e + m + 1]);
            }
            e += m;
        }
        cuts.retain(|&c| c <= len);
        cuts.sort_unstable();
        cuts.dedup();
        for block in [1u64, 2, 3, 7, Stream::<C>::BLOCK] {
            let mut got = Vec::new();
            for w in cuts.windows(2) {
                let mut s = Stream::<C>::with_block(&t, w[0], w[1], block);
                while s.live() {
                    got.push(s.head());
                    s.advance();
                }
            }
            assert!(got == want, "{tag} streams, blocks of {block}");
        }
        // one stream reset over the cuts, and one over the table
        let (mut s, mut got) = (Stream::<C>::with_block(&t, 0, 0, 5).own_files(), Vec::new());
        for w in cuts.windows(2) {
            s.reset(w[0], w[1]);
            while s.live() {
                got.push(s.head());
                s.advance();
            }
        }
        assert!(got == want, "{tag} stream reset");
        s.reset(0, len);
        let mut whole = Vec::new();
        while s.live() {
            whole.push(s.head());
            s.advance();
        }
        assert!(whole == want, "{tag} stream");
        // through the mappings
        let (mut dk, mut dc) = (Vec::new(), Vec::new());
        let mut ranged = Vec::new();
        for w in cuts.windows(2) {
            t.decode_into::<C>(w[0], w[1], &mut dk, &mut dc);
            ranged.extend(t.range::<C>(w[0], w[1]));
        }
        assert!(dk.iter().copied().zip(dc.iter().copied()).eq(want.iter().copied()), "{tag} decode_into");
        assert!(ranged == want, "{tag} range");
        assert!(t.range::<C>(0, len).eq(want.iter().copied()), "{tag} range");
        for i in (0..len).step_by(3) {
            let j = of[i as usize];
            assert_eq!(t.entry::<C>(i), (ks[j], want_cs[j]), "{tag} entry {i}");
        }
        // searches
        let mut e = 0u64;
        for (j, &(x, c)) in want.iter().enumerate() {
            assert_eq!(t.lower_bound(x), e, "{tag} lower_bound");
            assert_eq!(t.get(x), Some(c), "{tag} get");
            assert_eq!(t.count_bits(x), c, "{tag} count_bits");
            let y = x ^ C::from_u64(1);
            assert_eq!(t.count_bits(y), ks.binary_search(&y).map_or(0, |j| want_cs[j]), "{tag} count_bits");
            e += plan[j].len().max(1) as u64;
        }
        // (lookup takes either orientation: the canonical k-mers)
        let (kmers, counts): (Vec<crate::Kmer>, Vec<u16>) =
            want.iter().map(|&(x, c)| (crate::Kmer::from_bits(x.to_u128(), k), c)).filter(|(x, _)| x.canonical() == *x).unzip();
        let table = crate::Table::open(&split).unwrap();
        assert!(table.lookup(&kmers).unwrap() == counts, "{tag} lookup");
        assert_eq!(table.instances(), want_cs.iter().map(|&c| c as u64).sum::<u64>(), "{tag} instances");
        // raw entries of whole index prefixes, as the profile engine reads them
        if let Some(g) = t.prefix_shift::<C>() {
            let rd = EntryReader::new(&t).unwrap();
            let eb = t.entry_bytes();
            let below = |z: C| z & crate::radix::low::<C>(g);
            for (j, &(x, c)) in want.iter().enumerate().step_by(7) {
                let (a, b) = t.prefix_entries((x >> g).index());
                let mut raw = vec![0xAAu8; (b - a) as usize * eb + TAIL];
                rd.read(a, b, &mut raw[..(b - a) as usize * eb]);
                let y = x ^ C::from_u64(2);
                let wy = ks.binary_search(&y).map_or(0, |j| want_cs[j]);
                assert_eq!(t.search_keys(&raw, [t.key(below(x)), t.key(below(y))]), [c, wy], "{tag} search_keys");
                if t.keys_fit_u64() {
                    let key = |z: C| t.key(below(z).to_u64());
                    assert_eq!(t.search_keys(&raw, [key(x), key(y), key(x)]), [c, wy, c], "{tag} search_keys u64");
                }
                let (mut rk, mut rc) = (Vec::new(), Vec::new());
                t.decode_raw::<C>(a, &raw, &mut rk, &mut rc);
                let (u, v) = (of[a as usize], of[b as usize - 1] + 1);
                assert!(u <= j && j < v, "{tag}");
                assert_eq!((&rk[..], &rc[..]), (&ks[u..v], &want_cs[u..v]), "{tag} decode_raw");
            }
        }
        // a table written from it is the sound one, with the counts added
        let (fixed, good) = (dir.join("fixed"), dir.join("good"));
        write_kept(&t, &fixed, 1, parts, 0).unwrap();
        write_ktab(&good, k, &[Piece { base: C::default(), keys: Keys::U128(&wide(&ks)), counts: &want_cs }], 1, parts).unwrap();
        assert!(read_all(&fixed, parts) == read_all(&good, parts), "{tag} write_kept");
    }

    #[test]
    fn reads_kmers_split_over_entries() {
        let dir = test_dir("ktab-fk50");
        let mut r = Lcg(50);
        for (k, n, parts) in [(31usize, 20_000usize, 4usize), (31, 300_000, 3), (21, 5000, 1), (13, 3000, 2)] {
            check_split::<u64>(&dir, k, n, parts, &mut r, false);
        }
        check_split::<u64>(&dir, 31, 300_000, 2, &mut r, true);
        for (k, n, parts) in [(40usize, 20_000usize, 3usize), (64, 5000, 2)] {
            check_split::<u128>(&dir, k, n, parts, &mut r, false);
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// A table whose index runs some entries ahead of its entries (ToL's
    /// fDanRer4: entries of zeros stored in a later prefix but counted in
    /// the first) is refused, saying so: where its part starts with two
    /// equal entries, as an FK-34 X and its second do, and the first
    /// disorder is past the 4096 entries looked at for FK-50; where the
    /// part's first prefix runs past the window read at its start; and where
    /// its first disorder is in the part's first 4096 entries but past the
    /// first 256 (as in ToL's idAnoFune12). One whose part's first 4096
    /// entries are in order, its first prefix within the window, is read as
    /// it is, as mmkt 0.8.0 read it.
    #[test]
    fn refuses_index_ahead_of_entries() {
        let dir = test_dir("ktab-ahead");
        let mut r = Lcg(144);
        let (k, d) = (31usize, 5usize);
        // (entries in the first index prefix, the part's first k-mer twice,
        // refused): 6000 or 2000 in the first 1-byte prefix (aaaa), or
        // 70,000 in the first prefix of 1 or 2 bytes
        for (dense, twice, refused) in [(6000usize, true, true), (6000, false, false), (2000, false, true), (70_000, false, true)] {
            let shift = if dense > 10_000 { 16 } else { 8 };
            let mut ks: Vec<u64> = (0..dense).map(|_| r.code::<u64>(k) >> shift).collect();
            ks.extend((0..14_000).map(|_| r.code::<u64>(k)));
            ks.retain(|&x| x != 0);
            ks.sort_unstable();
            ks.dedup();
            // d entries of zeros (a..a, count 0), then the table, its first
            // k-mer twice if `twice`; the zeros then moved near the end
            let mut all: Vec<u128> = vec![0; d];
            let mut cs: Vec<u16> = vec![0; d];
            if twice {
                all.push(ks[0] as u128);
                cs.push(3);
            }
            all.extend(ks.iter().map(|&x| x as u128));
            cs.extend(ks.iter().map(|_| 2u16));
            let p = dir.join(format!("t{dense}-{twice}"));
            write_ktab(&p, k, &[Piece { base: 0u64, keys: Keys::U128(&all), counts: &cs }], 0, 1).unwrap();
            let (eb, ib) = {
                let t = FastkTable::open_as_stored(&p).unwrap();
                (t.entry_bytes(), t.index_bytes())
            };
            assert!(ib == 1 || shift == 16 && ib == 2);
            let (_, hidden) = ktab_paths(&p, 1);
            let mut part = std::fs::read(&hidden[0]).unwrap();
            let body = part.split_off(PART_HEADER);
            let mut es: Vec<&[u8]> = body.chunks(eb).collect();
            assert!(es[..d].iter().all(|e| e.iter().all(|&b| b == 0)));
            let zeros: Vec<&[u8]> = es.drain(..d).collect();
            let at = es.len() - 100;
            es.splice(at..at, zeros);
            for e in es {
                part.extend_from_slice(e);
            }
            std::fs::write(&hidden[0], &part).unwrap();
            match FastkTable::open(&p) {
                Err(e) => {
                    assert!(refused, "{e}");
                    assert!(e.to_string().contains(&format!("the index is {d} entries ahead")), "{e}");
                }
                Ok(t) => {
                    assert!(!refused, "an index {d} entries ahead read ({dense}, {twice}), {} mended", t.mended());
                    assert_eq!(t.mended(), 0);
                    assert!(!t.split_kmers());
                }
            }
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    /// FastK's bytes for a k-mer: its bases 4 a byte, first in the highest
    /// bits, padded with a (0) bits, as libfastk's compress_norm.
    fn fastk_bytes(kmer: &str) -> Vec<u8> {
        let code = |b: u8| DECODE.iter().position(|&d| d == b).unwrap() as u8;
        let s = kmer.as_bytes();
        (0..s.len().div_ceil(4)).map(|i| (0..4).fold(0u8, |a, j| (a << 2) | s.get(4 * i + j).map_or(0, |&b| code(b)))).collect()
    }

    /// The table layout against a naive encoding, and every way of reading
    /// it back.
    fn check_layout<C: Code>(dir: &Path, k: usize, n: usize, r: &mut Lcg) {
        let (ks, cs) = table::<C>(k, n, r);
        let prefix = dir.join("layout");
        let all = wide(&ks);
        write_ktab(&prefix, k, &[Piece { base: C::default(), keys: Keys::U128(&all), counts: &cs }], 1, 1).unwrap();
        let t = FastkTable::open(&prefix).unwrap();
        let tag = format!("k={k} n={}", ks.len());
        let (ib, kb) = (t.index_bytes(), kmer_bytes(k));
        assert_eq!(ib, index_bytes(ks.len() as u64, k), "{tag}");
        assert_eq!(t.entry_bytes(), kb - ib + 2, "{tag}");
        let part = &read_all(&prefix, 1)[1];
        assert_eq!(i32::from_le_bytes(part[0..4].try_into().unwrap()), k as i32);
        for (i, (&x, &c)) in ks.iter().zip(&cs).enumerate() {
            let s = crate::Kmer::of_code(x, k).to_string();
            let e = &part[PART_HEADER + i * t.entry_bytes()..][..t.entry_bytes()];
            let b = fastk_bytes(&s);
            assert_eq!(&e[..kb - ib], &b[ib..], "{tag} entry {i} {s}");
            assert_eq!(u16::from_le_bytes([e[kb - ib], e[kb - ib + 1]]), c, "{tag}");
            assert_eq!(t.prefix_at(i as u64), b[..ib].iter().fold(0usize, |a, &v| (a << 8) | v as usize), "{tag}");
        }
        for (i, (&x, &c)) in ks.iter().zip(&cs).enumerate().step_by(7) {
            assert_eq!(t.entry::<C>(i as u64), (x, c), "{tag}");
            assert_eq!(t.lower_bound(x), i as u64, "{tag}");
            assert_eq!(t.get(x), Some(c), "{tag}");
            assert_eq!(t.count_bits(x), c, "{tag}");
            let y = x ^ C::from_u64(1);
            assert_eq!(t.count_bits(y), ks.binary_search(&y).map_or(0, |j| cs[j]), "{tag}");
        }
        let listed: Vec<(C, u16)> = t.range(0, t.len()).collect();
        assert_eq!(listed, ks.iter().copied().zip(cs.iter().copied()).collect::<Vec<_>>(), "{tag}");
        let (mut dk, mut dc) = (Vec::new(), Vec::new());
        t.decode_into::<C>(0, t.len(), &mut dk, &mut dc);
        assert_eq!((&dk, &dc), (&ks, &cs), "{tag}");
        let mut s = Stream::<C>::with_block(&t, 0, t.len(), 100);
        let mut streamed = Vec::new();
        while s.live() {
            streamed.push(s.head());
            s.advance();
        }
        assert_eq!(streamed, listed, "{tag}");
        // raw entries, as the profile engine reads them
        if let Some(g) = t.prefix_shift::<C>().filter(|_| !ks.is_empty()) {
            let eb = t.entry_bytes();
            let mut raw = part[PART_HEADER..].to_vec();
            raw.extend_from_slice(&[0xAA; TAIL]);
            let (mut rk, mut rc) = (Vec::new(), Vec::new());
            t.decode_raw::<C>(0, &raw, &mut rk, &mut rc);
            assert_eq!((&rk, &rc), (&ks, &cs), "{tag} decode_raw");
            for (&x, &c) in ks.iter().zip(&cs).step_by(5) {
                let (a, b) = t.prefix_entries((x >> g).index());
                let raw = &raw[a as usize * eb..b as usize * eb + TAIL];
                assert_eq!(t.search_raw(raw, x), c, "{tag} search_raw");
                // (an entry holds a byte or more of k-mer, so g >= 2: y
                // has x's prefix)
                let y = x ^ C::from_u64(2);
                let want = ks.binary_search(&y).map_or(0, |j| cs[j]);
                assert_eq!(t.search_raw_many(raw, [x, y, x]), [c, want, c], "{tag} search_raw_many");
                // as the profile engine searches: keys of the bits below
                // the prefix, as u64s where they fit
                let below = |z: C| z & crate::radix::low::<C>(g);
                if t.keys_fit_u64() {
                    let key = |z: C| t.key(below(z).to_u64());
                    assert_eq!(t.search_keys(raw, [key(x), key(y), key(x)]), [c, want, c], "{tag} search_keys u64");
                }
                assert_eq!(t.search_keys(raw, [t.key(below(x)), t.key(below(y))]), [c, want], "{tag} search_keys");
            }
        }
    }

    #[test]
    fn layout_at_code_boundaries() {
        let dir = test_dir("ktab-layout");
        let mut r = Lcg(11);
        for k in [5usize, 12, 31, 32] {
            for n in [1usize, 300, 0x5_0000] {
                check_layout::<u64>(&dir, k, n, &mut r);
            }
        }
        for k in [33usize, 34, 39, 40, 41, 48, 63, 64] {
            for n in [1usize, 300, 0x5_0000] {
                check_layout::<u128>(&dir, k, n, &mut r);
            }
        }
        // 3 index bytes take more than 0x4000000 entries, too many for a
        // unit test: the width is FastK's choice at every k
        assert_eq!((index_bytes(0x400_0001, 40), index_bytes(0x4_0000, 64), index_bytes(0x3_FFFF, 33)), (3, 2, 1));
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
