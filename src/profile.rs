//! K-mer count profiles: for every position of a sequence, the count of the
//! k-mer starting there (0 where the k-mer touches a non-acgt base or is
//! not in the counts), as FastK's `-p` (counts of the data itself) and
//! `-p:TABLE` (counts in another table) make them.
//!
//! ```
//! # fn main() -> mmkt::Result<()> {
//! use mmkt::{Counter, KmerCounts};
//! let counts = Counter::new(5)?.count_seqs([b"ACGTACGTAC".as_slice()])?;
//! assert_eq!(counts.profile(b"ACGTACGTNAC"), vec![3, 3, 3, 3, 0, 0, 0]);
//! # Ok(()) }
//! ```
//!
//! Profiles are stored in FastK's layout (`<root>.prof` plus hidden
//! `.<root>.pidx.N` / `.<root>.prof.N` parts) and codec, so FastK's Profex
//! reads mmkt's profiles and [`Profiles`] reads FastK's.

use std::fs::File;
use std::io::Write;
use std::path::{Path, PathBuf};

use memmap2::Mmap;
use rayon::prelude::*;

use crate::error::IoContext;
use crate::fastk::{begin_output, fastk_path, remove_stale_parts, split_name, write_atomic};
use crate::count::{low_mask, Layout};
use crate::kmer::for_each_canonical;
use crate::radix::Word;
use crate::scatter::{env_bits, Phases};
use crate::util::{Buf, SyncPtr};
use crate::{Error, Result, Sequences};

/// Something that gives the count of a canonical k-mer: the in-memory
/// [`Counts`](crate::Counts) of a data set, or a [`Table`](crate::Table)
/// on disk. Profiles are made against either.
///
/// ```
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
/// # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-kmercounts", std::process::id()));
/// # std::fs::create_dir_all(&dir)?;
/// use mmkt::{Counter, KmerCounts, Table, TableOptions};
///
/// // share of a sequence's k-mers seen at least twice
/// fn solid(counts: &impl KmerCounts, seq: &[u8]) -> f64 {
///     let p = counts.profile(seq);
///     p.iter().filter(|&&c| c >= 2).count() as f64 / p.len() as f64
/// }
///
/// let counts = Counter::new(5)?.threads(2).count_seqs(["ACGTACGTAC", "GGGTTT"])?;
/// counts.write_table(dir.join("t"), &TableOptions::default())?;
/// let table = Table::open(dir.join("t"))?;
/// assert_eq!(solid(&counts, b"ACGTACGGGTTT"), 3.0 / 8.0); // in memory
/// assert_eq!(solid(&table, b"ACGTACGGGTTT"), 3.0 / 8.0);  // on disk
/// assert_eq!(table.count_bits("acgta".parse::<mmkt::Kmer>()?.bits()), 3);
/// # std::fs::remove_dir_all(&dir)?;
/// # Ok(()) }
/// ```
pub trait KmerCounts: Sealed + Sync {
    /// The k-mer length.
    fn k(&self) -> usize;

    /// Count of a canonical k-mer given as its 2-bit code
    /// ([`Kmer::bits`](crate::Kmer::bits)); 0 if absent.
    fn count_bits(&self, canonical: u64) -> u16;

    /// Number of distinct k-mers held.
    fn len(&self) -> usize;

    /// Whether it holds no k-mers.
    fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Counts of many canonical k-mers at once (implementations overlap
    /// the memory accesses).
    fn count_many(&self, kmers: &[u64], out: &mut [u16]) {
        for (o, &x) in out.iter_mut().zip(kmers) {
            *o = self.count_bits(x);
        }
    }

    /// The profile of `seq`: one count per k-mer position (`len - k + 1`
    /// values, none if `seq` is shorter than k), 0 where the k-mer is
    /// absent or touches a non-acgt base.
    fn profile(&self, seq: &[u8]) -> Vec<u16> {
        let mut out = Vec::new();
        self.profile_into(seq, &mut out);
        out
    }

    /// [`profile`](KmerCounts::profile) into a reused vector (cleared
    /// first), for many sequences without allocating.
    ///
    /// ```
    /// # fn main() -> mmkt::Result<()> {
    /// use mmkt::{Counter, KmerCounts};
    /// let counts = Counter::new(5)?.threads(2).count_seqs(["ACGTACGTAC"])?;
    /// let mut p = Vec::new();
    /// for seq in [b"ACGTAC".as_slice(), b"TTTTTACGT"] {
    ///     counts.profile_into(seq, &mut p);
    ///     println!("{p:?}"); // [3, 3], then [0, 0, 0, 0, 3]
    /// }
    /// assert_eq!(p, [0, 0, 0, 0, 3]);
    /// # Ok(()) }
    /// ```
    fn profile_into(&self, seq: &[u8], out: &mut Vec<u16>) {
        let k = self.k();
        out.clear();
        if seq.len() < k {
            return;
        }
        out.resize(seq.len() - k + 1, 0);
        profile_slice(self, seq, out);
    }
}

/// The part of [`KmerCounts`] the bulk profile engine uses. It is not
/// nameable outside the crate, which seals `KmerCounts`: only
/// [`Counts`](crate::Counts) and [`Table`](crate::Table) implement it.
pub trait Sealed {
    /// The sorted k-mers with codes in `lo..=last` and their counts,
    /// borrowed where they are stored together, else decoded into `buf`.
    fn segment<'a>(&'a self, lo: u64, last: u64, buf: &'a mut SegmentBuf) -> (&'a [u64], &'a [u16]);
}

/// Scratch space for [`Sealed::segment`].
#[derive(Default, Debug)]
pub struct SegmentBuf {
    pub(crate) kmers: Vec<u64>,
    pub(crate) counts: Vec<u16>,
}

impl SegmentBuf {
    pub(crate) fn clear(&mut self) {
        self.kmers.clear();
        self.counts.clear();
    }
}

/// Fills `out` (`seq.len() - k + 1` values) with the profile of `seq`.
fn profile_slice<C: KmerCounts + ?Sized>(counts: &C, seq: &[u8], out: &mut [u16]) {
    const B: usize = 64;
    let k = counts.k();
    debug_assert_eq!(out.len() + k - 1, seq.len());
    out.fill(0);
    let mut pos = [0usize; B];
    let mut xs = [0u64; B];
    let mut cs = [0u16; B];
    let mut n = 0;
    for_each_canonical(seq, k, |p, x| {
        pos[n] = p;
        xs[n] = x;
        n += 1;
        if n == B {
            counts.count_many(&xs, &mut cs);
            for i in 0..B {
                out[pos[i]] = cs[i];
            }
            n = 0;
        }
    });
    counts.count_many(&xs[..n], &mut cs[..n]);
    for i in 0..n {
        out[pos[i]] = cs[i];
    }
}

/// The profile value at every k-mer start of `seqs`' arena (0 elsewhere).
///
/// Random lookups (a chain of cache and TLB misses per position) are slow,
/// so this answers them in bulk, on the counting engine's bucket layout:
/// 1. the k-mers are scattered into buckets of k-mer space, stored as their
///    bits below the bucket (no positions);
/// 2. each bucket's queries are answered from the matching sorted segment
///    of `counts`, which fits in cache; the answers (u16) overwrite the
///    bucket's queries from its start, in the same order;
/// 3. each chunk of the input is replayed in sequence order, taking its
///    answers from the buckets in turn, so the profile is written
///    sequentially.
///
/// Memory: 2 bytes per input base for the profile, plus 4 (k <= 23) or 8
/// bytes per k-mer for the queries; rounds over ranges of buckets bound the
/// latter. Runs on the current rayon pool (the caller installs its own).
pub(crate) fn profile_arena<C: KmerCounts + ?Sized>(counts: &C, seqs: &Sequences) -> Buf<u16> {
    // u32 query words as the counter chooses them (k <= 23): half the
    // memory of u64 words (MMKT_WORDS=64) and as fast (2026-12, one round
    // of 2^14 buckets).
    let need = (2 * counts.k() as u32).saturating_sub(32);
    let words32 = match std::env::var("MMKT_WORDS").ok().as_deref() {
        Some("64") => false,
        Some("32") => need <= 16,
        _ => need <= crate::count::U32_MAX_NEED,
    };
    if words32 { profile_engine::<C, u32, 16>(counts, seqs) } else { profile_engine::<C, u64, 8>(counts, seqs) }
}

fn profile_engine<C: KmerCounts + ?Sized, W: Word, const N: usize>(counts: &C, seqs: &Sequences) -> Buf<u16> {
    let mut ph = Phases::new();
    let k = counts.k();
    let arena = seqs.arena();
    let mut prof: Buf<u16> = Buf::zeroed(arena.len());
    let threads = rayon::current_num_threads();
    let lay = Layout::new(k, threads, seqs, W::BITS, counts.len() as u64);
    ph.mark("pass1");
    let biggest = lay.tot.iter().copied().max().unwrap_or(0);
    if biggest == 0 {
        return prof;
    }
    let streams = 1usize << env_bits("MMKT_SBITS").unwrap_or(14);
    let per = std::mem::size_of::<W>() as u64;
    let cap = (crate::count::DEFAULT_MEMORY as u64 / per).max(biggest);
    let rounds = lay.rounds(streams, cap);
    let most = rounds.iter().map(|r| r.2).max().unwrap_or(0);
    let mut queries: Buf<W> = Buf::zeroed(most + N);
    // answers are u16s in the queries' memory: bucket j's start at u16
    // index ratio * starts[j]
    let ratio = std::mem::size_of::<W>() / 2;
    let (shift, smask) = (lay.shift, low_mask(lay.shift));
    let pp = SyncPtr(prof.as_mut_ptr());

    for &(b0, b1, _) in &rounds {
        let nr = b1 - b0;
        let (starts, off) = lay.offsets(b0, b1);
        lay.scatter_off::<W, N>(arena, b0, b1, &mut queries, off.clone(), starts[nr]);
        ph.mark("scatter");

        let qp = SyncPtr(queries.as_mut_ptr());
        (b0..b1).into_par_iter().with_max_len(16).for_each_init(
            || (SegmentBuf::default(), Answerer::default()),
            |(buf, ans), b| {
                let j = b - b0;
                let len = starts[j + 1] - starts[j];
                if len == 0 {
                    return;
                }
                let qp = qp;
                let lo = (b as u64) << shift;
                let (sk, sc) = counts.segment(lo, lo | smask, buf);
                // SAFETY: bucket j's queries are its own range of the
                // buffer, touched by no other task.
                unsafe { ans.answer_in_place(qp.0.add(starts[j]), len, lo, shift, sk, sc) };
            },
        );
        ph.mark("lookup");

        // Replay each chunk in order: its k-mers' answers come from each
        // bucket's answers in turn, as they were scattered.
        let ans: &[u16] = unsafe { std::slice::from_raw_parts(queries.as_ptr() as *const u16, ratio * queries.len()) };
        let starts = &starts;
        lay.chunks.par_iter().zip(off.into_par_iter()).for_each(|(r, mut cur)| {
            let pp = pp;
            // the chunk's first query slot in bucket j -> its first answer
            for (j, c) in cur.iter_mut().enumerate() {
                *c += (ratio - 1) * starts[j];
            }
            for &(s, e) in &lay.segs[r.clone()] {
                for_each_canonical(&arena[s..e], k, |p, x| {
                    let j = ((x >> shift) as usize).wrapping_sub(b0);
                    if j < nr {
                        // SAFETY: cur[j] stays within bucket j's answers (as
                        // in the scatter), and s + p is in the arena; each
                        // position is written once.
                        unsafe {
                            let c = cur.get_unchecked_mut(j);
                            *pp.0.add(s + p) = *ans.get_unchecked(*c);
                            *c += 1;
                        }
                    }
                });
            }
        });
        ph.mark("replay");
    }
    prof
}

/// Answers a bucket's queries from the sorted segment of the counts that
/// covers it, through a slot index on the k-mers' next bits (about half an
/// entry a slot). Probes are branch-free for slots of up to 4 entries
/// (all but about 1 in 600), as hits and slot sizes are unpredictable.
#[derive(Default)]
struct Answerer {
    ends: Vec<u32>,
}

impl Answerer {
    /// Answers the `len` queries at `q` (k-mers as their bits below
    /// `shift`, bucket base `lo`) from `sk`, `sc` (the k-mers of the bucket
    /// in the counts and their counts), writing answer `i` as the `i`th
    /// u16 from `q`.
    ///
    /// # Safety
    /// `q` must be valid for reads and writes of `len` words, and not
    /// accessed by anyone else meanwhile.
    unsafe fn answer_in_place<W: Word>(&mut self, q: *mut W, len: usize, lo: u64, shift: u32, sk: &[u64], sc: &[u16]) {
        // answer i (bytes 2i..2i+2) only overlaps queries <= i, already read
        let out = q as *mut u16;
        if sk.is_empty() {
            unsafe { std::ptr::write_bytes(out, 0, len) };
            return;
        }
        let n = sk.len();
        let ib = (65 - (n as u64).leading_zeros()).min(20).min(shift);
        let isht = shift - ib;
        let imask = low_mask(ib);
        // ends[s]..ends[s + 1]: slot s's entries
        let ends = &mut self.ends;
        ends.clear();
        ends.resize((1 << ib) + 1, 0);
        for &x in sk {
            ends[((x >> isht) & imask) as usize + 1] += 1;
        }
        for s in 0..1usize << ib {
            ends[s + 1] += ends[s];
        }
        let last = n - 1;
        for qi in 0..len {
            let x = lo | unsafe { q.add(qi).read() }.to_u64();
            let s = ((x >> isht) & imask) as usize;
            // SAFETY: s < 2^ib, so s + 1 < ends.len(); indices into sk/sc
            // are clamped to `last`.
            let (a, b) = unsafe { (*ends.get_unchecked(s) as usize, *ends.get_unchecked(s + 1) as usize) };
            let mut v = 0u16;
            for t in 0..4 {
                let i = (a + t).min(last);
                let (kx, cx) = unsafe { (*sk.get_unchecked(i), *sc.get_unchecked(i)) };
                v = if (a + t < b) & (kx == x) { cx } else { v };
            }
            if b - a > 4 {
                for i in a + 4..b {
                    if sk[i] == x {
                        v = sc[i];
                    }
                }
            }
            unsafe { out.add(qi).write(v) };
        }
    }
}

/// Appends the FastK encoding of a profile to `out`: the first count (one
/// byte below 128, else two), then per position a run of up to 63 repeats
/// (`00rrrrrr`), a difference of -31..=31 (`01dddddd`), or a 15-bit
/// difference (`1ddddddd dddddddd`). [`decode_profile`] reverses it.
///
/// ```
/// # fn main() -> mmkt::Result<()> {
/// use mmkt::{decode_profile, encode_profile};
/// let p = [3, 3, 3, 0, 0, 0, 2, 2, 0, 0, 0];
/// let mut e = Vec::new();
/// encode_profile(&p, &mut e);
/// // 3, run of 2, -3, run of 2, +2, run of 1, -2, run of 2
/// assert_eq!(e, [3, 2, 0x7d, 2, 0x42, 1, 0x7e, 2]);
/// let mut d = Vec::new();
/// decode_profile(&e, &mut d)?;
/// assert_eq!(d, p);
/// # Ok(()) }
/// ```
pub fn encode_profile(p: &[u16], out: &mut Vec<u8>) {
    let Some(&first) = p.first() else { return };
    if first < 0x80 {
        out.push(first as u8);
    } else {
        out.push(0x80 | (first >> 8) as u8);
        out.push(first as u8);
    }
    let (mut prev, mut run) = (first, 0u8);
    for &c in &p[1..] {
        if c == prev {
            if run == 63 {
                out.push(63);
                run = 1;
            } else {
                run += 1;
            }
            continue;
        }
        if run > 0 {
            out.push(run);
            run = 0;
        }
        let d = c.wrapping_sub(prev) as i16;
        if (-31..=31).contains(&d) {
            out.push(0x40 | (d as u8 & 0x3f));
        } else {
            let d = d as u16;
            out.push(0x80 | (d >> 8) as u8);
            out.push(d as u8);
        }
        prev = c;
    }
    if run > 0 {
        out.push(run);
    }
}

/// Decodes one profile written by [`encode_profile`] (or by FastK) into
/// `out`, replacing its contents.
pub fn decode_profile(b: &[u8], out: &mut Vec<u16>) -> Result<()> {
    out.clear();
    let bad = || Error::Invalid("corrupt profile encoding".into());
    let Some(&x) = b.first() else { return Ok(()) };
    let (mut d, mut i) = if x & 0x80 != 0 {
        (((x & 0x7f) as u16) << 8 | *b.get(1).ok_or_else(bad)? as u16, 2)
    } else {
        (x as u16, 1)
    };
    out.push(d);
    while i < b.len() {
        let x = b[i];
        i += 1;
        if x & 0xc0 == 0 {
            out.extend(std::iter::repeat_n(d, x as usize));
            continue;
        }
        if x & 0x80 != 0 {
            let hi = if x & 0x40 != 0 { (x as u16) << 8 } else { ((x as u16) << 8) & 0x7fff };
            let v = hi | *b.get(i).ok_or_else(bad)? as u16;
            i += 1;
            d = d.wrapping_add(v) & 0x7fff;
        } else if x & 0x20 != 0 {
            d = d.wrapping_add((x & 0x1f) as u16 | 0xffe0);
        } else {
            d = d.wrapping_add((x & 0x1f) as u16);
        }
        out.push(d);
    }
    Ok(())
}

/// Settings for writing profiles ([`Counts::write_profiles`](crate::Counts::write_profiles),
/// [`Table::write_profiles`](crate::Table::write_profiles)).
///
/// The stub `<prefix>.prof` comes with `parts` pairs of hidden part files
/// `.<root>.pidx.N` and `.<root>.prof.N`, the sequences split into
/// contiguous ranges of about equal length. FastK writes one pair per
/// thread; mmkt's default of 1 keeps the file count low, and any number
/// reads the same.
///
/// ```
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
/// # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-writeprof", std::process::id()));
/// # std::fs::create_dir_all(&dir)?;
/// use mmkt::{Counter, ProfileOptions, Profiles, Sequences};
/// let counts = Counter::new(5)?.threads(2).count_seqs(["ACGTACGTAC"])?;
/// let seqs: Sequences = ["ACGTAC", "GGGGG", "ACG"].into_iter().collect();
/// let opts = ProfileOptions { parts: 2, threads: 2 };
/// let stub = counts.write_profiles(&seqs, dir.join("p"), &opts)?;
/// assert_eq!(stub, dir.join("p.prof"));
/// for f in [".p.pidx.1", ".p.prof.1", ".p.pidx.2", ".p.prof.2"] {
///     assert!(dir.join(f).exists());
/// }
/// let p = Profiles::open(&stub)?;
/// assert_eq!((p.get(0)?, p.get(1)?, p.get(2)?), (vec![3, 3], vec![0], vec![]));
/// # std::fs::remove_dir_all(&dir)?;
/// # Ok(()) }
/// ```
#[derive(Clone, Debug)]
pub struct ProfileOptions {
    /// Number of part-file pairs (at most one per sequence). Default 1.
    pub parts: usize,
    /// Threads (0 = all available, [`default_threads`](crate::default_threads)). Default 0.
    pub threads: usize,
}

impl Default for ProfileOptions {
    fn default() -> Self {
        ProfileOptions { parts: 1, threads: 0 }
    }
}

/// Writes the profiles of every sequence of `seqs` against `counts` in
/// FastK's layout (see [`ProfileOptions`]); returns the stub's path.
pub(crate) fn write_profiles<C: KmerCounts + ?Sized>(counts: &C, seqs: &Sequences, prefix: &Path, opts: &ProfileOptions) -> Result<PathBuf> {
    crate::util::with_threads(opts.threads, || write_profiles_here(counts, seqs, prefix, opts.parts))?
}

fn write_profiles_here<C: KmerCounts + ?Sized>(counts: &C, seqs: &Sequences, prefix: &Path, parts: usize) -> Result<PathBuf> {
    let k = counts.k();
    let parts = parts.clamp(1, seqs.len().max(1));
    let (dir, root) = split_name(prefix, "prof");
    let stub = fastk_path(prefix, "prof");
    begin_output(&stub)?;
    remove_stale_parts(prefix, "pidx", parts);
    remove_stale_parts(prefix, "prof", parts);

    // Contiguous read ranges of about equal total length.
    let total = seqs.total_bases().max(1);
    let mut bounds = vec![0usize];
    let mut acc = 0usize;
    for i in 0..seqs.len() {
        acc += seqs.get(i).len();
        if bounds.len() < parts && acc * parts >= total * bounds.len() && i + 1 < seqs.len() {
            bounds.push(i + 1);
        }
    }
    while bounds.len() < parts + 1 {
        bounds.push(seqs.len());
    }

    let prof = profile_arena(counts, seqs);
    let values = |r: usize| -> &[u16] {
        let n = seqs.get(r).len();
        if n < k { &[] } else { &prof[seqs.start(r)..seqs.start(r) + n - k + 1] }
    };
    let mut first = 0u64;
    for p in 0..parts {
        let (a, b) = (bounds[p], bounds[p + 1]);
        let ipath = dir.join(format!(".{root}.pidx.{}", p + 1));
        let ppath = dir.join(format!(".{root}.prof.{}", p + 1));
        let mut pf = std::io::BufWriter::with_capacity(1 << 20, File::create(&ppath).at(&ppath)?);
        let mut ends: Vec<i64> = Vec::with_capacity(b - a);
        let mut off = 0i64;
        // batches of reads, encoded in parallel and written in order
        let mut i = a;
        while i < b {
            let mut j = i;
            let mut bases = 0usize;
            while j < b && (j == i || bases < 1 << 22) {
                bases += seqs.get(j).len();
                j += 1;
            }
            let encoded: Vec<Vec<u8>> = (i..j)
                .into_par_iter()
                .with_min_len(16)
                .map(|r| {
                    let v = values(r);
                    let mut e = Vec::with_capacity(v.len() / 8 + 4);
                    encode_profile(v, &mut e);
                    e
                })
                .collect();
            for e in &encoded {
                pf.write_all(e).at(&ppath)?;
                off += e.len() as i64;
                ends.push(off);
            }
            i = j;
        }
        pf.flush().at(&ppath)?;
        let mut head = Vec::with_capacity(20 + 8 * ends.len());
        head.extend_from_slice(&(k as i32).to_le_bytes());
        head.extend_from_slice(&(first as i64).to_le_bytes());
        head.extend_from_slice(&(ends.len() as i64).to_le_bytes());
        for e in &ends {
            head.extend_from_slice(&e.to_le_bytes());
        }
        std::fs::write(&ipath, head).at(&ipath)?;
        first += ends.len() as u64;
    }
    let mut s = Vec::with_capacity(8);
    s.extend_from_slice(&(k as i32).to_le_bytes());
    s.extend_from_slice(&(parts as i32).to_le_bytes());
    write_atomic(&stub, &s)?;
    Ok(stub)
}

/// Profiles on disk (FastK layout, written by mmkt or FastK): read `i`'s
/// profile is decoded on request. Reads are numbered from 0 here and from 1
/// in Profex and [`print_profiles`].
///
/// ```
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
/// # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-profiles", std::process::id()));
/// # std::fs::create_dir_all(&dir)?;
/// use mmkt::{Counter, ProfileOptions, Profiles, Sequences};
/// let reads: Sequences = ["ACGTACGTAC", "TTACGTACG", "NNNNN"].into_iter().collect();
/// let counts = Counter::new(5)?.threads(2).count(&reads)?;
/// counts.write_profiles(&reads, dir.join("reads"), &ProfileOptions { parts: 2, threads: 2 })?;
///
/// let p = Profiles::open(dir.join("reads"))?; // reads.prof; the extension may be left off
/// assert_eq!((p.len(), p.k()), (3, 5));
/// assert_eq!(p.get(1)?, [1, 5, 5, 5, 5]); // TTACG once, then acgta/cgtac 5 times each
/// assert_eq!(p.get(2)?, [0]);              // NNNNN: one position, no k-mer
///
/// // decode many reads into one buffer
/// let mut buf = Vec::new();
/// let mut total = 0;
/// for i in 0..p.len() {
///     p.get_into(i, &mut buf)?;
///     total += buf.len();
/// }
/// assert_eq!(total, 6 + 5 + 1);
/// assert!(p.get(3).is_err() && p.encoded(3).is_none()); // past the end
/// # std::fs::remove_dir_all(&dir)?;
/// # Ok(()) }
/// ```
///
/// Profiles FastK wrote:
///
/// Reading profiles that FastK wrote: `fastk_out/reads.prof` and its hidden
/// parts, made from a file of reads by `FastK -p -Nfastk_out/reads reads.fq`.
///
/// ```no_run
/// # fn main() -> mmkt::Result<()> {
/// let p = mmkt::Profiles::open("fastk_out/reads")?; // FastK -p -Nfastk_out/reads reads.fq
/// let first = p.get(0)?;                             // read 1 in Profex
/// println!("{} reads, read 1 has {} k-mers", p.len(), first.len());
/// # Ok(()) }
/// ```
pub struct Profiles {
    path: PathBuf,
    k: usize,
    /// per part: compressed profiles, and the end offset of each read
    parts: Vec<(Mmap, Vec<u64>)>,
    /// `firsts[p]` = number of reads before part p; last = total
    firsts: Vec<usize>,
}

impl Profiles {
    /// Opens `<path>.prof` (the `.prof` may be left off) and its parts.
    pub fn open(path: impl AsRef<Path>) -> Result<Profiles> {
        let path = path.as_ref();
        let stub = fastk_path(path, "prof");
        let (dir, root) = split_name(path, "prof");
        let bad = |p: &Path, msg: &str| Error::Format { path: p.to_path_buf(), msg: msg.into() };
        let s = std::fs::read(&stub).at(&stub)?;
        if s.len() < 8 {
            return Err(bad(&stub, "profile stub is too short"));
        }
        let k = i32::from_le_bytes(s[0..4].try_into().unwrap());
        let nparts = i32::from_le_bytes(s[4..8].try_into().unwrap());
        if !(1..=4096).contains(&nparts) {
            return Err(bad(&stub, "bad number of parts"));
        }
        let mut parts = Vec::with_capacity(nparts as usize);
        let mut firsts = vec![0usize];
        for p in 1..=nparts {
            let ipath = dir.join(format!(".{root}.pidx.{p}"));
            let ppath = dir.join(format!(".{root}.prof.{p}"));
            let ix = std::fs::read(&ipath).at(&ipath)?;
            if ix.len() < 20 || i32::from_le_bytes(ix[0..4].try_into().unwrap()) != k {
                return Err(bad(&ipath, "profile index header does not match the stub"));
            }
            let n = i64::from_le_bytes(ix[12..20].try_into().unwrap());
            if n < 0 || (ix.len() as u128) != 20 + 8 * n as u128 {
                return Err(bad(&ipath, "profile index has the wrong size"));
            }
            let ends: Vec<u64> = ix[20..].chunks_exact(8).map(|c| i64::from_le_bytes(c.try_into().unwrap()) as u64).collect();
            let f = File::open(&ppath).at(&ppath)?;
            // SAFETY: read-only map of a file we do not modify.
            let m = unsafe { Mmap::map(&f) }.at(&ppath)?;
            if ends.last().is_some_and(|&e| e as usize > m.len()) || ends.windows(2).any(|w| w[0] > w[1]) {
                return Err(bad(&ppath, "profile index points past the data"));
            }
            firsts.push(firsts.last().unwrap() + ends.len());
            parts.push((m, ends));
        }
        Ok(Profiles { path: stub, k: k as usize, parts, firsts })
    }

    /// The stub's path.
    pub fn path(&self) -> &Path {
        &self.path
    }

    /// The k-mer length.
    pub fn k(&self) -> usize {
        self.k
    }

    /// Number of reads (sequences) profiled.
    pub fn len(&self) -> usize {
        *self.firsts.last().unwrap()
    }

    /// Whether there are none.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The encoded profile of read `i` (0-based), as stored; `None` if
    /// `i >= len()`.
    pub fn encoded(&self, i: usize) -> Option<&[u8]> {
        if i >= self.len() {
            return None;
        }
        let p = self.firsts.partition_point(|&f| f <= i) - 1;
        let (m, ends) = &self.parts[p];
        let j = i - self.firsts[p];
        let a = if j == 0 { 0 } else { ends[j - 1] as usize };
        Some(&m[a..ends[j] as usize])
    }

    /// The profile of read `i` (0-based; Profex numbers reads from 1). An
    /// error if `i >= len()` or the profile is corrupt.
    pub fn get(&self, i: usize) -> Result<Vec<u16>> {
        let mut v = Vec::new();
        self.get_into(i, &mut v)?;
        Ok(v)
    }

    /// [`Profiles::get`] into a reused vector.
    pub fn get_into(&self, i: usize, out: &mut Vec<u16>) -> Result<()> {
        let e = self.encoded(i).ok_or_else(|| {
            Error::Invalid(format!("read {i} is outside the profiles (0..{} of {})", self.len(), self.path.display()))
        })?;
        decode_profile(e, out)
    }
}

/// How [`print_profiles`] (`mmkt prof`, Profex) prints profiles.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ProfStyle {
    /// Profex's default report.
    #[default]
    Report,
    /// `-A`: tab-separated.
    Ascii,
}

/// Prints the profiles of `reads` (0-based indices, in the order given:
/// `0..p.len()` for all) byte for byte as FastK's Profex does (`mmkt
/// prof`; Profex numbers reads from 1, so read 0 prints as "Read 1"). As a
/// report or tab-separated (`style`, Profex `-A`), every position or, with
/// `runs` (Profex `-z`), runs of equal non-zero counts as `first last
/// count` (0-based positions). An index past the end is an error, before
/// anything is printed.
///
/// ```
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
/// # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-printprof", std::process::id()));
/// # std::fs::create_dir_all(&dir)?;
/// use mmkt::{print_profiles, Counter, ProfStyle, ProfileOptions, Profiles, Sequences};
///
/// let reads = Counter::new(5)?.threads(2).count_seqs(["ACGTACGTAC", "GGGTTT", "GGGTTT"])?;
/// let contig: Sequences = ["ACGTACGGGTTTNAC"].into_iter().collect();
/// reads.write_profiles(&contig, dir.join("contig"), &ProfileOptions::default())?; // 3 3 3 0 0 0 2 2 0 0 0
/// let p = Profiles::open(dir.join("contig"))?;
/// let text = |style, runs| -> mmkt::Result<String> {
///     let mut out = Vec::new();
///     print_profiles(&mut out, &p, [0], style, runs)?;
///     Ok(String::from_utf8(out).unwrap())
/// };
///
/// // Profex -z contig 1
/// assert_eq!(text(ProfStyle::Report, true)?, "\nRead 1:\n     0 -     2 (3)\n     6 -     7 (2)\n");
/// // Profex -A -z contig 1
/// assert_eq!(text(ProfStyle::Ascii, true)?, "Read\t1\n0\t2\t3\n6\t7\t2\n");
/// // Profex contig 1: every position
/// assert!(text(ProfStyle::Report, false)?.starts_with("\nRead 1:\n     0:     3\n     1:     3\n"));
/// // Profex contig 1-2 (there is one read)
/// assert!(print_profiles(&mut Vec::new(), &p, 0..2, ProfStyle::Ascii, false).is_err());
/// # std::fs::remove_dir_all(&dir)?;
/// # Ok(()) }
/// ```
pub fn print_profiles(
    w: &mut impl Write,
    profiles: &Profiles,
    reads: impl IntoIterator<Item = usize>,
    style: ProfStyle,
    runs: bool,
) -> Result<()> {
    let reads: Vec<usize> = reads.into_iter().collect();
    if let Some(&i) = reads.iter().find(|&&i| i >= profiles.len()) {
        return Err(Error::Invalid(format!("read {i} is outside the profiles (0..{})", profiles.len())));
    }
    let mut w = std::io::BufWriter::with_capacity(1 << 20, w);
    let io = |e| Error::io(Path::new("<stdout>"), e);
    let zero_runs = runs;
    let mut p = Vec::new();
    {
        for r in reads.into_iter().map(|i| i + 1) {
            profiles.get_into(r - 1, &mut p)?;
            match style {
                ProfStyle::Ascii => writeln!(w, "Read\t{r}").map_err(io)?,
                ProfStyle::Report => write!(w, "\nRead {r}:\n").map_err(io)?,
            }
            if zero_runs {
                let mut last = 0u16;
                for (i, &c) in p.iter().enumerate() {
                    if c != last {
                        if last != 0 {
                            end_run(&mut w, style, i - 1, last).map_err(io)?;
                        }
                        if c != 0 {
                            match style {
                                ProfStyle::Ascii => write!(w, "{i}").map_err(io)?,
                                ProfStyle::Report => write!(w, " {i:5}").map_err(io)?,
                            }
                        }
                        last = c;
                    }
                }
                if last != 0 {
                    end_run(&mut w, style, p.len() - 1, last).map_err(io)?;
                }
            } else {
                for (i, &c) in p.iter().enumerate() {
                    match style {
                        ProfStyle::Ascii => writeln!(w, "{c}").map_err(io)?,
                        ProfStyle::Report => writeln!(w, " {i:5}: {c:5}").map_err(io)?,
                    }
                }
            }
        }
    }
    w.flush().map_err(io)
}

fn end_run(w: &mut impl Write, style: ProfStyle, end: usize, c: u16) -> std::io::Result<()> {
    match style {
        ProfStyle::Ascii => writeln!(w, "\t{end}\t{c}"),
        ProfStyle::Report => writeln!(w, " - {end:5} ({c})"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn codec_round_trip() {
        let mut seed = 9u64;
        let mut rnd = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            seed >> 33
        };
        let mut cases: Vec<Vec<u16>> = vec![vec![], vec![0], vec![127], vec![128], vec![32767], vec![5; 200]];
        cases.push((0..5000).map(|_| (rnd() % 32768) as u16).collect());
        cases.push((0..5000).map(|i| (i / 70 % 3) as u16 * 20).collect());
        cases.push(vec![0, 32767, 0, 16384, 16383, 32, 0, 31, 62, 31, 0, 1, 0, 32767, 32736, 32735]);
        let mut walk = vec![1000u16];
        for _ in 0..5000 {
            let d = (rnd() % 81) as i32 - 40;
            walk.push((*walk.last().unwrap() as i32 + d).clamp(0, 32767) as u16);
        }
        cases.push(walk);
        for p in cases {
            let mut e = Vec::new();
            encode_profile(&p, &mut e);
            let mut d = Vec::new();
            decode_profile(&e, &mut d).unwrap();
            assert_eq!(d, p);
        }
        // runs: 1 + 63 + 63 + 4 repeats
        let mut e = Vec::new();
        encode_profile(&[7u16; 131], &mut e);
        assert_eq!(e, vec![7, 63, 63, 4]);
    }
}
