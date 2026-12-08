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
use crate::fastk::ktab::EntryReader;
use crate::fastk::{begin_output, fastk_path, remove_stale_parts, split_name, write_atomic, FastkTable};
use crate::count::{word_bits, word_size, Layout, WordSize};
use crate::fastk::ktab::TAIL;
use crate::kmer::{for_each_canonical, with_code, Code};
use crate::radix::{low, Word};
use crate::scatter::{env_bits, Combiner, Phases};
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
    fn count_bits(&self, canonical: u128) -> u16;

    /// Number of distinct k-mers held.
    fn len(&self) -> usize;

    /// Whether it holds no k-mers.
    fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Counts of many canonical k-mers at once, given as their 2-bit codes
    /// (implementations overlap the memory accesses).
    fn count_many(&self, kmers: &[u128], out: &mut [u16]) {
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
    /// [`KmerCounts::count_many`] for k <= 32, with the codes as `u64`s
    /// (the profile engine's codes there).
    fn count_many64(&self, kmers: &[u64], out: &mut [u16]);

    /// The sorted k-mers with codes in `lo..=last` and their counts,
    /// borrowed where they are stored together, else decoded into `buf`;
    /// for k <= 32.
    fn segment64<'a>(&'a self, lo: u64, last: u64, buf: &'a mut SegmentBuf<u64>) -> (&'a [u64], &'a [u16]);

    /// [`Sealed::segment64`] for k > 32. (One method per code type keeps
    /// [`KmerCounts`] usable as a trait object.)
    fn segment128<'a>(&'a self, lo: u128, last: u128, buf: &'a mut SegmentBuf<u128>) -> (&'a [u128], &'a [u16]);

    /// The FastK table these counts are, if they are one: the profile
    /// engine then reads it from its files ([`TableLookup`]) rather than
    /// through [`segment64`](Sealed::segment64).
    fn fastk(&self) -> Option<&FastkTable> {
        None
    }

    /// The counts in memory these are, if they are: the profile engine then
    /// answers a bucket's queries through their own lookup index rather
    /// than copying the bucket's k-mers out and indexing them again (which,
    /// with the input profiled a batch at a time, was done once a batch).
    fn in_memory(&self) -> Option<&crate::Counts> {
        None
    }
}

/// Scratch space for [`Sealed::segment64`] and [`Sealed::segment128`].
#[derive(Default, Debug)]
pub struct SegmentBuf<C> {
    pub(crate) kmers: Vec<C>,
    pub(crate) counts: Vec<u16>,
}

impl<C> SegmentBuf<C> {
    pub(crate) fn clear(&mut self) {
        self.kmers.clear();
        self.counts.clear();
    }
}

/// Fills `out` (`seq.len() - k + 1` values) with the profile of `seq`.
fn profile_slice<K: KmerCounts + ?Sized>(counts: &K, seq: &[u8], out: &mut [u16]) {
    with_code!(counts.k(), C => profile_slice_as::<K, C>(counts, seq, out))
}

/// [`profile_slice`] with k-mer codes of type `C`.
fn profile_slice_as<K: KmerCounts + ?Sized, C: Code>(counts: &K, seq: &[u8], out: &mut [u16]) {
    const B: usize = 64;
    let k = counts.k();
    debug_assert_eq!(out.len() + k - 1, seq.len());
    out.fill(0);
    let mut pos = [0usize; B];
    let mut xs = [C::default(); B];
    let mut cs = [0u16; B];
    let mut n = 0;
    for_each_canonical::<C>(seq, k, |p, x| {
        pos[n] = p;
        xs[n] = x;
        n += 1;
        if n == B {
            C::count_many(counts, &xs, &mut cs);
            for i in 0..B {
                out[pos[i]] = cs[i];
            }
            n = 0;
        }
    });
    C::count_many(counts, &xs[..n], &mut cs[..n]);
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
/// Memory: 2 bytes per input base for the profile, plus 4 (k <= 23), 8
/// (k <= 39) or 16 bytes per k-mer for the queries; rounds over ranges of
/// buckets bound the latter. Runs on the current rayon pool (the caller
/// installs its own).
pub(crate) fn profile_arena<K: KmerCounts + ?Sized>(counts: &K, seqs: &Sequences) -> Buf<u16> {
    profile_arena_with(counts, seqs, TableReading::from_env(), &mut Spare::default())
}

/// The memory of a batch's profile and queries, kept for the next batch
/// (by [`write_profiles_files`]): fresh memory costs a page fault for each
/// 4 KB as it is first written, and at --mem 12 a batch writes 5 GB.
#[derive(Default)]
pub(crate) struct Spare {
    prof: Option<Buf<u8>>,
    queries: Option<Buf<u8>>,
}

impl Spare {
    /// A buffer of `n` from `slot` (its contents as left), else a fresh
    /// zeroed one with room for a later batch's few more.
    fn take<T: Copy>(slot: &mut Option<Buf<u8>>, n: usize) -> (Buf<T>, bool) {
        match slot.take().and_then(|b| b.reuse(n)) {
            Some(b) => (b, true),
            None => (Buf::<T>::zeroed(n + n / 16).reuse(n).unwrap_or_else(|| Buf::zeroed(n)), false),
        }
    }

    /// Keeps a batch's profile for the next.
    pub(crate) fn keep_prof(&mut self, prof: Buf<u16>) {
        self.prof = prof.reuse(0);
    }
}

/// [`profile_arena`] with the way a table is read given, and the memory
/// of the last batch to reuse.
fn profile_arena_with<K: KmerCounts + ?Sized>(counts: &K, seqs: &Sequences, how: TableReading, spare: &mut Spare) -> Buf<u16> {
    // query words as the counter chooses them: u32 ones (k <= 23) take half
    // the memory of u64 words (MMKT_WORDS=64) and are as fast (2026-12, one
    // round of 2^14 buckets)
    match word_size(counts.k()) {
        WordSize::W32 => profile_engine::<K, u64, u32, 16>(counts, seqs, how, spare),
        WordSize::W64 if counts.k() <= 32 => profile_engine::<K, u64, u64, 8>(counts, seqs, how, spare),
        WordSize::W64 => profile_engine::<K, u128, u64, 8>(counts, seqs, how, spare),
        WordSize::W128 => profile_engine::<K, u128, u128, 4>(counts, seqs, how, spare),
    }
}

/// How the profile engine runs: its rounds, its replay, and how it reads a
/// FastK table ([`TableLookup`]). The defaults can be changed for
/// experiments with `MMKT_MMAP` (any value: decoded through the memory map,
/// as before 2026-12), `MMKT_PROBE_PART`, `MMKT_PROBE_RUNS`,
/// `MMKT_PROBE_LANES`, `MMKT_NOTED` and `MMKT_SBITS`.
#[derive(Clone, Copy, Debug)]
struct TableReading {
    /// decode segments through the memory map ([`Sealed::segment`])
    mmap: bool,
    /// read a bucket whole when the prefixes queried are this share of
    /// its bytes or more
    part: f64,
    /// ... or when they take more reads than this and are not all in the
    /// page cache
    runs: usize,
    /// searches run in lockstep (1, 2, 4 or 8)
    lanes: usize,
    /// in one round, replay the buckets the scatter noted
    /// ([`scatter_noting`]); `MMKT_NOTED=0` finds the k-mers again
    noted: bool,
    /// buckets a round scatters to at most (`MMKT_SBITS`: log2): 2^15,
    /// the most a count has (k39), so that a batch takes one round (at
    /// k39 2^14 took two, and 1.6x the time, 2026-12)
    streams: usize,
    /// queries a round may hold beyond [`PROFILE_MEMORY`]: a batch's (the
    /// batch size is chosen for the memory budget), so that a batch takes
    /// one round
    batch: usize,
    /// bytes of a bucket's entries read at a time ([`LOOKUP_WINDOW`];
    /// `MMKT_LOOKUP_WINDOW`)
    window: usize,
}

impl TableReading {
    fn from_env() -> TableReading {
        let env = |name: &str, d: f64| std::env::var(name).ok().and_then(|v| v.parse().ok()).unwrap_or(d);
        TableReading {
            mmap: std::env::var_os("MMKT_MMAP").is_some(),
            part: env("MMKT_PROBE_PART", 0.25),
            runs: env("MMKT_PROBE_RUNS", 8.0) as usize,
            lanes: env("MMKT_PROBE_LANES", 4.0) as usize,
            noted: std::env::var_os("MMKT_NOTED").is_none_or(|v| v != "0"),
            streams: 1 << env_bits("MMKT_SBITS").unwrap_or(15),
            batch: 0,
            window: env("MMKT_LOOKUP_WINDOW", LOOKUP_WINDOW as f64) as usize,
        }
    }
}

/// Bytes of k-mer queries a profile round holds, unless a batch's take more
/// ([`TableReading::batch`]). Each round finds every k-mer of the input
/// again (and the replay too, without [`scatter_noting`]).
const PROFILE_MEMORY: usize = 4 << 30;

/// The profile engine with k-mer codes of type `C`, queries stored as `W`
/// words (`N` to a cache line).
fn profile_engine<K: KmerCounts + ?Sized, C: Code, W: Word, const N: usize>(counts: &K, seqs: &Sequences, how: TableReading, spare: &mut Spare) -> Buf<u16> {
    let mut ph = Phases::new();
    let k = counts.k();
    let arena = seqs.arena();
    let (mut prof, reused) = Spare::take::<u16>(&mut spare.prof, arena.len());
    let threads = rayon::current_num_threads();
    let lay = Layout::new::<C>(k, threads, seqs, word_bits::<C, W>(), counts.len() as u64);
    ph.mark("p:pass1");
    let biggest = lay.tot.iter().copied().max().unwrap_or(0);
    let per = std::mem::size_of::<W>() as u64;
    let cap = (PROFILE_MEMORY as u64 / per).max(biggest).max(how.batch as u64);
    let rounds = lay.rounds(how.streams, cap);
    // in one round, the scatter notes each k-mer's bucket in the profile,
    // and the replay reads them back instead of finding the k-mers again
    let noted = rounds.len() == 1 && lay.nb < u16::MAX as usize && how.noted;
    if reused && (biggest == 0 || !noted) {
        // positions without a k-mer are 0 (a noting scatter writes them)
        prof.par_chunks_mut(1 << 20).for_each(|c| c.fill(0));
        ph.mark("p:zero");
    }
    if biggest == 0 {
        return prof;
    }
    let most = rounds.iter().map(|r| r.2).max().unwrap_or(0);
    // (every query is written before it is read)
    let (mut queries, _) = Spare::take::<W>(&mut spare.queries, most + N);
    // answers are u16s in the queries' memory: bucket j's start at u16
    // index ratio * starts[j]
    let ratio = std::mem::size_of::<W>() / 2;
    let (shift, smask) = (lay.shift, low::<C>(lay.shift));
    let pp = SyncPtr(prof.as_mut_ptr());
    // a FastK table is read from its files, not decoded segment by segment
    let table = counts.fastk().filter(|_| !how.mmap).and_then(|t| TableLookup::new::<C>(t, shift, how));

    for &(b0, b1, _) in &rounds {
        let nr = b1 - b0;
        let (starts, off) = lay.offsets(b0, b1);
        if noted {
            scatter_noting::<C, W, N>(&lay, arena, &mut queries, off.clone(), starts[nr], pp);
        } else {
            lay.scatter_off::<C, W, N>(arena, b0, b1, &mut queries, off.clone(), starts[nr]);
        }
        ph.mark("p:scatter");

        let qp = SyncPtr(queries.as_mut_ptr());
        // scratch per thread of the pool, for all the round's buckets (per
        // task of 16 buckets, each grew its own afresh)
        let scratch: Vec<std::sync::Mutex<Scratch<C>>> = (0..threads).map(|_| Default::default()).collect();
        (b0..b1).into_par_iter().with_max_len(16).for_each(|b| {
            // (a thread's own, unless it is busy further up this thread's
            // stack)
            let mut own = scratch[rayon::current_thread_index().unwrap_or(0) % threads].try_lock().ok();
            let mut fresh = None;
            let (buf, ans, lb) = match own.as_deref_mut() {
                Some(s) => s,
                None => fresh.insert(Default::default()),
            };
            {
                let j = b - b0;
                let len = starts[j + 1] - starts[j];
                if len == 0 {
                    return;
                }
                let qp = qp;
                let lo = C::from_u64(b as u64) << shift;
                // SAFETY: bucket j's queries are its own range of the
                // buffer, touched by no other task.
                let q = unsafe { qp.0.add(starts[j]) };
                match &table {
                    Some(tl) => unsafe { tl.answer(q, len, lo, shift, lb, buf, ans) },
                    None => match counts.in_memory() {
                        Some(c) => unsafe { c.answer_in_place(q, len, lo) },
                        None => {
                            let (sk, sc) = C::segment(counts, lo, lo | smask, buf);
                            unsafe { ans.answer_in_place(q, len, lo, shift, sk, sc) };
                        }
                    },
                }
            }
        });
        ph.mark("p:lookup");
        if let Some(tl) = &table {
            tl.report();
        }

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
            if noted {
                for &(s, e) in &lay.segs[r.clone()] {
                    // (bucket + 1 at each k-mer's position, 0 elsewhere)
                    for at in s..(e + 1).saturating_sub(k).max(s) {
                        // SAFETY: as below; a noted bucket is < nb = nr.
                        unsafe {
                            let v = *pp.0.add(at) as usize;
                            if v != 0 {
                                let c = cur.get_unchecked_mut(v - 1);
                                *pp.0.add(at) = *ans.get_unchecked(*c);
                                *c += 1;
                            }
                        }
                    }
                }
                return;
            }
            for &(s, e) in &lay.segs[r.clone()] {
                for_each_canonical::<C>(&arena[s..e], k, |p, x| {
                    let j = (x >> shift).index().wrapping_sub(b0);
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
        ph.mark("p:replay");
    }
    spare.queries = queries.reuse(0);
    prof
}

/// [`Layout::scatter_off`] of every bucket that also notes each k-mer's
/// bucket, plus 1, at its position in `prof`, and 0 at every other k-mer
/// start of the segments (a non-acgt base; the rest of `prof` is left as
/// it is), for a replay that reads them rather than finding the k-mers
/// again (at k 40 that took 6-7 ns a base on a thread, 2026-12). So `prof`
/// needs no zeroing first (a batch's 1 GB at --mem 12).
fn scatter_noting<C: Code, W: Word, const N: usize>(lay: &Layout, arena: &[u8], buf: &mut [W], off: Vec<Vec<usize>>, n: usize, prof: SyncPtr<u16>) {
    assert!(buf.len() >= n + N && lay.nb < u16::MAX as usize);
    let dst = SyncPtr(buf.as_mut_ptr());
    let (k, shift, smask) = (lay.k, lay.shift, low::<C>(lay.shift));
    // many buckets: batch k-mers and prefetch their lines (as the counter)
    let batched = lay.nb > 1 << 12;
    lay.chunks.par_iter().zip(off.into_par_iter()).for_each(|(r, off)| {
        let (dst, prof) = (dst, prof);
        let mut w: Combiner<W, N> = Combiner::with_discard(off, dst.0, n);
        for &(s, e) in &lay.segs[r.clone()] {
            // the segment's k-mer starts before `next` are written
            let mut next = 0usize;
            // SAFETY: s + p is a k-mer start of the arena, as long as `prof`
            // and written by this task only (as are the starts before it
            // from `next`); the bucket is < nb.
            let mut note = |p: usize, b: usize| unsafe {
                if p > next {
                    std::ptr::write_bytes(prof.0.add(s + next), 0, p - next);
                }
                *prof.0.add(s + p) = b as u16 + 1;
                next = p + 1;
            };
            if batched {
                const B: usize = 32;
                let mut bat = [(0u32, W::default()); B];
                let mut m = 0;
                for_each_canonical::<C>(&arena[s..e], k, |p, x| {
                    let b = (x >> shift).index();
                    note(p, b);
                    bat[m] = (b as u32, (x & smask).word());
                    m += 1;
                    if m == B {
                        w.push_batch(&bat);
                        m = 0;
                    }
                });
                w.push_batch(&bat[..m]);
            } else {
                for_each_canonical::<C>(&arena[s..e], k, |p, x| {
                    let b = (x >> shift).index();
                    note(p, b);
                    w.push(b, (x & smask).word());
                });
            }
            // the k-mer starts after the last k-mer
            let starts = (e - s + 1).saturating_sub(k);
            if starts > next {
                // SAFETY: as for `note`
                unsafe { std::ptr::write_bytes(prof.0.add(s + next), 0, starts - next) };
            }
        }
        w.finish();
    });
}

/// A thread's scratch for the lookups of a round's buckets.
type Scratch<C> = (SegmentBuf<C>, Answerer, LookupBuf<C>);

/// Per-thread scratch of [`TableLookup`].
#[derive(Default)]
struct LookupBuf<C> {
    /// a bucket's raw entries (as many as it has, plus [`TAIL`] bytes)
    raw: Vec<u8>,
    /// per index prefix of the bucket: queries, then where they go
    cnt: Vec<u32>,
    /// the queries' search keys grouped by index prefix (as codes, or as
    /// u64s where they fit one), and their places in the bucket
    xs: Vec<C>,
    keys: Vec<u64>,
    ix: Vec<u32>,
    /// entry ranges to read
    runs: Vec<(u64, u64)>,
    /// page residency (`mincore`)
    vec: Vec<u8>,
}

/// Answers the profile lookups of a bucket from a FastK table on disk.
///
/// The table is read from its part files ([`EntryReader`]), not through its
/// memory map: on Lustre a mapping costs a page fault per 4 KB page, and
/// faults are slow there. Profiling 2,000 HiFi reads (29 Mb) against an
/// 888 M-entry table (6.2 GB, 1.55 M pages) at 3 threads took 11-16 s with
/// the table in the page cache and 15-17 s from Lustre through the map, and
/// 2.1-2.2 s and 4.1-4.3 s reading the files (2026-12, same node).
///
/// A bucket is whole index prefixes of the table (the k-mers sharing their
/// first `4 ibyte` bases, about 50 entries each in a big table). Its
/// queries are grouped by prefix, and each group is answered by binary
/// searches among the raw entries of its prefix, which stay in the L1
/// cache meanwhile; the searches of a group run in lockstep. Nothing is
/// decoded, and only the prefixes queried are read, unless they are a
/// large share of the bucket's bytes, or need many separate reads and are
/// not in the page cache: each read from Lustre costs about 0.5 ms, so a
/// 1 Mb query took 17-18 s read prefix by prefix and 3.2-3.8 s by buckets.
///
/// Where a bucket lies within one prefix (small tables), its entries are
/// read, decoded and searched as [`Answerer`] does.
struct TableLookup<'a> {
    rd: EntryReader<'a>,
    /// bits below the table's index prefix, if a bucket is whole prefixes
    g: Option<u32>,
    how: TableReading,
    /// with `MMKT_TIMING`: thread time (ns) planning, reading, grouping and
    /// searching, and the entries read
    times: Option<[std::sync::atomic::AtomicU64; 5]>,
}

impl<'a> TableLookup<'a> {
    /// For lookups of codes of type `C` (as [`TableLookup::answer`] is
    /// given).
    fn new<C: Code>(t: &'a FastkTable, shift: u32, how: TableReading) -> Option<TableLookup<'a>> {
        let rd = EntryReader::new(t)?;
        let g = t.prefix_shift::<C>().filter(|&g| g <= shift);
        let times = std::env::var_os("MMKT_TIMING").map(|_| Default::default());
        Some(TableLookup { rd, g, how, times })
    }

    /// Prints the thread times so far (`MMKT_TIMING`).
    fn report(&self) {
        if let Some(t) = &self.times {
            let s = |i: usize| t[i].load(std::sync::atomic::Ordering::Relaxed) as f64 * 1e-9;
            eprintln!(
                "    thread time: plan {:.3}s, read {:.3}s, group {:.3}s, search {:.3}s; {} entries read",
                s(0),
                s(1),
                s(2),
                s(3),
                t[4].load(std::sync::atomic::Ordering::Relaxed)
            );
        }
    }

    /// Counts a bucket's queries per index prefix (`lb.cnt[r + 1]` for
    /// prefix `(lo >> g) + r`), and plans the reads of the prefixes with
    /// queries as runs of entries (`lb.runs`, joined when closer than a
    /// page). Returns whether to read the bucket's entries `i..j` whole
    /// instead.
    ///
    /// # Safety
    /// `q` must be valid for reads of `len` words.
    #[allow(clippy::too_many_arguments)]
    unsafe fn plan<C: Code, W: Word>(&self, g: u32, q: *const W, len: usize, lo: C, shift: u32, (i, j): (u64, u64), lb: &mut LookupBuf<C>) -> bool {
        let t = self.rd.table();
        let eb = t.entry_bytes();
        let p0 = (lo >> g).index();
        let np = 1usize << (shift - g);
        let pm = low::<u64>(shift - g);
        let cnt = &mut lb.cnt;
        cnt.clear();
        cnt.resize(np + 1, 0);
        for qi in 0..len {
            let r = (unsafe { q.add(qi).read() }.digit(g) & pm) as usize;
            cnt[r + 1] += 1;
        }
        let runs = &mut lb.runs;
        runs.clear();
        let gap = (4096 / eb) as u64;
        let mut entries = 0u64;
        for r in 0..np {
            if cnt[r + 1] == 0 {
                continue;
            }
            let (a, b) = t.prefix_entries(p0 + r);
            if a == b {
                continue;
            }
            match runs.last_mut() {
                Some(l) if a <= l.1 + gap => {
                    entries += b - l.1;
                    l.1 = b;
                }
                _ => {
                    entries += b - a;
                    runs.push((a, b));
                }
            }
        }
        entries as f64 >= self.how.part * (j - i) as f64 || (runs.len() > self.how.runs && !t.runs_cached(i, j, runs, &mut lb.vec))
    }

    /// Answers the `len` queries at `q` (bucket base `lo`, as for
    /// [`Answerer::answer_in_place`]).
    ///
    /// # Safety
    /// As [`Answerer::answer_in_place`].
    #[allow(clippy::too_many_arguments)]
    unsafe fn answer<C: Code, W: Word>(&self, q: *mut W, len: usize, lo: C, shift: u32, lb: &mut LookupBuf<C>, seg: &mut SegmentBuf<C>, ans: &mut Answerer) {
        use std::sync::atomic::Ordering::Relaxed;
        let t = self.rd.table();
        let k = t.k();
        let last = lo | low::<C>(shift);
        let (i, j) = match self.g {
            Some(g) => (t.prefix_entries((lo >> g).index()).0, t.prefix_entries((last >> g).index()).1),
            None => (t.lower_bound(lo), if last >= C::mask(k) { t.len() } else { t.lower_bound(last + C::from_u64(1)) }),
        };
        let n = (j - i) as usize;
        let out = q as *mut u16;
        if n == 0 {
            unsafe { std::ptr::write_bytes(out, 0, len) };
            return;
        }
        let eb = t.entry_bytes();
        let Some(g) = self.g else {
            if lb.raw.len() < n * eb + TAIL {
                lb.raw.resize(n * eb + TAIL, 0);
            }
            self.rd.read(i, j, &mut lb.raw[..n * eb]);
            seg.clear();
            t.decode_raw(i, &lb.raw[..n * eb + TAIL], &mut seg.kmers, &mut seg.counts);
            unsafe { ans.answer_in_place(q, len, lo, shift, &seg.kmers, &seg.counts) };
            return;
        };
        let mut clock = self.times.as_ref().map(|t| (t, std::time::Instant::now()));
        let mut tick = |phase: usize| {
            if let Some((t, at)) = clock.as_mut() {
                let now = std::time::Instant::now();
                t[phase].fetch_add((now - *at).as_nanos() as u64, Relaxed);
                *at = now;
            }
        };
        let (p0, np, pm) = ((lo >> g).index(), 1usize << (shift - g), low::<u64>(shift - g));
        // SAFETY: as for this function
        let whole = unsafe { self.plan(g, q, len, lo, shift, (i, j), lb) };
        tick(0);
        // group the queries by prefix, as their search keys: u64s where the
        // k-mer bytes of an entry fit one (k <= 44 in a big table), else
        // codes (u128s at k > 32 take twice the memory and time); then read
        // the entries and search them
        let LookupBuf { raw, cnt, xs, keys, ix, runs, .. } = lb;
        // SAFETY: as for this function
        let read = unsafe {
            if t.keys_fit_u64() {
                self.group::<u64, W>(q, len, g, (np, pm), cnt, keys, ix);
                tick(2);
                self.read_search::<u64>((i, j), p0, np, whole, (&cnt[..], &keys[..], &ix[..]), runs, raw, out, &mut tick)
            } else {
                self.group::<C, W>(q, len, g, (np, pm), cnt, xs, ix);
                tick(2);
                self.read_search::<C>((i, j), p0, np, whole, (&cnt[..], &xs[..], &ix[..]), runs, raw, out, &mut tick)
            }
        };
        if let Some(t) = &self.times {
            t[4].fetch_add(read, Relaxed);
        }
    }

    /// Groups a bucket's `len` queries at `q` by index prefix (`cnt[r +
    /// 1]` holds the queries of prefix `r` of the bucket's `np`), each as
    /// its search key of type `K` with its place; then `cnt[r]` is the end
    /// of group `r`.
    ///
    /// # Safety
    /// `q` must be valid for reads of `len` words.
    #[allow(clippy::too_many_arguments)]
    #[inline]
    unsafe fn group<K: Code, W: Word>(&self, q: *const W, len: usize, g: u32, (np, pm): (usize, u64), cnt: &mut [u32], xs: &mut Vec<K>, ix: &mut Vec<u32>) {
        let t = self.rd.table();
        // cnt[r]: first place of group r
        for r in 0..np {
            cnt[r + 1] += cnt[r];
        }
        if xs.len() < len {
            xs.resize(len, K::default());
            ix.resize(len, 0);
        }
        // the bits below the prefix (the bucket is whole prefixes)
        let km = low::<K>(g);
        for qi in 0..len {
            let w = unsafe { q.add(qi).read() };
            let r = (w.digit(g) & pm) as usize;
            let d = cnt[r] as usize;
            cnt[r] += 1;
            xs[d] = t.key(K::of_word(w) & km);
            ix[d] = qi as u32;
        }
    }

    /// Reads the entries `i..j` of a bucket of `np` index prefixes from
    /// `p0` (whole, or the `runs` planned, into `raw`) and answers its
    /// grouped queries ([`group`](Self::group)), writing answer `d` to
    /// `out[d]`; returns the entries read. A bucket of more than its
    /// window's bytes ([`LOOKUP_WINDOW`]) is read and answered a window of
    /// whole prefixes at a time. Calls `tick(1)` once read and `tick(3)` once
    /// answered.
    ///
    /// # Safety
    /// `out` must be valid for writes at every place in `ix`.
    #[allow(clippy::too_many_arguments)]
    #[inline]
    unsafe fn read_search<K: Code>(
        &self,
        (i, j): (u64, u64),
        p0: usize,
        np: usize,
        whole: bool,
        (cnt, xs, ix): (&[u32], &[K], &[u32]),
        runs: &[(u64, u64)],
        raw: &mut Vec<u8>,
        out: *mut u16,
        tick: &mut impl FnMut(usize),
    ) -> u64 {
        let t = self.rd.table();
        let eb = t.entry_bytes();
        let n = (j - i) as usize;
        let mut read = 0u64;
        let window = self.how.window;
        if n * eb <= window {
            if raw.len() < n * eb + TAIL {
                raw.resize(n * eb + TAIL, 0);
            }
            if whole {
                self.rd.read(i, j, &mut raw[..n * eb]);
                read = n as u64;
            } else {
                for &(a, b) in runs {
                    self.rd.read(a, b, &mut raw[(a - i) as usize * eb..(b - i) as usize * eb]);
                    read += b - a;
                }
            }
            tick(1);
            // SAFETY: as for this function
            unsafe { self.search_groups((0, np), i, p0, (cnt, xs, ix), raw, out) };
            tick(3);
            return read;
        }
        // the runs planned are of whole prefixes, so a window's entries to
        // read are the parts of the runs within it
        let (mut r0, mut ri) = (0, 0);
        while r0 < np {
            let a = t.prefix_entries(p0 + r0).0;
            let mut r1 = r0 + 1;
            while r1 < np && (t.prefix_entries(p0 + r1).1 - a) as usize * eb <= window {
                r1 += 1;
            }
            if cnt[r1 - 1] > if r0 == 0 { 0 } else { cnt[r0 - 1] } {
                let e = t.prefix_entries(p0 + r1 - 1).1;
                let m = (e - a) as usize;
                if raw.len() < m * eb + TAIL {
                    raw.resize(m * eb + TAIL, 0);
                }
                if whole {
                    self.rd.read(a, e, &mut raw[..m * eb]);
                    read += m as u64;
                } else {
                    while ri < runs.len() && runs[ri].1 <= a {
                        ri += 1;
                    }
                    for &(ra, rb) in runs[ri..].iter().take_while(|r| r.0 < e) {
                        let (ra, rb) = (ra.max(a), rb.min(e));
                        self.rd.read(ra, rb, &mut raw[(ra - a) as usize * eb..(rb - a) as usize * eb]);
                        read += rb - ra;
                    }
                }
                tick(1);
                // SAFETY: as for this function
                unsafe { self.search_groups((r0, r1), a, p0, (cnt, xs, ix), raw, out) };
                tick(3);
            }
            r0 = r1;
        }
        read
    }

    /// Answers the grouped queries of prefixes `r0..r1` of a bucket
    /// ([`group`](Self::group)) from `raw`, the entries from entry `base`
    /// (followed by [`TAIL`] readable bytes), writing answer `d` to
    /// `out[d]`.
    ///
    /// # Safety
    /// `out` must be valid for writes at every place in `ix`.
    #[inline]
    unsafe fn search_groups<K: Code>(&self, (r0, r1): (usize, usize), base: u64, p0: usize, (cnt, xs, ix): (&[u32], &[K], &[u32]), raw: &[u8], out: *mut u16) {
        let t = self.rd.table();
        let eb = t.entry_bytes();
        // cnt[r] is the end of group r; every query is copied, so the
        // answers may overwrite them in any order
        let mut s = if r0 == 0 { 0 } else { cnt[r0 - 1] as usize };
        for r in r0..r1 {
            let e = cnt[r] as usize;
            if e > s {
                let (a, b) = t.prefix_entries(p0 + r);
                let raw = &raw[(a - base) as usize * eb..(b - base) as usize * eb + TAIL];
                let n = (b - a) as usize;
                let (xs, ix) = (&xs[s..e], &ix[s..e]);
                // SAFETY: every ix < len
                unsafe {
                    match self.how.lanes {
                        8 => search_group::<K, 8>(t, raw, n, xs, ix, out),
                        4 => search_group::<K, 4>(t, raw, n, xs, ix, out),
                        2 => search_group::<K, 2>(t, raw, n, xs, ix, out),
                        _ => search_group::<K, 1>(t, raw, n, xs, ix, out),
                    }
                }
            }
            s = e;
        }
    }
}

/// Bytes of table entries a lookup reads at a time for one bucket: a
/// bigger bucket is read and answered in windows of whole index prefixes,
/// each searched while the bytes just read are in the core's cache. Read
/// whole, the first, A-rich buckets (~14x the mean) took ~90 MB each at
/// k64 on 26.8 Gb of HiFi, one a thread: 0.7-1.0 GB beside the batch at
/// --mem 4, which then peaked at 4.35-4.5 GiB. Profiling 200k HiFi reads
/// against that set's k48 and k64 tables (EPYC 7713, 512 KB L2 a core;
/// 2026-12), windows of 256 KB took 10-30% less lookup time than 8 MB,
/// the most with the smaller batches of --mem 4; 64 KB about as 256.
const LOOKUP_WINDOW: usize = 256 << 10;

/// Answers the queries with search keys `xs` of one index prefix (its `n`
/// raw entries), `L` at a time, writing the answer of each to
/// `out[ix[d]]`. The last few go in lockstep too, the lanes past them
/// repeating the last.
///
/// # Safety
/// `out` must be valid for writes at every `ix[d]`.
#[inline]
unsafe fn search_group<K: Code, const L: usize>(t: &FastkTable, raw: &[u8], n: usize, xs: &[K], ix: &[u32], out: *mut u16) {
    let (xc, ic) = (xs.chunks_exact(L), ix.chunks_exact(L));
    let (xr, ir) = (xc.remainder(), ic.remainder());
    for (x, i) in xc.zip(ic) {
        let v = t.search_keys_n::<K, L>(raw, n, std::array::from_fn(|l| x[l]));
        for l in 0..L {
            unsafe { out.add(i[l] as usize).write(v[l]) };
        }
    }
    if !xr.is_empty() {
        let v = t.search_keys_n::<K, L>(raw, n, std::array::from_fn(|l| xr[l.min(xr.len() - 1)]));
        for (l, &i) in ir.iter().enumerate() {
            unsafe { out.add(i as usize).write(v[l]) };
        }
    }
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
    unsafe fn answer_in_place<C: Code, W: Word>(&mut self, q: *mut W, len: usize, lo: C, shift: u32, sk: &[C], sc: &[u16]) {
        // answer i (bytes 2i..2i+2) only overlaps queries <= i, already read
        let out = q as *mut u16;
        if sk.is_empty() {
            unsafe { std::ptr::write_bytes(out, 0, len) };
            return;
        }
        let n = sk.len();
        let ib = (65 - (n as u64).leading_zeros()).min(20).min(shift);
        let isht = shift - ib;
        let imask = low::<u64>(ib);
        // ends[s]..ends[s + 1]: slot s's entries
        let ends = &mut self.ends;
        ends.clear();
        ends.resize((1 << ib) + 1, 0);
        for &x in sk {
            ends[(x.digit(isht) & imask) as usize + 1] += 1;
        }
        for s in 0..1usize << ib {
            ends[s + 1] += ends[s];
        }
        let last = n - 1;
        for qi in 0..len {
            let x = lo | C::of_word(unsafe { q.add(qi).read() });
            let s = (x.digit(isht) & imask) as usize;
            // SAFETY: s < 2^ib, so s + 1 < ends.len(); indices into sk/sc
            // are clamped to `last`.
            let (a, b) = unsafe { (*ends.get_unchecked(s) as usize, *ends.get_unchecked(s + 1) as usize) };
            let mut v = 0u16;
            for t in 0..4 {
                let i = (a + t).min(last);
                let (kx, cx) = unsafe { (*sk.get_unchecked(i), *sc.get_unchecked(i)) };
                v = std::hint::select_unpredictable((a + t < b) & (kx == x), cx, v);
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
    encode_after(first, &p[1..], out);
}

/// What [`encode_profile`] appends for `p` when `p` follows a count
/// `prev`, if `p` starts with a new count (or `prev` is the first count).
/// Where the count changes the encoder's state is just the previous count,
/// so a profile cut at such places encodes piece by piece to the same
/// bytes.
fn encode_after(prev: u16, p: &[u16], out: &mut Vec<u8>) {
    let (mut prev, mut run) = (prev, 0u8);
    for &c in p {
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

/// [`encode_profile`] on the current rayon pool: a long profile (a
/// chromosome's) is cut where its count changes, about every `piece`
/// positions, and the pieces are encoded in parallel to the same bytes.
fn encode_profile_par(p: &[u16], piece: usize, out: &mut Vec<u8>) {
    if p.len() < 2 * piece {
        return encode_profile(p, out);
    }
    let mut cuts = vec![0usize];
    let mut c = piece;
    while c < p.len() {
        // the first change at or after c
        match p[c - 1..].windows(2).position(|w| w[0] != w[1]) {
            Some(d) => {
                cuts.push(c + d);
                c += d + piece;
            }
            None => break,
        }
    }
    cuts.push(p.len());
    let pieces: Vec<Vec<u8>> = cuts
        .par_windows(2)
        .map(|w| {
            let mut e = Vec::with_capacity((w[1] - w[0]) / 8 + 4);
            if w[0] == 0 {
                encode_profile(&p[..w[1]], &mut e);
            } else {
                encode_after(p[w[0] - 1], &p[w[0]..w[1]], &mut e);
            }
            e
        })
        .collect();
    out.reserve(pieces.iter().map(|e| e.len()).sum());
    for e in &pieces {
        out.extend_from_slice(e);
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
pub(crate) fn write_profiles<K: KmerCounts + ?Sized>(counts: &K, seqs: &Sequences, prefix: &Path, opts: &ProfileOptions) -> Result<PathBuf> {
    crate::util::with_threads(opts.threads, || write_profiles_here(counts, seqs, prefix, opts.parts))?
}

fn write_profiles_here<K: KmerCounts + ?Sized>(counts: &K, seqs: &Sequences, prefix: &Path, parts: usize) -> Result<PathBuf> {
    let k = counts.k();
    let mut w = PartWriter::new(prefix, k, parts, seqs.len() as u64, seqs.total_bases() as u64)?;
    let mut ph = Phases::new();
    let prof = profile_arena(counts, seqs);
    ph.mark("profile");
    let values = |r: usize| -> &[u16] {
        let n = seqs.get(r).len();
        if n < k { &[] } else { &prof[seqs.start(r)..seqs.start(r) + n - k + 1] }
    };
    w.push_range(0..seqs.len(), values, |r| seqs.get(r).len())?;
    let stub = w.finish()?;
    ph.mark("encode");
    Ok(stub)
}

/// Writes profiles in FastK's layout as they come, in read order, each to
/// the part FastK's split puts it in: parts of about equal total length in
/// bases, which needs the number of reads and their bases up front.
pub(crate) struct PartWriter {
    prefix: PathBuf,
    dir: PathBuf,
    root: String,
    k: usize,
    parts: usize,
    /// reads, and their bases (at least 1)
    reads: u64,
    total: u64,
    /// the part being written (from 0), and the bases and reads written
    part: usize,
    acc: u64,
    done: u64,
    /// reads in the parts before this one
    first: u64,
    file: Option<(std::io::BufWriter<File>, PathBuf)>,
    ends: Vec<i64>,
    off: i64,
    /// with `MMKT_TIMING`: time encoding and writing, printed at the end
    times: Option<[std::time::Duration; 2]>,
}

impl PartWriter {
    /// Starts profiles of `reads` reads of `bases` bases in all, of
    /// k-mers of length `k`, in `parts` parts (at most one per read).
    pub(crate) fn new(prefix: &Path, k: usize, parts: usize, reads: u64, bases: u64) -> Result<PartWriter> {
        let parts = parts.clamp(1, (reads as usize).max(1));
        let (dir, root) = split_name(prefix, "prof");
        begin_output(&fastk_path(prefix, "prof"))?;
        remove_stale_parts(prefix, "pidx", parts);
        remove_stale_parts(prefix, "prof", parts);
        let mut w = PartWriter {
            prefix: prefix.to_path_buf(),
            dir,
            root,
            k,
            parts,
            reads,
            total: bases.max(1),
            part: 0,
            acc: 0,
            done: 0,
            first: 0,
            file: None,
            ends: Vec::new(),
            off: 0,
            times: std::env::var_os("MMKT_TIMING").map(|_| Default::default()),
        };
        w.open()?;
        Ok(w)
    }

    fn open(&mut self) -> Result<()> {
        let path = self.dir.join(format!(".{}.prof.{}", self.root, self.part + 1));
        let f = std::io::BufWriter::with_capacity(1 << 20, File::create(&path).at(&path)?);
        self.file = Some((f, path));
        Ok(())
    }

    /// Ends the part being written: its profiles, then its index.
    fn close(&mut self) -> Result<()> {
        let (mut f, path) = self.file.take().expect("a part is open");
        f.flush().at(&path)?;
        let ipath = self.dir.join(format!(".{}.pidx.{}", self.root, self.part + 1));
        let mut head = Vec::with_capacity(20 + 8 * self.ends.len());
        head.extend_from_slice(&(self.k as i32).to_le_bytes());
        head.extend_from_slice(&(self.first as i64).to_le_bytes());
        head.extend_from_slice(&(self.ends.len() as i64).to_le_bytes());
        for e in &self.ends {
            head.extend_from_slice(&e.to_le_bytes());
        }
        std::fs::write(&ipath, head).at(&ipath)?;
        self.first += self.ends.len() as u64;
        self.ends.clear();
        self.off = 0;
        Ok(())
    }

    /// Writes the next read's encoded profile `e`; the read has `bases`
    /// bases. FastK's split: a part ends after the read that brings the
    /// bases so far to its share, unless it is the last read.
    pub(crate) fn push(&mut self, e: &[u8], bases: usize) -> Result<()> {
        let (f, path) = self.file.as_mut().expect("a part is open");
        f.write_all(e).at(path)?;
        self.off += e.len() as i64;
        self.ends.push(self.off);
        self.acc += bases as u64;
        self.done += 1;
        let next = self.part as u128 + 1;
        if next < self.parts as u128 && self.acc as u128 * self.parts as u128 >= self.total as u128 * next && self.done < self.reads {
            self.close()?;
            self.part += 1;
            self.open()?;
        }
        Ok(())
    }

    /// Writes encoded profiles in order, each with its read's bases.
    pub(crate) fn push_group(&mut self, group: &[(Vec<u8>, usize)]) -> Result<()> {
        let t0 = self.times.map(|_| std::time::Instant::now());
        for (e, bases) in group {
            self.push(e, *bases)?;
        }
        if let (Some(t), Some(t0)) = (&mut self.times, t0) {
            t[1] += t0.elapsed();
        }
        Ok(())
    }

    /// Encodes the profiles of reads `rs` (`values(r)`, of `bases(r)`
    /// bases) in parallel, a few million bases at a time, and writes them
    /// in order.
    pub(crate) fn push_range<'a>(&mut self, rs: std::ops::Range<usize>, values: impl Fn(usize) -> &'a [u16] + Sync, bases: impl Fn(usize) -> usize) -> Result<()> {
        let mut took = std::time::Duration::ZERO;
        encode_groups(None, rs, values, bases, &mut took, |g| self.push_group(&g))?;
        if let Some(t) = &mut self.times {
            t[0] += took;
        }
        Ok(())
    }

    /// Ends the last part, writes the parts no read reached (empty), then
    /// the stub; returns its path.
    pub(crate) fn finish(mut self) -> Result<PathBuf> {
        let t0 = std::time::Instant::now();
        self.close()?;
        while self.part + 1 < self.parts {
            self.part += 1;
            self.open()?;
            self.close()?;
        }
        let mut s = Vec::with_capacity(8);
        s.extend_from_slice(&(self.k as i32).to_le_bytes());
        s.extend_from_slice(&(self.parts as i32).to_le_bytes());
        let stub = fastk_path(&self.prefix, "prof");
        write_atomic(&stub, &s)?;
        if let Some(t) = self.times {
            if !t[0].is_zero() {
                eprintln!("  {:<10} {:7.3}s", "p:encode", t[0].as_secs_f64());
            }
            eprintln!("  {:<10} {:7.3}s", "p:write", (t[1] + t0.elapsed()).as_secs_f64());
        }
        Ok(stub)
    }
}

/// Encodes the profiles of reads `rs` (`values(r)`, of `bases(r)` bases)
/// on the current rayon pool, a few million positions at a time, handing
/// each group's encodings, with their reads' bases, to `emit` in order;
/// adds the time encoding to `took`. On `pool`, else the current pool
/// (`emit` is called on this thread).
fn encode_groups<'a>(
    pool: Option<&rayon::ThreadPool>,
    rs: std::ops::Range<usize>,
    values: impl Fn(usize) -> &'a [u16] + Sync,
    bases: impl Fn(usize) -> usize,
    took: &mut std::time::Duration,
    mut emit: impl FnMut(Vec<(Vec<u8>, usize)>) -> Result<()>,
) -> Result<()> {
    let mut i = rs.start;
    while i < rs.end {
        let mut j = i;
        let mut n = 0usize;
        while j < rs.end && (j == i || n < 1 << 22) {
            n += values(j).len() + 1;
            j += 1;
        }
        let t0 = std::time::Instant::now();
        let encode = || -> Vec<(Vec<u8>, usize)> {
            (i..j)
                .into_par_iter()
                .with_min_len(16)
                .map(|r| {
                    let v = values(r);
                    let mut e = Vec::with_capacity(v.len() / 8 + 4);
                    encode_profile_par(v, 1 << 20, &mut e);
                    (e, 0)
                })
                .collect()
        };
        let mut encoded = match pool {
            Some(p) => p.install(encode),
            None => encode(),
        };
        *took += t0.elapsed();
        for (r, x) in (i..j).zip(&mut encoded) {
            x.1 = bases(r);
        }
        emit(encoded)?;
        i = j;
    }
    Ok(())
}

/// Profiles the sequences of files against `counts` as they are read, in
/// batches of about `batch` bases (never held whole), into `parts` parts
/// split as FastK splits them, which needs the number of reads and their
/// bases first: `totals`, else a first pass that only reads. A record cut
/// between batches has its profile put back together before it is encoded.
/// On `pool`. With `batch.give_back`, the heap's free pages are given back
/// after each batch.
///
/// The next batch is read while the last is profiled, on a thread of its
/// own, and the profiles are written on a third thread (`MMKT_OVERLAP=0`:
/// one step after another), so two batches of input are held.
#[allow(clippy::too_many_arguments)]
pub(crate) fn write_profiles_files<K: KmerCounts + ?Sized, P: AsRef<Path>>(
    counts: &K,
    paths: &[P],
    read: &crate::ReadOptions,
    prefix: &Path,
    parts: usize,
    totals: Option<crate::seqs::Tally>,
    batch: Batching,
    pool: &rayon::ThreadPool,
) -> Result<PathBuf> {
    let overlapped = std::env::var_os("MMKT_OVERLAP").is_none_or(|v| v != "0");
    profile_files(counts, paths, read, prefix, parts, totals, batch, pool, overlapped)
}

/// [`write_profiles_files`], its steps overlapped or not.
#[allow(clippy::too_many_arguments)]
fn profile_files<K: KmerCounts + ?Sized, P: AsRef<Path>>(
    counts: &K,
    paths: &[P],
    read: &crate::ReadOptions,
    prefix: &Path,
    parts: usize,
    totals: Option<crate::seqs::Tally>,
    batching: Batching,
    pool: &rayon::ThreadPool,
    overlapped: bool,
) -> Result<PathBuf> {
    use crate::seqs::{Batcher, Tally};
    let batch = batching.bases;
    let k = counts.k();
    let overlap = k - 1;
    let totals = match totals {
        Some(t) => t,
        None if parts <= 1 => Tally::default(),
        None => {
            let mut t = Tally::default();
            let mut sink = |s: Sequences, cut: bool| -> anyhow::Result<Sequences> {
                t.note(&s, cut, overlap);
                Ok(s)
            };
            let mut b = Batcher { target: batch, then: batch, overlap, sink: &mut sink, handed: 0 };
            let last = Sequences::read_files_batched(paths, read, &mut b)?;
            t.note(&last, false, overlap);
            t
        }
    };
    let w = PartWriter::new(prefix, k, parts, totals.records, totals.bases)?;
    let ph = Phases::new();
    let spare = Spare::default();
    // a batch's queries in one round (a batch may pass its size by a little)
    let how = TableReading { batch: batch + batch / 8, ..TableReading::from_env() };
    let mut bp = BatchProfiler { counts, k, how, pool, carry: None, spare, give_back: batching.give_back, ph, took: Default::default() };
    if !overlapped {
        // one step after another, on this thread
        let mut w = w;
        let mut emit = |g: Vec<(Vec<u8>, usize)>| w.push_group(&g);
        let mut err = None;
        let mut sink = |s: Sequences, cut: bool| -> anyhow::Result<Sequences> {
            if let Err(e) = bp.take(&s, cut, &mut emit) {
                err = Some(e);
                anyhow::bail!("profiles not written");
            }
            Ok(s)
        };
        let mut b = Batcher { target: batch, then: batch, overlap, sink: &mut sink, handed: 0 };
        let read_res = Sequences::read_files_batched(paths, read, &mut b);
        if let Some(e) = err {
            return Err(e);
        }
        bp.take(&read_res?, false, &mut emit)?;
        bp.report();
        return w.finish();
    }
    // Three threads: this one reads batches, a second profiles and encodes
    // each (on `pool`) and gives its memory back to be read into, a third
    // writes. The ends are told: a channel that closes without them means
    // a failure elsewhere, and the profiles are left unfinished (no stub).
    enum Batch {
        Next(Sequences, bool),
        End,
    }
    let stopped = || Error::Invalid("profiles not written".into());
    std::thread::scope(|sc| {
        let (gtx, grx) = std::sync::mpsc::sync_channel::<Option<Vec<(Vec<u8>, usize)>>>(4);
        let writer = sc.spawn(move || -> Result<Option<PathBuf>> {
            let mut w = w;
            loop {
                match grx.recv() {
                    Ok(Some(g)) => w.push_group(&g)?,
                    Ok(None) => return w.finish().map(Some),
                    Err(_) => return Ok(None),
                }
            }
        });
        let (btx, brx) = std::sync::mpsc::sync_channel::<Batch>(0);
        let (ftx, frx) = std::sync::mpsc::sync_channel::<Sequences>(1);
        // the memory the reader fills while the first batch is profiled
        let _ = ftx.send(Sequences::new());
        let profiler = sc.spawn(move || -> Result<()> {
            let mut emit = |g: Vec<(Vec<u8>, usize)>| gtx.send(Some(g)).map_err(|_| stopped());
            while let Ok(b) = brx.recv() {
                match b {
                    Batch::Next(s, cut) => {
                        bp.take(&s, cut, &mut emit)?;
                        // (the reader may have stopped taking memory back)
                        let _ = ftx.try_send(s);
                    }
                    Batch::End => {
                        bp.report();
                        return gtx.send(None).map_err(|_| stopped());
                    }
                }
            }
            Ok(())
        });
        let to = &btx;
        let mut sink = move |s: Sequences, cut: bool| -> anyhow::Result<Sequences> {
            to.send(Batch::Next(s, cut)).map_err(|_| anyhow::anyhow!("profiles not written"))?;
            frx.recv().map_err(|_| anyhow::anyhow!("profiles not written"))
        };
        let read_res = Sequences::read_files_batched(paths, read, &mut Batcher { target: batch, then: batch, overlap, sink: &mut sink, handed: 0 });
        // (no memory is taken back now)
        drop(sink);
        let read_res = read_res.map(|last| {
            let _ = btx.send(Batch::Next(last, false)).and_then(|_| btx.send(Batch::End));
        });
        drop(btx);
        let prof = profiler.join().unwrap_or_else(|e| std::panic::resume_unwind(e));
        let written = writer.join().unwrap_or_else(|e| std::panic::resume_unwind(e));
        // the first failure's own error: the writer's, the profiler's, then
        // the reader's (the others only see their channels close)
        let stub = written?;
        prof?;
        read_res?;
        stub.ok_or_else(stopped)
    })
}

/// The profiling of [`write_profiles_files`]' batches, one after another.
struct BatchProfiler<'a, K: ?Sized> {
    counts: &'a K,
    k: usize,
    how: TableReading,
    pool: &'a rayon::ThreadPool,
    /// a record cut at a batch's end: its profile and bases so far, and
    /// the bases the next batch repeats
    carry: Option<(Vec<u16>, usize, usize)>,
    spare: Spare,
    /// the heap's free pages given back after each batch
    give_back: bool,
    /// with `MMKT_TIMING`: the time each batch is waited for, and the time
    /// encoding
    ph: Phases,
    took: std::time::Duration,
}

impl<K: KmerCounts + ?Sized> BatchProfiler<'_, K> {
    /// Profiles a batch (`cut`: its last record goes on in the next) and
    /// hands its records' encoded profiles to `emit`, in order, each with
    /// its record's bases: a cut record's once it is whole.
    fn take(&mut self, s: &Sequences, cut: bool, emit: &mut dyn FnMut(Vec<(Vec<u8>, usize)>) -> Result<()>) -> Result<()> {
        self.ph.mark("p:read");
        let (k, overlap, pool) = (self.k, self.k - 1, self.pool);
        let prof = pool.install(|| profile_arena_with(self.counts, s, self.how, &mut self.spare));
        let n = s.len();
        let values = |r: usize| -> &[u16] {
            let len = s.get(r).len();
            if len < k { &[] } else { &prof[s.start(r)..s.start(r) + len - k + 1] }
        };
        let mut i = 0;
        let mut res = Ok(());
        if n > 0
            && let Some((mut v, mut bases, keep)) = self.carry.take()
        {
            v.extend_from_slice(values(0));
            bases += s.get(0).len() - keep;
            if cut && n == 1 {
                self.carry = Some((v, bases, s.get(0).len().min(overlap)));
                self.spare.keep_prof(prof);
                self.ph.skip();
                return Ok(());
            }
            let mut e = Vec::with_capacity(v.len() / 8 + 4);
            pool.install(|| encode_profile_par(&v, 1 << 20, &mut e));
            res = emit(vec![(e, bases)]);
            i = 1;
        }
        let end = if cut { n.saturating_sub(1) } else { n };
        if res.is_ok() {
            res = encode_groups(Some(pool), i..end.max(i), values, |r| s.get(r).len(), &mut self.took, &mut *emit);
        }
        if cut && n > i {
            let last = s.get(n - 1).len();
            self.carry = Some((values(n - 1).to_vec(), last, last.min(overlap)));
        }
        self.spare.keep_prof(prof);
        if self.give_back {
            crate::util::trim_heap();
        }
        self.ph.skip();
        res
    }

    /// Prints the time encoding (`MMKT_TIMING`).
    fn report(&self) {
        if std::env::var_os("MMKT_TIMING").is_some() {
            eprintln!("  {:<10} {:7.3}s", "p:encode", self.took.as_secs_f64());
        }
    }
}

/// How [`write_profiles_files`] takes its input: the bases of a batch, and
/// whether the heap's free pages are given back after each batch.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Batching {
    pub(crate) bases: usize,
    pub(crate) give_back: bool,
}

impl Batching {
    /// Batches for about `memory` (`mmkt profile`): with the profile (2
    /// bytes a base) and the queries (4, 8, or 16 for k >= 40), about half
    /// of it (three quarters for k >= 40).
    pub(crate) fn of(memory: usize) -> Self {
        Batching { bases: (memory / 24).clamp(16 << 20, 1 << 30), give_back: false }
    }

    /// Batches within a count's `memory` at `k`: as [`of`](Self::of), but
    /// with 16-byte queries (k >= 40) [`PROFILE_RESERVE`] kept back first,
    /// and the heap's free pages given back after each batch.
    pub(crate) fn within(memory: usize, k: usize) -> Self {
        if word_size(k) == WordSize::W128 {
            Batching { give_back: true, ..Self::of(memory.saturating_sub(PROFILE_RESERVE)) }
        } else {
            Self::of(memory)
        }
    }
}

/// Memory the profiling of batches takes besides them, kept back from a
/// count's budget at k >= 40, where the batches take three quarters. At
/// k40 --mem 4 (2026-12, 200k HiFi reads, 7 threads) the profiling took
/// 0.8-0.9 GiB besides: the lookups' buffers, the mapped program and
/// input, and heap pages freed and touched again batch after batch, which
/// glibc keeps (anon 3.6 -> 4.1 GiB over 18 batches; the profiling peaked
/// at 4.33 GiB, 4.59 with the next batch read meanwhile). With this kept
/// back and the free pages given back after each batch it peaked at 3.40
/// GiB at k40 and 3.69 at k64; 4.01 and 4.26 without giving them back.
const PROFILE_RESERVE: usize = 768 << 20;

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
    fn profile_batches_keep_room_for_wide_queries() {
        // 24 bytes a base of the budget, at least 16M and at most 1G bases;
        // within a count's budget at k >= 40 (16-byte queries) after
        // PROFILE_RESERVE, the heap given back after each batch
        let g = 1usize << 30;
        let of = |bases, give_back| Batching { bases, give_back };
        for m in [4 * g, 12 * g] {
            assert_eq!(Batching::of(m), of(m / 24, false));
            for k in [5, 21, 31, 39] {
                assert_eq!(Batching::within(m, k), of(m / 24, false), "k{k}");
            }
            for k in [40, 48, 64] {
                assert_eq!(Batching::within(m, k), of((m - PROFILE_RESERVE) / 24, true), "k{k}");
            }
        }
        assert_eq!(Batching::within(g / 2, 40), of(16 << 20, true));
        assert_eq!(Batching::of(64 * g), of(1 << 30, false));
        assert_eq!(Batching::of(0), of(16 << 20, false));
    }

    #[test]
    fn batched_profiles_equal_whole() {
        // records long and short (some cut by many batches, some shorter
        // than k), profiled from files in small batches: the same files as
        // profiling them held whole, for any number of parts
        let d = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("target/tmp").join(format!("mmkt-prof-batch-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let mut r = 41u64;
        let mut base = || {
            r = r.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            b"ACGTACGTAAACCN"[(r >> 33) as usize % 14]
        };
        let mut fa = Vec::new();
        for (i, len) in [30_000usize, 7, 0, 21, 4_999, 12_000, 3, 55_000, 600, 22].iter().cycle().take(40).enumerate() {
            fa.extend_from_slice(format!(">r{i}\n").as_bytes());
            for j in 0..*len {
                fa.push(base());
                if j % 70 == 69 {
                    fa.push(b'\n');
                }
            }
            fa.push(b'\n');
        }
        let path = d.join("r.fa");
        std::fs::write(&path, &fa).unwrap();
        let files = |p: &Path| -> Vec<(String, Vec<u8>)> {
            let (dir, root) = split_name(p, "prof");
            let mut v: Vec<(String, Vec<u8>)> = std::fs::read_dir(&dir)
                .unwrap()
                .map(|e| e.unwrap().path())
                .filter(|f| f.file_name().unwrap().to_string_lossy().contains(&root))
                .map(|f| (f.file_name().unwrap().to_string_lossy().replace(&root, "X"), std::fs::read(&f).unwrap()))
                .collect();
            v.sort();
            v
        };
        let pool = rayon::ThreadPoolBuilder::new().num_threads(3).build().unwrap();
        // batches of 5,000 bases cut records (the test's point)
        let mut cuts = 0;
        let mut sink = |s: Sequences, cut: bool| -> anyhow::Result<Sequences> {
            cuts += cut as usize;
            Ok(s)
        };
        let mut b = crate::seqs::Batcher { target: 5_000, then: 5_000, overlap: 20, sink: &mut sink, handed: 0 };
        Sequences::read_files_batched(&[&path], &crate::ReadOptions { threads: 3, ..Default::default() }, &mut b).unwrap();
        assert!(cuts > 40, "{cuts} cuts");
        for (hoco, skip) in [(false, 0), (true, 0), (true, 5)] {
            let read = crate::ReadOptions { threads: 3, hoco, skip, ..Default::default() };
            let seqs = Sequences::read_files_with(&[&path], &read).unwrap();
            for k in [5usize, 21, 40] {
                let counts = crate::Counter::new(k).unwrap().threads(3).count(&seqs).unwrap();
                // and against the counts' table on disk
                let tp = d.join(format!("t{k}"));
                counts.write_table(&tp, &crate::TableOptions { min_count: 1, parts: 2, threads: 3 }).unwrap();
                let table = crate::Table::open(&tp).unwrap();
                for parts in [1usize, 3, 4] {
                    let tag = format!("hoco {hoco} skip {skip} k {k} parts {parts}");
                    let whole = d.join(format!("w{parts}"));
                    counts.write_profiles(&seqs, &whole, &ProfileOptions { parts, threads: 3 }).unwrap();
                    let want = files(&whole);
                    assert_eq!(want.len(), 1 + 2 * parts, "{tag}");
                    for (batch, totals) in [(5_000usize, None), (9_999, None), (70_000, None), (6_000, Some(())), (1 << 30, None)] {
                        let streamed = d.join(format!("s{parts}"));
                        let tally = totals.map(|_| {
                            let mut t = crate::seqs::Tally::default();
                            t.records = seqs.len() as u64;
                            t.bases = seqs.total_bases() as u64;
                            t
                        });
                        // overlapped or not, in turn; the heap given back or not
                        let overlapped = batch % 2 == 0;
                        let batching = Batching { bases: batch, give_back: batch % 3 == 0 };
                        profile_files(&counts, &[&path], &read, &streamed, parts, tally, batching, &pool, overlapped).unwrap();
                        assert!(files(&streamed) == want, "{tag}, batches of {batch} (overlapped {overlapped}): files differ");
                    }
                    // against the table, read for each batch
                    for (batch, overlapped, give_back) in [(5_000usize, true, false), (5_000, false, true), (70_000, true, true)] {
                        let streamed = d.join(format!("s{parts}"));
                        let batching = Batching { bases: batch, give_back };
                        profile_files(&table, &[&path], &read, &streamed, parts, None, batching, &pool, overlapped).unwrap();
                        assert!(files(&streamed) == want, "{tag}, batches of {batch} against the table (overlapped {overlapped}): files differ");
                    }
                }
            }
        }
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn failed_input_leaves_no_profiles() {
        // a FASTQ record malformed after many batches: an error (the
        // reader's), not a hang, and no stub, whether the reading, profiling
        // and writing overlap or not
        let d = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("target/tmp").join(format!("mmkt-prof-fail-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let mut fq = Vec::new();
        for i in 0..400 {
            let s: Vec<u8> = (0..150).map(|j| b"ACGT"[(i * 7 + j * j) % 4]).collect();
            fq.extend_from_slice(format!("@r{i}\n").as_bytes());
            fq.extend_from_slice(&s);
            fq.extend_from_slice(b"\n+\n");
            fq.extend(std::iter::repeat_n(b'I', 150));
            fq.push(b'\n');
        }
        fq.extend_from_slice(b"@bad\nACGTACGT\n+\nII\n");
        let path = d.join("r.fq");
        std::fs::write(&path, &fq).unwrap();
        let pool = rayon::ThreadPoolBuilder::new().num_threads(3).build().unwrap();
        let read = crate::ReadOptions { threads: 3, ..Default::default() };
        let seqs: Sequences = (0..50).map(|i| vec![b"ACGT"[i % 4]; 40]).collect();
        let counts = crate::Counter::new(21).unwrap().threads(3).count(&seqs).unwrap();
        for (overlapped, parts) in [(true, 1), (true, 3), (false, 3)] {
            let out = d.join(format!("p{overlapped}{parts}"));
            let mut tally = crate::seqs::Tally::default();
            (tally.records, tally.bases) = (401, 60_008);
            let batching = Batching { bases: 2_000, give_back: parts == 3 };
            let r = profile_files(&counts, &[&path], &read, &out, parts, Some(tally), batching, &pool, overlapped);
            // the reader's own error, which names the file
            let e = r.expect_err("an error").to_string();
            assert!(e.contains("r.fq") && !e.contains("profiles not written"), "overlapped {overlapped}: {e}");
            assert!(!fastk_path(&out, "prof").exists(), "overlapped {overlapped}: a stub");
        }
        std::fs::remove_dir_all(&d).unwrap();
    }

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

    #[test]
    fn parallel_encoding_is_the_same() {
        let mut seed = 3u64;
        let mut rnd = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            seed >> 33
        };
        // runs of up to 300 equal counts (across the cuts), some long flat stretches
        let mut p: Vec<u16> = Vec::new();
        while p.len() < 200_000 {
            let c = if rnd() % 5 == 0 { 0 } else { (rnd() % 32768) as u16 };
            let n = if rnd() % 50 == 0 { 5000 } else { (rnd() % 300) as usize + 1 };
            p.extend(std::iter::repeat_n(c, n));
        }
        p.extend(std::iter::repeat_n(9, 70_000));
        for piece in [1, 2, 7, 64, 1000, 4096, 100_000, 1 << 20] {
            for len in [0, 1, 2, 3, 100, 5001, p.len()] {
                let mut a = vec![1, 2];
                let mut b = vec![1, 2];
                encode_profile(&p[..len], &mut a);
                encode_profile_par(&p[..len], piece, &mut b);
                assert!(a == b, "piece {piece}, length {len}");
            }
        }
    }

    /// Every way of reading a table gives the profiles the in-memory counts
    /// give: through the map, dense and probed buckets, the probed ones
    /// read whole or by prefix, or a window of prefixes at a time, with
    /// index prefixes of 1 and 2 bytes, buckets of whole prefixes or within
    /// one (12 threads: finer buckets), and tables split into parts and
    /// with a count cutoff.
    #[test]
    fn table_reading_agrees() {
        use crate::{Counter, Table, TableOptions};
        let mut seed = 11u64;
        let mut rnd = move || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            seed >> 33
        };
        // an N about every 300 bases
        let mut dna = |n: usize| -> Vec<u8> { (0..n).map(|_| *b"ACGT".get((rnd() % 301 / 75) as usize).unwrap_or(&b'N')).collect() };
        let dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("target/tmp").join(format!("mmkt-test-{}-table-reading", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let d = TableReading { mmap: false, part: 0.25, runs: 8, lanes: 4, noted: true, streams: 1 << 15, batch: 0, window: LOOKUP_WINDOW };
        let modes = [
            TableReading { mmap: true, noted: false, ..d },
            TableReading { part: 0.0, runs: usize::MAX, ..d },
            TableReading { part: 2.0, runs: usize::MAX, lanes: 1, ..d },
            TableReading { part: 2.0, runs: usize::MAX, lanes: 8, ..d },
            TableReading { runs: 2, lanes: 2, ..d },
            d,
            // rounds of a few buckets, k-mers found again in the replay
            TableReading { streams: 3, ..d },
            TableReading { mmap: true, streams: 5, ..d },
            TableReading { noted: false, ..d },
            // buckets read a prefix at a time, and a few at a time
            TableReading { window: 1, ..d },
            TableReading { window: 200, lanes: 2, ..d },
        ];
        // (k, bases of data, threads, min count, parts): k on both sides of
        // each change of code and word type (32/33, 38/39), and tables of
        // one and two index bytes
        for (k, n, threads, min_count, parts) in [
            (5, 3000, 2, 1, 1),
            (13, 60_000, 2, 1, 3),
            (13, 120_000, 12, 1, 2),
            (21, 350_000, 3, 1, 4),
            (31, 350_000, 2, 2, 1),
            (32, 60_000, 3, 1, 2),
            (33, 120_000, 3, 1, 2),
            (38, 60_000, 2, 1, 1),
            (39, 120_000, 12, 1, 3),
            (40, 350_000, 3, 2, 4),
            (48, 60_000, 2, 1, 2),
            (64, 350_000, 3, 1, 1),
        ] {
            // the data twice over in parts, so counts vary
            let data: Vec<Vec<u8>> = (0..20).map(|_| dna(n / 20)).collect();
            let mut all = data.clone();
            all.extend(data.iter().take(7).cloned());
            let counts = Counter::new(k).unwrap().threads(2).count_seqs(all.iter().map(|s| s.as_slice())).unwrap();
            let prefix = dir.join(format!("t{k}"));
            counts.write_table(&prefix, &TableOptions { min_count, parts, threads: 2 }).unwrap();
            let table = Table::open(&prefix).unwrap();
            let some: Vec<Vec<u8>> = vec![data[3][..300.min(data[3].len())].to_vec(), dna(500)];
            let mut many: Vec<Vec<u8>> = data.iter().step_by(2).cloned().collect();
            many.push(dna(n / 10));
            for queries in [some, many] {
                let seqs: Sequences = queries.iter().map(|s| s.as_slice()).collect();
                let want: Vec<u16> = crate::util::with_threads(threads, || {
                    let p = profile_arena_with(&counts, &seqs, modes[0], &mut Spare::default());
                    // the table holds counts >= min_count only
                    p.iter().map(|&c| if c >= min_count { c } else { 0 }).collect()
                })
                .unwrap();
                // and the counts' own profile against one looked up k-mer
                // by k-mer
                let mut naive = vec![0u16; seqs.arena().len()];
                for i in 0..seqs.len() {
                    let at = seqs.start(i);
                    for_each_canonical::<u128>(seqs.get(i), k, |p, x| {
                        let c = counts.get(crate::Kmer::from_bits(x, k)).unwrap_or(0);
                        naive[at + p] = if c >= min_count { c } else { 0 };
                    });
                }
                assert!(want == naive[..want.len()] && naive[want.len()..].iter().all(|&c| c == 0), "k {k}: profile against naive");
                for how in modes {
                    let got = crate::util::with_threads(threads, || profile_arena_with(&table, &seqs, how, &mut Spare::default()).to_vec()).unwrap();
                    assert!(got == want, "k {k}, {} queries, {threads} threads, {how:?}", seqs.len());
                }
            }
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
