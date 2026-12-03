//! Counting canonical k-mers in memory.
//!
//! 1. Cut the input into chunks (long sequences into pieces overlapping by
//!    k-1 bases) so all threads have work.
//! 2. Pass 1: every chunk counts its canonical k-mers per bucket, a bucket
//!    being the top `B` bits of the 2k-bit k-mer.
//! 3. If the k-mers fit the memory budget, one round: prefix sums give
//!    each chunk a write offset per bucket, and the k-mers are scattered
//!    through per-bucket cache-line buffers (deterministic, few TLB
//!    misses). Only the bits below the bucket are stored, so a k-mer takes
//!    a `u32` for k <= 23.
//! 4. Each bucket is sorted in cache (radix + insertion sort) and its runs
//!    counted; distinct k-mers stay at the front of the bucket's region.
//!    Buckets are in k-mer order, so the result is sorted.
//! 5. If not, the input is read once, in fills: consecutive chunks of about
//!    the budget's k-mers, scattered over all buckets, each bucket sorted
//!    and merged (with exact counts) into that bucket's distinct k-mers so
//!    far; at the end these are gathered into one table and clipped. The
//!    merges cost about the distinct k-mers per fill, so data with many
//!    repeats (reads) cost little more than in one round. (`MMKT_ROUNDS=1`
//!    gives the old way: rounds over ranges of buckets, each rescanning
//!    all of the input.)

use std::path::{Path, PathBuf};
use std::sync::Mutex;

use rayon::prelude::*;

use crate::fastk::ktab::{write_ktab, Keys, Piece};
use crate::hist::{Histogram, MAX_COUNT};
use crate::kmer::{check_k, for_each_canonical, Kmer};
use crate::radix::{leaf_sort, msd_sort, split_into, Word, LEAF_MAX};
use crate::scatter::{env_bits, plan, Combiner, Phases, Seg};
use crate::util::{default_threads, prefetch, Buf, SyncPtr};
use crate::profile::ProfileOptions;
use crate::seqs::Batcher;
use crate::{Error, Result, Sequences};

/// Default memory for the sorting buffer (4 GiB; see [`Counter::memory`]).
pub const DEFAULT_MEMORY: usize = 4 << 30;

/// Counts k-mers (FastK; `mmkt count`). Set options with the builder
/// methods, then call one of the `count_*` methods. The result is the
/// [`Counts`] of the data, from which the histogram, table and profiles
/// FastK writes are written.
///
/// ```
/// # fn main() -> mmkt::Result<()> {
/// use mmkt::Counter;
/// let counts = Counter::new(5)?
///     .threads(2)
///     .count_seqs([b"ACGTACGTAC".as_slice(), b"NNACGTAC".as_slice()])?;
/// assert_eq!(counts.len(), 2);
/// assert_eq!(counts.get("acgta".parse()?), Some(4));
/// assert_eq!(counts.get("TACGT".parse()?), Some(4)); // same canonical k-mer
/// assert_eq!(counts.get("aaaaa".parse()?), None);
/// # Ok(()) }
/// ```
///
/// From files, with FastK's `-T` (threads) and `-M` (sorting memory):
///
/// Counting one sample's reads from two sequencing lanes (`lane1.fq.gz`,
/// `lane2.fq.gz`, gzipped FASTQ) as one data set, into `kmers/sample.hist`
/// and `kmers/sample.ktab` (the directory `kmers/` must exist):
///
/// ```no_run
/// # fn main() -> mmkt::Result<()> {
/// use mmkt::Counter;
/// let counts = Counter::new(21)?
///     .threads(8)
///     .memory(12 << 30)
///     .count_files(&["lane1.fq.gz", "lane2.fq.gz"])?;
/// counts.write_hist("kmers/sample")?;
/// counts.write_table("kmers/sample", &mmkt::TableOptions::default())?;
/// # Ok(()) }
/// ```
#[derive(Clone, Debug)]
pub struct Counter {
    k: usize,
    threads: usize,
    memory: usize,
    reference: Option<std::path::PathBuf>,
}

impl Counter {
    /// A counter for k-mers of length `k` (5..=32), on all available threads.
    pub fn new(k: usize) -> Result<Counter> {
        check_k(k)?;
        Ok(Counter { k, threads: default_threads(), memory: DEFAULT_MEMORY, reference: None })
    }

    /// The reference FASTA that CRAM inputs' mapped reads are stored
    /// against, for [`count_files`](Counter::count_files) (see
    /// [`ReadOptions::reference`](crate::ReadOptions::reference); without
    /// one, the file named by the CRAM header's `@SQ UR:` tags, or the
    /// copies in `REF_PATH`).
    pub fn reference(mut self, fasta: impl Into<std::path::PathBuf>) -> Counter {
        self.reference = Some(fasta.into());
        self
    }

    /// About how many bytes the k-mer sorting buffer may take (FastK's
    /// `-M`; default [`DEFAULT_MEMORY`], 4 GiB). Inputs with more k-mers are
    /// counted a buffer's worth at a time: each part sorted and merged into
    /// the counts so far, or, once the data show many repeats (reads with
    /// coverage), added to hash tables, in parts of at most 1 GiB from then
    /// on. [`count_files`](Counter::count_files) counts the input as it
    /// reads it and never holds it whole; the methods given [`Sequences`]
    /// hold them. The counts themselves are held in memory regardless:
    /// about 6 bytes per distinct k-mer for k <= 23 and 10 above, and 9--18
    /// while in hash tables (8-byte slots, at most 7/8 full).
    pub fn memory(mut self, bytes: usize) -> Counter {
        self.memory = bytes.max(1 << 20);
        self
    }

    /// Number of threads (0 = all available, [`default_threads`]). Reading
    /// compressed input uses up to 8 of them.
    pub fn threads(mut self, n: usize) -> Counter {
        self.threads = if n == 0 { default_threads() } else { n };
        self
    }

    /// The k-mer length.
    pub fn k(&self) -> usize {
        self.k
    }

    /// Counts the k-mers of one sequence file (FASTA, FASTQ, GenBank; plain,
    /// gzip, BGZF or zstd).
    pub fn count_file(&self, path: impl AsRef<Path>) -> Result<Counts> {
        self.count_files(&[path.as_ref()])
    }

    /// Counts the k-mers of several sequence files together. Input with
    /// more k-mers than [`memory`](Counter::memory) holds is counted as it
    /// is read, a buffer's worth at a time, and never held whole.
    pub fn count_files<P: AsRef<Path>>(&self, paths: &[P]) -> Result<Counts> {
        let pool = self.pool()?;
        let (words32, mode) = choose(self.k);
        if mode.rescan || std::env::var_os("MMKT_STREAM").is_some_and(|v| v == "0") {
            let opts = crate::ReadOptions { threads: self.threads, reference: self.reference.clone() };
            let seqs = Sequences::read_files_with(paths, &opts)?;
            return Ok(pool.install(|| count_in_memory(self.k, self.threads, Input::Owned(seqs), self.memory)));
        }
        let r = self.reference.as_deref();
        if words32 {
            count_streamed::<u32, 16, P>(self.k, self.threads, self.memory, mode, paths, r, &pool)
        } else {
            count_streamed::<u64, 8, P>(self.k, self.threads, self.memory, mode, paths, r, &pool)
        }
    }

    fn pool(&self) -> Result<rayon::ThreadPool> {
        rayon::ThreadPoolBuilder::new()
            .num_threads(self.threads)
            .build()
            .map_err(|e| Error::Invalid(format!("cannot start {} threads: {e}", self.threads)))
    }

    /// Counts the k-mers of sequences given as byte strings.
    pub fn count_seqs<I, S>(&self, seqs: I) -> Result<Counts>
    where
        I: IntoIterator<Item = S>,
        S: AsRef<[u8]>,
    {
        self.count_owned(seqs.into_iter().collect())
    }

    /// Counts the k-mers of a [`Sequences`] set.
    pub fn count(&self, seqs: &Sequences) -> Result<Counts> {
        Ok(self.pool()?.install(|| count_in_memory(self.k, self.threads, Input::Borrowed(seqs), self.memory)))
    }

    /// Counts the k-mers of a [`Sequences`] set it takes over, freeing the
    /// sequences as soon as they are no longer needed (before the sort),
    /// which lowers peak memory by about a byte per base.
    pub fn count_owned(&self, seqs: Sequences) -> Result<Counts> {
        Ok(self.pool()?.install(|| count_in_memory(self.k, self.threads, Input::Owned(seqs), self.memory)))
    }
}

/// Distinct k-mers stored as the bits below their bucket: `u32` words when
/// those fit, else `u64`.
#[derive(Clone)]
enum Words {
    U32(Buf<u32>),
    U64(Buf<u64>),
}

/// Evaluates `$body` with `$ks` bound to the words' buffer, whichever type.
macro_rules! with_words {
    ($w:expr, $ks:ident => $body:expr) => {
        match $w {
            Words::U32($ks) => $body,
            Words::U64($ks) => $body,
        }
    };
}

/// A word type the engine can store k-mers in.
trait Storable: Word {
    fn wrap(b: Buf<Self>) -> Words;
}
impl Storable for u32 {
    fn wrap(b: Buf<u32>) -> Words {
        Words::U32(b)
    }
}
impl Storable for u64 {
    fn wrap(b: Buf<u64>) -> Words {
        Words::U64(b)
    }
}

#[inline(always)]
pub(crate) fn low_mask(bits: u32) -> u64 {
    if bits == 0 { 0 } else { u64::MAX >> (64 - bits) }
}

#[inline]
fn find<W: Word>(ks: &[W], x: u64) -> Option<usize> {
    ks.binary_search(&W::from_u64(x)).ok()
}

/// The counted k-mers of a data set: every distinct canonical k-mer with its
/// count (clipped at 32,767), in sorted order, and the histogram. Held in
/// memory; write it out with [`write_hist`](Counts::write_hist),
/// [`write_table`](Counts::write_table) and
/// [`write_profiles`](Counts::write_profiles).
///
/// ```
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
/// use mmkt::{Counter, Kmer, KmerCounts};
///
/// let counts = Counter::new(5)?.threads(2).count_seqs(["ACGTACGTAC", "AAAAAA"])?;
/// assert_eq!((counts.k(), counts.len()), (5, 3));
/// assert_eq!(counts.get("ttttt".parse()?), Some(2)); // = aaaaa
///
/// // by 2-bit code of the canonical form (0 if absent; KmerCounts)
/// let x: Kmer = "aaaaa".parse()?;
/// assert_eq!(counts.count_bits(x.bits()), 2);
///
/// let all: Vec<(String, u16)> = counts.iter().map(|(x, n)| (x.to_string(), n)).collect();
/// assert_eq!(all, [("aaaaa".into(), 2), ("acgta".into(), 3), ("cgtac".into(), 3)]);
/// # Ok(()) }
/// ```
#[derive(Clone)]
pub struct Counts {
    k: usize,
    hist: Histogram,
    /// Bucket `b`'s distinct k-mers, as their low `2k - bbits` bits, are
    /// `kmers[start[b]..start[b] + len[b]]`; their counts likewise.
    kmers: Words,
    counts: Buf<u16>,
    start: Vec<usize>,
    len: Vec<usize>,
    bbits: u32,
    /// Lookup index over the top `ibits` bits: `ends[s]` = one past the last
    /// k-mer of slot `s`, relative to its bucket's start; a slot starts where
    /// the previous one in its bucket ends.
    ibits: u32,
    ends: Vec<u32>,
    distinct: usize,
}

impl std::fmt::Debug for Counts {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Counts").field("k", &self.k).field("distinct", &self.distinct).finish()
    }
}

impl Counts {
    /// The k-mer length.
    pub fn k(&self) -> usize {
        self.k
    }

    /// The count histogram (what FastK writes as `.hist`).
    pub fn histogram(&self) -> &Histogram {
        &self.hist
    }

    /// Number of distinct canonical k-mers.
    pub fn len(&self) -> usize {
        self.distinct
    }

    /// Whether no k-mer was counted.
    pub fn is_empty(&self) -> bool {
        self.distinct == 0
    }

    /// Count of a k-mer (either orientation), if it occurs.
    ///
    /// # Panics
    ///
    /// If `kmer.k()` is not the counts' k.
    pub fn get(&self, kmer: Kmer) -> Option<u16> {
        assert_eq!(kmer.k(), self.k, "k-mer length differs from the counts' k");
        self.position(kmer.canonical().bits()).map(|i| self.counts[i])
    }

    /// Count of a k-mer given as the bits of its canonical form; 0 if absent.
    #[inline]
    pub(crate) fn lookup_bits(&self, bits: u64) -> u16 {
        self.position(bits).map_or(0, |i| self.counts[i])
    }

    /// Bits below the bucket.
    #[inline(always)]
    fn shift(&self) -> u32 {
        2 * self.k as u32 - self.bbits
    }

    #[inline]
    fn position(&self, bits: u64) -> Option<usize> {
        let (lo, hi) = self.slot_range(bits);
        let suffix = bits & low_mask(self.shift());
        with_words!(&self.kmers, ks => find(&ks[lo..hi], suffix)).map(|i| lo + i)
    }

    /// The range of `kmers` that holds `bits` if it is present.
    #[inline]
    fn slot_range(&self, bits: u64) -> (usize, usize) {
        let slot = (bits >> (2 * self.k as u32 - self.ibits)) as usize;
        let per_bucket = 1usize << (self.ibits - self.bbits);
        let base = self.start[slot / per_bucket];
        let lo = if slot & (per_bucket - 1) == 0 { 0 } else { self.ends[slot - 1] as usize };
        (base + lo, base + self.ends[slot] as usize)
    }

    /// The `i`th distinct k-mer of bucket `b`.
    #[inline]
    fn kmer_at(&self, b: usize, i: usize) -> u64 {
        let base = (b as u64) << self.shift();
        base | with_words!(&self.kmers, ks => ks[self.start[b] + i].to_u64())
    }

    /// The profile of every sequence of `seqs` against these counts
    /// (FastK's `-p`), written as `<prefix>.prof` plus hidden part pairs
    /// (see [`ProfileOptions`]). Returns the stub's path. `seqs` is
    /// normally the data that was counted ([`Counter::count`] borrows it).
    ///
    /// ```
    /// # fn main() -> Result<(), Box<dyn std::error::Error>> {
    /// # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-countsprof", std::process::id()));
    /// # std::fs::create_dir_all(&dir)?;
    /// use mmkt::{Counter, ProfileOptions, Profiles, Sequences};
    /// let reads: Sequences = ["ACGTACGTAC", "CGTACG"].into_iter().collect();
    /// let counts = Counter::new(5)?.threads(2).count(&reads)?;
    /// counts.write_profiles(&reads, dir.join("reads"), &ProfileOptions::default())?;
    /// let p = Profiles::open(dir.join("reads"))?;
    /// assert_eq!(p.get(1)?, [5, 5]); // CGTAC and GTACG are both cgtac: 3 + 2 times
    /// # std::fs::remove_dir_all(&dir)?;
    /// # Ok(()) }
    /// ```
    pub fn write_profiles(&self, seqs: &Sequences, prefix: impl AsRef<Path>, opts: &ProfileOptions) -> Result<PathBuf> {
        crate::profile::write_profiles(self, seqs, prefix.as_ref(), opts)
    }

    /// Every distinct canonical k-mer and its count, in sorted order.
    pub fn iter(&self) -> impl Iterator<Item = (Kmer, u16)> + '_ {
        let k = self.k;
        (0..self.start.len()).flat_map(move |b| {
            let s = self.start[b];
            (0..self.len[b]).map(move |i| (Kmer::from_bits(self.kmer_at(b, i), k), self.counts[s + i]))
        })
    }

    /// The table as consecutive sorted pieces, one per non-empty bucket.
    pub(crate) fn pieces(&self) -> Vec<Piece<'_>> {
        let sh = self.shift();
        (0..self.start.len())
            .filter(|&b| self.len[b] > 0)
            .map(|b| {
                let r = self.start[b]..self.start[b] + self.len[b];
                let keys = match &self.kmers {
                    Words::U32(ks) => Keys::U32(&ks[r.clone()]),
                    Words::U64(ks) => Keys::U64(&ks[r.clone()]),
                };
                Piece { base: (b as u64) << sh, keys, counts: &self.counts[r] }
            })
            .collect()
    }

    /// Writes the histogram as `<prefix>.hist` (FastK layout), returning
    /// its path. FastK's Histex, GeneScope.FK and [`Histogram::open`] read
    /// it.
    pub fn write_hist(&self, prefix: impl AsRef<Path>) -> Result<PathBuf> {
        self.hist.write(prefix.as_ref())
    }

    /// Writes the k-mers as a FastK table (FastK's `-t`; see
    /// [`TableOptions`]): `<prefix>.ktab` plus hidden part files
    /// `.<root>.ktab.N`. Returns the stub's path.
    ///
    /// ```
    /// # fn main() -> Result<(), Box<dyn std::error::Error>> {
    /// # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-countstab", std::process::id()));
    /// # std::fs::create_dir_all(&dir)?;
    /// use mmkt::{Counter, Table, TableOptions};
    /// let counts = Counter::new(5)?.threads(2).count_seqs(["ACGTACGTAC", "AAAAAA"])?;
    /// let all = counts.write_table(dir.join("all"), &TableOptions::default())?;
    /// assert_eq!(Table::open(&all)?.len(), 3); // aaaaa, acgta, cgtac
    ///
    /// // FastK -t3, in 2 parts: the k-mers seen 3 or more times
    /// let opts = TableOptions { min_count: 3, parts: 2, ..Default::default() };
    /// let stub = counts.write_table(dir.join("solid"), &opts)?;
    /// assert_eq!(stub, dir.join("solid.ktab"));
    /// assert!(dir.join(".solid.ktab.1").exists() && dir.join(".solid.ktab.2").exists());
    /// assert_eq!(Table::open(&stub)?.len(), 2); // acgta, cgtac
    /// # std::fs::remove_dir_all(&dir)?;
    /// # Ok(()) }
    /// ```
    pub fn write_table(&self, prefix: impl AsRef<Path>, opts: &TableOptions) -> Result<PathBuf> {
        let prefix = prefix.as_ref();
        let pieces = self.pieces();
        crate::util::with_threads(opts.threads, || write_ktab(prefix, self.k, &pieces, opts.min_count.max(1), opts.parts))??;
        Ok(crate::fastk::ktab_paths(prefix, 1).0)
    }
}

/// Settings for [`Counts::write_table`].
///
/// | FastK | `TableOptions` |
/// |---|---|
/// | `-t` | `TableOptions::default()` |
/// | `-t3` | `{ min_count: 3, .. }` |
/// | `-T8` (8 part files) | `{ parts: 8, threads: 8, .. }` |
#[derive(Clone, Debug)]
pub struct TableOptions {
    /// Leave out k-mers seen fewer times (FastK's `-t<N>`). Default 1.
    pub min_count: u16,
    /// Number of hidden part files `.<root>.ktab.N`. FastK writes one per
    /// thread; mmkt's default of 1 keeps the file count low, and any number
    /// reads the same.
    pub parts: usize,
    /// Threads (0 = all available, [`default_threads`]). Default 0.
    pub threads: usize,
}

impl Default for TableOptions {
    fn default() -> Self {
        TableOptions { min_count: 1, parts: 1, threads: 0 }
    }
}

impl crate::KmerCounts for Counts {
    fn k(&self) -> usize {
        self.k
    }

    #[inline]
    fn count_bits(&self, canonical: u64) -> u16 {
        self.lookup_bits(canonical)
    }

    fn len(&self) -> usize {
        self.distinct
    }

    fn count_many(&self, kmers: &[u64], out: &mut [u16]) {
        self.lookup_many(kmers, out)
    }
}

impl crate::profile::Sealed for Counts {
    fn segment<'a>(&'a self, lo: u64, last: u64, buf: &'a mut crate::profile::SegmentBuf) -> (&'a [u64], &'a [u16]) {
        let sh = self.shift();
        let m = low_mask(sh);
        buf.clear();
        let nb = self.start.len();
        let (b0, b1) = ((lo >> sh) as usize, ((last >> sh) as usize).min(nb - 1));
        for b in b0..=b1 {
            let (s, n) = (self.start[b], self.len[b]);
            let lo_s = if b == b0 { lo & m } else { 0 };
            let hi_s = if b == b1 { last & m } else { m };
            let base = (b as u64) << sh;
            with_words!(&self.kmers, ks => {
                let ks = &ks[s..s + n];
                let a = ks.partition_point(|w| w.to_u64() < lo_s);
                let z = ks.partition_point(|w| w.to_u64() <= hi_s);
                buf.kmers.extend(ks[a..z].iter().map(|w| base | w.to_u64()));
                buf.counts.extend_from_slice(&self.counts[s + a..s + z]);
            });
        }
        (&buf.kmers, &buf.counts)
    }
}

impl Counts {
    fn lookup_many(&self, kmers: &[u64], out: &mut [u16]) {
        // Three sweeps over a group so its cache misses overlap: slot ends,
        // then the middle of each k-mer range, then the searches.
        const G: usize = 32;
        let sh = 2 * self.k as u32 - self.ibits;
        let m = low_mask(self.shift());
        for (xs, os) in kmers.chunks(G).zip(out.chunks_mut(G)) {
            for &x in xs {
                prefetch(self.ends.as_ptr().wrapping_add(((x >> sh) as usize).wrapping_sub(1)));
            }
            let mut r = [(0usize, 0usize); G];
            for (i, &x) in xs.iter().enumerate() {
                r[i] = self.slot_range(x);
                let mid = (r[i].0 + r[i].1) / 2;
                with_words!(&self.kmers, ks => prefetch(ks.as_ptr().wrapping_add(mid)));
            }
            for (i, (&x, o)) in xs.iter().zip(os.iter_mut()).enumerate() {
                let (lo, hi) = r[i];
                *o = with_words!(&self.kmers, ks => find(&ks[lo..hi], x & m)).map_or(0, |j| self.counts[lo + j]);
            }
        }
    }
}

/// The input cut into chunks, the bucket layout, and pass-1 bucket counts
/// (shared by the counting and profile engines).
pub(crate) struct Layout {
    pub(crate) k: usize,
    kbits: u32,
    bbits: u32,
    /// Bits below the bucket (stored per k-mer).
    pub(crate) shift: u32,
    pub(crate) nb: usize,
    ibits: u32,
    pub(crate) segs: Vec<Seg>,
    pub(crate) chunks: Vec<std::ops::Range<usize>>,
    /// `rel[c][b]`: k-mers of chunk `c` in bucket `b`.
    rel: Vec<Vec<u32>>,
    /// K-mers per bucket.
    pub(crate) tot: Vec<u64>,
}

impl Layout {
    /// Plans the chunks and buckets for `word_bits`-bit words, and runs
    /// pass 1. Buckets are sized for the larger of the input's k-mers and
    /// `entries` (the size of a table to look them up in).
    pub(crate) fn new(k: usize, threads: usize, seqs: &Sequences, word_bits: u32, entries: u64) -> Layout {
        Layout::build(k, threads, seqs, |upper| bucket_bits(upper.max(entries), threads, 2 * k as u32, word_bits))
    }

    /// [`Layout::new`] with the bucket bits given (the batches of a stream
    /// share their buckets).
    fn with_bbits(k: usize, threads: usize, seqs: &Sequences, bbits: u32) -> Layout {
        Layout::build(k, threads, seqs, |_| bbits)
    }

    /// Plans the chunks, takes the bucket bits from `bits` (given the
    /// input's k-mers at most), and runs pass 1.
    fn build(k: usize, threads: usize, seqs: &Sequences, bits: impl FnOnce(u64) -> u32) -> Layout {
        let total = seqs.total_bases();
        let target = (total / (threads * 8).max(1)).clamp(1 << 16, 1 << 23);
        let (segs, chunks, upper) = plan(seqs, k, target);
        let kbits = 2 * k as u32;
        let bbits = bits(upper);
        let nb = 1usize << bbits;
        let shift = kbits - bbits;
        let ibits = index_bits(upper, bbits, kbits);

        let arena = seqs.arena();
        let rel: Vec<Vec<u32>> = chunks
            .par_iter()
            .map(|r| {
                let mut h = vec![0u32; nb];
                for &(s, e) in &segs[r.clone()] {
                    // SAFETY: the bucket of a k-mer is < nb.
                    for_each_canonical(&arena[s..e], k, |_, x| unsafe {
                        *h.get_unchecked_mut((x >> shift) as usize) += 1;
                    });
                }
                h
            })
            .collect();
        let mut tot = vec![0u64; nb];
        for h in &rel {
            for (t, &c) in tot.iter_mut().zip(h) {
                *t += c as u64;
            }
        }
        if let Some(b) = tot.iter().position(|&t| t >= u32::MAX as u64) {
            panic!("bucket {b} too large ({} k-mers)", tot[b]);
        }
        Layout { k, kbits, bbits, shift, nb, ibits, segs, chunks, rel, tot }
    }

    fn per_bucket(&self) -> usize {
        1usize << (self.ibits - self.bbits)
    }

    /// Consecutive bucket ranges `(b0, b1, k-mers)` of at most `streams`
    /// buckets and (unless one bucket is bigger) `cap` k-mers.
    pub(crate) fn rounds(&self, streams: usize, cap: u64) -> Vec<(usize, usize, usize)> {
        let mut out = Vec::new();
        let (mut b0, mut acc) = (0usize, 0u64);
        for b in 0..self.nb {
            if b > b0 && (b - b0 >= streams || acc + self.tot[b] > cap) {
                out.push((b0, b, acc as usize));
                b0 = b;
                acc = 0;
            }
            acc += self.tot[b];
        }
        out.push((b0, self.nb, acc as usize));
        out
    }

    /// Where buckets `b0..b1` go in a round's buffer: their starts (`b1 -
    /// b0 + 1` of them), and each chunk's first slot in each.
    pub(crate) fn offsets(&self, b0: usize, b1: usize) -> (Vec<usize>, Vec<Vec<usize>>) {
        let nr = b1 - b0;
        let mut starts = vec![0usize; nr + 1];
        let mut off: Vec<Vec<usize>> = (0..self.chunks.len()).map(|_| Vec::with_capacity(nr)).collect();
        for j in 0..nr {
            let mut acc = starts[j];
            for (c, h) in self.rel.iter().enumerate() {
                off[c].push(acc);
                acc += h[b0 + j] as usize;
            }
            starts[j + 1] = acc;
        }
        (starts, off)
    }

    /// Scatters the k-mers of buckets `b0..b1` into `buf`, each stored as
    /// its bits below the bucket. Returns the buckets' starts (`b1 - b0 + 1`
    /// of them); `buf` needs `N` scratch words past the last.
    fn scatter<W: Word, const N: usize>(&self, arena: &[u8], b0: usize, b1: usize, buf: &mut [W]) -> Vec<usize> {
        let (starts, off) = self.offsets(b0, b1);
        self.scatter_off::<W, N>(arena, b0, b1, buf, off, starts[b1 - b0]);
        starts
    }

    /// [`Layout::scatter`] with the offsets given (`n` k-mers in all).
    pub(crate) fn scatter_off<W: Word, const N: usize>(
        &self,
        arena: &[u8],
        b0: usize,
        b1: usize,
        buf: &mut [W],
        off: Vec<Vec<usize>>,
        n: usize,
    ) {
        self.scatter_range::<W, N>(arena, 0..self.chunks.len(), b0, b1, buf, off, n)
    }

    /// The next range of chunks ("fill") from chunk `c0` (< the number of
    /// chunks), of at most `cap` k-mers in all unless one chunk is bigger,
    /// and its k-mer count.
    fn next_fill(&self, c0: usize, cap: u64) -> (std::ops::Range<usize>, usize) {
        let mut acc = 0u64;
        for (c, h) in self.rel.iter().enumerate().skip(c0) {
            let t: u64 = h.iter().map(|&x| x as u64).sum();
            if c > c0 && acc + t > cap {
                return (c0..c, acc as usize);
            }
            acc += t;
        }
        (c0..self.rel.len(), acc as usize)
    }

    /// Scatters every bucket's k-mers of the chunks `cr` into `buf`
    /// (stored as in [`Layout::scatter`]). Returns the buckets' starts
    /// (`nb + 1` of them); `buf` needs `N` scratch words past the last.
    fn scatter_fill<W: Word, const N: usize>(&self, arena: &[u8], cr: std::ops::Range<usize>, buf: &mut [W]) -> Vec<usize> {
        let nb = self.nb;
        let mut starts = vec![0usize; nb + 1];
        let mut off: Vec<Vec<usize>> = cr.clone().map(|_| Vec::with_capacity(nb)).collect();
        for b in 0..nb {
            let mut acc = starts[b];
            for (o, h) in off.iter_mut().zip(&self.rel[cr.clone()]) {
                o.push(acc);
                acc += h[b] as usize;
            }
            starts[b + 1] = acc;
        }
        self.scatter_range::<W, N>(arena, cr, 0, nb, buf, off, starts[nb]);
        starts
    }

    /// [`Layout::scatter_off`] over the chunks `cr` only (`off` holds their
    /// offsets, one entry per chunk of `cr`).
    #[allow(clippy::too_many_arguments)]
    fn scatter_range<W: Word, const N: usize>(
        &self,
        arena: &[u8],
        cr: std::ops::Range<usize>,
        b0: usize,
        b1: usize,
        buf: &mut [W],
        off: Vec<Vec<usize>>,
        n: usize,
    ) {
        let nr = b1 - b0;
        assert!(buf.len() >= n + N);
        let dst = SyncPtr(buf.as_mut_ptr());
        let (k, shift, smask) = (self.k, self.shift, low_mask(self.shift));
        let all = nr == self.nb;
        let discard = std::env::var_os("MMKT_DISCARD").is_some();
        // many buckets: batch k-mers and prefetch their lines
        let batched = match std::env::var("MMKT_BATCH").ok().as_deref() {
            Some("0") => false,
            Some(_) => true,
            None => nr > 1 << 12,
        };
        self.chunks[cr].par_iter().zip(off.into_par_iter()).for_each(|(r, off)| {
            let dst = dst;
            let mut w: Combiner<W, N> = Combiner::with_discard(off, dst.0, n);
            for &(s, e) in &self.segs[r.clone()] {
                let a = &arena[s..e];
                if all && batched {
                    const B: usize = 32;
                    let mut bat = [(0u32, W::default()); B];
                    let mut m = 0;
                    for_each_canonical(a, k, |_, x| {
                        bat[m] = ((x >> shift) as u32, W::from_u64(x & smask));
                        m += 1;
                        if m == B {
                            w.push_batch(&bat);
                            m = 0;
                        }
                    });
                    w.push_batch(&bat[..m]);
                } else if all {
                    for_each_canonical(a, k, |_, x| w.push((x >> shift) as usize, W::from_u64(x & smask)));
                } else if discard {
                    for_each_canonical(a, k, |_, x| {
                        let j = ((x >> shift) as usize).wrapping_sub(b0);
                        w.push(j.min(nr), W::from_u64(x & smask));
                    });
                } else {
                    for_each_canonical(a, k, |_, x| {
                        let j = ((x >> shift) as usize).wrapping_sub(b0);
                        if j < nr {
                            w.push(j, W::from_u64(x & smask));
                        }
                    });
                }
            }
            w.finish();
        });
    }

    /// Sorts and counts the scattered buckets of a round (`starts` as from
    /// `scatter`): each bucket's distinct k-mers go to the front of its
    /// region of `buf`, their counts to the same offsets of `cs`, its slot
    /// ends to its `per_bucket` entries of `ends`. Returns the distinct
    /// k-mers per bucket and the true total of the clipped counts.
    fn sort<W: Word>(&self, buf: &mut [W], cs: &mut [u16], ends: &mut [u32], starts: &[usize], scratch: &[Mutex<Vec<W>>]) -> (Vec<usize>, u64) {
        let nr = starts.len() - 1;
        let per_bucket = self.per_bucket();
        let mut work = Vec::with_capacity(nr);
        {
            let (mut kr, mut cr, mut er) = (&mut buf[..starts[nr]], &mut cs[..starts[nr]], &mut ends[..nr * per_bucket]);
            for j in 0..nr {
                let len = starts[j + 1] - starts[j];
                let (a, rest) = kr.split_at_mut(len);
                kr = rest;
                let (c, rest) = cr.split_at_mut(len);
                cr = rest;
                let (e, rest) = er.split_at_mut(per_bucket);
                er = rest;
                work.push((a, c, e));
            }
        }
        let (shift, islot_shift) = (self.shift, self.kbits - self.ibits);
        let out: Vec<(usize, u64)> = work
            .into_par_iter()
            .with_max_len(1)
            .map(|(ks, c, e)| {
                let t = rayon::current_thread_index().unwrap_or(0) % scratch.len();
                let mut tmp = scratch[t].lock().unwrap();
                if tmp.len() < ks.len() {
                    tmp.resize(ks.len(), W::default());
                }
                sort_count_bucket(ks, c, e, &mut tmp[..ks.len()], shift, islot_shift)
            })
            .collect();
        (out.iter().map(|x| x.0).collect(), out.iter().map(|x| x.1).sum())
    }

    /// Adds each bucket of a fill (`starts` as from [`Layout::scatter_fill`])
    /// to the bucket's accumulator: into its hash table, or sorted and
    /// counted, then merged in while in cache. Returns the k-mers the merges
    /// found already present and the distinct k-mers they merged.
    fn add_fill<W: Word>(&self, buf: &mut [W], cs: &mut [u32], starts: &[usize], acc: &mut [Acc<W>], scratch: &[Mutex<Vec<W>>]) -> (usize, usize) {
        let nb = starts.len() - 1;
        let mut work = Vec::with_capacity(nb);
        {
            // `cs` is empty once the accumulators hash (they take no counts)
            let (mut kr, mut cr) = (&mut buf[..starts[nb]], if cs.is_empty() { cs } else { &mut cs[..starts[nb]] });
            for j in 0..nb {
                let len = starts[j + 1] - starts[j];
                let (a, rest) = kr.split_at_mut(len);
                kr = rest;
                let c: &mut [u32] = if cr.is_empty() {
                    &mut []
                } else {
                    let (c, rest) = std::mem::take(&mut cr).split_at_mut(len);
                    cr = rest;
                    c
                };
                work.push((a, c));
            }
        }
        let shift = self.shift;
        work.into_par_iter()
            .zip(acc.par_iter_mut())
            .with_max_len(1)
            .map(|((ks, c), a)| {
                if ks.is_empty() {
                    return (0, 0);
                }
                if let Some(h) = &mut a.hash {
                    h.add_all(ks);
                    return (0, 0);
                }
                let u = {
                    let t = rayon::current_thread_index().unwrap_or(0) % scratch.len();
                    let mut tmp = scratch[t].lock().unwrap();
                    if tmp.len() < ks.len() {
                        tmp.resize(ks.len(), W::default());
                    }
                    let mut e = [0u32; 1];
                    sort_count_bucket(ks, c, &mut e, &mut tmp[..ks.len()], shift, 0).0
                };
                (a.merge(&ks[..u], &c[..u]), u)
            })
            .reduce(|| (0, 0), |x, y| (x.0 + y.0, x.1 + y.1))
    }
}

/// Bucket bits for `size` k-mers: buckets of about 128K k-mers (sorted in
/// cache), 8..=12 bits, at least 10 with many threads (to balance), fewer
/// for tiny inputs; more if `word_bits` words need them (k-mer bits beyond
/// the word). `MMKT_BBITS` sets them.
fn bucket_bits(size: u64, threads: usize, kbits: u32, word_bits: u32) -> u32 {
    let lg = 64 - size.max(1).leading_zeros();
    let auto = if size < 1 << 16 { 4 } else { lg.saturating_sub(17).clamp(8, 12).max(if threads > 8 { 10 } else { 8 }) };
    let need = kbits.saturating_sub(word_bits);
    env_bits("MMKT_BBITS").unwrap_or(auto).max(need).min(kbits)
}

/// Bits of the lookup index for `n` k-mers: about 32 k-mers per slot, at
/// least the bucket bits.
fn index_bits(n: u64, bbits: u32, kbits: u32) -> u32 {
    (64 - (n / 32).max(1).leading_zeros()).clamp(bbits, (bbits + 16).min(kbits))
}

/// Frees a large buffer on a thread of its own, so that unmapping it
/// (about 0.2 s per GB) overlaps the work that follows.
fn drop_later<T: Send + 'static>(x: T) {
    if let Err(e) = std::thread::Builder::new().name("mmkt-free".into()).spawn(move || drop(x)) {
        drop(e); // no thread: the value was moved into the failed closure and is dropped with it
    }
}

/// A bucket's distinct k-mers so far and their exact counts, while the
/// input is counted in fills: sorted (`ks`, `cs`), or, for data with many
/// repeats, in a hash table that a fill's k-mers are added to unsorted.
struct Acc<W: Copy> {
    ks: Vec<W>,
    cs: Vec<u32>,
    hash: Option<Hash<W>>,
}

/// A bucket's hash table: 8-byte slots packing the key and a count when
/// the key leaves room for at least [`PACK_MIN`] count bits (u64 k-mers
/// below the bucket's prefix), else a key and a u32 count side by side.
enum Hash<W: Copy> {
    Wide(HashAcc<W>),
    Packed(PackedAcc),
}

/// Eighths of a hash table's slots that may be full before it doubles
/// (`MMKT_LOAD`, 4..=7; default 7). Most adds to a table of reads find a
/// k-mer already there, which linear probing finds in a few slots even at
/// 7/8 full: on the full HiFi read set, 7/8 took the same time as 3/4 and
/// 1.3 GB less memory (2026-12).
fn max_load() -> usize {
    static L: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *L.get_or_init(|| env_bits("MMKT_LOAD").map_or(7, |v| (v as usize).clamp(4, 7)))
}

/// Slots (a power of two) for about `n` k-mers at most [`max_load`] full.
fn table_bits(n: usize) -> u32 {
    (n.max(8) * 8 / max_load() + 1).next_power_of_two().trailing_zeros()
}

/// Bytes of words a fill takes once the accumulators hash (small in unit
/// tests, so that their small budgets shrink too).
const HASH_FILL: usize = if cfg!(test) { 64 << 10 } else { 1 << 30 };

#[cfg(test)]
thread_local! {
    /// The fill (1-based) after which this thread's last count switched to
    /// hash tables, for tests.
    static SWITCHED_AT: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Fewest count bits a packed slot may have (counts past them are carried
/// to a side table every 2^bits - 2 adds).
const PACK_MIN: u32 = 8;

impl<W: Word> Hash<W> {
    /// A table for k-mers below 2^`bits` with room for about `n`.
    fn new(n: usize, bits: u32) -> Hash<W> {
        // count bits: what the key leaves of 64, at most 32
        let cb = 64u32.saturating_sub(bits).min(32);
        let pack = W::BITS == 64 && cb >= PACK_MIN && std::env::var_os("MMKT_PACK").is_none_or(|v| v != "0");
        if pack { Hash::Packed(PackedAcc::new(n, cb)) } else { Hash::Wide(HashAcc::new(n)) }
    }

    fn len(&self) -> usize {
        match self {
            Hash::Wide(h) => h.len,
            Hash::Packed(h) => h.len,
        }
    }

    fn add(&mut self, x: W, c: u32) {
        match self {
            Hash::Wide(h) => h.add(x, c),
            Hash::Packed(h) => h.add(x.to_u64(), c as u64),
        }
    }

    fn add_all(&mut self, xs: &[W]) {
        match self {
            Hash::Wide(h) => h.add_all(xs),
            Hash::Packed(h) => h.add_all(xs),
        }
    }

    fn into_sorted(self, bits: u32) -> (Vec<W>, Vec<u32>) {
        match self {
            Hash::Wide(h) => h.into_sorted(bits),
            Hash::Packed(h) => h.into_sorted(bits),
        }
    }
}

impl<W: Copy> Default for Acc<W> {
    fn default() -> Self {
        Acc { ks: Vec::new(), cs: Vec::new(), hash: None }
    }
}

impl<W: Word> Acc<W> {
    /// Distinct k-mers so far.
    fn len(&self) -> usize {
        self.hash.as_ref().map_or(self.ks.len(), |h| h.len())
    }

    /// Moves the k-mers (below 2^`bits`) into a hash table with room for
    /// `more` new ones.
    fn switch_to_hash(&mut self, more: usize, bits: u32) {
        let mut h = Hash::new(self.ks.len() + more, bits);
        for (&x, &c) in self.ks.iter().zip(&self.cs) {
            h.add(x, c);
        }
        self.ks = Vec::new();
        self.cs = Vec::new();
        self.hash = Some(h);
    }

    /// The k-mers in order and their counts (`bits`: the k-mers' bits).
    fn into_sorted(self, bits: u32) -> (Vec<W>, Vec<u32>) {
        match self.hash {
            Some(h) => h.into_sorted(bits),
            None => (self.ks, self.cs),
        }
    }

    /// Merges in the sorted distinct k-mers `nk` with counts `nc`, adding
    /// the counts of k-mers already here, and returns how many were.
    /// Merges from the back into the grown vectors, then moves the result
    /// down over the gap left by k-mers that were in both.
    fn merge(&mut self, nk: &[W], nc: &[u32]) -> usize {
        let (a, f) = (self.ks.len(), nk.len());
        if f == 0 {
            return 0;
        }
        if self.ks.capacity() - a < f {
            // grow by at least a quarter: amortised, with little slack
            let more = f.max(a / 4);
            self.ks.reserve_exact(more);
            self.cs.reserve_exact(more);
        }
        self.ks.resize(a + f, W::default());
        self.cs.resize(a + f, 0);
        let (ks, cs) = (&mut self.ks[..], &mut self.cs[..]);
        // w >= i + j throughout, so writing at w - 1 never overwrites an
        // entry of ks[..i] not yet merged
        let (mut i, mut j, mut w) = (a, f, a + f);
        while i > 0 && j > 0 {
            let (x, y) = (ks[i - 1], nk[j - 1]);
            w -= 1;
            if x > y {
                ks[w] = x;
                cs[w] = cs[i - 1];
                i -= 1;
            } else if x < y {
                ks[w] = y;
                cs[w] = nc[j - 1];
                j -= 1;
            } else {
                ks[w] = x;
                cs[w] = cs[i - 1].saturating_add(nc[j - 1]);
                i -= 1;
                j -= 1;
            }
        }
        if j > 0 {
            ks[w - j..w].copy_from_slice(&nk[..j]);
            cs[w - j..w].copy_from_slice(&nc[..j]);
            w -= j;
        } else {
            if w > i {
                ks.copy_within(0..i, w - i);
                cs.copy_within(0..i, w - i);
            }
            w -= i;
        }
        if w > 0 {
            ks.copy_within(w..a + f, 0);
            cs.copy_within(w..a + f, 0);
            self.ks.truncate(a + f - w);
            self.cs.truncate(a + f - w);
        }
        w
    }
}

/// A slot of a [`HashAcc`]: a k-mer and its count (0: empty), packed, so a
/// `u64` k-mer takes 12 bytes.
#[derive(Clone, Copy, Default)]
#[repr(C, packed(4))]
struct Slot<W> {
    key: W,
    count: u32,
}

/// An open-addressing hash table (linear probing, at most [`max_load`] full) of
/// k-mers and their exact counts.
struct HashAcc<W: Copy> {
    /// in a mapping of its own, so that dropping it (as each bucket is
    /// gathered) returns the memory at once, which the heap may not
    slots: Buf<Slot<W>>,
    len: usize,
    bits: u32,
}

impl<W: Word> HashAcc<W> {
    /// A table with room for about `n` k-mers.
    fn new(n: usize) -> HashAcc<W> {
        let bits = table_bits(n);
        HashAcc { slots: Buf::zeroed(1 << bits), len: 0, bits }
    }

    #[inline(always)]
    fn home(&self, x: W) -> usize {
        (x.to_u64().wrapping_mul(0x9E37_79B9_7F4A_7C15) >> (64 - self.bits)) as usize
    }

    /// Adds `c` to the count of `x`.
    #[inline]
    fn add(&mut self, x: W, c: u32) {
        let mask = self.slots.len() - 1;
        let mut i = self.home(x);
        loop {
            // SAFETY: i <= mask.
            let s = unsafe { self.slots.get_unchecked_mut(i) };
            let n = s.count;
            if n == 0 {
                *s = Slot { key: x, count: c };
                self.len += 1;
                if self.len * 8 > self.slots.len() * max_load() {
                    self.grow();
                }
                return;
            }
            let key = s.key;
            if key == x {
                s.count = n.saturating_add(c);
                return;
            }
            i = (i + 1) & mask;
        }
    }

    fn grow(&mut self) {
        let old = std::mem::replace(&mut self.slots, Buf::zeroed(2 << self.bits));
        self.bits += 1;
        self.len = 0;
        for s in old.iter() {
            let (key, count) = (s.key, s.count);
            if count > 0 {
                self.add(key, count);
            }
        }
    }

    /// Counts every k-mer of `xs` once more, each slot prefetched `D`
    /// k-mers ahead so that the cache misses overlap (a fifth faster than
    /// prefetching groups of 16 in turn).
    fn add_all(&mut self, xs: &[W]) {
        const D: usize = 24;
        for &x in xs.iter().take(D) {
            prefetch(self.slots.as_ptr().wrapping_add(self.home(x)));
        }
        for (i, &x) in xs.iter().enumerate() {
            if let Some(&y) = xs.get(i + D) {
                prefetch(self.slots.as_ptr().wrapping_add(self.home(y)));
            }
            self.add(x, 1);
        }
    }

    /// The k-mers in order (sorted by their low `bits` bits) and counts.
    fn into_sorted(self, bits: u32) -> (Vec<W>, Vec<u32>) {
        let mut ks = Vec::with_capacity(self.len);
        let mut cs = Vec::with_capacity(self.len);
        for s in self.slots.iter() {
            let (key, count) = (s.key, s.count);
            if count > 0 {
                ks.push(key);
                cs.push(count);
            }
        }
        drop(self.slots);
        sort_pairs(ks, cs, bits)
    }
}

/// An open-addressing hash table like [`HashAcc`] in 8-byte slots: a slot
/// is `key << cb | f`, with `f` (`cb` bits) the count kept in the slot and
/// 0 for an empty slot. When `f` would pass 2^cb - 1, all but 1 of it is
/// carried to `big`, so a k-mer's count is `f` plus its carries.
struct PackedAcc {
    /// (in a mapping of its own, as [`HashAcc`]'s)
    slots: Buf<u64>,
    len: usize,
    bits: u32,
    cb: u32,
    big: std::collections::HashMap<u64, u64>,
}

impl PackedAcc {
    /// A table with room for about `n` k-mers, `cb` count bits per slot.
    fn new(n: usize, cb: u32) -> PackedAcc {
        debug_assert!((PACK_MIN..=32).contains(&cb));
        let bits = table_bits(n);
        PackedAcc { slots: Buf::zeroed(1 << bits), len: 0, bits, cb, big: Default::default() }
    }

    #[inline(always)]
    fn home(&self, x: u64) -> usize {
        (x.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> (64 - self.bits)) as usize
    }

    /// Adds `c` (> 0) to the count of `x` (below 2^(64 - cb)).
    #[inline]
    fn add(&mut self, x: u64, c: u64) {
        let (cb, mask) = (self.cb, self.slots.len() - 1);
        let full = (1u64 << cb) - 1;
        let mut i = self.home(x);
        loop {
            // SAFETY: i <= mask.
            let s = unsafe { self.slots.get_unchecked_mut(i) };
            if *s == 0 {
                *s = x << cb | c.min(full);
                if c > full {
                    *self.big.entry(x).or_insert(0) += c - full;
                }
                self.len += 1;
                if self.len * 8 > self.slots.len() * max_load() {
                    self.grow();
                }
                return;
            }
            if *s >> cb == x {
                let f = (*s & full) + c;
                if f <= full {
                    *s += c;
                } else {
                    // keep 1 in the slot (0 would mark it empty)
                    *s = x << cb | 1;
                    *self.big.entry(x).or_insert(0) += f - 1;
                }
                return;
            }
            i = (i + 1) & mask;
        }
    }

    /// Doubles the table; slots move whole (carries stay in `big`).
    fn grow(&mut self) {
        let old = std::mem::replace(&mut self.slots, Buf::zeroed(2 << self.bits));
        self.bits += 1;
        let (cb, mask) = (self.cb, self.slots.len() - 1);
        for &s in old.iter() {
            if s != 0 {
                let mut i = self.home(s >> cb);
                // SAFETY: i <= mask.
                while unsafe { *self.slots.get_unchecked(i) } != 0 {
                    i = (i + 1) & mask;
                }
                self.slots[i] = s;
            }
        }
    }

    /// Counts every k-mer of `xs` once more, prefetching as
    /// [`HashAcc::add_all`] does.
    fn add_all<W: Word>(&mut self, xs: &[W]) {
        const D: usize = 24;
        for &x in xs.iter().take(D) {
            prefetch(self.slots.as_ptr().wrapping_add(self.home(x.to_u64())));
        }
        for (i, &x) in xs.iter().enumerate() {
            if let Some(&y) = xs.get(i + D) {
                prefetch(self.slots.as_ptr().wrapping_add(self.home(y.to_u64())));
            }
            self.add(x.to_u64(), 1);
        }
    }

    /// The k-mers in order (keys below 2^`bits`) and their exact counts
    /// (saturating at u32::MAX, as the wide table's).
    fn into_sorted<W: Word>(self, bits: u32) -> (Vec<W>, Vec<u32>) {
        let (cb, full) = (self.cb, (1u64 << self.cb) - 1);
        let mut ks = Vec::with_capacity(self.len);
        let mut cs = Vec::with_capacity(self.len);
        for &s in self.slots.iter() {
            if s != 0 {
                ks.push(W::from_u64(s >> cb));
                cs.push((s & full) as u32);
            }
        }
        drop(self.slots);
        let (ks, mut cs) = sort_pairs(ks, cs, bits);
        for (x, more) in self.big {
            let i = ks.binary_search(&W::from_u64(x)).expect("a carried k-mer has a slot");
            cs[i] = (cs[i] as u64 + more).min(u32::MAX as u64) as u32;
        }
        (ks, cs)
    }
}

/// Sorts keys (below 2^`bits`) with their counts alongside, by LSD radix
/// passes of at most 13 bits (a bucket's keys fit in cache).
fn sort_pairs<W: Word>(ks: Vec<W>, cs: Vec<u32>, bits: u32) -> (Vec<W>, Vec<u32>) {
    let n = ks.len();
    if n < 2 || bits == 0 {
        return (ks, cs);
    }
    let passes = bits.div_ceil(13);
    let d = bits.div_ceil(passes);
    let mask = (1u64 << d) - 1;
    let mut hist = vec![vec![0usize; 1 << d]; passes as usize];
    for &x in &ks {
        let v = x.to_u64();
        for (p, h) in hist.iter_mut().enumerate() {
            // SAFETY: the digit is masked below 2^d.
            unsafe { *h.get_unchecked_mut(((v >> (p as u32 * d)) & mask) as usize) += 1 };
        }
    }
    let mut a = (ks, cs);
    let mut b = (vec![W::default(); n], vec![0u32; n]);
    for (p, h) in hist.iter().enumerate() {
        if h.contains(&n) {
            continue; // every key has this digit
        }
        let mut off = vec![0usize; 1 << d];
        let mut sum = 0;
        for (o, &c) in off.iter_mut().zip(h) {
            *o = sum;
            sum += c;
        }
        let sh = p as u32 * d;
        // SAFETY: offsets come from a histogram of these keys, so each
        // lands in 0..n exactly once.
        unsafe {
            for (&x, &c) in a.0.iter().zip(&a.1) {
                let o = off.get_unchecked_mut(((x.to_u64() >> sh) & mask) as usize);
                *b.0.get_unchecked_mut(*o) = x;
                *b.1.get_unchecked_mut(*o) = c;
                *o += 1;
            }
        }
        std::mem::swap(&mut a, &mut b);
    }
    a
}

/// A bucket's lookup-slot ends from its sorted keys, as [`Runs`] makes
/// them: `es[s]` = one past the last key in slots `..=s` (slot = the key's
/// bits above `islot_shift`).
fn slot_ends<W: Word>(ks: &[W], es: &mut [u32], islot_shift: u32) {
    let mask = es.len() - 1;
    let mut s = 0;
    for (u, x) in ks.iter().enumerate() {
        let slot = (x.to_u64() >> islot_shift) as usize & mask;
        while s < slot {
            es[s] = u as u32;
            s += 1;
        }
    }
    while s <= mask {
        es[s] = ks.len() as u32;
        s += 1;
    }
}

/// Bucket bits of a `u32` word beyond which `u64` words are used (k <= 23
/// takes `u32`; one round of 2^14 write streams).
pub(crate) const U32_MAX_NEED: u32 = 14;

/// The engine's input: borrowed, or owned and dropped once scattered.
enum Input<'a> {
    Borrowed(&'a Sequences),
    Owned(Sequences),
}

impl Input<'_> {
    fn get(&self) -> &Sequences {
        match self {
            Input::Borrowed(s) => s,
            Input::Owned(s) => s,
        }
    }
}

fn count_in_memory(k: usize, threads: usize, seqs: Input, memory: usize) -> Counts {
    let (words32, mode) = choose(k);
    if words32 { engine::<u32, 16>(k, threads, seqs, memory, mode) } else { engine::<u64, 8>(k, threads, seqs, memory, mode) }
}

/// Whether k-mers are stored in `u32` words, and the [`Mode`] (from the
/// environment switches).
fn choose(k: usize) -> (bool, Mode) {
    let need = (2 * k as u32).saturating_sub(32);
    let words32 = match std::env::var("MMKT_WORDS").ok().as_deref() {
        Some("64") => false,
        Some("32") => need <= 16,
        _ => need <= U32_MAX_NEED,
    };
    let rescan = std::env::var_os("MMKT_ROUNDS").is_some();
    let hash = match std::env::var("MMKT_HASH").ok().as_deref() {
        Some("1") => Some(true),
        Some("0") => Some(false),
        _ => None,
    };
    (words32, Mode { rescan, hash })
}

/// Counts files as they are read, in batches of a fill's worth of bases
/// ([`Sequences::read_files_batched`]), each counted into a [`Filler`] with
/// the same buckets. If the input fits in one batch it is counted as
/// [`engine`] counts a set in memory.
#[allow(clippy::too_many_arguments)]
fn count_streamed<W: Storable, const N: usize, P: AsRef<Path>>(
    k: usize,
    threads: usize,
    memory: usize,
    mode: Mode,
    paths: &[P],
    reference: Option<&Path>,
    pool: &rayon::ThreadPool,
) -> Result<Counts> {
    let words = ((memory / std::mem::size_of::<W>()) as u64).max(1);
    let target = words as usize;
    // bigger than a batch: sized as for a few batches
    let bbits = bucket_bits((target as u64).saturating_mul(4), threads, 2 * k as u32, W::BITS);
    let mut filler: Option<Filler<W>> = None;
    let mut ph = Phases::new();
    let mut sink = |batch: Sequences| -> anyhow::Result<Sequences> {
        pool.install(|| {
            let lay = Layout::with_bbits(k, threads, &batch, bbits);
            ph.mark("pass1");
            filler.get_or_insert_with(|| Filler::new(&lay, words, mode.hash)).add::<N>(&lay, batch.arena(), &mut ph);
        });
        Ok(batch)
    };
    let mut b = Batcher { target, overlap: k - 1, sink: &mut sink, handed: 0 };
    let last = Sequences::read_files_batched(paths, threads, reference, &mut b)?;
    Ok(pool.install(|| match filler {
        None => engine::<W, N>(k, threads, Input::Owned(last), memory, mode),
        Some(mut f) => {
            let lay = Layout::with_bbits(k, threads, &last, bbits);
            ph.mark("pass1");
            f.add::<N>(&lay, last.arena(), &mut ph);
            drop_later(last);
            f.gather(&mut ph).into_counts(k, bbits, &mut ph)
        }
    }))
}

/// How the engine counts data bigger than its memory (switches for
/// comparisons and tests; the defaults are best).
#[derive(Clone, Copy, Default)]
struct Mode {
    /// Rounds over ranges of buckets, each rescanning the input
    /// (`MMKT_ROUNDS`), instead of fills.
    rescan: bool,
    /// Hash tables for every fill (`Some(true)`, `MMKT_HASH=1`), never
    /// (`Some(false)`), or from the third fill if the second showed many
    /// repeats (`None`).
    hash: Option<bool>,
}

/// Counts with `W` words. Data with more k-mers than fit in `memory` are
/// read once, in fills (see below), or with `rescan` in rounds over ranges
/// of buckets that each rescan the input (the old way, for comparison).
fn engine<W: Storable, const N: usize>(k: usize, threads: usize, seqs: Input, memory: usize, mode: Mode) -> Counts {
    let mut ph = Phases::new();
    let lay = Layout::new(k, threads, seqs.get(), W::BITS, 0);
    ph.mark("pass1");
    let mut seqs = Some(seqs);
    let nb = lay.nb;
    let n: usize = lay.tot.iter().sum::<u64>() as usize;
    let streams = 1usize << env_bits("MMKT_SBITS").unwrap_or(14);
    let biggest = lay.tot.iter().copied().max().unwrap_or(0);
    let words = ((memory / std::mem::size_of::<W>()) as u64).max(1);
    let cap = words.max(biggest);
    let rounds = lay.rounds(streams, cap);
    let per_bucket = lay.per_bucket();
    let mut ends = vec![0u32; nb * per_bucket];
    let scratch: Vec<Mutex<Vec<W>>> = (0..rayon::current_num_threads().max(1)).map(|_| Mutex::new(Vec::new())).collect();
    let mut start = vec![0usize; nb];
    let mut len = vec![0usize; nb];
    let mut clipped = 0u64;
    let mut ibits = lay.ibits;
    // More k-mers than the memory holds: by default the input is read once,
    // in fills of consecutive chunks (a bucket may span fills), each fill's
    // buckets sorted and merged into per-bucket accumulators; with `rescan`
    // (MMKT_ROUNDS set), rounds over ranges of buckets instead, each
    // rescanning the input.
    let fills = n as u64 > words && nb <= streams && !mode.rescan;

    let (kmers, counts) = if rounds.len() == 1 && !fills {
        // One round: count in place.
        let mut buf: Buf<W> = Buf::zeroed(n + N);
        let mut cs: Buf<u16> = Buf::zeroed(n);
        let st = lay.scatter::<W, N>(seqs.as_ref().unwrap().get().arena(), 0, nb, &mut buf);
        if matches!(seqs, Some(Input::Owned(_))) {
            // frees the input before the sort
            if let Some(Input::Owned(s)) = seqs.take() {
                drop_later(s);
            }
        }
        ph.mark("scatter");
        let (l, c) = lay.sort(&mut buf, &mut cs, &mut ends, &st, &scratch);
        // each bucket's distinct k-mers stay at its start; the rest of the
        // bucket, written by the scatter, is not needed again
        let gaps: Vec<_> = (0..nb).map(|b| st[b] + l[b]..st[b + 1]).collect();
        buf.release(&gaps);
        ph.mark("sort");
        start.copy_from_slice(&st[..nb]);
        len = l;
        clipped = c;
        (buf, cs)
    } else if fills {
        let mut f = Filler::<W>::new(&lay, words, mode.hash);
        // each fill planned as it starts (fills shrink once hashing)
        let mut c0 = 0;
        while c0 < lay.rel.len() {
            let (cr, n) = lay.next_fill(c0, f.words);
            c0 = cr.end;
            f.scatter::<N>(&lay, seqs.as_ref().unwrap().get().arena(), cr, n, &mut ph);
            if c0 == lay.rel.len() && matches!(seqs, Some(Input::Owned(_))) {
                // frees the input before the last sort
                if let Some(Input::Owned(s)) = seqs.take() {
                    drop_later(s);
                }
            }
            f.count(&lay, &mut ph);
        }
        let g = f.gather(&mut ph);
        (start, len, ends, ibits, clipped) = (g.start, g.len, g.ends, g.ibits, g.clipped);
        (g.kmers, g.counts)
    } else {
        // Rounds: count in one reused buffer, copy each round out compactly.
        let most = rounds.iter().map(|r| r.2).max().unwrap_or(0);
        let mut buf: Buf<W> = Buf::zeroed(most + N);
        let mut rcs: Buf<u16> = Buf::zeroed(most);
        let mut out_k: Buf<W> = Buf::zeroed(n);
        let mut out_c: Buf<u16> = Buf::zeroed(n);
        let (ok, oc) = (SyncPtr(out_k.as_mut_ptr()), SyncPtr(out_c.as_mut_ptr()));
        let mut cursor = 0usize;
        for &(b0, b1, _) in &rounds {
            let st = lay.scatter::<W, N>(seqs.as_ref().unwrap().get().arena(), b0, b1, &mut buf);
            ph.mark("scatter");
            let (l, c) = lay.sort(&mut buf, &mut rcs, &mut ends[b0 * per_bucket..b1 * per_bucket], &st, &scratch);
            clipped += c;
            let mut dst = Vec::with_capacity(b1 - b0);
            for (j, &lj) in l.iter().enumerate() {
                start[b0 + j] = cursor;
                len[b0 + j] = lj;
                dst.push(cursor);
                cursor += lj;
            }
            let (bk, bc): (&[W], &[u16]) = (&buf, &rcs);
            (0..b1 - b0).into_par_iter().for_each(|j| {
                let (ok, oc) = (ok, oc);
                // SAFETY: bucket j's distinct k-mers go to their own range
                // dst[j]..dst[j] + l[j] of the outputs, within n.
                unsafe {
                    std::ptr::copy_nonoverlapping(bk.as_ptr().add(st[j]), ok.0.add(dst[j]), l[j]);
                    std::ptr::copy_nonoverlapping(bc.as_ptr().add(st[j]), oc.0.add(dst[j]), l[j]);
                }
            });
            ph.mark("sort");
        }
        drop_later(buf);
        drop_later(rcs);
        (out_k, out_c)
    };
    let g = Gathered { kmers, counts, start, len, ends, ibits, clipped };
    g.into_counts(k, lay.bbits, &mut ph)
}

/// Counted k-mers before they are [`Counts`].
struct Gathered<W: Copy> {
    kmers: Buf<W>,
    counts: Buf<u16>,
    start: Vec<usize>,
    len: Vec<usize>,
    ends: Vec<u32>,
    ibits: u32,
    clipped: u64,
}

impl<W: Storable> Gathered<W> {
    /// Adds the histogram.
    fn into_counts(self, k: usize, bbits: u32, ph: &mut Phases) -> Counts {
        let Gathered { kmers, counts, start, len, ends, ibits, clipped } = self;
        let distinct: usize = len.iter().sum();
        let cs: &[u16] = &counts;
        let unique = (0..start.len())
            .into_par_iter()
            .with_min_len(64)
            .fold(
                || vec![0u64; MAX_COUNT as usize + 1],
                |mut h, b| {
                    for &c in &cs[start[b]..start[b] + len[b]] {
                        h[c as usize] += 1;
                    }
                    h
                },
            )
            .reduce(
                || vec![0u64; MAX_COUNT as usize + 1],
                |mut a, b| {
                    a.iter_mut().zip(b).for_each(|(x, y)| *x += y);
                    a
                },
            );
        ph.mark("hist");
        Counts { k, hist: Histogram::from_unique(k, &unique, clipped), kmers: W::wrap(kmers), counts, start, len, bbits, ibits, ends, distinct }
    }
}

/// Counts data bigger than its memory a fill at a time: each fill (input
/// chunks of up to `words` k-mers, for all buckets) is scattered, then each
/// bucket's part sorted and merged into the bucket's accumulator, or added
/// to its hash table once the data show repeats (see [`Filler::count`]).
/// Fills may come from one [`Layout`] or from many with the same buckets
/// (batches of a stream).
struct Filler<W: Copy> {
    words: u64,
    nb: usize,
    bbits: u32,
    kbits: u32,
    shift: u32,
    buf: Buf<W>,
    rcs: Buf<u32>,
    /// the current fill's buckets' starts in `buf`
    starts: Vec<usize>,
    acc: Vec<Acc<W>>,
    scratch: Vec<Mutex<Vec<W>>>,
    /// fills counted so far
    done: usize,
    hashing: bool,
    hash: Option<bool>,
}

impl<W: Storable> Filler<W> {
    fn new(lay: &Layout, words: u64, hash: Option<bool>) -> Filler<W> {
        Filler {
            words,
            nb: lay.nb,
            bbits: lay.bbits,
            kbits: lay.kbits,
            shift: lay.shift,
            buf: Buf::zeroed(0),
            rcs: Buf::zeroed(0),
            starts: Vec::new(),
            acc: (0..lay.nb).map(|_| Acc::default()).collect(),
            scratch: (0..rayon::current_num_threads().max(1)).map(|_| Mutex::new(Vec::new())).collect(),
            done: 0,
            hashing: false,
            hash,
        }
    }

    /// Scatters the fill of `lay`'s chunks `cr` (`n` k-mers).
    fn scatter<const N: usize>(&mut self, lay: &Layout, arena: &[u8], cr: std::ops::Range<usize>, n: usize, ph: &mut Phases) {
        debug_assert_eq!((lay.nb, lay.shift), (self.nb, self.shift));
        if self.done == 0 && self.hash == Some(true) {
            self.start_hashing(Some(n / self.nb + 1));
        }
        if self.buf.len() < n + N {
            // the first fill, or a bigger one (sized from pass 1); hash
            // tables take no counts from a fill
            drop_later(std::mem::replace(&mut self.buf, Buf::zeroed(n + N)));
            drop_later(std::mem::replace(&mut self.rcs, Buf::zeroed(if self.hashing { 0 } else { n })));
        }
        self.starts = lay.scatter_fill::<W, N>(arena, cr, &mut self.buf);
        ph.mark("scatter");
    }

    /// Counts the scattered fill into the accumulators. After any fill but
    /// the first, if its merges found at least a quarter of its k-mers
    /// already counted (data with repeats: reads with coverage), the
    /// accumulators become hash tables (or as `hash` says). Small fills of
    /// reads may only reach a quarter after a few.
    fn count(&mut self, lay: &Layout, ph: &mut Phases) {
        let (hits, merged) = lay.add_fill(&mut self.buf, &mut self.rcs, &self.starts, &mut self.acc, &self.scratch);
        ph.mark(if self.hashing { "hashadd" } else { "sortmerge" });
        if self.done >= 1 && !self.hashing && self.hash.is_none() && hits * 4 >= merged {
            self.start_hashing(None);
            ph.mark("tohash");
        }
        self.done += 1;
    }

    /// Scatters and counts every fill of `lay` over `arena`, each planned
    /// as it starts (the fill size shrinks once hashing).
    fn add<const N: usize>(&mut self, lay: &Layout, arena: &[u8], ph: &mut Phases) {
        let mut c0 = 0;
        while c0 < lay.rel.len() {
            let (cr, n) = lay.next_fill(c0, self.words);
            c0 = cr.end;
            self.scatter::<N>(lay, arena, cr, n, ph);
            self.count(lay, ph);
        }
    }

    /// Makes the accumulators hash tables with room for `per` more k-mers
    /// each. Hash tables take a fill unsorted, so a fill's size no longer
    /// matters much: fills shrink to [`HASH_FILL`] bytes of words, freeing
    /// the rest of the sort buffer (the default 4 GB is there for inputs
    /// sorted whole, such as assemblies).
    fn start_hashing(&mut self, per: Option<usize>) {
        // the buffers go first (and now, not on another thread), so that
        // they and the new tables are never held together
        drop(std::mem::replace(&mut self.rcs, Buf::zeroed(0)));
        let small = (HASH_FILL / std::mem::size_of::<W>()) as u64;
        if self.words > small && std::env::var_os("MMKT_HASHFILL").is_none_or(|v| v != "0") {
            self.words = small;
            drop(std::mem::replace(&mut self.buf, Buf::zeroed(0)));
        }
        let bits = self.shift;
        self.acc.par_iter_mut().for_each(|a| {
            let more = per.unwrap_or(a.len());
            a.switch_to_hash(more, bits);
        });
        self.hashing = true;
        #[cfg(test)]
        SWITCHED_AT.with(|c| c.set(self.done + 1));
    }

    /// Gathers the accumulators into the table, clipping the counts; the
    /// lookup index is sized for the distinct k-mers.
    fn gather(self, ph: &mut Phases) -> Gathered<W> {
        let Filler { nb, bbits, kbits, shift, buf, rcs, acc, .. } = self;
        drop_later(buf);
        drop_later(rcs);
        let (mut start, mut len) = (vec![0usize; nb], vec![0usize; nb]);
        let mut cursor = 0usize;
        for (b, a) in acc.iter().enumerate() {
            start[b] = cursor;
            len[b] = a.len();
            cursor += a.len();
        }
        let ibits = index_bits(cursor as u64, bbits, kbits);
        let per_bucket = 1usize << (ibits - bbits);
        let islot_shift = kbits - ibits;
        let mut ends = vec![0u32; nb * per_bucket];
        let mut out_k: Buf<W> = Buf::zeroed(cursor);
        let mut out_c: Buf<u16> = Buf::zeroed(cursor);
        let (ok, oc) = (SyncPtr(out_k.as_mut_ptr()), SyncPtr(out_c.as_mut_ptr()));
        let st = &start;
        let clipped = acc
            .into_par_iter()
            .zip(ends.par_chunks_mut(per_bucket))
            .enumerate()
            .map(|(b, (a, es))| {
                let (ok, oc) = (ok, oc);
                let s = st[b];
                let (aks, acs) = a.into_sorted(shift);
                // SAFETY: bucket b's k-mers go to their own range
                // start[b]..start[b] + len[b] of the outputs.
                let (dk, dc) = unsafe { (std::slice::from_raw_parts_mut(ok.0.add(s), aks.len()), std::slice::from_raw_parts_mut(oc.0.add(s), aks.len())) };
                dk.copy_from_slice(&aks);
                let mut cl = 0u64;
                for (d, &c) in dc.iter_mut().zip(&acs) {
                    let (v, x) = u16::tally(c as usize);
                    *d = v;
                    cl += x;
                }
                slot_ends(&aks, es, islot_shift);
                cl
            })
            .sum();
        ph.mark("gather");
        Gathered { kmers: out_k, counts: out_c, start, len, ends, ibits, clipped }
    }
}

/// Sorts one bucket's k-mers (`ks`, as their low `bits` bits), moves its
/// distinct k-mers to the front with their clipped counts in `cs`, and
/// fills its lookup-slot ends `es` (slot = bits above `islot_shift`).
/// Returns the number of distinct k-mers and the true total count of the
/// clipped ones. `tmp` is scratch of the same length.
fn sort_count_bucket<W: Word, C: Tally>(ks: &mut [W], cs: &mut [C], es: &mut [u32], tmp: &mut [W], bits: u32, islot_shift: u32) -> (usize, u64) {
    let n = ks.len();
    let mut run = Runs::<W>::new(es.len());
    if n <= LEAF_MAX {
        leaf_sort(ks, tmp, bits);
        ks.copy_from_slice(tmp);
        run.feed(ks, 0, n, cs, islot_shift);
    } else {
        // One split into groups of about a thousand, then each group is
        // sorted back into ks and counted while it is in cache.
        let lg = 64 - (n as u64).leading_zeros();
        let d = lg.saturating_sub(10).clamp(1, 12).min(bits);
        let bounds = split_into(ks, tmp, bits, d);
        let sub = bits - d;
        for g in 0..bounds.len() - 1 {
            let (a, b) = (bounds[g], bounds[g + 1]);
            if a == b {
                continue;
            }
            if b - a <= LEAF_MAX {
                leaf_sort(&tmp[a..b], &mut ks[a..b], sub);
            } else {
                // skewed group (low-complexity sequence): general sort
                let (t, k) = (&mut tmp[a..b], &mut ks[a..b]);
                msd_sort(t, k, sub);
                k.copy_from_slice(t);
            }
            run.feed(ks, a, b, cs, islot_shift);
        }
    }
    run.finish(ks, cs, es, islot_shift)
}

/// A count as stored by a sort: `u16` clipped at [`MAX_COUNT`] (the
/// table's counts), or exact `u32` (counts of a fill, to be summed).
trait Tally: Copy + Default + Send + Sync {
    /// The stored value of a run of `n`, and what it adds to the true
    /// total of clipped counts.
    fn tally(n: usize) -> (Self, u64);
}

impl Tally for u16 {
    #[inline(always)]
    fn tally(n: usize) -> (u16, u64) {
        if n >= MAX_COUNT as usize { (MAX_COUNT, n as u64) } else { (n as u16, 0) }
    }
}

impl Tally for u32 {
    #[inline(always)]
    fn tally(n: usize) -> (u32, u64) {
        (n.min(u32::MAX as usize) as u32, 0)
    }
}

/// Run counting over a bucket's sorted keys, fed group by group; distinct
/// keys are written back to the front of the same slice.
struct Runs<W> {
    u: usize,
    last: W,
    len: usize,
    clipped: u64,
    slot: usize,
    mask: usize,
    ends: Vec<u32>,
}

impl<W: Word> Runs<W> {
    fn new(slots: usize) -> Runs<W> {
        Runs { u: 0, last: W::default(), len: 0, clipped: 0, slot: 0, mask: slots - 1, ends: Vec::with_capacity(slots) }
    }

    #[inline]
    fn emit<C: Tally>(&mut self, ks: &mut [W], cs: &mut [C], islot_shift: u32) {
        let x = self.last;
        ks[self.u] = x;
        let (c, clipped) = C::tally(self.len);
        cs[self.u] = c;
        self.clipped += clipped;
        let slot = (x.to_u64() >> islot_shift) as usize & self.mask;
        while self.slot < slot {
            self.ends.push(self.u as u32);
            self.slot += 1;
        }
        self.u += 1;
    }

    #[inline]
    fn feed<C: Tally>(&mut self, ks: &mut [W], a: usize, b: usize, cs: &mut [C], islot_shift: u32) {
        for i in a..b {
            let x = ks[i];
            if self.len > 0 && x == self.last {
                self.len += 1;
            } else {
                if self.len > 0 {
                    self.emit(ks, cs, islot_shift);
                }
                self.last = x;
                self.len = 1;
            }
        }
    }

    fn finish<C: Tally>(mut self, ks: &mut [W], cs: &mut [C], es: &mut [u32], islot_shift: u32) -> (usize, u64) {
        if self.len > 0 {
            self.emit(ks, cs, islot_shift);
        }
        while self.slot <= self.mask {
            self.ends.push(self.u as u32);
            self.slot += 1;
        }
        es.copy_from_slice(&self.ends);
        (self.u, self.clipped)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;

    fn naive(seqs: &[&[u8]], k: usize) -> BTreeMap<u64, usize> {
        let mut m = BTreeMap::new();
        for s in seqs {
            for_each_canonical(s, k, |_, x| *m.entry(x).or_insert(0) += 1);
        }
        m
    }

    fn lcg_seq(n: usize, seed: &mut u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                let r = *seed >> 33;
                if r % 50 == 0 { b'N' } else { b"ACGTacgt"[(r % 8) as usize] }
            })
            .collect()
    }

    #[test]
    fn plan_covers_every_kmer_once() {
        let seqs: Sequences = [vec![b'A'; 1000], vec![b'C'; 10], vec![b'G'; 3]].iter().collect();
        for target in [1usize, 7, 50, 2000] {
            let (segs, chunks, upper) = plan(&seqs, 5, target);
            let got: usize = segs.iter().map(|(s, e)| e - s - 4).sum();
            assert_eq!(got as u64, upper);
            assert_eq!(upper, 996 + 6);
            assert_eq!(chunks.last().unwrap().end, segs.len());
        }
    }

    #[test]
    fn matches_naive() {
        let mut seed = 11;
        let data: Vec<Vec<u8>> = (0..40).map(|i| lcg_seq(50 + i * 997 % 5000, &mut seed)).collect();
        let refs: Vec<&[u8]> = data.iter().map(|v| v.as_slice()).collect();
        for k in [5usize, 6, 12, 21, 31, 32] {
            for threads in [1usize, 3, 12] {
                let c = Counter::new(k).unwrap().threads(threads).count_seqs(&refs).unwrap();
                let want = naive(&refs, k);
                let got: Vec<(u64, usize)> = c.iter().map(|(x, n)| (x.bits(), n as usize)).collect();
                let want: Vec<(u64, usize)> = want.into_iter().map(|(x, n)| (x, n.min(32767))).collect();
                assert_eq!(got, want, "k={k} threads={threads}");
                assert_eq!(c.histogram().distinct() as usize, c.len());
                for &(x, n) in want.iter().step_by(7) {
                    assert_eq!(c.lookup_bits(x) as usize, n);
                    assert_eq!(c.lookup_bits(x ^ 1), want.binary_search_by_key(&(x ^ 1), |p| p.0).map_or(0, |i| want[i].1 as u16));
                }
            }
        }
    }

    #[test]
    fn rounds_and_words_match() {
        // every engine variant (word size, rounds forced by a tiny memory
        // budget or few write streams) gives the same counts
        let mut seed = 23;
        let data: Vec<Vec<u8>> = (0..30).map(|i| lcg_seq(2000 + i * 7919 % 30000, &mut seed)).collect();
        let refs: Vec<&[u8]> = data.iter().map(|v| v.as_slice()).collect();
        for k in [7usize, 16, 21, 23, 24, 31] {
            let want: Vec<(u64, usize)> = naive(&refs, k).into_iter().map(|(x, n)| (x, n.min(32767))).collect();
            for (words, mem, rescan, hash) in [
                (64, usize::MAX, false, None),
                (32, usize::MAX, false, None),
                (64, 1 << 20, false, None),
                (32, 1 << 20, false, None),
                (64, 1 << 20, false, Some(true)),
                (32, 1 << 20, false, Some(true)),
                (64, 1 << 20, true, None),
                (32, 1 << 20, true, None),
            ] {
                let mode = Mode { rescan, hash };
                let k32 = 2 * k as u32 <= 32 + 16;
                if words == 32 && !k32 {
                    continue;
                }
                let n = refs.iter().map(|s| s.len()).sum::<usize>() as u64;
                let lay_words = if words == 32 { 32 } else { 64 };
                let seqs: Sequences = refs.iter().collect();
                let c = rayon::ThreadPoolBuilder::new().num_threads(3).build().unwrap().install(|| {
                    // a budget of ~n/7 words forces several rounds
                    let mem = if mem == usize::MAX { mem } else { (n as usize / 7).max(64) * (lay_words / 8) };
                    if words == 32 {
                        engine::<u32, 16>(k, 3, Input::Borrowed(&seqs), mem, mode)
                    } else {
                        engine::<u64, 8>(k, 3, Input::Borrowed(&seqs), mem, mode)
                    }
                });
                let got: Vec<(u64, usize)> = c.iter().map(|(x, n)| (x.bits(), n as usize)).collect();
                assert!(got == want, "k={k} words={words} mem={mem} rescan={rescan} hash={hash:?}");
                assert_eq!(c.histogram().distinct() as usize, c.len());
                for &(x, n) in want.iter().step_by(11) {
                    assert_eq!(c.lookup_bits(x) as usize, n);
                }
                let mut buf = crate::profile::SegmentBuf::default();
                let (lo, hi) = (want[want.len() / 3].0, want[2 * want.len() / 3].0);
                let (ks, _) = crate::profile::Sealed::segment(&c, lo, hi, &mut buf);
                let w: Vec<u64> = want.iter().map(|p| p.0).filter(|&x| x >= lo && x <= hi).collect();
                assert_eq!(ks, &w[..], "segment k={k} words={words}");
            }
        }
    }

    #[test]
    fn merges_like_a_map() {
        let mut seed = 5u64;
        let mut next = |m: u64| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 33) % m
        };
        for round in 0..200 {
            let mut acc: Acc<u64> = Acc::default();
            let mut want: BTreeMap<u64, u32> = BTreeMap::new();
            for _ in 0..(1 + round % 7) {
                let n = next(60) as usize;
                let range = 1 + next(100);
                let mut fill: BTreeMap<u64, u32> = BTreeMap::new();
                for _ in 0..n {
                    *fill.entry(next(range)).or_insert(0) += 1 + next(3) as u32;
                }
                let (ks, cs): (Vec<u64>, Vec<u32>) = fill.iter().map(|(&k, &c)| (k, c)).unzip();
                acc.merge(&ks, &cs);
                for (k, c) in fill {
                    *want.entry(k).or_insert(0) += c;
                }
            }
            let got: Vec<(u64, u32)> = acc.ks.iter().copied().zip(acc.cs.iter().copied()).collect();
            assert_eq!(got, want.into_iter().collect::<Vec<_>>(), "round {round}");
        }
    }

    #[test]
    fn fills_clip_summed_counts() {
        // aaaaa 40,000 times, spread over two chunks of 64K k-mers that are
        // counted in separate fills (64-word budget), so each fill sees
        // fewer than 32,767: it is clipped only once the fills are summed
        let mut seed = 3;
        let seqs: Sequences = (0..120)
            .map(|i| if i % 3 == 0 { vec![b'A'; 1004] } else { lcg_seq(1004, &mut seed) })
            .collect();
        let refs: Vec<&[u8]> = seqs.iter().collect();
        let want = naive(&refs, 5);
        let total: usize = want.values().sum();
        let big = want.values().filter(|&&n| n >= 32767).count();
        assert_eq!(big, 1);
        for (rescan, hash) in [(false, None), (false, Some(true)), (true, None)] {
            let mode = Mode { rescan, hash };
            let c = rayon::ThreadPoolBuilder::new()
                .num_threads(2)
                .build()
                .unwrap()
                .install(|| engine::<u64, 8>(5, 2, Input::Borrowed(&seqs), 64 * 8, mode));
            let got: Vec<(u64, usize)> = c.iter().map(|(x, n)| (x.bits(), n as usize)).collect();
            let w: Vec<(u64, usize)> = want.iter().map(|(&x, &n)| (x, n.min(32767))).collect();
            assert!(got == w, "rescan={rescan} hash={hash:?}");
            assert_eq!(c.histogram().get(32767), 1);
            assert_eq!(c.histogram().instances() as usize, total);
        }
    }

    #[test]
    fn packed_tables_count_exactly() {
        // keys below 2^56 (8 count bits: a carry every 254 adds), a few very
        // common k-mers among many rare ones, growing from a tiny table,
        // with some counts added whole (as when switching to hash tables)
        let mut r = 7u64;
        let mut next = move || {
            r ^= r << 13;
            r ^= r >> 7;
            r ^= r << 17;
            r
        };
        for (bits, cb) in [(56u32, 8u32), (50, 14), (36, 28)] {
            let keymask = (1u64 << bits) - 1;
            let common: Vec<u64> = (0..20).map(|_| next() & keymask).chain([0, keymask]).collect();
            let mut want: BTreeMap<u64, u64> = BTreeMap::new();
            let mut packed = PackedAcc::new(4, cb);
            let mut wide = HashAcc::<u64>::new(4);
            let mut xs = Vec::new();
            for i in 0..300_000 {
                let x = if i % 3 == 0 { common[(next() % common.len() as u64) as usize] } else { next() % 50_000 & keymask };
                xs.push(x);
                *want.entry(x).or_insert(0) += 1;
            }
            packed.add_all(&xs);
            wide.add_all(&xs);
            for &(x, c) in &[(common[0], 1_000_000u64), (common[1], 255), (common[2], 256), (12_345, 70_000), (common[3], 300_000_000)] {
                packed.add(x, c);
                wide.add(x, c as u32);
                *want.entry(x).or_insert(0) += c;
            }
            assert!(!packed.big.is_empty(), "cb {cb}: no carries tested");
            let (pk, pc) = packed.into_sorted::<u64>(bits);
            let (wk, wc) = wide.into_sorted(bits);
            let wk2: Vec<u64> = want.keys().copied().collect();
            let wc2: Vec<u32> = want.values().map(|&c| c as u32).collect();
            assert_eq!(pk, wk2, "cb {cb}: keys");
            assert_eq!(pc, wc2, "cb {cb}: counts");
            assert_eq!((pk, pc), (wk, wc), "cb {cb}: packed vs wide");
        }
    }

    #[test]
    fn sorts_pairs() {
        let mut seed = 5u64;
        for (n, bits) in [(0usize, 50u32), (1, 50), (1000, 50), (5000, 20), (3000, 3), (70_000, 62), (4000, 32), (2000, 1)] {
            let ks: Vec<u64> = (0..n)
                .map(|_| {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    (seed >> 2) & ((1u64 << bits) - 1)
                })
                .collect();
            let cs: Vec<u32> = (0..n as u32).collect();
            let mut want: Vec<(u64, u32)> = ks.iter().copied().zip(cs.iter().copied()).collect();
            want.sort();
            let (sk, sc) = sort_pairs(ks, cs, bits);
            let got: Vec<(u64, u32)> = sk.into_iter().zip(sc).collect();
            assert!(got == want, "n={n} bits={bits}");
        }
    }

    #[test]
    fn reads_switch_to_hash_tables() {
        // reads at 30x of a 20 kb genome, in fills of about 24K k-mers: the
        // second fill finds most k-mers already counted, so later fills go
        // into hash tables; the counts must still be exact
        let mut seed = 17;
        let genome = lcg_seq(20_000, &mut seed);
        let reads: Vec<Vec<u8>> = (0..300)
            .map(|_| {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                let at = (seed >> 33) as usize % (genome.len() - 2000);
                genome[at..at + 2000].to_vec()
            })
            .collect();
        // and the same reads after two unrelated 150 kb sequences, which fill
        // the first two fills with k-mers seen once: the switch comes later
        let other = [lcg_seq(150_000, &mut seed), lcg_seq(150_000, &mut seed)];
        let late: Vec<&[u8]> = other.iter().map(|v| v.as_slice()).chain(reads.iter().map(|v| v.as_slice())).collect();
        let refs: Vec<&[u8]> = reads.iter().map(|v| v.as_slice()).collect();
        for (what, refs) in [("reads", &refs), ("late", &late)] {
          let seqs: Sequences = refs.iter().collect();
          for k in [21usize, 31] {
            let want: Vec<(u64, usize)> = naive(refs, k).into_iter().map(|(x, n)| (x, n.min(32767))).collect();
            for hash in [None, Some(false), Some(true)] {
                let mode = Mode { rescan: false, hash };
                let (c, at) = rayon::ThreadPoolBuilder::new().num_threads(3).build().unwrap().install(|| {
                    SWITCHED_AT.with(|c| c.set(0));
                    let c = if k <= 23 {
                        engine::<u32, 16>(k, 3, Input::Borrowed(&seqs), 100_000, mode)
                    } else {
                        engine::<u64, 8>(k, 3, Input::Borrowed(&seqs), 200_000, mode)
                    };
                    (c, SWITCHED_AT.with(|c| c.get()))
                });
                let tag = format!("{what} k={k} hash={hash:?}");
                match (hash, what) {
                    (Some(false), _) => assert_eq!(at, 0, "{tag}: switched"),
                    (Some(true), _) => assert_eq!(at, 1, "{tag}: switch"),
                    (None, "reads") => assert_eq!(at, 2, "{tag}: switch"),
                    _ => assert!(at > 2, "{tag}: switched at fill {at}"),
                }
                let got: Vec<(u64, usize)> = c.iter().map(|(x, n)| (x.bits(), n as usize)).collect();
                assert!(got == want, "{tag}");
                assert_eq!(c.histogram().distinct() as usize, c.len());
                for &(x, n) in want.iter().step_by(13) {
                    assert_eq!(c.lookup_bits(x) as usize, n);
                }
            }
          }
        }
    }

    #[test]
    fn clips_at_32767() {
        let s = vec![b'A'; 40000];
        let c = Counter::new(5).unwrap().threads(2).count_seqs([&s]).unwrap();
        assert_eq!(c.len(), 1);
        assert_eq!(c.iter().next().unwrap().1, 32767);
        assert_eq!(c.histogram().get(32767), 1);
        assert_eq!(c.histogram().instances(), 39996);
    }
}
