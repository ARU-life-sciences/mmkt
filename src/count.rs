//! Counting canonical k-mers in memory.
//!
//! 1. Cut the input into chunks (long sequences into pieces overlapping by
//!    k-1 bases) so all threads have work.
//! 2. Pass 1: every chunk counts its canonical k-mers per bucket, a bucket
//!    being the top `B` bits of the 2k-bit k-mer.
//! 3. Rounds over consecutive ranges of buckets: one, unless the memory
//!    budget or the number of write streams asks for more (each further
//!    round rescans the input). Prefix sums give each chunk a write offset
//!    per bucket, and the round's k-mers are scattered through per-bucket
//!    cache-line buffers (deterministic, few TLB misses). Only the bits
//!    below the bucket are stored, so a k-mer takes a `u32` for k <= 23.
//! 4. Each bucket is sorted in cache (radix + insertion sort) and its runs
//!    counted; distinct k-mers stay at the front of the bucket's region
//!    (one round) or are copied out compactly (several). Buckets are in
//!    k-mer order, so the result is sorted.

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
}

impl Counter {
    /// A counter for k-mers of length `k` (5..=32), on all available threads.
    pub fn new(k: usize) -> Result<Counter> {
        check_k(k)?;
        Ok(Counter { k, threads: default_threads(), memory: DEFAULT_MEMORY })
    }

    /// About how many bytes the k-mer sorting buffer may take (FastK's
    /// `-M`; default [`DEFAULT_MEMORY`], 4 GiB). Inputs with more k-mers are
    /// counted in rounds over ranges of k-mers, each rescanning the input;
    /// the counts themselves (about 6 bytes per distinct k-mer for k <= 23,
    /// 10 above) and the input are held in memory regardless.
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

    /// Counts the k-mers of several sequence files together.
    pub fn count_files<P: AsRef<Path>>(&self, paths: &[P]) -> Result<Counts> {
        let seqs = Sequences::read_files(paths, self.threads)?;
        self.count_owned(seqs)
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
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(self.threads)
            .build()
            .map_err(|e| Error::Invalid(format!("cannot start {} threads: {e}", self.threads)))?;
        Ok(pool.install(|| count_in_memory(self.k, self.threads, Input::Borrowed(seqs), self.memory)))
    }

    /// Counts the k-mers of a [`Sequences`] set it takes over, freeing the
    /// sequences as soon as they are no longer needed (before the sort),
    /// which lowers peak memory by about a byte per base.
    pub fn count_owned(&self, seqs: Sequences) -> Result<Counts> {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(self.threads)
            .build()
            .map_err(|e| Error::Invalid(format!("cannot start {} threads: {e}", self.threads)))?;
        Ok(pool.install(|| count_in_memory(self.k, self.threads, Input::Owned(seqs), self.memory)))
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
        let total = seqs.total_bases();
        let target = (total / (threads * 8).max(1)).clamp(1 << 16, 1 << 23);
        let (segs, chunks, upper) = plan(seqs, k, target);
        let kbits = 2 * k as u32;
        // Buckets of about 128K k-mers (sorted in cache), 8..=12 bits, at
        // least 10 with many threads (to balance), fewer for tiny inputs;
        // more if the words need them (k-mer bits beyond the word).
        let size = upper.max(entries);
        let lg = 64 - size.max(1).leading_zeros();
        let auto = if size < 1 << 16 { 4 } else { lg.saturating_sub(17).clamp(8, 12).max(if threads > 8 { 10 } else { 8 }) };
        let need = kbits.saturating_sub(word_bits);
        let bbits = env_bits("MMKT_BBITS").unwrap_or(auto).max(need).min(kbits);
        let nb = 1usize << bbits;
        let shift = kbits - bbits;
        // Lookup index: about 32 k-mers per slot, at least the bucket bits.
        let ibits = (64 - (upper / 32).max(1).leading_zeros()).clamp(bbits, (bbits + 16).min(kbits));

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
        self.chunks.par_iter().zip(off.into_par_iter()).for_each(|(r, off)| {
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
    let need = (2 * k as u32).saturating_sub(32);
    let words32 = match std::env::var("MMKT_WORDS").ok().as_deref() {
        Some("64") => false,
        Some("32") => need <= 16,
        _ => need <= U32_MAX_NEED,
    };
    if words32 { engine::<u32, 16>(k, threads, seqs, memory) } else { engine::<u64, 8>(k, threads, seqs, memory) }
}

fn engine<W: Storable, const N: usize>(k: usize, threads: usize, seqs: Input, memory: usize) -> Counts {
    let mut ph = Phases::new();
    let lay = Layout::new(k, threads, seqs.get(), W::BITS, 0);
    ph.mark("pass1");
    let mut seqs = Some(seqs);
    let nb = lay.nb;
    let n: usize = lay.tot.iter().sum::<u64>() as usize;
    let streams = 1usize << env_bits("MMKT_SBITS").unwrap_or(14);
    let biggest = lay.tot.iter().copied().max().unwrap_or(0);
    let cap = ((memory / std::mem::size_of::<W>()) as u64).max(biggest).max(1);
    let rounds = lay.rounds(streams, cap);
    let per_bucket = lay.per_bucket();
    let mut ends = vec![0u32; nb * per_bucket];
    let scratch: Vec<Mutex<Vec<W>>> = (0..rayon::current_num_threads().max(1)).map(|_| Mutex::new(Vec::new())).collect();
    let mut start = vec![0usize; nb];
    let mut len = vec![0usize; nb];
    let mut clipped = 0u64;

    let (kmers, counts) = if rounds.len() == 1 {
        // One round: count in place.
        let mut buf: Buf<W> = Buf::zeroed(n + N);
        let mut cs: Buf<u16> = Buf::zeroed(n);
        let st = lay.scatter::<W, N>(seqs.as_ref().unwrap().get().arena(), 0, nb, &mut buf);
        if matches!(seqs, Some(Input::Owned(_))) {
            drop(seqs.take()); // frees the input before the sort
        }
        ph.mark("scatter");
        let (l, c) = lay.sort(&mut buf, &mut cs, &mut ends, &st, &scratch);
        ph.mark("sort");
        start.copy_from_slice(&st[..nb]);
        len = l;
        clipped = c;
        (buf, cs)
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
        (out_k, out_c)
    };
    let distinct: usize = len.iter().sum();

    // Histogram of the clipped counts.
    let cs: &[u16] = &counts;
    let unique = (0..nb)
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
    Counts {
        k,
        hist: Histogram::from_unique(k, &unique, clipped),
        kmers: W::wrap(kmers),
        counts,
        start,
        len,
        bbits: lay.bbits,
        ibits: lay.ibits,
        ends,
        distinct,
    }
}

/// Sorts one bucket's k-mers (`ks`, as their low `bits` bits), moves its
/// distinct k-mers to the front with their clipped counts in `cs`, and
/// fills its lookup-slot ends `es` (slot = bits above `islot_shift`).
/// Returns the number of distinct k-mers and the true total count of the
/// clipped ones. `tmp` is scratch of the same length.
fn sort_count_bucket<W: Word>(ks: &mut [W], cs: &mut [u16], es: &mut [u32], tmp: &mut [W], bits: u32, islot_shift: u32) -> (usize, u64) {
    let n = ks.len();
    let mut run = Runs::new(es.len());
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
    fn emit(&mut self, ks: &mut [W], cs: &mut [u16], islot_shift: u32) {
        let x = self.last;
        ks[self.u] = x;
        if self.len >= MAX_COUNT as usize {
            cs[self.u] = MAX_COUNT;
            self.clipped += self.len as u64;
        } else {
            cs[self.u] = self.len as u16;
        }
        let slot = (x.to_u64() >> islot_shift) as usize & self.mask;
        while self.slot < slot {
            self.ends.push(self.u as u32);
            self.slot += 1;
        }
        self.u += 1;
    }

    #[inline]
    fn feed(&mut self, ks: &mut [W], a: usize, b: usize, cs: &mut [u16], islot_shift: u32) {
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

    fn finish(mut self, ks: &mut [W], cs: &mut [u16], es: &mut [u32], islot_shift: u32) -> (usize, u64) {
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
            for (words, mem) in [(64, usize::MAX), (32, usize::MAX), (64, 1 << 20), (32, 1 << 20)] {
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
                        engine::<u32, 16>(k, 3, Input::Borrowed(&seqs), mem)
                    } else {
                        engine::<u64, 8>(k, 3, Input::Borrowed(&seqs), mem)
                    }
                });
                let got: Vec<(u64, usize)> = c.iter().map(|(x, n)| (x.bits(), n as usize)).collect();
                assert!(got == want, "k={k} words={words} mem={mem}");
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
    fn clips_at_32767() {
        let s = vec![b'A'; 40000];
        let c = Counter::new(5).unwrap().threads(2).count_seqs([&s]).unwrap();
        assert_eq!(c.len(), 1);
        assert_eq!(c.iter().next().unwrap().1, 32767);
        assert_eq!(c.histogram().get(32767), 1);
        assert_eq!(c.histogram().instances(), 39996);
    }
}
