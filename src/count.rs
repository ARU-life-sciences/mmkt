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
//!    a quarter of the budget, scattered over all buckets, each bucket
//!    sorted and merged (with exact counts) into that bucket's distinct
//!    k-mers so far; at the end these are gathered into one table and
//!    clipped. The merges cost about the distinct k-mers per fill, so data
//!    with many repeats (reads) cost little more than in one round.
//!    (`MMKT_ROUNDS=1` gives the old way: rounds over ranges of buckets,
//!    each rescanning all of the input.)
//!    Once a fill finds a quarter of its k-mers already counted (reads with
//!    coverage), each bucket's counts become a hash table instead, which a
//!    fill is added to unsorted.
//! 6. The memory budget covers the input batches, the fill and the counts
//!    so far ([`Budget`]). Hash tables take any number of slots, so before
//!    each fill they grow (doubling, or as far as the budget allows) to
//!    hold the new k-mers the last fill's rate predicts. Counts that would
//!    pass their share are spilled to a temporary file as sorted runs (see
//!    `spill`; tables are emptied in place and filled again) and merged
//!    back into the table at the end, so only the finished table may take
//!    more; if even that cannot fit, the count fails with a message rather
//!    than being killed for its memory. A count that goes to disk
//!    ([`Counter::count_files_to`]) merges a window of buckets at a time
//!    and writes each window's part of the table as it goes, so it never
//!    holds the table.

use std::path::{Path, PathBuf};
use std::sync::Mutex;

use rayon::prelude::*;

mod spill;
use spill::Spill;

use crate::fastk::ktab::{write_ktab, Chunk, Keys, KtabStream, Piece};
use crate::hist::{Histogram, MAX_COUNT};
use crate::kmer::{check_k, for_each_canonical, with_code, Code, Kmer};
use crate::over::Overflow;
use crate::radix::{leaf_sort, low, msd_sort, split_into, Word, LEAF_MAX};
use crate::scatter::{env_bits, plan, Combiner, Phases, Seg};
use crate::util::{default_threads, prefetch, Buf, SyncPtr};
use crate::profile::ProfileOptions;
use crate::seqs::Batcher;
use crate::{Error, Result, Sequences};

/// K-mers clipped at [`MAX_COUNT`], as their canonical codes, with their
/// true counts: what a table's side file holds ([`Overflow`]).
type Capped = Vec<(u128, u64)>;

/// The most memory a count takes by default (12 GiB, as FastK's `-M12`;
/// see [`Counter::memory`] and [`default_memory`]).
pub const DEFAULT_MEMORY: usize = 12 << 30;

/// The memory a [`Counter`] takes when not told: [`DEFAULT_MEMORY`], or
/// three quarters of the memory this process may still use if that is less,
/// and at least 1 GiB. The memory it may use is the least of the free
/// memory, the room under its control group's limit (containers, Slurm)
/// and its resident-memory limit (`ulimit -m`, which LSF sets to a job's
/// `-M`).
///
/// ```
/// let m = mmkt::default_memory();
/// assert!(m >= 1 << 30 && m <= mmkt::DEFAULT_MEMORY);
/// ```
pub fn default_memory() -> usize {
    match crate::util::memory_available() {
        Some(n) => (n / 4 * 3).clamp(1 << 30, DEFAULT_MEMORY),
        None => DEFAULT_MEMORY,
    }
}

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
    temp: Option<PathBuf>,
    hoco: bool,
    skip: usize,
    /// through super-mers or not, whatever the default ([`use_smers`])
    smers: Option<bool>,
}

impl Counter {
    /// A counter for k-mers of length `k` (5..=64), on all available
    /// threads, with [`default_memory`].
    pub fn new(k: usize) -> Result<Counter> {
        check_k(k)?;
        Ok(Counter { k, threads: default_threads(), memory: default_memory(), reference: None, temp: None, hoco: false, skip: 0, smers: None })
    }

    /// Counts through super-mers ([`crate::smer`]) or k-mer by k-mer,
    /// whatever [`use_smers`] would pick (for tests).
    #[cfg(test)]
    pub(crate) fn smers(mut self, on: bool) -> Counter {
        self.smers = Some(on);
        self
    }

    /// The directory for temporary files (default: `$TMPDIR`, else `/tmp`):
    /// the counts spilled when they would pass the
    /// [`memory`](Counter::memory) budget or, where a count goes through
    /// super-mers (see [`memory`](Counter::memory)), the input's super-mers
    /// (about a byte a base, 1.5 at k 21), the table's runs and the
    /// profiles' pieces. The files have no names from the moment they are
    /// made, so nothing is left there however the count ends.
    ///
    /// ```
    /// # fn main() -> mmkt::Result<()> {
    /// let counter = mmkt::Counter::new(21)?.temp_dir("/scratch/tmp");
    /// # let _ = counter;
    /// # Ok(()) }
    /// ```
    pub fn temp_dir(mut self, dir: impl Into<PathBuf>) -> Counter {
        self.temp = Some(dir.into());
        self
    }

    fn temp(&self) -> PathBuf {
        self.temp.clone().unwrap_or_else(std::env::temp_dir)
    }

    /// Homopolymer-compresses every sequence the counter reads from a file
    /// before counting it (FastK's `-c`; see [`ReadOptions::hoco`](crate::ReadOptions::hoco)):
    /// each run of one letter becomes one, case-sensitively, so `AAAACGG`
    /// is counted as `ACG`. For [`count_file`](Counter::count_file) and
    /// [`count_files`](Counter::count_files); the methods given sequences
    /// count them as they are, so for profiles of the compressed sequences
    /// read them with [`ReadOptions::hoco`](crate::ReadOptions::hoco), or
    /// call [`Sequences::hoco`], and count those.
    ///
    /// ```
    /// # fn main() -> Result<(), Box<dyn std::error::Error>> {
    /// # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-hoco", std::process::id()));
    /// # std::fs::create_dir_all(&dir)?;
    /// use mmkt::Counter;
    /// std::fs::write(dir.join("r.fa"), ">r\nAAACCCGGGTTTAAACCCGG\n")?;
    /// // ACGTACG: acgta, cgtac and gtacg (= cgtac reversed)
    /// let counts = Counter::new(5)?.threads(2).hoco(true).count_file(dir.join("r.fa"))?;
    /// assert_eq!(counts.iter().map(|(x, n)| format!("{x} {n}")).collect::<Vec<_>>(), ["acgta 1", "cgtac 2"]);
    /// # std::fs::remove_dir_all(&dir)?;
    /// # Ok(()) }
    /// ```
    pub fn hoco(mut self, yes: bool) -> Counter {
        self.hoco = yes;
        self
    }

    /// Ignores the first `n` bases of every sequence the counter reads from
    /// a file (FastK's `-bc`, for bar codes; see
    /// [`ReadOptions::skip`](crate::ReadOptions::skip)); with
    /// [`hoco`](Counter::hoco), of the compressed sequence. For
    /// [`count_file`](Counter::count_file) and
    /// [`count_files`](Counter::count_files), as `hoco`.
    ///
    /// ```
    /// # fn main() -> Result<(), Box<dyn std::error::Error>> {
    /// # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-skip", std::process::id()));
    /// # std::fs::create_dir_all(&dir)?;
    /// use mmkt::Counter;
    /// // 16 bases of bar code, then the read
    /// std::fs::write(dir.join("r.fq"), "@r\nGGGGGGGGGGGGGGGGACGTACGTAC\n+\nIIIIIIIIIIIIIIIIIIIIIIIIII\n")?;
    /// let counts = Counter::new(5)?.threads(2).skip(16).count_file(dir.join("r.fq"))?;
    /// assert_eq!(counts.iter().map(|(x, n)| format!("{x} {n}")).collect::<Vec<_>>(), ["acgta 3", "cgtac 3"]);
    /// # std::fs::remove_dir_all(&dir)?;
    /// # Ok(()) }
    /// ```
    pub fn skip(mut self, n: usize) -> Counter {
        self.skip = n;
        self
    }

    /// How the counter reads files.
    fn read_options(&self) -> crate::ReadOptions {
        crate::ReadOptions { threads: self.threads, reference: self.reference.clone(), hoco: self.hoco, skip: self.skip }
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

    /// About how many bytes counting may take (FastK's `-M`; default
    /// [`default_memory`]): the input being read, the k-mers being sorted
    /// and the counts so far. An input of up to about a ninth of the budget
    /// in bases (a seventh for k <= 23) is counted in one round; a bigger
    /// one is read as it is counted, never held whole
    /// ([`count_files`](Counter::count_files)), in fills of a quarter of the
    /// budget, each sorted and merged into the counts so far or, once the
    /// data show many repeats (reads with coverage), added to hash tables.
    /// Counts that would pass what is left are spilled to a temporary file
    /// ([`temp_dir`](Counter::temp_dir)) and merged back at the end. The
    /// finished [`Counts`] are held in memory whatever the budget: about 6
    /// bytes per distinct k-mer for k <= 23 and 10 above. The methods given
    /// [`Sequences`] hold them too, outside the budget.
    /// [`count_files_to`](Counter::count_files_to) writes the table as it is
    /// merged instead, so it is never held.
    ///
    /// [`count_files_profiled_to`](Counter::count_files_profiled_to) from k
    /// 21, and [`count_files_to`](Counter::count_files_to) above k 32, count
    /// through super-mers instead, as FastK does: the input is read once and
    /// written to the [`temp_dir`](Counter::temp_dir) as runs of k-mers with
    /// the same minimizer, which are then counted a group of minimizer bins
    /// at a time, each group sized to fit the budget with its counts and
    /// the threads' work, and each distinct run is profiled once.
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
    /// gzip, BGZF or zstd; SAM, BAM or CRAM).
    pub fn count_file(&self, path: impl AsRef<Path>) -> Result<Counts> {
        self.count_files(&[path.as_ref()])
    }

    /// Counts the k-mers of several sequence files together. Input with
    /// more k-mers than [`memory`](Counter::memory) holds is counted as it
    /// is read, a buffer's worth at a time, and never held whole.
    pub fn count_files<P: AsRef<Path>>(&self, paths: &[P]) -> Result<Counts> {
        let pool = self.pool()?;
        let (_, mode) = choose(self.k);
        let opts = self.read_options();
        if mode.rescan || std::env::var_os("MMKT_STREAM").is_some_and(|v| v == "0") {
            let seqs = Sequences::read_files_with(paths, &opts)?;
            return pool.install(|| self.in_memory(Input::Owned(seqs)));
        }
        Ok(self.streamed(paths, &opts, &pool, Ending::Counts)?.0.counts())
    }

    /// The counts in sequence files of the k-mers of `set` only, one per
    /// k-mer in the set's order: what counting the files to a table (with
    /// [`TableOptions::min_count`] 1) and looking the set up in it, as
    /// [`count_matrix`](crate::matrix::count_matrix) does, would give
    /// (canonical k-mers, those touching a byte other than a/c/g/t
    /// skipped, [`hoco`](Counter::hoco) and [`skip`](Counter::skip) as
    /// counting, counts stopping at [`MAX_COUNT`](crate::MAX_COUNT)), with
    /// no table made. The files are read once, in batches, on the counter's
    /// threads; the memory taken is about the set's (some 30 bytes a k-mer)
    /// and a batch's, whatever the input. The set's k must be the
    /// counter's.
    ///
    /// ```
    /// # fn main() -> Result<(), Box<dyn std::error::Error>> {
    /// # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-cset", std::process::id()));
    /// # std::fs::create_dir_all(&dir)?;
    /// use mmkt::list::{KmerList, ListOptions};
    /// use mmkt::matrix::KmerSet;
    /// std::fs::write(dir.join("r.fq"), "@r\nACGTACGTAC\n+\nIIIIIIIIII\n")?;
    /// let set = KmerList::parse("CGTAC\nGTACG\nAAAAA\n".as_bytes(), "set", &ListOptions::default())?;
    /// // in the set's order: aaaaa, cgtac (= gtacg, its reverse complement, listed twice)
    /// let counts = mmkt::Counter::new(5)?.threads(2).count_set(KmerSet::List(&set), &[dir.join("r.fq")])?;
    /// assert_eq!(counts, [0, 3]);
    /// # std::fs::remove_dir_all(&dir)?;
    /// # Ok(()) }
    /// ```
    pub fn count_set<P: AsRef<Path>>(&self, set: crate::matrix::KmerSet, paths: &[P]) -> Result<Vec<u16>> {
        if set.k() != self.k {
            return Err(Error::Invalid(format!("The k-mers have k = {}, but the counter's k is {}", set.k(), self.k)));
        }
        let pool = self.pool()?;
        crate::matrix::count_in_files(set, paths, &self.read_options(), &pool)
    }

    /// [`count_set`](Counter::count_set) with no cap: each k-mer's true
    /// count in the files, past [`MAX_COUNT`](crate::MAX_COUNT) (to
    /// `u32::MAX`). For the true counts of k-mers a table holds at the cap
    /// ([`over`](crate::over)), counted again in the reads the table was
    /// made from.
    ///
    /// ```
    /// # fn main() -> Result<(), Box<dyn std::error::Error>> {
    /// # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-csetx", std::process::id()));
    /// # std::fs::create_dir_all(&dir)?;
    /// use mmkt::list::{KmerList, ListOptions};
    /// use mmkt::matrix::KmerSet;
    /// std::fs::write(dir.join("r.fa"), format!(">r\n{}\n", "A".repeat(40_004)))?;
    /// let set = KmerList::parse("AAAAA\n".as_bytes(), "set", &ListOptions::default())?;
    /// let counter = mmkt::Counter::new(5)?.threads(2);
    /// assert_eq!(counter.count_set_exact(KmerSet::List(&set), &[dir.join("r.fa")])?, [40_000]);
    /// assert_eq!(counter.count_set(KmerSet::List(&set), &[dir.join("r.fa")])?, [32_767]);
    /// # std::fs::remove_dir_all(&dir)?;
    /// # Ok(()) }
    /// ```
    ///
    /// # Errors
    ///
    /// As [`count_set`](Counter::count_set).
    pub fn count_set_exact<P: AsRef<Path>>(&self, set: crate::matrix::KmerSet, paths: &[P]) -> Result<Vec<u32>> {
        if set.k() != self.k {
            return Err(Error::Invalid(format!("The k-mers have k = {}, but the counter's k is {}", set.k(), self.k)));
        }
        let pool = self.pool()?;
        crate::matrix::count_in_files_exact(set, paths, &self.read_options(), &pool)
    }

    /// The counts of the k-mers of `set` in sequences held in memory (an
    /// assembly's, say), one per k-mer in the set's order, as
    /// [`count_set`](Counter::count_set) gives for files. The sequences are
    /// taken as they are, as [`count_seqs`](Counter::count_seqs) does:
    /// [`hoco`](Counter::hoco) and [`skip`](Counter::skip) are for files.
    /// Long sequences are looked up in pieces, so a few chromosomes keep
    /// all the counter's threads busy. `seqs` is taken a batch of about
    /// 134 Mb at a time, each looked up before the next is taken, so
    /// sequences made as they are taken (read from a file, say) are never
    /// all held at once. The set's k must be the counter's.
    ///
    /// ```
    /// # fn main() -> Result<(), Box<dyn std::error::Error>> {
    /// use mmkt::list::{KmerList, ListOptions};
    /// use mmkt::matrix::KmerSet;
    /// let set = KmerList::parse("CGTAC\nGTACG\nAAAAA\n".as_bytes(), "set", &ListOptions::default())?;
    /// let genome = ["ACGTACGTAC", "AAAAAAANAAAAA"];
    /// // in the set's order: aaaaa (3 + 1 times: the N breaks the run), cgtac
    /// // (= gtacg, listed twice)
    /// let counts = mmkt::Counter::new(5)?.threads(2).count_set_seqs(KmerSet::List(&set), genome)?;
    /// assert_eq!(counts, [4, 3]);
    /// # Ok(()) }
    /// ```
    pub fn count_set_seqs<I, S>(&self, set: crate::matrix::KmerSet, seqs: I) -> Result<Vec<u16>>
    where
        I: IntoIterator<Item = S>,
        S: AsRef<[u8]>,
    {
        if set.k() != self.k {
            return Err(Error::Invalid(format!("The k-mers have k = {}, but the counter's k is {}", set.k(), self.k)));
        }
        let pool = self.pool()?;
        crate::matrix::count_in_seqs(set, seqs, &pool)
    }

    /// Counts the k-mers of sequence files, as
    /// [`count_files`](Counter::count_files), and writes their histogram
    /// as `<prefix>.hist` and, given `table`, their table as
    /// `<prefix>.ktab` (as [`Counts::write_hist`] and
    /// [`Counts::write_table`]; `table.threads` is the counter's), with the
    /// table's side file of true counts when it holds k-mers at
    /// [`MAX_COUNT`] ([`over`](crate::over)). Returns the histogram. Once
    /// the input is bigger than the
    /// [`memory`](Counter::memory) budget's first batch, the table is
    /// written as the counts are merged, so it is never held in memory:
    /// the count takes about its budget however big the table.
    ///
    /// ```
    /// # fn main() -> Result<(), Box<dyn std::error::Error>> {
    /// # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-cfto", std::process::id()));
    /// # std::fs::create_dir_all(&dir)?;
    /// use mmkt::{Counter, Table, TableOptions};
    /// std::fs::write(dir.join("r.fa"), ">a\nACGTACGTAC\n>b\nCGTACG\n")?;
    /// let h = Counter::new(5)?.threads(2).count_files_to(&[dir.join("r.fa")], dir.join("r"), Some(&TableOptions::default()))?;
    /// assert_eq!(h.distinct(), 2);
    /// assert_eq!(Table::open(dir.join("r.ktab"))?.len(), 2);
    /// # std::fs::remove_dir_all(&dir)?;
    /// # Ok(()) }
    /// ```
    pub fn count_files_to<P: AsRef<Path>>(&self, paths: &[P], prefix: impl AsRef<Path>, table: Option<&TableOptions>) -> Result<Histogram> {
        let prefix = prefix.as_ref();
        let pool = self.pool()?;
        let (_, mode) = choose(self.k);
        let opts = self.read_options();
        let table = table.map(|t| TableOptions { threads: self.threads, ..t.clone() });
        if self.smers.unwrap_or_else(|| use_smers(self.k, false)) && !mode.rescan {
            let p = crate::smer::Params::new(self.k, self.memory, self.temp());
            return crate::smer::count_profiled(&p, &pool, paths, &opts, prefix, table.as_ref(), None);
        }
        let ended = if mode.rescan || std::env::var_os("MMKT_STREAM").is_some_and(|v| v == "0") {
            let seqs = Sequences::read_files_with(paths, &opts)?;
            Ended::Counts(pool.install(|| self.in_memory(Input::Owned(seqs)))?)
        } else {
            self.streamed(paths, &opts, &pool, Ending::Disk(table.as_ref().map(|t| (prefix, t))))?.0
        };
        match ended {
            Ended::Counts(c) => {
                if let Some(t) = &table {
                    c.write_table(prefix, t)?;
                }
                c.write_hist(prefix)?;
                Ok(c.hist)
            }
            Ended::Disk(h) => {
                h.write(prefix)?;
                Ok(h)
            }
        }
    }

    /// Counts files as they are read; also returns their records and bases.
    fn streamed<P: AsRef<Path>>(&self, paths: &[P], opts: &crate::ReadOptions, pool: &rayon::ThreadPool, ending: Ending) -> Result<(Ended, crate::seqs::Tally)> {
        let (words, mode) = choose(self.k);
        let (k, temp, m, t) = (self.k, self.temp(), self.memory, self.threads);
        match words {
            WordSize::W32 => count_streamed::<u64, u32, 16, P>(k, Budget::new(m, 4, t), &temp, mode, paths, opts, pool, ending),
            WordSize::W64 if k <= 32 => count_streamed::<u64, u64, 8, P>(k, Budget::new(m, 8, t), &temp, mode, paths, opts, pool, ending),
            WordSize::W64 => count_streamed::<u128, u64, 8, P>(k, Budget::new(m, 8, t), &temp, mode, paths, opts, pool, ending),
            WordSize::W128 => count_streamed::<u128, u128, 4, P>(k, Budget::new(m, 16, t), &temp, mode, paths, opts, pool, ending),
        }
    }

    /// Counts the k-mers of sequence files, as
    /// [`count_files`](Counter::count_files), and writes every sequence's
    /// profile against the counts ([`Counts::write_profiles`]; FastK's
    /// `-p`), with `opts.parts` parts, on the counter's threads. The files
    /// are read twice, once to count and once to profile, each time in
    /// batches, so the input is never held whole (stdin, `-`, is read once
    /// and held). Returns the counts.
    ///
    /// ```
    /// # fn main() -> Result<(), Box<dyn std::error::Error>> {
    /// # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-cfprof", std::process::id()));
    /// # std::fs::create_dir_all(&dir)?;
    /// use mmkt::{Counter, ProfileOptions, Profiles};
    /// std::fs::write(dir.join("r.fa"), ">a\nACGTACGTAC\n>b\nCGTACG\n")?;
    /// let counts = Counter::new(5)?.threads(2).count_files_profiled(&[dir.join("r.fa")], dir.join("r"), &ProfileOptions::default())?;
    /// assert_eq!(counts.len(), 2);
    /// assert_eq!(Profiles::open(dir.join("r"))?.get(1)?, [5, 5]);
    /// # std::fs::remove_dir_all(&dir)?;
    /// # Ok(()) }
    /// ```
    pub fn count_files_profiled<P: AsRef<Path>>(&self, paths: &[P], prefix: impl AsRef<Path>, opts: &ProfileOptions) -> Result<Counts> {
        let pool = self.pool()?;
        let read = self.read_options();
        let (_, mode) = choose(self.k);
        let whole = mode.rescan || std::env::var_os("MMKT_STREAM").is_some_and(|v| v == "0");
        if whole || paths.iter().any(|p| p.as_ref() == Path::new("-")) {
            let seqs = Sequences::read_files_with(paths, &read)?;
            let mut counts = pool.install(|| self.in_memory(Input::Borrowed(&seqs)))?;
            pool.install(|| counts.index_finely());
            counts.write_profiles(&seqs, prefix, &ProfileOptions { parts: opts.parts, threads: self.threads })?;
            return Ok(counts);
        }
        let (counts, tally) = self.streamed(paths, &read, &pool, Ending::Counts)?;
        let mut counts = counts.counts();
        pool.install(|| counts.index_finely());
        let batch = crate::profile::Batching::within(self.memory, self.k);
        crate::profile::write_profiles_files(&counts, paths, &read, prefix.as_ref(), opts.parts, Some(tally), batch, &pool)?;
        Ok(counts)
    }

    /// Counts the k-mers of sequence files and writes their histogram
    /// (`<prefix>.hist`), their table if `table` is given (`<prefix>.ktab`;
    /// `table.threads` is the counter's) and every sequence's profile
    /// against the counts (`<prefix>.prof`, `opts.parts` parts; FastK's
    /// `-p`). Returns the histogram. The files are those of
    /// [`count_files_profiled`](Counter::count_files_profiled) followed by
    /// [`Counts::write_hist`] and [`Counts::write_table`], but the counts
    /// are not held while the input is profiled: once it is bigger than
    /// the [`memory`](Counter::memory) budget's first batch, the counts are
    /// written as a table as they are merged (as
    /// [`count_files_to`](Counter::count_files_to) writes them), and the
    /// files are read again, a batch at a time, and profiled against that
    /// table on disk. So the count and the profiles each take about the
    /// budget, rather than the profiles taking it on top of the counts.
    /// The profiles need every k-mer's count, so without a table, or with
    /// a cutoff (`min_count` above 1), the table of every k-mer is written
    /// to the [`temp_dir`](Counter::temp_dir) and removed at the end (the
    /// table with the cutoff is copied from it).
    ///
    /// ```
    /// # fn main() -> Result<(), Box<dyn std::error::Error>> {
    /// # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-cfprofto", std::process::id()));
    /// # std::fs::create_dir_all(&dir)?;
    /// use mmkt::{Counter, ProfileOptions, Profiles, Table, TableOptions};
    /// std::fs::write(dir.join("r.fa"), ">a\nACGTACGTAC\n>b\nCGTACG\n")?;
    /// let solid = TableOptions { min_count: 3, ..Default::default() };
    /// let h = Counter::new(5)?.threads(2).count_files_profiled_to(&[dir.join("r.fa")], dir.join("r"), Some(&solid), &ProfileOptions::default())?;
    /// assert_eq!(h.distinct(), 2);
    /// assert_eq!(Profiles::open(dir.join("r"))?.get(1)?, [5, 5]);
    /// assert_eq!(Table::open(dir.join("r"))?.len(), 2);
    /// # std::fs::remove_dir_all(&dir)?;
    /// # Ok(()) }
    /// ```
    pub fn count_files_profiled_to<P: AsRef<Path>>(&self, paths: &[P], prefix: impl AsRef<Path>, table: Option<&TableOptions>, opts: &ProfileOptions) -> Result<Histogram> {
        let prefix = prefix.as_ref();
        let table = table.map(|t| TableOptions { threads: self.threads, ..t.clone() });
        let held = |counts: Counts| -> Result<Histogram> {
            if let Some(t) = &table {
                counts.write_table(prefix, t)?;
            }
            counts.write_hist(prefix)?;
            Ok(counts.hist)
        };
        // through super-mers the input is read once, stdin too
        let (_, mode) = choose(self.k);
        if self.smers.unwrap_or_else(|| use_smers(self.k, true)) && !mode.rescan && std::env::var_os("MMKT_PROFILE_HELD").is_none() {
            let p = crate::smer::Params::new(self.k, self.memory, self.temp());
            return crate::smer::count_profiled(&p, &self.pool()?, paths, &self.read_options(), prefix, table.as_ref(), Some(opts.parts));
        }
        // stdin cannot be read twice; MMKT_PROFILE_HELD (for comparisons)
        // profiles against the counts held in memory, as before 2026-12
        let whole = mode.rescan || std::env::var_os("MMKT_STREAM").is_some_and(|v| v == "0");
        if whole || paths.iter().any(|p| p.as_ref() == Path::new("-")) || std::env::var_os("MMKT_PROFILE_HELD").is_some() {
            return held(self.count_files_profiled(paths, prefix, opts)?);
        }
        let pool = self.pool()?;
        let read = self.read_options();
        // the table profiled against: the one asked for if it has every
        // k-mer, else one of the temporary directory's
        let temp = match &table {
            Some(t) if t.min_count <= 1 => None,
            _ => Some(crate::fastk::ktab::TempTable::new(&self.temp())?),
        };
        let every = TableOptions { min_count: 1, parts: 1, threads: self.threads };
        let (tp, topts) = match (&temp, &table) {
            (Some(t), _) => (t.prefix(), &every),
            (None, Some(t)) => (prefix, t),
            (None, None) => unreachable!("a table, or a temporary one"),
        };
        let (ended, tally) = self.streamed(paths, &read, &pool, Ending::Disk(Some((tp, topts))))?;
        let batch = crate::profile::Batching::within(self.memory, self.k);
        match ended {
            // the input fit in one batch: counted, and profiled, in memory
            Ended::Counts(mut counts) => {
                pool.install(|| counts.index_finely());
                crate::profile::write_profiles_files(&counts, paths, &read, prefix, opts.parts, Some(tally), batch, &pool)?;
                held(counts)
            }
            Ended::Disk(h) => {
                let t = crate::Table::open(tp)?;
                crate::profile::write_profiles_files(&t, paths, &read, prefix, opts.parts, Some(tally), batch, &pool)?;
                if let (Some(want), Some(_)) = (&table, &temp) {
                    let kept = h.iter().filter(|&(f, _)| f >= want.min_count as u32).map(|(_, n)| n as u64).sum();
                    let entries = pool.install(|| crate::fastk::ktab::write_kept(t.as_fastk(), prefix, want.min_count, want.parts, kept))?;
                    // the true counts past the cap, beside the table cut
                    if let Some(o) = t.overflow()? {
                        o.write_beside(prefix, want.min_count, entries)?;
                    }
                }
                drop(t);
                drop(temp);
                h.write(prefix)?;
                Ok(h)
            }
        }
    }

    /// Counts sequences held in memory (on the current pool).
    fn in_memory(&self, seqs: Input) -> Result<Counts> {
        let (words, mode) = choose(self.k);
        let (k, t, temp, m) = (self.k, self.threads, self.temp(), self.memory);
        match words {
            WordSize::W32 => engine::<u64, u32, 16>(k, t, seqs, Budget::new(m, 4, t), &temp, mode),
            WordSize::W64 if k <= 32 => engine::<u64, u64, 8>(k, t, seqs, Budget::new(m, 8, t), &temp, mode),
            WordSize::W64 => engine::<u128, u64, 8>(k, t, seqs, Budget::new(m, 8, t), &temp, mode),
            WordSize::W128 => engine::<u128, u128, 4>(k, t, seqs, Budget::new(m, 16, t), &temp, mode),
        }
    }

    fn pool(&self) -> Result<rayon::ThreadPool> {
        rayon::ThreadPoolBuilder::new()
            .num_threads(self.threads)
            .build()
            .map_err(|e| Error::Invalid(format!("cannot start {} threads: {e}", self.threads)))
    }

    /// Counts the k-mers of sequences given as byte strings (as they are:
    /// [`hoco`](Counter::hoco) and [`skip`](Counter::skip) are for files).
    pub fn count_seqs<I, S>(&self, seqs: I) -> Result<Counts>
    where
        I: IntoIterator<Item = S>,
        S: AsRef<[u8]>,
    {
        self.count_owned(seqs.into_iter().collect())
    }

    /// Counts the k-mers of a [`Sequences`] set.
    pub fn count(&self, seqs: &Sequences) -> Result<Counts> {
        self.pool()?.install(|| self.in_memory(Input::Borrowed(seqs)))
    }

    /// Counts the k-mers of a [`Sequences`] set it takes over, freeing the
    /// sequences as soon as they are no longer needed (before the sort),
    /// which lowers peak memory by about a byte per base.
    pub fn count_owned(&self, seqs: Sequences) -> Result<Counts> {
        self.pool()?.install(|| self.in_memory(Input::Owned(seqs)))
    }
}

/// Distinct k-mers stored as the bits below their bucket, in the words
/// [`word_size`] chooses.
#[derive(Clone)]
enum Words {
    U32(Buf<u32>),
    U64(Buf<u64>),
    U128(Buf<u128>),
}

/// Evaluates `$body` with `$ks` bound to the words' buffer, whichever type.
macro_rules! with_words {
    ($w:expr, $ks:ident => $body:expr) => {
        match $w {
            Words::U32($ks) => $body,
            Words::U64($ks) => $body,
            Words::U128($ks) => $body,
        }
    };
}

/// A word type the engine can store k-mers in.
trait Storable: Word {
    /// The word of a hash-table slot that packs such a key and its count
    /// ([`PackedAcc`]; where the key leaves room, see [`Hash::packs`]), and
    /// that a table's k-mers are sorted in ([`Hash::sort_out`]): `u64` for
    /// `u32` and `u64` keys, `u128` for `u128` keys (k >= 40).
    type Slot: SlotWord;
    fn wrap(b: Buf<Self>) -> Words;
    /// The key as a slot word (zero-extended).
    fn to_slot(self) -> Self::Slot;
    /// A key from a slot word below 2^`Self::BITS`.
    fn from_slot(s: Self::Slot) -> Self;
}
impl Storable for u32 {
    type Slot = u64;
    fn wrap(b: Buf<u32>) -> Words {
        Words::U32(b)
    }
    #[inline(always)]
    fn to_slot(self) -> u64 {
        self as u64
    }
    #[inline(always)]
    fn from_slot(s: u64) -> u32 {
        s as u32
    }
}
impl Storable for u64 {
    type Slot = u64;
    fn wrap(b: Buf<u64>) -> Words {
        Words::U64(b)
    }
    #[inline(always)]
    fn to_slot(self) -> u64 {
        self
    }
    #[inline(always)]
    fn from_slot(s: u64) -> u64 {
        s
    }
}
impl Storable for u128 {
    type Slot = u128;
    fn wrap(b: Buf<u128>) -> Words {
        Words::U128(b)
    }
    #[inline(always)]
    fn to_slot(self) -> u128 {
        self
    }
    #[inline(always)]
    fn from_slot(s: u128) -> u128 {
        s
    }
}

/// The word of a packed hash-table slot ([`PackedAcc`]): how a probe tells
/// that a slot holds its key.
trait SlotWord: Word {
    /// Whether a probe tests a slot for its key before testing that it is
    /// empty ([`SlotWord::holds`] is then false for an empty slot).
    const HIT_FIRST: bool;
    /// Whether slot `s` holds key `x` (`key`: `x << cb`, `cb` count bits);
    /// `s` is not empty unless [`SlotWord::HIT_FIRST`].
    fn holds(s: Self, x: Self, key: Self, cb: u32) -> bool;
}

impl SlotWord for u64 {
    const HIT_FIRST: bool = false;
    #[inline(always)]
    fn holds(s: u64, x: u64, _key: u64, cb: u32) -> bool {
        s >> cb == x
    }
}

impl SlotWord for u128 {
    const HIT_FIRST: bool = true;
    /// The high halves first: they differ for nearly every other key, and
    /// one compare rules those out where a u128 shift takes several steps.
    /// In a micro-benchmark (2026-12) adds took about 20% less time than
    /// with `s >> cb == x` in tables of 0.4-4 MB, 5-15% less at 64 MB, and
    /// were level with 20-byte wide slots (which `s >> cb == x` trailed by
    /// 20%). A full slot's low half is never 0 (its count is at least 1),
    /// so the key 0 is never found in an empty slot.
    #[inline(always)]
    fn holds(s: u128, _x: u128, key: u128, cb: u32) -> bool {
        let (shi, slo) = ((s >> 64) as u64, s as u64);
        shi == (key >> 64) as u64 && slo != 0 && (slo ^ key as u64) >> cb == 0
    }
}

#[inline]
fn find<W: Word>(ks: &[W], x: W) -> Option<usize> {
    ks.binary_search(&x).ok()
}

/// The counted k-mers of a data set: every distinct canonical k-mer with its
/// count (clipped at 32,767), in sorted order, the histogram, and the true
/// counts of the k-mers clipped ([`overflow`](Counts::overflow)). Held in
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
    /// The true counts of the k-mers clipped at [`MAX_COUNT`].
    over: Overflow,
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

    /// The true counts of the k-mers whose counts stop at [`MAX_COUNT`]
    /// (those seen 32,767 times or more), which
    /// [`write_table`](Counts::write_table) writes beside the table (see
    /// [`over`](crate::over)); empty if there are none.
    ///
    /// ```
    /// # fn main() -> Result<(), Box<dyn std::error::Error>> {
    /// use mmkt::{Counter, MAX_COUNT};
    /// let poly_a = vec![b'A'; 40_004]; // aaaaa 40,000 times
    /// let counts = Counter::new(5)?.threads(2).count_seqs([poly_a.as_slice(), b"ACGTACGTAC".as_slice()])?;
    /// assert_eq!(counts.get("aaaaa".parse()?), Some(MAX_COUNT));
    /// assert_eq!(counts.overflow().get("ttttt".parse()?), Some(40_000)); // = aaaaa
    /// assert_eq!(counts.overflow().len(), 1);
    /// # Ok(()) }
    /// ```
    pub fn overflow(&self) -> &Overflow {
        &self.over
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
        with_code!(self.k, C => self.position(kmer.canonical().code::<C>())).map(|i| self.counts[i])
    }

    /// Count of a k-mer given as the code of its canonical form (of any
    /// [`Code`] type that holds it); 0 if absent.
    #[inline]
    pub(crate) fn lookup<C: Code>(&self, x: C) -> u16 {
        self.position(x).map_or(0, |i| self.counts[i])
    }

    /// Bits below the bucket.
    #[inline(always)]
    fn shift(&self) -> u32 {
        2 * self.k as u32 - self.bbits
    }

    #[inline]
    fn position<C: Code>(&self, x: C) -> Option<usize> {
        let (lo, hi) = self.slot_range(x);
        let suffix = x & low::<C>(self.shift());
        with_words!(&self.kmers, ks => find(&ks[lo..hi], suffix.word())).map(|i| lo + i)
    }

    /// The range of `kmers` that holds `x` if it is present.
    #[inline]
    fn slot_range<C: Code>(&self, x: C) -> (usize, usize) {
        let slot = (x >> (2 * self.k as u32 - self.ibits)).index();
        let per_bucket = 1usize << (self.ibits - self.bbits);
        let base = self.start[slot / per_bucket];
        let lo = if slot & (per_bucket - 1) == 0 { 0 } else { self.ends[slot - 1] as usize };
        (base + lo, base + self.ends[slot] as usize)
    }

    /// The `i`th distinct k-mer of bucket `b`.
    #[inline]
    fn kmer_at<C: Code>(&self, b: usize, i: usize) -> C {
        let base = C::from_u64(b as u64) << self.shift();
        base | with_words!(&self.kmers, ks => C::of_word(ks[self.start[b] + i]))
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

    /// The table as consecutive sorted pieces, one per non-empty bucket,
    /// with codes of type `C`.
    pub(crate) fn pieces<C: Code>(&self) -> Vec<Piece<'_, C>> {
        let sh = self.shift();
        (0..self.start.len())
            .filter(|&b| self.len[b] > 0)
            .map(|b| {
                let r = self.start[b]..self.start[b] + self.len[b];
                let keys = match &self.kmers {
                    Words::U32(ks) => Keys::U32(&ks[r.clone()]),
                    Words::U64(ks) => Keys::U64(&ks[r.clone()]),
                    Words::U128(ks) => Keys::U128(&ks[r.clone()]),
                };
                Piece { base: C::from_u64(b as u64) << sh, keys, counts: &self.counts[r] }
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
    /// `.<root>.ktab.N`. Returns the stub's path. If the table holds k-mers
    /// at [`MAX_COUNT`], their true counts ([`overflow`](Counts::overflow))
    /// go to the side file `.<root>.ktab.over` beside it (see
    /// [`over`](crate::over)), which FastK ignores and
    /// [`Table::overflow`](crate::Table::overflow) reads. An older side file
    /// there is removed either way.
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
    ///
    /// # Errors
    ///
    /// If the table's files cannot be written.
    pub fn write_table(&self, prefix: impl AsRef<Path>, opts: &TableOptions) -> Result<PathBuf> {
        let prefix = prefix.as_ref();
        let min_count = opts.min_count.max(1);
        with_code!(self.k, C => {
            let pieces = self.pieces::<C>();
            crate::util::with_threads(opts.threads, || write_ktab(prefix, self.k, &pieces, min_count, opts.parts))??;
        });
        // the table's entries: the k-mers seen at least min_count times
        let entries = self.hist.iter().filter(|&(f, _)| f >= min_count as u32).map(|(_, n)| n as u64).sum();
        self.over.write_beside(prefix, min_count, entries)?;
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
    /// The side file of true counts past [`MAX_COUNT`] ([`over`](crate::over))
    /// holds only k-mers the table keeps.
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
    fn count_bits(&self, canonical: u128) -> u16 {
        with_code!(self.k, C => self.lookup(C::from_u128(canonical)))
    }

    fn len(&self) -> usize {
        self.distinct
    }

    fn count_many(&self, kmers: &[u128], out: &mut [u16]) {
        // (the lookups take codes of any width that holds the k-mers)
        self.lookup_many(kmers, out)
    }
}

impl crate::profile::Sealed for Counts {
    fn in_memory(&self) -> Option<&Counts> {
        Some(self)
    }

    fn count_many64(&self, kmers: &[u64], out: &mut [u16]) {
        self.lookup_many(kmers, out)
    }

    fn segment64<'a>(&'a self, lo: u64, last: u64, buf: &'a mut crate::profile::SegmentBuf<u64>) -> (&'a [u64], &'a [u16]) {
        self.segment(lo, last, buf)
    }

    fn segment128<'a>(&'a self, lo: u128, last: u128, buf: &'a mut crate::profile::SegmentBuf<u128>) -> (&'a [u128], &'a [u16]) {
        self.segment(lo, last, buf)
    }
}

impl Counts {
    /// The k-mers with codes in `lo..=last` and their counts, copied into
    /// `buf`.
    fn segment<'a, C: Code>(&'a self, lo: C, last: C, buf: &'a mut crate::profile::SegmentBuf<C>) -> (&'a [C], &'a [u16]) {
        let sh = self.shift();
        let m = low::<C>(sh);
        buf.clear();
        let nb = self.start.len();
        let (b0, b1) = ((lo >> sh).index(), (last >> sh).index().min(nb - 1));
        for b in b0..=b1 {
            let (s, n) = (self.start[b], self.len[b]);
            let lo_s = if b == b0 { lo & m } else { C::default() };
            let hi_s = if b == b1 { last & m } else { m };
            let base = C::from_u64(b as u64) << sh;
            with_words!(&self.kmers, ks => {
                let ks = &ks[s..s + n];
                let a = ks.partition_point(|&w| C::of_word(w) < lo_s);
                let z = ks.partition_point(|&w| C::of_word(w) <= hi_s);
                buf.kmers.extend(ks[a..z].iter().map(|&w| base | C::of_word(w)));
                buf.counts.extend_from_slice(&self.counts[s + a..s + z]);
            });
        }
        (&buf.kmers, &buf.counts)
    }
}

impl Counts {
    /// Answers `len` queries at `q` in place, each a k-mer's bits below a
    /// profile bucket that starts at `lo`: answer i (a `u16` count, bytes
    /// 2i..2i+2) overlaps only queries <= i, already read. A bucket's
    /// queries fall in one small part of the k-mers and their index, which
    /// stays in cache; [`Counts::index_finely`] makes each lookup about
    /// twice as fast.
    ///
    /// # Safety
    /// `q` points to `len` readable and writable words.
    pub(crate) unsafe fn answer_in_place<C: Code, Q: Word>(&self, q: *mut Q, len: usize, lo: C) {
        // in groups of G whose cache misses overlap, as in lookup_many (a
        // pipeline with a fixed distance ahead was slower): a group's
        // queries are all read before its answers are written
        const G: usize = 32;
        let out = q as *mut u16;
        let m = low::<C>(self.shift());
        let sh = 2 * self.k as u32 - self.ibits;
        let (mut xs, mut r) = ([C::default(); G], [(0usize, 0usize); G]);
        with_words!(&self.kmers, ks => {
            let mut q0 = 0;
            while q0 < len {
                let g = (len - q0).min(G);
                for (i, x) in xs[..g].iter_mut().enumerate() {
                    // SAFETY: q0 + i < len (the caller's promise)
                    *x = lo | C::of_word(unsafe { q.add(q0 + i).read() });
                    prefetch(self.ends.as_ptr().wrapping_add((*x >> sh).index().wrapping_sub(1)));
                }
                for i in 0..g {
                    r[i] = self.slot_range(xs[i]);
                    prefetch(ks.as_ptr().wrapping_add((r[i].0 + r[i].1) / 2));
                }
                for i in 0..g {
                    let (a, b) = r[i];
                    let v = find(&ks[a..b], (xs[i] & m).word()).map_or(0, |j| self.counts[a + j]);
                    unsafe { out.add(q0 + i).write(v) };
                }
                q0 += g;
            }
        })
    }

    /// Rebuilds the lookup index with about [`LOOKUP_PER`] k-mers a slot
    /// rather than [`INDEX_PER`] (a byte a k-mer rather than an eighth),
    /// for many lookups, as profiles make: each then reads one cache line
    /// of k-mers, and profiling reads is about twice as fast.
    pub(crate) fn index_finely(&mut self) {
        let kbits = 2 * self.k as u32;
        let ibits = index_bits(self.distinct as u64, LOOKUP_PER, self.bbits, kbits);
        if ibits <= self.ibits {
            return;
        }
        let per_bucket = 1usize << (ibits - self.bbits);
        let mut ends = vec![0u32; self.start.len() * per_bucket];
        let (start, len) = (&self.start, &self.len);
        with_words!(&self.kmers, ks => ends.par_chunks_mut(per_bucket).enumerate().for_each(|(b, es)| slot_ends(&ks[start[b]..start[b] + len[b]], es, kbits - ibits)));
        self.ends = ends;
        self.ibits = ibits;
    }

    /// The counts of canonical k-mers given as codes of any [`Code`] type
    /// that holds them (0 if absent).
    fn lookup_many<C: Code>(&self, kmers: &[C], out: &mut [u16]) {
        // Three sweeps over a group so its cache misses overlap: slot ends,
        // then the middle of each k-mer range, then the searches.
        const G: usize = 32;
        let sh = 2 * self.k as u32 - self.ibits;
        let m = low::<C>(self.shift());
        for (xs, os) in kmers.chunks(G).zip(out.chunks_mut(G)) {
            for &x in xs {
                prefetch(self.ends.as_ptr().wrapping_add((x >> sh).index().wrapping_sub(1)));
            }
            let mut r = [(0usize, 0usize); G];
            for (i, &x) in xs.iter().enumerate() {
                r[i] = self.slot_range(x);
                let mid = (r[i].0 + r[i].1) / 2;
                with_words!(&self.kmers, ks => prefetch(ks.as_ptr().wrapping_add(mid)));
            }
            for (i, (&x, o)) in xs.iter().zip(os.iter_mut()).enumerate() {
                let (lo, hi) = r[i];
                *o = with_words!(&self.kmers, ks => find(&ks[lo..hi], (x & m).word())).map_or(0, |j| self.counts[lo + j]);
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
    /// Plans the chunks and buckets for words holding `word_bits` bits
    /// ([`word_bits`]), and runs pass 1 over the k-mers as `C` codes.
    /// Buckets are sized for the larger of the input's k-mers and `entries`
    /// (the size of a table to look them up in).
    pub(crate) fn new<C: Code>(k: usize, threads: usize, seqs: &Sequences, word_bits: u32, entries: u64) -> Layout {
        Layout::build::<C>(k, threads, seqs, |upper| bucket_bits(upper.max(entries), threads, 2 * k as u32, word_bits))
    }

    /// [`Layout::new`] with the bucket bits given (the batches of a stream
    /// share their buckets).
    fn with_bbits<C: Code>(k: usize, threads: usize, seqs: &Sequences, bbits: u32) -> Layout {
        Layout::build::<C>(k, threads, seqs, |_| bbits)
    }

    /// Plans the chunks, takes the bucket bits from `bits` (given the
    /// input's k-mers at most), and runs pass 1.
    fn build<C: Code>(k: usize, threads: usize, seqs: &Sequences, bits: impl FnOnce(u64) -> u32) -> Layout {
        let total = seqs.total_bases();
        let target = (total / (threads * 8).max(1)).clamp(1 << 16, 1 << 23);
        let (segs, chunks, upper) = plan(seqs, k, target);
        let kbits = 2 * k as u32;
        let bbits = bits(upper);
        let nb = 1usize << bbits;
        let shift = kbits - bbits;
        let ibits = index_bits(upper, INDEX_PER, bbits, kbits);

        let arena = seqs.arena();
        let rel: Vec<Vec<u32>> = chunks
            .par_iter()
            .map(|r| {
                let mut h = vec![0u32; nb];
                for &(s, e) in &segs[r.clone()] {
                    // SAFETY: the bucket of a k-mer is < nb.
                    for_each_canonical::<C>(&arena[s..e], k, |_, x| unsafe {
                        *h.get_unchecked_mut((x >> shift).index()) += 1;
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
    fn scatter<C: Code, W: Word, const N: usize>(&self, arena: &[u8], b0: usize, b1: usize, buf: &mut [W]) -> Vec<usize> {
        let (starts, off) = self.offsets(b0, b1);
        self.scatter_off::<C, W, N>(arena, b0, b1, buf, off, starts[b1 - b0]);
        starts
    }

    /// [`Layout::scatter`] with the offsets given (`n` k-mers in all).
    pub(crate) fn scatter_off<C: Code, W: Word, const N: usize>(
        &self,
        arena: &[u8],
        b0: usize,
        b1: usize,
        buf: &mut [W],
        off: Vec<Vec<usize>>,
        n: usize,
    ) {
        self.scatter_range::<C, W, N>(arena, 0..self.chunks.len(), b0, b1, buf, off, n)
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
    fn scatter_fill<C: Code, W: Word, const N: usize>(&self, arena: &[u8], cr: std::ops::Range<usize>, buf: &mut [W]) -> Vec<usize> {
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
        self.scatter_range::<C, W, N>(arena, cr, 0, nb, buf, off, starts[nb]);
        starts
    }

    /// [`Layout::scatter_off`] over the chunks `cr` only (`off` holds their
    /// offsets, one entry per chunk of `cr`).
    #[allow(clippy::too_many_arguments)]
    fn scatter_range<C: Code, W: Word, const N: usize>(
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
        let (k, shift, smask) = (self.k, self.shift, low::<C>(self.shift));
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
                    for_each_canonical::<C>(a, k, |_, x| {
                        bat[m] = ((x >> shift).index() as u32, (x & smask).word());
                        m += 1;
                        if m == B {
                            w.push_batch(&bat);
                            m = 0;
                        }
                    });
                    w.push_batch(&bat[..m]);
                } else if all {
                    for_each_canonical::<C>(a, k, |_, x| w.push((x >> shift).index(), (x & smask).word()));
                } else if discard {
                    for_each_canonical::<C>(a, k, |_, x| {
                        let j = (x >> shift).index().wrapping_sub(b0);
                        w.push(j.min(nr), (x & smask).word());
                    });
                } else {
                    for_each_canonical::<C>(a, k, |_, x| {
                        let j = (x >> shift).index().wrapping_sub(b0);
                        if j < nr {
                            w.push(j, (x & smask).word());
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
    /// ends to its `per_bucket` entries of `ends`. The buckets are bucket
    /// `b0` onwards. Returns the distinct k-mers per bucket and the k-mers
    /// clipped at [`MAX_COUNT`] (codes, with their true counts), in order.
    fn sort<W: Word>(&self, buf: &mut [W], cs: &mut [u16], ends: &mut [u32], starts: &[usize], b0: usize, scratch: &[Mutex<Vec<W>>]) -> (Vec<usize>, Capped) {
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
        let out: Vec<(usize, Vec<(W, u64)>)> = work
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
        let over = out.iter().enumerate().flat_map(|(j, (_, o))| o.iter().map(move |&(w, n)| ((((b0 + j) as u128) << shift) | w.to_u128(), n))).collect();
        (out.into_iter().map(|x| x.0).collect(), over)
    }

    /// Adds each bucket of a fill (`starts` as from [`Layout::scatter_fill`])
    /// to the bucket's accumulator: into its hash table, or sorted and
    /// counted, then merged in while in cache. Returns the k-mers the merges
    /// found already present and the distinct k-mers they merged.
    fn add_fill<W: Storable>(&self, buf: &mut [W], cs: &mut [u32], starts: &[usize], acc: &mut [Acc<W>], scratch: &[Mutex<Vec<W>>]) -> (usize, usize) {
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

/// K-mers per slot of the lookup index of [`Counts`]: 4 bytes for 32.
const INDEX_PER: u64 = 32;

/// K-mers per slot of the index rebuilt for profiling
/// ([`Counts::index_finely`]): a byte a k-mer, for lookups twice as fast.
const LOOKUP_PER: u64 = 4;

/// Bits of the lookup index for `n` k-mers: about `per` k-mers per slot, at
/// least the bucket bits.
fn index_bits(n: u64, per: u64, bbits: u32, kbits: u32) -> u32 {
    (64 - (n / per).max(1).leading_zeros()).clamp(bbits, (bbits + 16).min(kbits))
}

/// Whether the counts of `distinct` k-mers, `need` bytes, fit in the
/// memory left once `freed` bytes are freed: if not, an error saying what
/// they need, so that a count too big for its memory stops with a reason
/// rather than being killed.
fn check_fits(need: usize, freed: usize, distinct: usize) -> Result<()> {
    match crate::util::memory_available() {
        Some(room) if need > room.saturating_add(freed) => Err(too_big(distinct, "", need, room.saturating_add(freed))),
        _ => Ok(()),
    }
}

/// The error of [`check_fits`] (`about`: "about ", for k-mers estimated
/// from the part merged when the merge stopped).
fn too_big(distinct: usize, about: &str, need: usize, room: usize) -> Error {
    let gb = |b: usize| {
        let g = b as f64 / (1u64 << 30) as f64;
        if g < 10.0 { format!("{g:.2}") } else { format!("{g:.1}") }
    };
    Error::Invalid(format!(
        "the counts of {about}{distinct} distinct k-mers need {about}{} GB of memory, and only {} GB is left \
         (the free memory, or what the job may use): run it with more memory",
        gb(need),
        gb(room)
    ))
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
struct Acc<W: Storable> {
    ks: Vec<W>,
    cs: Vec<u32>,
    hash: Option<Hash<W>>,
}

/// A bucket's hash table: slots packing the key and a count into one
/// [`Storable::Slot`] word when the key leaves room for at least
/// [`PACK_MIN`] count bits (8-byte slots for u64 k-mers below the bucket's
/// prefix, 16-byte ones for u128 k-mers), else a key and a u32 count side
/// by side.
enum Hash<W: Storable> {
    Wide(HashAcc<W>),
    Packed(PackedAcc<W::Slot>),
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

/// Slots for about `n` k-mers at most [`max_load`] full. Tables take any
/// number of slots (not only powers of two), so that together they can
/// grow to what the budget leaves rather than doubling past it.
fn table_slots(n: usize) -> usize {
    n.max(8) * 8 / max_load() + 1
}

/// A k-mer's home slot in a table of `n`: the high bits of a multiplicative
/// hash ([`Word::hash64`] of its word) scaled to `n` (for a power of two,
/// the same slot as taking the top bits).
#[inline(always)]
fn home(x: u64, n: usize) -> usize {
    ((x.wrapping_mul(0x9E37_79B9_7F4A_7C15) as u128 * n as u128) >> 64) as usize
}

/// Slots a table grows to when an add finds it full: a quarter more (the
/// [`Filler`] grows tables before each fill, so this is seldom needed).
fn grown(n: usize) -> usize {
    n + n / 4 + 8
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

impl<W: Storable> Hash<W> {
    /// Count bits of a packed slot for k-mers below 2^`bits`: what the key
    /// leaves of the slot word, at most 32.
    fn count_bits(bits: u32) -> u32 {
        W::Slot::BITS.saturating_sub(bits).min(32)
    }

    /// Whether a table for k-mers below 2^`bits` packs a count into each
    /// key's slot (u64 and u128 words; `MMKT_PACK=0` turns it off).
    fn packs(bits: u32) -> bool {
        W::BITS >= 64 && Self::count_bits(bits) >= PACK_MIN && std::env::var_os("MMKT_PACK").is_none_or(|v| v != "0")
    }

    /// Whether a table for k-mers below 2^`bits` is sorted in its own slots
    /// for a drain ([`Hash::sort_out`]): packed ones, and wide ones whose
    /// slot is a slot word (u32 words); else in buffers as big as it is.
    fn sorts_in_place(bits: u32) -> bool {
        Self::packs(bits) || std::mem::size_of::<Slot<W>>() == std::mem::size_of::<W::Slot>()
    }

    /// A table for k-mers below 2^`bits` of `slots` slots.
    fn with_slots(slots: usize, bits: u32) -> Hash<W> {
        if Self::packs(bits) {
            Hash::Packed(PackedAcc::with_slots(slots, Self::count_bits(bits)))
        } else {
            Hash::Wide(HashAcc::with_slots(slots))
        }
    }

    /// Grows the table to `slots` slots.
    fn grow_to(&mut self, slots: usize) {
        match self {
            Hash::Wide(h) => h.grow_to(slots),
            Hash::Packed(h) => h.grow_to(slots),
        }
    }

    /// The k-mers in order and their counts, leaving the table empty with
    /// its memory kept (for a spill).
    fn drain_sorted(&mut self, bits: u32) -> (Vec<W>, Vec<u32>) {
        match self {
            Hash::Wide(h) => h.drain_sorted(bits),
            Hash::Packed(h) => h.drain_sorted(bits),
        }
    }

    /// Bytes per slot of a table for k-mers below 2^`bits`.
    fn slot_bytes(bits: u32) -> usize {
        if Self::packs(bits) { std::mem::size_of::<W::Slot>() } else { std::mem::size_of::<Slot<W>>() }
    }

    /// Slots and bytes per slot.
    fn slots(&self) -> (usize, usize) {
        match self {
            Hash::Wide(h) => (h.slots.len(), std::mem::size_of::<Slot<W>>()),
            Hash::Packed(h) => (h.slots.len(), std::mem::size_of::<W::Slot>()),
        }
    }

    /// Bytes held (the side table of a packed one at about 48 per entry,
    /// 64 for u128 keys).
    fn bytes(&self) -> usize {
        let (n, s) = self.slots();
        n * s + if let Hash::Packed(h) = self { h.big.len() * if W::Slot::BITS > 64 { 64 } else { 48 } } else { 0 }
    }

    fn len(&self) -> usize {
        match self {
            Hash::Wide(h) => h.len,
            Hash::Packed(h) => h.len,
        }
    }

    #[cfg(test)]
    fn add(&mut self, x: W, c: u32) {
        match self {
            Hash::Wide(h) => h.add(x, c),
            Hash::Packed(h) => h.add(x.to_slot(), c as u64),
        }
    }

    fn add_all(&mut self, xs: &[W]) {
        match self {
            Hash::Wide(h) => h.add_all(xs),
            Hash::Packed(h) => h.add_all(xs),
        }
    }

    /// Adds `cs[i]` to the count of each k-mer `xs[i]` (prefetching, as
    /// [`Hash::add_all`]).
    fn add_counted(&mut self, xs: &[W], cs: &[u32]) {
        assert_eq!(xs.len(), cs.len());
        match self {
            Hash::Wide(h) => h.add_with(xs, |i| cs[i]),
            Hash::Packed(h) => h.add_with(xs, |i| cs[i]),
        }
    }

    fn into_sorted(self, bits: u32) -> (Vec<W>, Vec<u32>) {
        match self {
            Hash::Wide(h) => h.into_sorted(bits),
            Hash::Packed(h) => h.into_sorted(bits),
        }
    }

    /// The slots as slot words, where a slot is one (packed ones, and wide
    /// ones of `u32` words, 8 bytes); `None` for wide ones of `u64` and
    /// `u128` words.
    fn slot_words(&mut self) -> Option<&mut [W::Slot]> {
        match self {
            Hash::Packed(h) => Some(&mut h.slots[..]),
            Hash::Wide(h) if std::mem::size_of::<Slot<W>>() == std::mem::size_of::<W::Slot>() && !h.slots.is_empty() => {
                // SAFETY: slots of plain integers as big as a slot word, in
                // a mapping of their own (so aligned for it), viewed as as
                // many slot words
                Some(unsafe { std::slice::from_raw_parts_mut(h.slots.as_mut_ptr() as *mut W::Slot, h.slots.len()) })
            }
            Hash::Wide(_) => None,
        }
    }

    /// Sorts the k-mers for a drain, then [`Hash::sorted`] gives them: in
    /// the table's own slots where a slot is a slot word (packed slots
    /// `key << cb | count`; a wide `u32` slot's key and count swapped to
    /// `key << 32 | count`, so that the value orders it), moved to the
    /// front in order; else in `d`'s buffers, the table emptied (its memory
    /// kept if `keep`, for a spill). In-place slots are no table until
    /// [`Hash::clear_sorted`] (or dropped).
    fn sort_out(&mut self, bits: u32, keep: bool, d: &mut Drain<W>) {
        d.carry.clear();
        let lo = match self {
            Hash::Packed(h) => {
                d.carry.extend(h.big.drain());
                d.carry.sort_unstable();
                h.cb
            }
            Hash::Wide(_) => 32,
        };
        let wide = matches!(self, Hash::Wide(_));
        let tmp = &mut d.tmp;
        match self.slot_words() {
            Some(s) => {
                let zero = W::Slot::default();
                let mut n = 0;
                for r in 0..s.len() {
                    let v = s[r];
                    if v != zero {
                        // an empty slot is 0, and so is every one past n
                        s[r] = zero;
                        // (wide: a u32 slot read as a u64, rotated by 32)
                        s[n] = if wide { v << 32 | v >> (W::Slot::BITS - 32) } else { v };
                        n += 1;
                    }
                }
                // keys below 2^bits, shifted past the counts' bits
                sort_in_place(&mut s[..n], tmp, (bits + lo).min(W::Slot::BITS));
                (d.slots, d.lo) = (Some(n), lo);
            }
            None => {
                if let Hash::Wide(h) = self {
                    h.sorted_into(bits, keep, d);
                }
                d.slots = None;
            }
        }
    }

    /// The k-mers in order and their counts, after [`Hash::sort_out`] with
    /// `d`.
    fn sorted<'a>(&'a mut self, d: &'a Drain<W>) -> Sorted<'a, W> {
        match (d.slots, self.slot_words()) {
            (Some(n), Some(s)) => Sorted::Slots { s: &s[..n], lo: d.lo, carry: &d.carry, j: 0 },
            _ => Sorted::Pairs { ks: &d.ks, cs: &d.cs },
        }
    }

    /// Empties a table after [`Hash::sort_out`] with `d`, keeping its
    /// memory.
    fn clear_sorted(&mut self, d: &Drain<W>) {
        if let (Some(n), Some(s)) = (d.slots, self.slot_words()) {
            s[..n].fill(W::Slot::default());
        }
        match self {
            Hash::Wide(h) => h.len = 0,
            Hash::Packed(h) => h.len = 0,
        }
    }
}

/// A bucket's k-mers in order with their counts (saturating at u32::MAX,
/// as the tables' own): from a table's slots sorted in place
/// ([`Hash::sort_out`]), or from sorted vectors.
#[derive(Clone)]
enum Sorted<'a, W: Storable> {
    /// Slots `key << lo | count`, and the counts carried past a slot's
    /// bits, (k-mer, more) in order; `j`: the next carry.
    Slots { s: &'a [W::Slot], lo: u32, carry: &'a [(W::Slot, u64)], j: usize },
    Pairs { ks: &'a [W], cs: &'a [u32] },
}

impl<W: Storable> Iterator for Sorted<'_, W> {
    type Item = (W, u64);
    #[inline]
    fn next(&mut self) -> Option<(W, u64)> {
        match self {
            Sorted::Slots { s, lo, carry, j } => {
                let (&v, rest) = s.split_first()?;
                *s = rest;
                // (lo <= 32: the count is in the low 64 bits)
                let (x, mut c) = (v >> *lo, v.to_u64() & ((1u64 << *lo) - 1));
                if let Some(&(y, more)) = carry.get(*j)
                    && y == x
                {
                    c = (c + more).min(u32::MAX as u64);
                    *j += 1;
                }
                Some((W::from_slot(x), c))
            }
            Sorted::Pairs { ks, cs } => {
                let ((&x, rk), (&c, rc)) = (ks.split_first()?, cs.split_first()?);
                (*ks, *cs) = (rk, rc);
                Some((x, c as u64))
            }
        }
    }
}

/// Keys up to which [`sort_in_place`] sorts a group with scratch.
const IN_PLACE_SMALL: usize = 1 << 14;

/// Sorts `v` (below 2^`bits`) with no more memory beside it than `tmp`
/// grows to for [`IN_PLACE_SMALL`] keys: a bigger group is first split in
/// place by its top 8 bits (an American flag sort pass), and its parts
/// sorted the same way.
fn sort_in_place<S: Word>(v: &mut [S], tmp: &mut Vec<S>, bits: u32) {
    let n = v.len();
    if n <= IN_PLACE_SMALL {
        if tmp.len() < n {
            tmp.resize(n, S::default());
        }
        msd_sort(v, &mut tmp[..n], bits);
        return;
    }
    if bits == 0 {
        return; // all equal
    }
    let d = bits.min(8);
    let shift = bits - d;
    let mask = (1u64 << d) - 1;
    let digit = |x: S| (x.digit(shift) & mask) as usize;
    let mut cnt = [0usize; 256];
    for &x in v.iter() {
        cnt[digit(x)] += 1;
    }
    if cnt[digit(v[0])] == n {
        return sort_in_place(v, tmp, shift);
    }
    let mut start = [0usize; 257];
    for g in 0..256 {
        start[g + 1] = start[g] + cnt[g];
    }
    // each group's next unplaced slot; a key taken from it is swapped
    // along to its own group's until one of this group's turns up
    let mut next = [0usize; 256];
    next.copy_from_slice(&start[..256]);
    for g in 0..256 {
        while next[g] < start[g + 1] {
            let mut x = v[next[g]];
            let mut e = digit(x);
            while e != g {
                std::mem::swap(&mut x, &mut v[next[e]]);
                next[e] += 1;
                e = digit(x);
            }
            v[next[g]] = x;
            next[g] += 1;
        }
    }
    for g in 0..256 {
        if start[g + 1] - start[g] > 1 {
            sort_in_place(&mut v[start[g]..start[g + 1]], tmp, shift);
        }
    }
}

/// A thread's buffers for tables' k-mers in order (in a spill, and in the
/// final merge), used for bucket after bucket. A table's k-mers are sorted
/// in its own slots where a slot holds one as a `u64` ([`Hash::sort_out`]):
/// buckets differ in size 30-fold (low-complexity k-mers), and a thread's
/// buffers sized for the biggest it has had took 0.3 GB beside a 4 GB
/// budget's tables in a spill. Buffers allocated afresh for each bucket
/// would land in heap pages the last [`trim_heap`](crate::util::trim_heap)
/// gave back, which the allocator then keeps resident.
#[derive(Default)]
struct Drain<W: Storable> {
    /// The k-mers and their counts, for tables whose slots cannot hold
    /// them sorted.
    ks: Vec<W>,
    cs: Vec<u32>,
    /// For the sort's passes.
    spare: Pairs<W>,
    /// Bytes encoded (a spilled run), a piece at a time.
    out: Vec<u8>,
    /// For [`sort_in_place`]'s small groups.
    tmp: Vec<W::Slot>,
    /// After [`Hash::sort_out`]: the k-mers are the table's first `slots`
    /// slots (`Some`), each `key << lo | count`, with the counts carried
    /// past a slot's bits in `carry` (sorted); else in `ks` and `cs`.
    slots: Option<usize>,
    lo: u32,
    carry: Vec<(W::Slot, u64)>,
}

impl<W: Storable> Drain<W> {
    /// Sorts `ks` (below 2^`bits`) with `cs`.
    fn sort(&mut self, bits: u32) {
        let a = (std::mem::take(&mut self.ks), std::mem::take(&mut self.cs));
        let ((ks, cs), spare) = sort_pairs_with(a, std::mem::take(&mut self.spare), bits);
        (self.ks, self.cs, self.spare) = (ks, cs, spare);
    }

    /// One per thread of the current pool.
    fn per_thread() -> Vec<Mutex<Drain<W>>> {
        (0..rayon::current_num_threads().max(1)).map(|_| Mutex::new(Drain::default())).collect()
    }

    /// This thread's, of [`Drain::per_thread`]'s.
    fn mine(all: &[Mutex<Drain<W>>]) -> std::sync::MutexGuard<'_, Drain<W>> {
        all[rayon::current_thread_index().unwrap_or(0) % all.len()].lock().unwrap_or_else(|e| e.into_inner())
    }
}

impl<W: Storable> Default for Acc<W> {
    fn default() -> Self {
        Acc { ks: Vec::new(), cs: Vec::new(), hash: None }
    }
}

impl<W: Storable> Acc<W> {
    /// Distinct k-mers so far.
    fn len(&self) -> usize {
        self.hash.as_ref().map_or(self.ks.len(), |h| h.len())
    }

    /// Bytes held.
    fn bytes(&self) -> usize {
        match &self.hash {
            Some(h) => h.bytes(),
            None => self.ks.capacity() * std::mem::size_of::<W>() + self.cs.capacity() * 4,
        }
    }

    /// Bytes of [`Acc::bytes`] on the heap (a table's slots are not).
    fn heap_bytes(&self) -> usize {
        match &self.hash {
            Some(h) => h.bytes() - h.slots().0 * h.slots().1,
            None => self.bytes(),
        }
    }

    /// Bytes that adding `f` k-mers could add: a table grown to hold them
    /// all as new ones, or the sorted vectors grown as [`Acc::merge`] grows
    /// them.
    fn growth(&self, f: usize) -> usize {
        match &self.hash {
            Some(h) => {
                let (n, s) = h.slots();
                table_slots(h.len() + f).saturating_sub(n) * s
            }
            None => {
                let (a, cap) = (self.ks.len(), self.ks.capacity());
                if cap - a >= f { 0 } else { f.max(a / 4) * (std::mem::size_of::<W>() + 4) }
            }
        }
    }

    /// Moves the k-mers (below 2^`bits`) into a hash table of `slots` slots
    /// (or more if they need more).
    fn switch_to_hash(&mut self, slots: usize, bits: u32) {
        let mut h = Hash::with_slots(slots.max(table_slots(self.ks.len())), bits);
        // in order of k-mer, so in no order of slot: prefetched (the switch,
        // 3 Gb of HiFi at k48/k64 --mem 12: 19-20 s without, 14-15 with)
        h.add_counted(&self.ks, &self.cs);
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

    /// As [`Acc::into_sorted`], leaving the accumulator empty; a hash table
    /// keeps its memory.
    fn drain_sorted(&mut self, bits: u32) -> (Vec<W>, Vec<u32>) {
        match &mut self.hash {
            Some(h) => h.drain_sorted(bits),
            None => (std::mem::take(&mut self.ks), std::mem::take(&mut self.cs)),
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
}

impl<W: Storable> HashAcc<W> {
    /// A table of `slots` slots.
    fn with_slots(slots: usize) -> HashAcc<W> {
        HashAcc { slots: Buf::zeroed(slots.max(8)), len: 0 }
    }

    #[inline(always)]
    fn home(&self, x: W) -> usize {
        home(x.hash64(), self.slots.len())
    }

    /// Adds `c` to the count of `x`.
    #[inline]
    fn add(&mut self, x: W, c: u32) {
        let n = self.slots.len();
        let mut i = self.home(x);
        loop {
            // SAFETY: i < n.
            let s = unsafe { self.slots.get_unchecked_mut(i) };
            let have = s.count;
            if have == 0 {
                *s = Slot { key: x, count: c };
                self.len += 1;
                if self.len * 8 > n * max_load() {
                    self.grow_to(grown(n));
                }
                return;
            }
            let key = s.key;
            if key == x {
                s.count = have.saturating_add(c);
                return;
            }
            i += 1;
            if i == n {
                i = 0;
            }
        }
    }

    fn grow_to(&mut self, slots: usize) {
        let old = std::mem::replace(&mut self.slots, Buf::zeroed(slots));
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
        self.add_with(xs, |_| 1);
    }

    /// Adds `c(i)` to the count of each k-mer `xs[i]`, prefetching as
    /// [`HashAcc::add_all`] does.
    #[inline]
    fn add_with(&mut self, xs: &[W], c: impl Fn(usize) -> u32) {
        const D: usize = 24;
        for &x in xs.iter().take(D) {
            prefetch(self.slots.as_ptr().wrapping_add(self.home(x)));
        }
        for (i, &x) in xs.iter().enumerate() {
            if let Some(&y) = xs.get(i + D) {
                prefetch(self.slots.as_ptr().wrapping_add(self.home(y)));
            }
            self.add(x, c(i));
        }
    }

    /// The k-mers and counts, unsorted.
    fn entries(&self) -> (Vec<W>, Vec<u32>) {
        let (mut ks, mut cs) = (Vec::new(), Vec::new());
        self.entries_into(&mut ks, &mut cs);
        (ks, cs)
    }

    /// [`HashAcc::entries`] into `ks` and `cs` (emptied first).
    fn entries_into(&self, ks: &mut Vec<W>, cs: &mut Vec<u32>) {
        ks.clear();
        cs.clear();
        ks.reserve(self.len);
        cs.reserve(self.len);
        for s in self.slots.iter() {
            let (key, count) = (s.key, s.count);
            if count > 0 {
                ks.push(key);
                cs.push(count);
            }
        }
    }

    /// The k-mers in order (sorted by their low `bits` bits) and counts.
    fn into_sorted(self, bits: u32) -> (Vec<W>, Vec<u32>) {
        let (ks, cs) = self.entries();
        drop(self.slots);
        sort_pairs(ks, cs, bits)
    }

    /// As [`HashAcc::into_sorted`], leaving the table empty.
    fn drain_sorted(&mut self, bits: u32) -> (Vec<W>, Vec<u32>) {
        let (ks, cs) = self.entries();
        self.slots.fill(Slot::default());
        self.len = 0;
        sort_pairs(ks, cs, bits)
    }

    /// As [`HashAcc::into_sorted`] (`keep`: [`HashAcc::drain_sorted`]),
    /// into `d`'s buffers.
    fn sorted_into(&mut self, bits: u32, keep: bool, d: &mut Drain<W>) {
        self.entries_into(&mut d.ks, &mut d.cs);
        if keep {
            self.slots.fill(Slot::default());
        } else {
            self.slots = Buf::zeroed(0);
        }
        self.len = 0;
        d.sort(bits);
    }
}

/// An open-addressing hash table like [`HashAcc`] in slots of one word `S`
/// (8 bytes for u64 k-mers, 16 for u128 ones, so that no slot spans two
/// cache lines): a slot is `key << cb | f`, with `f` (`cb` bits) the count
/// kept in the slot and 0 for an empty slot. When `f` would pass 2^cb - 1,
/// all but 1 of it is carried to `big`, so a k-mer's count is `f` plus its
/// carries.
struct PackedAcc<S: SlotWord> {
    /// (in a mapping of its own, as [`HashAcc`]'s)
    slots: Buf<S>,
    len: usize,
    cb: u32,
    big: std::collections::HashMap<S, u64>,
}

impl<S: SlotWord> PackedAcc<S> {
    /// A table of `slots` slots, `cb` count bits per slot.
    fn with_slots(slots: usize, cb: u32) -> PackedAcc<S> {
        debug_assert!((PACK_MIN..=32).contains(&cb));
        PackedAcc { slots: Buf::zeroed(slots.max(8)), len: 0, cb, big: Default::default() }
    }

    /// The home slot of key `x`: as [`HashAcc`]'s for the same key (a u64
    /// key is its own hash).
    #[inline(always)]
    fn home(&self, x: S) -> usize {
        home(x.hash64(), self.slots.len())
    }

    /// Adds `c` (> 0) to the count of `x` (below 2^(S::BITS - cb)).
    #[inline]
    fn add(&mut self, x: S, c: u64) {
        let (cb, n) = (self.cb, self.slots.len());
        // (cb <= 32: a slot's count is in its low 64 bits)
        let full = (1u64 << cb) - 1;
        let zero = S::default();
        let mut i = self.home(x);
        loop {
            // SAFETY: i < n.
            let s = unsafe { self.slots.get_unchecked_mut(i) };
            // (`x << cb` is loop-invariant: computed once where used)
            if S::HIT_FIRST && S::holds(*s, x, x << cb, cb) {
                Self::bump(s, &mut self.big, x, cb, c, full);
                return;
            }
            if *s == zero {
                *s = x << cb | S::from_u64(c.min(full));
                if c > full {
                    *self.big.entry(x).or_insert(0) += c - full;
                }
                self.len += 1;
                if self.len * 8 > n * max_load() {
                    self.grow_to(grown(n));
                }
                return;
            }
            if !S::HIT_FIRST && S::holds(*s, x, x << cb, cb) {
                Self::bump(s, &mut self.big, x, cb, c, full);
                return;
            }
            i += 1;
            if i == n {
                i = 0;
            }
        }
    }

    /// Adds `c` to the count in `x`'s slot `s` (`full`: the most its `cb`
    /// count bits hold).
    #[inline(always)]
    fn bump(s: &mut S, big: &mut std::collections::HashMap<S, u64>, x: S, cb: u32, c: u64, full: u64) {
        let f = (s.to_u64() & full) + c;
        if f <= full {
            *s = *s + S::from_u64(c);
        } else {
            // keep 1 in the slot (0 would mark it empty)
            *s = x << cb | S::from_u64(1);
            *big.entry(x).or_insert(0) += f - 1;
        }
    }

    /// Grows the table to `slots` slots; slots move whole (carries stay in
    /// `big`).
    fn grow_to(&mut self, slots: usize) {
        let old = std::mem::replace(&mut self.slots, Buf::zeroed(slots));
        let (cb, n, zero) = (self.cb, self.slots.len(), S::default());
        for &s in old.iter() {
            if s != zero {
                let mut i = self.home(s >> cb);
                // SAFETY: i < n.
                while unsafe { *self.slots.get_unchecked(i) } != zero {
                    i += 1;
                    if i == n {
                        i = 0;
                    }
                }
                self.slots[i] = s;
            }
        }
    }

    /// Counts every k-mer of `xs` once more, prefetching as
    /// [`HashAcc::add_all`] does.
    fn add_all<W: Storable<Slot = S>>(&mut self, xs: &[W]) {
        self.add_with(xs, |_| 1);
    }

    /// Adds `c(i)` to the count of each k-mer `xs[i]`, prefetching as
    /// [`HashAcc::add_all`] does.
    #[inline]
    fn add_with<W: Storable<Slot = S>>(&mut self, xs: &[W], c: impl Fn(usize) -> u32) {
        const D: usize = 24;
        for &x in xs.iter().take(D) {
            prefetch(self.slots.as_ptr().wrapping_add(self.home(x.to_slot())));
        }
        for (i, &x) in xs.iter().enumerate() {
            if let Some(&y) = xs.get(i + D) {
                prefetch(self.slots.as_ptr().wrapping_add(self.home(y.to_slot())));
            }
            self.add(x.to_slot(), c(i) as u64);
        }
    }

    /// The k-mers and the counts in their slots, unsorted.
    fn entries<W: Storable<Slot = S>>(&self) -> (Vec<W>, Vec<u32>) {
        let (cb, full, zero) = (self.cb, (1u64 << self.cb) - 1, S::default());
        let mut ks = Vec::with_capacity(self.len);
        let mut cs = Vec::with_capacity(self.len);
        for &s in self.slots.iter() {
            if s != zero {
                ks.push(W::from_slot(s >> cb));
                cs.push((s.to_u64() & full) as u32);
            }
        }
        (ks, cs)
    }

    /// Sorts `entries` and adds the carries in `big`.
    fn finish<W: Storable<Slot = S>>((ks, cs): (Vec<W>, Vec<u32>), big: std::collections::HashMap<S, u64>, bits: u32) -> (Vec<W>, Vec<u32>) {
        let (ks, mut cs) = sort_pairs(ks, cs, bits);
        for (x, more) in big {
            let i = ks.binary_search(&W::from_slot(x)).expect("a carried k-mer has a slot");
            cs[i] = (cs[i] as u64 + more).min(u32::MAX as u64) as u32;
        }
        (ks, cs)
    }

    /// The k-mers in order (keys below 2^`bits`) and their exact counts
    /// (saturating at u32::MAX, as the wide table's).
    fn into_sorted<W: Storable<Slot = S>>(self, bits: u32) -> (Vec<W>, Vec<u32>) {
        let e = self.entries();
        drop(self.slots);
        Self::finish(e, self.big, bits)
    }

    /// As [`PackedAcc::into_sorted`], leaving the table empty.
    fn drain_sorted<W: Storable<Slot = S>>(&mut self, bits: u32) -> (Vec<W>, Vec<u32>) {
        let e = self.entries();
        self.slots.fill(S::default());
        self.len = 0;
        Self::finish(e, std::mem::take(&mut self.big), bits)
    }
}

/// Sorts keys (below 2^`bits`) with their counts alongside, by LSD radix
/// passes of at most 13 bits (a bucket's keys fit in cache).
fn sort_pairs<W: Word>(ks: Vec<W>, cs: Vec<u32>, bits: u32) -> (Vec<W>, Vec<u32>) {
    sort_pairs_with((ks, cs), (Vec::new(), Vec::new()), bits).0
}

/// Keys and their counts, side by side.
type Pairs<W> = (Vec<W>, Vec<u32>);

/// [`sort_pairs`] with `spare` vectors for the passes (their memory used
/// again); returns the sorted pairs and the vectors left spare.
fn sort_pairs_with<W: Word>((ks, cs): Pairs<W>, mut spare: Pairs<W>, bits: u32) -> (Pairs<W>, Pairs<W>) {
    let n = ks.len();
    if n < 2 || bits == 0 {
        return ((ks, cs), spare);
    }
    let passes = bits.div_ceil(13);
    let d = bits.div_ceil(passes);
    let mask = (1u64 << d) - 1;
    let mut hist = vec![vec![0usize; 1 << d]; passes as usize];
    for &x in &ks {
        for (p, h) in hist.iter_mut().enumerate() {
            // SAFETY: the digit is masked below 2^d.
            unsafe { *h.get_unchecked_mut((x.digit(p as u32 * d) & mask) as usize) += 1 };
        }
    }
    let mut a = (ks, cs);
    // every element is written by a pass before it is read
    spare.0.resize(n, W::default());
    spare.1.resize(n, 0);
    let mut b = spare;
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
                let o = off.get_unchecked_mut((x.digit(sh) & mask) as usize);
                *b.0.get_unchecked_mut(*o) = x;
                *b.1.get_unchecked_mut(*o) = c;
                *o += 1;
            }
        }
        std::mem::swap(&mut a, &mut b);
    }
    (a, b)
}

/// A bucket's lookup-slot ends from its sorted keys, as [`Runs`] makes
/// them: `es[s]` = one past the last key in slots `..=s` (slot = the key's
/// bits above `islot_shift`).
fn slot_ends<W: Word>(ks: &[W], es: &mut [u32], islot_shift: u32) {
    let mask = es.len() - 1;
    let mut s = 0;
    for (u, x) in ks.iter().enumerate() {
        let slot = x.digit(islot_shift) as usize & mask;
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

/// Bucket bits a word may need to hold the rest of a k-mer beyond which
/// the next wider words are used: 2^15 write streams at most. So k <= 23
/// takes `u32` words, k <= 32 `u64`, k <= 39 `u64` below a `u128` code (63
/// bits, [`word_bits`]), and longer k-mers `u128`. Only k39 takes 2^15
/// buckets (u32 words at k24 would need 2^16): there u64 words took a
/// quarter less CPU than u128 words at --mem 12, and as long or less wall
/// time at --mem 2 to 12 and with -p, on four nodes (2026-12).
pub(crate) const WORD_MAX_NEED: u32 = 15;

/// The words k-mers are stored in below their bucket.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum WordSize {
    W32,
    W64,
    W128,
}

/// The bits a `W` word holds of a `C` code below its bucket: all of it,
/// but 63 of a `u64` below a `u128` code's bucket, so that a word's shifts
/// by the bits below its bucket (lookup slots, index prefixes) stay below
/// 64.
pub(crate) fn word_bits<C: Code, W: Word>() -> u32 {
    if C::BITS > 64 && W::BITS == 64 { 63 } else { W::BITS }
}

/// The words for k-mers of length `k`: the narrowest whose bucket bits need
/// at most [`WORD_MAX_NEED`]. `MMKT_WORDS` (32, 64 or 128, for comparisons)
/// asks for a width, taken where it needs at most 16 bucket bits (32 and
/// 64) or the code is a `u128` (128).
pub(crate) fn word_size(k: usize) -> WordSize {
    let kbits = 2 * k as u32;
    let need32 = kbits.saturating_sub(32);
    let need64 = if k <= 32 { 0 } else { kbits - 63 };
    match std::env::var("MMKT_WORDS").ok().as_deref() {
        Some("32") if need32 <= 16 => return WordSize::W32,
        Some("64") if need64 <= 16 => return WordSize::W64,
        Some("128") if k > 32 => return WordSize::W128,
        _ => {}
    }
    if need32 <= WORD_MAX_NEED {
        WordSize::W32
    } else if need64 <= WORD_MAX_NEED {
        WordSize::W64
    } else {
        WordSize::W128
    }
}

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

/// Memory a count takes that no part of [`Budget`] is for: the program,
/// the threads' stacks, small allocations (about 40 MB), and, with
/// [`RESERVE_THREAD`] a thread, the pages of a mapped input file in
/// flight and the reader's work past what the budget last measured. With
/// 32 MB in all, peaks at --mem 1 on 7 threads (k31-64, 200k HiFi reads)
/// came to 45-90 MB past the rest of the budget.
const RESERVE: usize = 64 << 20;
/// [`RESERVE`] a thread.
const RESERVE_THREAD: usize = 8 << 20;

/// How a count divides its memory ([`Counter::memory`]): the input batches
/// read while counting, the fill being counted, and the counts so far,
/// which are spilled to disk when they would pass what the others leave.
#[derive(Clone, Copy, Debug)]
struct Budget {
    /// Bytes in all (`usize::MAX`: counts are never spilled).
    total: usize,
    /// Most k-mers counted in one round (in place: a word and a `u16` count
    /// each).
    round: u64,
    /// Bases per input batch when files are read as they are counted (an
    /// input of at most one batch is counted in one round, with the batch
    /// held too: a word, a count and a base per k-mer).
    batch: usize,
    /// K-mers per fill while fills are sorted (a word and a `u32` count
    /// each).
    fill: u64,
    /// K-mers per fill once the counts are hash tables (a word each).
    hash_fill: u64,
}

impl Budget {
    /// The budget of `memory` bytes for `word`-byte words on `threads`
    /// threads, less [`RESERVE`] (and [`RESERVE_THREAD`] a thread).
    fn new(memory: usize, word: usize, threads: usize) -> Budget {
        let memory = memory.saturating_sub(RESERVE + threads * RESERVE_THREAD).max(memory / 2);
        Budget {
            total: memory,
            round: ((memory / (word + 2)) as u64).max(1 << 10),
            batch: (memory / (word + 3)).max(1 << 12),
            fill: ((memory / 4 / (word + 4)) as u64).max(1 << 10),
            hash_fill: ((HASH_FILL.min(memory / 8) / word) as u64).max(1 << 10),
        }
    }

    /// Bytes the counts so far may take beside `fill` bytes of fill buffers
    /// and `held` bytes of input (at least an eighth of the budget).
    fn counts(&self, fill: usize, held: usize) -> usize {
        if self.total == usize::MAX {
            return usize::MAX;
        }
        self.total.saturating_sub(fill + held).max(self.total / 8)
    }

    /// The budget the engine had before it was one (for tests of fills and
    /// rounds): `words` k-mers per round and per sorted fill, nothing
    /// spilled.
    #[cfg(test)]
    fn words(words: usize, word: usize) -> Budget {
        let w = words as u64;
        Budget { total: usize::MAX, round: w, batch: words, fill: w, hash_fill: (HASH_FILL / word) as u64 }
    }
}

/// Whether a count (with `profiles` or not) goes through super-mers
/// ([`crate::smer`]): with profiles from k 21, without them above k 32.
/// Counting k-mer by k-mer, profiles take a second pass that looks up
/// every k-mer; through super-mers each distinct super-mer is profiled
/// once. Without profiles, k-mer by k-mer is faster up to k 32 (64-bit
/// k-mers; 26.8 Gb of HiFi reads, 7 threads: k31 169 s against 192), and
/// at low coverage at any k, where super-mers seldom repeat; at high
/// coverage above k 32 super-mers are (k40 238 s against 379).
/// `MMKT_SMER=1` or `0` decides instead.
fn use_smers(k: usize, profiles: bool) -> bool {
    match std::env::var("MMKT_SMER").ok().as_deref() {
        Some("1") => true,
        Some("0") => false,
        _ => k >= if profiles { 21 } else { 33 },
    }
}

/// The words k-mers are stored in, and the [`Mode`] (from the environment
/// switches).
fn choose(k: usize) -> (WordSize, Mode) {
    let words = word_size(k);
    let rescan = std::env::var_os("MMKT_ROUNDS").is_some();
    let hash = match std::env::var("MMKT_HASH").ok().as_deref() {
        Some("1") => Some(true),
        Some("0") => Some(false),
        _ => None,
    };
    (words, Mode { rescan, hash })
}

/// Counts files as they are read, in batches of a fill's worth of bases
/// ([`Sequences::read_files_batched`]), each counted into a [`Filler`] with
/// the same buckets. If the input fits in one batch it is counted as
/// [`engine`] counts a set in memory.
#[allow(clippy::too_many_arguments)]
fn count_streamed<C: Code, W: Storable, const N: usize, P: AsRef<Path>>(
    k: usize,
    budget: Budget,
    temp: &Path,
    mode: Mode,
    paths: &[P],
    opts: &crate::ReadOptions,
    pool: &rayon::ThreadPool,
    ending: Ending,
) -> Result<(Ended, crate::seqs::Tally)> {
    let threads = opts.threads;
    let target = budget.batch;
    // later batches: a quarter of the first, but at least a hash fill
    let then = (target / 4).max(budget.hash_fill as usize).min(target);
    // bigger than a batch: sized as for a few batches
    let bbits = bucket_bits((target as u64).saturating_mul(4), threads, 2 * k as u32, word_bits::<C, W>());
    let mut filler: Option<Filler<C, W>> = None;
    let mut ph = Phases::new();
    // The input held beside the counts: the batch being counted (the
    // reader waits for it), and the rest of the heap the counts do not
    // take: mostly the reader's buffers in flight (about 0.1 GB on 7
    // threads), the most seen at a batch's start or end.
    let mut other = 0usize;
    let mut tally = crate::seqs::Tally::default();
    let mut sink = |batch: Sequences, cut: bool| -> anyhow::Result<Sequences> {
        tally.note(&batch, cut, k - 1);
        pool.install(|| {
            let lay = Layout::with_bbits::<C>(k, threads, &batch, bbits);
            ph.mark("pass1");
            let f = filler.get_or_insert_with(|| Filler::new(&lay, budget, 0, temp, mode.hash));
            let input = batch.heap_bytes();
            other = other.max(f.unbudgeted(input));
            f.held = input + other;
            f.add::<N>(&lay, batch.arena(), &mut ph)?;
            other = other.max(f.unbudgeted(input));
            Ok::<(), Error>(())
        })?;
        Ok(batch)
    };
    let mut b = Batcher { target, then, overlap: k - 1, sink: &mut sink, handed: 0 };
    let last = Sequences::read_files_batched(paths, opts, &mut b)?;
    tally.note(&last, false, k - 1);
    let ended = pool.install(|| match filler {
        None => engine::<C, W, N>(k, threads, Input::Owned(last), budget, temp, mode).map(Ended::Counts),
        Some(mut f) => {
            let lay = Layout::with_bbits::<C>(k, threads, &last, bbits);
            ph.mark("pass1");
            // the reader is done, its buffers freed
            let input = last.heap_bytes();
            f.held = input + f.unbudgeted(input);
            f.add::<N>(&lay, last.arena(), &mut ph)?;
            drop_later(last);
            f.held = 0;
            match ending {
                Ending::Counts => Ok(Ended::Counts(f.gather(&mut ph)?.into_counts(k, bbits, &mut ph))),
                Ending::Disk(table) => Ok(Ended::Disk(f.merge_out(k, table, &mut ph)?)),
            }
        }
    })?;
    Ok((ended, tally))
}

/// How a count of files ends: with its [`Counts`] in memory, or (`Disk`)
/// with its histogram and, given, its table written to disk as the counts
/// are merged ([`Filler::merge_out`]).
#[derive(Clone, Copy)]
enum Ending<'a> {
    Counts,
    Disk(Option<(&'a Path, &'a TableOptions)>),
}

/// What a count of files ended with: [`Ending::Disk`] gives `Disk` unless
/// the input fit in one batch, counted in memory.
enum Ended {
    Counts(Counts),
    Disk(Histogram),
}

impl Ended {
    fn counts(self) -> Counts {
        match self {
            Ended::Counts(c) => c,
            Ended::Disk(_) => unreachable!("only Ending::Disk ends on disk"),
        }
    }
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

/// Counts k-mers as `C` codes, stored in `W` words below their buckets.
/// Data with more k-mers than one round of the budget are read once, in
/// fills (see below), or with `rescan` in rounds over ranges of buckets
/// that each rescan the input (the old way, for comparison). The input
/// given is not part of the budget.
fn engine<C: Code, W: Storable, const N: usize>(k: usize, threads: usize, seqs: Input, budget: Budget, temp: &Path, mode: Mode) -> Result<Counts> {
    let mut ph = Phases::new();
    let lay = Layout::new::<C>(k, threads, seqs.get(), word_bits::<C, W>(), 0);
    ph.mark("pass1");
    let mut seqs = Some(seqs);
    let nb = lay.nb;
    let n: usize = lay.tot.iter().sum::<u64>() as usize;
    let streams = 1usize << env_bits("MMKT_SBITS").unwrap_or(14);
    let biggest = lay.tot.iter().copied().max().unwrap_or(0);
    let words = budget.round;
    let cap = words.max(biggest);
    let rounds = lay.rounds(streams, cap);
    let per_bucket = lay.per_bucket();
    let mut ends = vec![0u32; nb * per_bucket];
    let scratch: Vec<Mutex<Vec<W>>> = (0..rayon::current_num_threads().max(1)).map(|_| Mutex::new(Vec::new())).collect();
    let mut start = vec![0usize; nb];
    let mut len = vec![0usize; nb];
    let mut over: Capped = Vec::new();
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
        let st = lay.scatter::<C, W, N>(seqs.as_ref().unwrap().get().arena(), 0, nb, &mut buf);
        if matches!(seqs, Some(Input::Owned(_))) {
            // frees the input before the sort
            if let Some(Input::Owned(s)) = seqs.take() {
                drop_later(s);
            }
        }
        ph.mark("scatter");
        let (l, o) = lay.sort(&mut buf, &mut cs, &mut ends, &st, 0, &scratch);
        // each bucket's distinct k-mers stay at its start; the rest of the
        // bucket, written by the scatter, is not needed again
        let gaps: Vec<_> = (0..nb).map(|b| st[b] + l[b]..st[b + 1]).collect();
        buf.release(&gaps);
        ph.mark("sort");
        start.copy_from_slice(&st[..nb]);
        len = l;
        over = o;
        (buf, cs)
    } else if fills {
        let mut f = Filler::<C, W>::new(&lay, budget, 0, temp, mode.hash);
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
            f.count(&lay, &mut ph)?;
        }
        let g = f.gather(&mut ph)?;
        (start, len, ends, ibits, over) = (g.start, g.len, g.ends, g.ibits, g.over);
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
            let st = lay.scatter::<C, W, N>(seqs.as_ref().unwrap().get().arena(), b0, b1, &mut buf);
            ph.mark("scatter");
            let (l, o) = lay.sort(&mut buf, &mut rcs, &mut ends[b0 * per_bucket..b1 * per_bucket], &st, b0, &scratch);
            over.extend(o);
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
    let g = Gathered { kmers, counts, start, len, ends, ibits, over };
    Ok(g.into_counts(k, lay.bbits, &mut ph))
}

/// Counted k-mers before they are [`Counts`].
struct Gathered<W: Copy> {
    kmers: Buf<W>,
    counts: Buf<u16>,
    start: Vec<usize>,
    len: Vec<usize>,
    ends: Vec<u32>,
    ibits: u32,
    /// The k-mers clipped at [`MAX_COUNT`]: codes and true counts, in
    /// order.
    over: Capped,
}

impl<W: Storable> Gathered<W> {
    /// Adds the histogram and the true counts of the k-mers clipped.
    fn into_counts(self, k: usize, bbits: u32, ph: &mut Phases) -> Counts {
        let Gathered { kmers, counts, start, len, ends, ibits, over } = self;
        let clipped = over.iter().map(|&(_, n)| n).sum();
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
        Counts { k, hist: Histogram::from_unique(k, &unique, clipped), kmers: W::wrap(kmers), counts, start, len, bbits, ibits, ends, distinct, over: Overflow::from_pairs(k, over) }
    }
}

/// Counts data bigger than its memory a fill at a time: each fill (input
/// chunks of up to `words` k-mers, for all buckets) is scattered, then each
/// bucket's part sorted and merged into the bucket's accumulator, or added
/// to its hash table once the data show repeats (see [`Filler::count`]).
/// Fills may come from one [`Layout`] or from many with the same buckets
/// (batches of a stream). The k-mers are `C` codes, stored as `W` words.
struct Filler<C, W: Storable> {
    /// K-mers per fill.
    words: u64,
    budget: Budget,
    /// Bytes of input held beside the counts (batches being read).
    held: usize,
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
    /// Where counts are spilled (made when first needed).
    temp: PathBuf,
    spill: Option<Spill>,
    /// Per bucket, the share of the last fill's k-mers that were new to
    /// its counts (buckets differ: repeats and low-complexity k-mers fall
    /// in some more than others).
    rates: Vec<f32>,
    code: std::marker::PhantomData<C>,
}

#[cfg(test)]
thread_local! {
    /// Runs this thread's last count spilled, for tests.
    static SPILLED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

impl<C: Code, W: Storable> Filler<C, W> {
    fn new(lay: &Layout, budget: Budget, held: usize, temp: &Path, hash: Option<bool>) -> Filler<C, W> {
        #[cfg(test)]
        SPILLED.with(|c| c.set(0));
        Filler {
            words: budget.fill,
            budget,
            held,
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
            temp: temp.to_path_buf(),
            spill: None,
            rates: vec![1.0; lay.nb],
            code: std::marker::PhantomData,
        }
    }

    /// Ends a phase (`ph.mark`); with `MMKT_RSS`, also prints what the
    /// budget counts: the counts, the fill buffers and the input held, and
    /// the counts' cap (GiB).
    fn mark(&self, ph: &mut Phases, what: &str) {
        ph.mark(what);
        if std::env::var_os("MMKT_RSS").is_some() && std::env::var_os("MMKT_TIMING").is_some() {
            let g = |b: usize| b as f64 / (1u64 << 30) as f64;
            let counts: usize = self.acc.iter().map(|a| a.bytes()).sum();
            let fill = self.buf.len() * std::mem::size_of::<W>() + self.rcs.len() * 4;
            let cap = self.counts_cap();
            eprintln!("  @budget {what} counts {:.3} fill {:.3} held {:.3} cap {:.3}", g(counts), g(fill), g(self.held), if cap == usize::MAX { -1.0 } else { g(cap) });
        }
    }

    /// Heap in use beside the counts' and `input` bytes of input: the
    /// reader's buffers in flight, and the rest the budget does not count
    /// (from the allocator's statistics; else an estimate of the reader's,
    /// about 16 MB a thread).
    fn unbudgeted(&self, input: usize) -> usize {
        match crate::util::heap_in_use() {
            Some(h) => h.saturating_sub(input + self.acc.iter().map(|a| a.heap_bytes()).sum::<usize>()),
            None => rayon::current_num_threads() * (16 << 20),
        }
    }

    /// Bytes the counts so far may take beside the fill buffers and input.
    fn counts_cap(&self) -> usize {
        let fill = self.buf.len() * std::mem::size_of::<W>() + self.rcs.len() * 4;
        self.budget.counts(fill, self.held)
    }

    /// Whether adding the scattered fill could take the counts past their
    /// share: what they hold plus what the fill could add to them (tables
    /// that may double, sorted counts that may grow).
    fn over_budget(&self) -> bool {
        let cap = self.counts_cap();
        if cap == usize::MAX {
            return false;
        }
        let st = &self.starts;
        let (now, more) = self
            .acc
            .par_iter()
            .enumerate()
            .with_min_len(64)
            .map(|(b, a)| (a.bytes(), a.growth(st[b + 1] - st[b])))
            .reduce(|| (0, 0), |x, y| (x.0 + y.0, x.1 + y.1));
        now > 0 && now + more > cap
    }

    /// Writes the counts so far to the spill file as a run, and starts them
    /// again empty (hash tables keep their memory, to fill again).
    fn spill(&mut self, ph: &mut Phases) -> Result<()> {
        if self.acc.iter().all(|a| a.len() == 0) {
            // nothing counted since the last: no empty run
            return Ok(());
        }
        if self.spill.is_none() {
            self.spill = Some(Spill::create(&self.temp)?);
        }
        let shift = self.shift;
        let s = self.spill.as_ref().expect("made above");
        // each bucket written as soon as it is encoded, where it reserves
        let drains = Drain::<W>::per_thread();
        let segs = self
            .acc
            .par_iter_mut()
            .with_max_len(1)
            .map(|a| {
                let mut g = Drain::mine(&drains);
                let d = &mut *g;
                let mut out = std::mem::take(&mut d.out);
                let seg = match &mut a.hash {
                    Some(h) => {
                        h.sort_out(shift, true, d);
                        let seg = s.write_pairs(h.sorted(d), &mut out);
                        h.clear_sorted(d);
                        seg
                    }
                    None => {
                        // the sorted vectors are the counts' own memory
                        let (ks, cs) = a.drain_sorted(shift);
                        s.write_pairs(Sorted::Pairs { ks: &ks, cs: &cs }, &mut out)
                    }
                };
                d.out = out;
                seg
            })
            .collect::<Result<Vec<_>>>()?;
        drop(drains);
        self.spill.as_mut().expect("made above").add_run(segs);
        #[cfg(test)]
        SPILLED.with(|c| c.set(c.get() + 1));
        self.mark(ph, "spill");
        Ok(())
    }

    /// Scatters the fill of `lay`'s chunks `cr` (`n` k-mers).
    fn scatter<const N: usize>(&mut self, lay: &Layout, arena: &[u8], cr: std::ops::Range<usize>, n: usize, ph: &mut Phases) {
        debug_assert_eq!((lay.nb, lay.shift), (self.nb, self.shift));
        if self.done == 0 && self.hash == Some(true) {
            let per = vec![table_slots(n / self.nb + 1); self.nb];
            self.start_hashing(Some(&per));
        }
        if self.buf.len() < n + N {
            // the first fill, or a bigger one (sized from pass 1); hash
            // tables take no counts from a fill
            drop_later(std::mem::replace(&mut self.buf, Buf::zeroed(n + N)));
            drop_later(std::mem::replace(&mut self.rcs, Buf::zeroed(if self.hashing { 0 } else { n })));
        }
        self.starts = lay.scatter_fill::<C, W, N>(arena, cr, &mut self.buf);
        self.mark(ph, "scatter");
    }

    /// Counts the scattered fill into the accumulators. After any fill but
    /// the first, if its merges found at least a quarter of its k-mers
    /// already counted (data with repeats: reads with coverage), the
    /// accumulators become hash tables (or as `hash` says). Small fills of
    /// reads may only reach a quarter after a few.
    fn count(&mut self, lay: &Layout, ph: &mut Phases) -> Result<()> {
        if self.hashing {
            self.make_room(ph)?;
        } else if self.over_budget() {
            self.spill(ph)?;
        }
        let before: Vec<usize> = if self.hashing { self.acc.iter().map(|a| a.len()).collect() } else { Vec::new() };
        let (hits, merged) = lay.add_fill(&mut self.buf, &mut self.rcs, &self.starts, &mut self.acc, &self.scratch);
        self.mark(ph, if self.hashing { "hashadd" } else { "sortmerge" });
        if self.hashing {
            let st = &self.starts;
            for (b, (r, a)) in self.rates.iter_mut().zip(&self.acc).enumerate() {
                let f = st[b + 1] - st[b];
                if f > 0 {
                    *r = (a.len() - before[b]) as f32 / f as f32;
                }
            }
        } else {
            let r = (merged - hits) as f32 / self.starts[self.nb].max(1) as f32;
            self.rates.fill(r);
        }
        if self.done >= 1 && !self.hashing && self.hash.is_none() && hits * 4 >= merged {
            self.begin_hashing(ph)?;
            self.mark(ph, "tohash");
        }
        // sorted merges, the switch to tables and spills free many vectors
        crate::util::trim_heap();
        self.mark(ph, "trim");
        self.done += 1;
        Ok(())
    }

    /// Switches the sorted accumulators to hash tables with room for three
    /// times as many k-mers again (reads' distinct k-mers go on growing:
    /// tables made big at once seldom grow), or as much room as the budget
    /// leaves; if it leaves too little for the k-mers already counted, they
    /// are spilled first and the tables share the budget.
    fn begin_hashing(&mut self, ph: &mut Phases) -> Result<()> {
        let slot = Hash::<W>::slot_bytes(self.shift);
        // the budget once the sort buffers have shrunk to a hash fill
        let fill = self.buf.len().min(self.budget.hash_fill as usize) * std::mem::size_of::<W>();
        let room = self.budget.counts(fill, self.held) / slot;
        let lens: Vec<usize> = self.acc.iter().map(|a| a.len()).collect();
        let least: usize = lens.iter().map(|&n| table_slots(n)).sum();
        let want: usize = lens.iter().map(|&n| table_slots(4 * n)).sum();
        let slots: Vec<usize> = if want <= room {
            lens.iter().map(|&n| table_slots(4 * n)).collect()
        } else if least <= room {
            let frac = (room - least) as f64 / (want - least) as f64;
            lens.iter().map(|&n| table_slots(n) + ((table_slots(4 * n) - table_slots(n)) as f64 * frac) as usize).collect()
        } else {
            self.spill(ph)?;
            let total = lens.iter().sum::<usize>().max(1) as f64;
            lens.iter().map(|&n| ((room as f64 * n as f64 / total) as usize).max(table_slots(0))).collect()
        };
        self.start_hashing(Some(&slots));
        Ok(())
    }

    /// Before a fill is added to the hash tables: grows each table that the
    /// fill's new k-mers could fill past [`max_load`] (estimated from the
    /// last fill's share of new ones), to twice its size, or as far as the
    /// budget allows; if it allows too little, the counts are spilled first
    /// (the tables keep their memory). A table an estimate falls short for
    /// grows as it is added to. Tables past their share (the input held
    /// grew since they were sized) are spilled and made smaller first.
    fn make_room(&mut self, ph: &mut Phases) -> Result<()> {
        let cap = self.counts_cap();
        let mut now: usize = self.acc.iter().map(|a| a.bytes()).sum();
        if std::env::var_os("MMKT_RSS").is_some() {
            // the tables and their cap, GiB (with MMKT_TIMING's phases)
            eprintln!("  @tables {:.3} {:.3}", now as f64 / (1u64 << 30) as f64, cap as f64 / (1u64 << 30) as f64);
        }
        if cap != usize::MAX && now > cap + self.budget.total / 64 {
            // The input held may grow after the tables took their share
            // (the reader's buffers once crept up: 0.65 GB of tables beside
            // a share of 0.53 at k48 --mem 1): spilled, which empties them,
            // and made anew at 90% of their share, to grow again as fills
            // need. Made anew, their pages fault in again as they fill, so
            // not for every small step (each time, 40 of them, was 25% off
            // that count).
            self.spill(ph)?;
            let f = 0.9 * cap as f64 / now as f64;
            self.acc.par_iter_mut().with_max_len(1).for_each(|a| {
                let h = a.hash.as_mut().expect("hashing");
                // (an empty table: grown to fewer slots is made anew)
                h.grow_to(((h.slots().0 as f64 * f) as usize).max(table_slots(0)));
            });
            now = self.acc.iter().map(|a| a.bytes()).sum();
            self.mark(ph, "shrink");
        }
        let mut p = self.room_plan();
        let extra = |p: &[(usize, usize, usize, usize)], pick: fn(&(usize, usize, usize, usize)) -> usize| -> usize { p.iter().map(|e| (pick(e) - e.0) * e.3).sum() };
        let (least, most) = (extra(&p, |e| e.1), extra(&p, |e| e.2));
        let sizes: Vec<usize> = if least == 0 {
            return Ok(());
        } else if cap == usize::MAX || now + most <= cap {
            p.iter().map(|e| e.2).collect()
        } else if now + least <= cap {
            let frac = (cap - now - least) as f64 / (most - least) as f64;
            p.iter().map(|e| e.1 + ((e.2 - e.1) as f64 * frac) as usize).collect()
        } else {
            self.spill(ph)?;
            // empty tables: only one smaller than a fill's new k-mers grows
            p = self.room_plan();
            p.iter().map(|e| e.1).collect()
        };
        self.acc.par_iter_mut().zip(sizes).with_max_len(1).for_each(|(a, t)| {
            let h = a.hash.as_mut().expect("hashing");
            if t > h.slots().0 {
                h.grow_to(t);
            }
        });
        self.mark(ph, "grow");
        Ok(())
    }

    /// Per table, for [`Filler::make_room`]: its slots, the slots the next
    /// fill needs, the slots it would grow to, and bytes per slot.
    fn room_plan(&self) -> Vec<(usize, usize, usize, usize)> {
        let st = &self.starts;
        self.acc
            .par_iter()
            .enumerate()
            .with_min_len(64)
            .map(|(b, a)| {
                let h = a.hash.as_ref().expect("hashing");
                let (n, s) = h.slots();
                let f = st[b + 1] - st[b];
                let est = ((f as f64 * self.rates[b] as f64 * 1.25) as usize + 16).min(f);
                let need = table_slots(h.len() + est);
                if need <= n { (n, n, n, s) } else { (n, need, need.max(2 * n), s) }
            })
            .collect()
    }

    /// Scatters and counts every fill of `lay` over `arena`, each planned
    /// as it starts (the fill size shrinks once hashing).
    fn add<const N: usize>(&mut self, lay: &Layout, arena: &[u8], ph: &mut Phases) -> Result<()> {
        let mut c0 = 0;
        while c0 < lay.rel.len() {
            let (cr, n) = lay.next_fill(c0, self.words);
            c0 = cr.end;
            self.scatter::<N>(lay, arena, cr, n, ph);
            self.count(lay, ph)?;
        }
        Ok(())
    }

    /// Makes the accumulators hash tables of `slots[b]` slots each (else
    /// with room for as many k-mers again, or for a fill when forced at the
    /// start). Hash tables take a fill unsorted, so a fill's size no longer
    /// matters much: fills shrink to the budget's `hash_fill` (at most
    /// [`HASH_FILL`] bytes of words), freeing the rest of the sort buffer
    /// for the counts.
    fn start_hashing(&mut self, slots: Option<&[usize]>) {
        // the buffers go first (and now, not on another thread), so that
        // they and the new tables are never held together
        drop(std::mem::replace(&mut self.rcs, Buf::zeroed(0)));
        let small = self.budget.hash_fill;
        if self.words > small && std::env::var_os("MMKT_HASHFILL").is_none_or(|v| v != "0") {
            self.words = small;
            drop(std::mem::replace(&mut self.buf, Buf::zeroed(0)));
        }
        let bits = self.shift;
        // a round of buckets at a time, the heap trimmed after each: the
        // allocator keeps the sorted vectors freed resident until then, and
        // all of them beside the new tables passed the budget (by 0.6 GB at
        // --mem 4)
        let round = (self.budget.total / 64).max(16 << 20);
        let mut b0 = 0;
        while b0 < self.nb {
            let (mut b1, mut bytes) = (b0, 0);
            while b1 < self.nb && (b1 == b0 || bytes + self.acc[b1].bytes() <= round) {
                bytes += self.acc[b1].bytes();
                b1 += 1;
            }
            self.acc[b0..b1].par_iter_mut().enumerate().for_each(|(j, a)| {
                let n = slots.map_or_else(|| table_slots(2 * a.len()), |s| s[b0 + j]);
                a.switch_to_hash(n, bits);
            });
            crate::util::trim_heap();
            b0 = b1;
        }
        self.hashing = true;
        #[cfg(test)]
        SWITCHED_AT.with(|c| c.set(self.done + 1));
    }

    /// Gathers the accumulators into the table, clipping the counts; the
    /// lookup index is sized for the distinct k-mers.
    fn gather(self, ph: &mut Phases) -> Result<Gathered<W>> {
        let Filler { nb, bbits, kbits, shift, buf, rcs, acc, spill, .. } = self;
        drop_later(buf);
        drop_later(rcs);
        if let Some(s) = spill {
            return merge_spilled(acc, s, (nb, bbits, kbits, shift), ph);
        }
        let (mut start, mut len) = (vec![0usize; nb], vec![0usize; nb]);
        let mut cursor = 0usize;
        for (b, a) in acc.iter().enumerate() {
            start[b] = cursor;
            len[b] = a.len();
            cursor += a.len();
        }
        let ibits = index_bits(cursor as u64, INDEX_PER, bbits, kbits);
        let per_bucket = 1usize << (ibits - bbits);
        let islot_shift = kbits - ibits;
        let held: usize = acc.iter().map(|a| a.bytes()).sum();
        check_fits(cursor * (std::mem::size_of::<W>() + 2) + nb * per_bucket * 4, held, cursor)?;
        let mut ends = vec![0u32; nb * per_bucket];
        let mut out_k: Buf<W> = Buf::zeroed(cursor);
        let mut out_c: Buf<u16> = Buf::zeroed(cursor);
        let (ok, oc) = (SyncPtr(out_k.as_mut_ptr()), SyncPtr(out_c.as_mut_ptr()));
        let st = &start;
        let over: Capped = acc
            .into_par_iter()
            .zip(ends.par_chunks_mut(per_bucket))
            .enumerate()
            .flat_map_iter(|(b, (a, es))| {
                let (ok, oc) = (ok, oc);
                let s = st[b];
                let (aks, acs) = a.into_sorted(shift);
                // SAFETY: bucket b's k-mers go to their own range
                // start[b]..start[b] + len[b] of the outputs.
                let (dk, dc) = unsafe { (std::slice::from_raw_parts_mut(ok.0.add(s), aks.len()), std::slice::from_raw_parts_mut(oc.0.add(s), aks.len())) };
                dk.copy_from_slice(&aks);
                let mut over = Vec::new();
                for ((d, &c), &x) in dc.iter_mut().zip(&acs).zip(&aks) {
                    let (v, n) = u16::tally(c as usize);
                    *d = v;
                    if n > 0 {
                        over.push((((b as u128) << shift) | x.to_u128(), n));
                    }
                }
                slot_ends(&aks, es, islot_shift);
                over
            })
            .collect();
        ph.mark("gather");
        Ok(Gathered { kmers: out_k, counts: out_c, start, len, ends, ibits, over })
    }

    /// Ends the count as [`Filler::gather`] does, but into the histogram
    /// and, given `table` (prefix and options), the table on disk, instead
    /// of [`Counts`]: each bucket's runs are merged with what is still in
    /// memory, a window of buckets at a time, then encoded and written in
    /// order, so only a window's k-mers are held. The windows take what the
    /// budget leaves beside the tables not yet merged (the fill buffers' and
    /// the input's room at first), more as the tables are merged.
    fn merge_out(self, k: usize, table: Option<(&Path, &TableOptions)>, ph: &mut Phases) -> Result<Histogram> {
        let Filler { nb, shift, buf, rcs, acc, spill, budget, .. } = self;
        drop((buf, rcs));
        let spill = spill.as_ref();
        // per bucket, its biggest source (it has at least that many
        // distinct k-mers) and all its sources' k-mers (at most that many)
        let (least, room): (Vec<usize>, Vec<usize>) = (0..nb)
            .map(|b| {
                let a = acc[b].len();
                spill.map_or((a, a), |s| s.segments(b).fold((a, a), |(m, t), g| (m.max(g.n as usize), t + g.n as usize)))
            })
            .unzip();
        let mut out = match table {
            // the table's size guessed from the least it can be (exact
            // without spills, and certain at the sizes spills come at)
            Some((prefix, t)) => Some(KtabStream::create(prefix, k, t.min_count, t.parts, least.iter().sum::<usize>() as u64)?),
            None => None,
        };
        let enc = out.as_ref().map(|o| o.encoder());
        let eb = enc.map_or(0, |e| e.entry_bytes()) as f64;
        let threads = rayon::current_num_threads().max(1);
        let scratch: Vec<Mutex<MergeScratch<C, W>>> = (0..threads).map(|_| Mutex::new(MergeScratch::default())).collect();
        // Memory beside the windows: the tables not yet merged (each sorted
        // in its own slots), the table stream's counts, and each thread's
        // buffers: a piece of each run, a group of merged k-mers, its
        // histogram, the sort's scratch (wide tables of u64 or u128 words,
        // rare, are sorted in buffers as big as they are).
        let abytes: Vec<usize> = acc.iter().map(|a| a.bytes()).collect();
        let mut left: usize = abytes.iter().sum();
        let nruns = spill.map_or(0, |s| s.segments(0).count());
        let mut per_thread = nruns * (spill::PIECE + 64) + MERGE_GROUP * (std::mem::size_of::<C>() + 2) + (MAX_COUNT as usize + 1) * 8 + IN_PLACE_SMALL * std::mem::size_of::<W::Slot>();
        if !Hash::<W>::sorts_in_place(shift) {
            per_thread += acc.iter().map(|a| a.len()).max().unwrap_or(0) * 2 * (std::mem::size_of::<W>() + 4);
        }
        let fixed = out.as_ref().map_or(0, |o| o.bytes()) + threads * per_thread + spill.map_or(0, |s| s.index_bytes());
        // distinct k-mers per source k-mer: in the buckets merged so far,
        // or in the bounds before any are; and the bytes a bucket's chunk
        // took per source k-mer, its entries and their prefix runs, or
        // before any are merged the most it could take, every source's
        // k-mers distinct (the lower bounds are well below: a first window
        // of a bucket a thread came to 0.67 GB at k64 --mem 4, 0.4 GB over)
        let (mut found, mut seen, mut took) = (0f64, 0f64, 0f64);
        let first = least.iter().sum::<usize>() as f64 / room.iter().sum::<usize>().max(1) as f64;
        let mut clipped = 0u64;
        // the k-mers clipped and written, with their true counts
        let mut over: Capped = Vec::new();
        let mut accs = acc.into_iter();
        let (mut b0, mut written) = (0, Vec::new());
        while b0 < nb || !written.is_empty() {
            let ratio = if seen > 0.0 { found / seen } else { first };
            let per = if seen > 0.0 { took / seen } else { eb * 1.05 };
            // a window is written while the next is merged: each half of
            // what the budget leaves, at most an eighth of it; or, up to a
            // bucket a thread, most of what the window being written
            // leaves (windows have come to 1.25 times their estimates)
            let free = budget.total.saturating_sub(left + fixed) as f64;
            let window = (free / 2.0).min((budget.total / 8) as f64);
            let beside: usize = written.iter().map(|(b, r): &Chunk| b.capacity() + r.capacity() * std::mem::size_of::<crate::fastk::ktab::Run>()).sum();
            let most = 0.8 * (free - beside as f64);
            let (mut b1, mut bytes) = (b0, 0f64);
            // the buckets the window holds, at least one (a bucket bigger
            // than a window is merged on its own)
            while b1 < nb {
                let more = bytes + room[b1] as f64 * per;
                if b1 > b0 && more > window && (b1 - b0 >= threads || more > most) {
                    break;
                }
                bytes = more;
                b1 += 1;
            }
            let win: Vec<Acc<W>> = accs.by_ref().take(b1 - b0).collect();
            let (rm, sc) = (&room, &scratch);
            let last: Vec<Chunk> = std::mem::take(&mut written);
            let o = &mut out;
            let (w, merged) = rayon::join(
                move || -> Result<()> {
                    if let Some(o) = o.as_mut() {
                        o.append(&last)?;
                    }
                    // freed now, before the heap is trimmed below
                    drop(last);
                    Ok(())
                },
                || -> Vec<Result<(Chunk, usize, u64, Capped)>> {
                    win.into_par_iter()
                        .enumerate()
                        .with_max_len(1)
                        .map(|(j, mut a)| {
                            let b = b0 + j;
                            let mut guard = sc[rayon::current_thread_index().unwrap_or(0) % threads].lock().unwrap_or_else(|e| e.into_inner());
                            let MergeScratch { hist: h, ks, cs, drain, runs } = &mut *guard;
                            // a table's k-mers sorted in its own slots,
                            // sorted vectors as they are
                            let mem = match &mut a.hash {
                                Some(t) => {
                                    t.sort_out(shift, false, drain);
                                    t.sorted(drain)
                                }
                                None => Sorted::Pairs { ks: &a.ks, cs: &a.cs },
                            };
                            // the runs read a piece at a time, into the
                            // thread's buffers
                            let mut readers: Vec<spill::RunReader<W>> = match spill {
                                Some(s) => s.segments(b).map(|g| spill::RunReader::new(s, g, runs.pop().unwrap_or_default())).collect(),
                                None => Vec::new(),
                            };
                            let base = C::from_u64(b as u64) << shift;
                            let (mut u, mut cl, mut capped) = (0usize, 0u64, Vec::new());
                            let (mut bytes, mut pr) = (Vec::new(), Vec::new());
                            bytes.reserve((rm[b] as f64 * ratio * eb * 1.05) as usize);
                            ks.clear();
                            cs.clear();
                            spill::merge_streams(mem, &mut readers, |m, c| {
                                let (v, x) = u16::tally(c as usize);
                                h[v as usize] += 1;
                                cl += x;
                                if x > 0 && enc.is_some() {
                                    capped.push(((base | C::of_word(m)).to_u128(), x));
                                }
                                u += 1;
                                if let Some(e) = &enc {
                                    // encoded a group at a time, in bulk
                                    ks.push(base | C::of_word(m));
                                    cs.push(v);
                                    if ks.len() == MERGE_GROUP {
                                        e.encode(ks, cs, &mut bytes, &mut pr);
                                        ks.clear();
                                        cs.clear();
                                    }
                                }
                            });
                            if let Some(e) = &enc {
                                e.encode(ks, cs, &mut bytes, &mut pr);
                            }
                            let mut err = None;
                            for r in readers {
                                let (buf, e) = r.finish();
                                runs.push(buf);
                                err = err.or(e);
                            }
                            drop(a);
                            match err {
                                Some(e) => Err(e),
                                None => Ok(((bytes, pr), u, cl, capped)),
                            }
                        })
                        .collect()
                },
            );
            w?;
            for (j, m) in merged.into_iter().enumerate() {
                let (chunk, u, cl, capped) = m?;
                found += u as f64;
                took += (chunk.0.capacity() + chunk.1.capacity() * std::mem::size_of::<crate::fastk::ktab::Run>()) as f64;
                seen += room[b0 + j] as f64;
                clipped += cl;
                over.extend(capped);
                left -= abytes[b0 + j];
                written.push(chunk);
            }
            if std::env::var_os("MMKT_RSS").is_some() {
                // a window's chunks as estimated and as they came, GiB
                let g = |b: f64| b / (1u64 << 30) as f64;
                let got: usize = written.iter().map(|(b, r)| b.capacity() + r.capacity() * std::mem::size_of::<crate::fastk::ktab::Run>()).sum();
                eprintln!("  @window {b0}..{b1} est {:.3} got {:.3} tables {:.3} {}", g(bytes), g(got as f64), g(left as f64), crate::util::mem_parts());
            }
            // the window written and the sorted counts merged went back to
            // the heap, which keeps them resident (as later windows land in
            // pages it gave back) unless trimmed
            crate::util::trim_heap();
            b0 = b1;
        }
        ph.mark("merge");
        let mut unique = vec![0u64; MAX_COUNT as usize + 1];
        for m in scratch {
            let h = m.into_inner().unwrap_or_else(|e| e.into_inner()).hist;
            unique.iter_mut().zip(h).for_each(|(a, b)| *a += b);
        }
        crate::util::trim_heap();
        if let Some(o) = out {
            let entries = o.finish()?;
            // the true counts of the k-mers clipped, beside the table
            if let Some((prefix, t)) = table {
                Overflow::from_pairs(k, over).write_beside(prefix, t.min_count, entries)?;
            }
            ph.mark("w:table");
        }
        Ok(Histogram::from_unique(k, &unique, clipped))
    }
}

/// Merged k-mers [`Filler::merge_out`] encodes at a time.
const MERGE_GROUP: usize = 1 << 16;

/// A thread's buffers in [`Filler::merge_out`], used for bucket after
/// bucket: its histogram, a bucket's table in order ([`Drain`]), a buffer
/// per spilled run, and a group of merged k-mers.
struct MergeScratch<C, W: Storable> {
    hist: Vec<u64>,
    drain: Drain<W>,
    runs: Vec<Vec<u8>>,
    ks: Vec<C>,
    cs: Vec<u16>,
}

impl<C, W: Storable> Default for MergeScratch<C, W> {
    fn default() -> Self {
        MergeScratch { hist: vec![0u64; MAX_COUNT as usize + 1], drain: Drain::default(), runs: Vec::new(), ks: Vec::new(), cs: Vec::new() }
    }
}

/// [`Filler::gather`] after spills: each bucket's runs merged with what is
/// still in memory. A bucket is given room for every k-mer of every source
/// (its distinct k-mers are only known once merged); the room it does not
/// use is never written, so it takes no memory.
fn merge_spilled<W: Storable>(acc: Vec<Acc<W>>, spill: Spill, (nb, bbits, kbits, shift): (usize, u32, u32, u32), ph: &mut Phases) -> Result<Gathered<W>> {
    let room: Vec<usize> = (0..nb).map(|b| acc[b].len() + spill.segments(b).map(|s| s.n as usize).sum::<usize>()).collect();
    let mut start = vec![0usize; nb];
    let mut cursor = 0usize;
    for b in 0..nb {
        start[b] = cursor;
        cursor += room[b];
    }
    // The distinct k-mers are at least each bucket's biggest source and at
    // most their sum, and the outputs have room for the sum; but their
    // pages are only touched as k-mers are written, so only the distinct
    // k-mers must fit. If even the least cannot, stop now; else merge,
    // stopping once more are found than fit.
    let w = std::mem::size_of::<W>() + 2;
    let held: usize = acc.iter().map(|a| a.bytes()).sum();
    let least: usize = (0..nb).map(|b| spill.segments(b).map(|s| s.n as usize).fold(acc[b].len(), usize::max)).sum();
    check_fits(least * w, held, least)?;
    let room_now = crate::util::memory_available().map(|r| r.saturating_add(held));
    let fit = room_now.map_or(usize::MAX, |r| r / w);
    // k-mers found, and the room of the buckets they came from
    let (found, done) = (std::sync::atomic::AtomicUsize::new(0), std::sync::atomic::AtomicUsize::new(0));
    let mut out_k: Buf<W> = Buf::zeroed(cursor);
    let mut out_c: Buf<u16> = Buf::zeroed(cursor);
    let (ok, oc) = (SyncPtr(out_k.as_mut_ptr()), SyncPtr(out_c.as_mut_ptr()));
    let (st, rm, sp, fd, dn) = (&start, &room, &spill, &found, &done);
    let merged: Vec<Result<(usize, Capped)>> = acc
        .into_par_iter()
        .enumerate()
        .with_max_len(1)
        .map(|(b, a)| {
            let (ok, oc) = (ok, oc);
            if fd.load(std::sync::atomic::Ordering::Relaxed) > fit {
                return Ok((0, Vec::new())); // the error is reported below
            }
            let (aks, acs) = a.into_sorted(shift);
            let runs = read_runs(sp, b)?;
            // SAFETY: bucket b's k-mers go to their own range
            // start[b]..start[b] + room[b] of the outputs.
            let (dk, dc) = unsafe { (std::slice::from_raw_parts_mut(ok.0.add(st[b]), rm[b]), std::slice::from_raw_parts_mut(oc.0.add(st[b]), rm[b])) };
            let (u, over) = spill::merge(&aks, &acs, &runs, dk, dc, u16::tally);
            fd.fetch_add(u, std::sync::atomic::Ordering::Relaxed);
            dn.fetch_add(rm[b], std::sync::atomic::Ordering::Relaxed);
            Ok((u, over.into_iter().map(|(w, n)| (((b as u128) << shift) | w.to_u128(), n)).collect()))
        })
        .collect();
    let n = found.into_inner();
    if let Some(r) = room_now.filter(|_| n > fit) {
        // the rest of the buckets as distinct as those merged
        let est = (n as f64 * cursor as f64 / done.into_inner().max(1) as f64) as usize;
        return Err(too_big(est, "about ", est * w, r));
    }
    let mut len = vec![0usize; nb];
    let mut over = Vec::new();
    for (b, m) in merged.into_iter().enumerate() {
        let (u, o) = m?;
        len[b] = u;
        over.extend(o);
    }
    // the lookup index, sized for the merged k-mers
    let ibits = index_bits(len.iter().sum::<usize>() as u64, INDEX_PER, bbits, kbits);
    let per_bucket = 1usize << (ibits - bbits);
    let mut ends = vec![0u32; nb * per_bucket];
    let ks: &[W] = &out_k;
    ends.par_chunks_mut(per_bucket).enumerate().for_each(|(b, es)| slot_ends(&ks[start[b]..start[b] + len[b]], es, kbits - ibits));
    ph.mark("merge");
    Ok(Gathered { kmers: out_k, counts: out_c, start, len, ends, ibits, over })
}

/// Bucket `b` of every run of `spill`, encoded.
fn read_runs(spill: &Spill, b: usize) -> Result<Vec<Vec<u8>>> {
    spill
        .segments(b)
        .map(|seg| {
            let mut v = Vec::new();
            spill.read(seg, &mut v)?;
            Ok(v)
        })
        .collect()
}

/// Sorts one bucket's k-mers (`ks`, as their low `bits` bits), moves its
/// distinct k-mers to the front with their clipped counts in `cs`, and
/// fills its lookup-slot ends `es` (slot = bits above `islot_shift`).
/// Returns the number of distinct k-mers and those clipped at
/// [`MAX_COUNT`] (as their low bits) with their true counts, in order.
/// `tmp` is scratch of the same length.
fn sort_count_bucket<W: Word, T: Tally>(ks: &mut [W], cs: &mut [T], es: &mut [u32], tmp: &mut [W], bits: u32, islot_shift: u32) -> (usize, Vec<(W, u64)>) {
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
    /// The stored value of a run of `n`, and its true count if that is
    /// clipped (else 0).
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
    /// the keys clipped, with their true counts
    over: Vec<(W, u64)>,
    slot: usize,
    mask: usize,
    ends: Vec<u32>,
}

impl<W: Word> Runs<W> {
    fn new(slots: usize) -> Runs<W> {
        Runs { u: 0, last: W::default(), len: 0, over: Vec::new(), slot: 0, mask: slots - 1, ends: Vec::with_capacity(slots) }
    }

    #[inline]
    fn emit<T: Tally>(&mut self, ks: &mut [W], cs: &mut [T], islot_shift: u32) {
        let x = self.last;
        ks[self.u] = x;
        let (c, n) = T::tally(self.len);
        cs[self.u] = c;
        if n > 0 {
            self.over.push((x, n));
        }
        let slot = x.digit(islot_shift) as usize & self.mask;
        while self.slot < slot {
            self.ends.push(self.u as u32);
            self.slot += 1;
        }
        self.u += 1;
    }

    #[inline]
    fn feed<T: Tally>(&mut self, ks: &mut [W], a: usize, b: usize, cs: &mut [T], islot_shift: u32) {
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

    fn finish<T: Tally>(mut self, ks: &mut [W], cs: &mut [T], es: &mut [u32], islot_shift: u32) -> (usize, Vec<(W, u64)>) {
        if self.len > 0 {
            self.emit(ks, cs, islot_shift);
        }
        while self.slot <= self.mask {
            self.ends.push(self.u as u32);
            self.slot += 1;
        }
        es.copy_from_slice(&self.ends);
        (self.u, self.over)
    }
}


#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeMap;

    /// Where tests spill (not the system's temporary directory).
    fn test_tmp() -> PathBuf {
        let d = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("target/tmp");
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    /// The canonical k-mers of `seqs` and their counts, as `u128` codes
    /// (which hold any k).
    fn naive(seqs: &[&[u8]], k: usize) -> BTreeMap<u128, usize> {
        let mut m = BTreeMap::new();
        for s in seqs {
            for_each_canonical::<u128>(s, k, |_, x| *m.entry(x).or_insert(0) += 1);
        }
        m
    }

    /// [`naive`] clipped as the counts are.
    fn clipped(seqs: &[&[u8]], k: usize) -> Vec<(u128, usize)> {
        naive(seqs, k).into_iter().map(|(x, n)| (x, n.min(32767))).collect()
    }

    fn got(c: &Counts) -> Vec<(u128, usize)> {
        c.iter().map(|(x, n)| (x.bits(), n as usize)).collect()
    }

    /// The k-mers of `seqs` seen [`MAX_COUNT`] times or more, with their
    /// true counts: what [`Counts::overflow`] must hold.
    fn over_of(seqs: &[&[u8]], k: usize) -> Vec<(u128, u64)> {
        naive(seqs, k).into_iter().filter(|&(_, n)| n >= MAX_COUNT as usize).map(|(x, n)| (x, n as u64)).collect()
    }

    fn over_got(o: &Overflow) -> Vec<(u128, u64)> {
        o.iter().map(|(x, n)| (x.bits(), n)).collect()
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

    /// Bytes of a word of each size.
    fn bytes(w: WordSize) -> usize {
        match w {
            WordSize::W32 => 4,
            WordSize::W64 => 8,
            WordSize::W128 => 16,
        }
    }

    /// Whether words `w` can hold k-mers of length `k` below at most 16
    /// bucket bits (as `MMKT_WORDS` allows them).
    fn fits(w: WordSize, k: usize) -> bool {
        match w {
            WordSize::W32 => 2 * k <= 48,
            WordSize::W64 => k <= 32 || 2 * k - 63 <= 16,
            WordSize::W128 => k > 32,
        }
    }

    /// [`engine`] with words `w` (and the code type that goes with k), on
    /// the current pool.
    fn engine_as(k: usize, w: WordSize, seqs: &Sequences, budget: Budget, mode: Mode) -> Counts {
        let (t, s, tmp) = (rayon::current_num_threads(), Input::Borrowed(seqs), test_tmp());
        match w {
            WordSize::W32 => engine::<u64, u32, 16>(k, t, s, budget, &tmp, mode),
            WordSize::W64 if k <= 32 => engine::<u64, u64, 8>(k, t, s, budget, &tmp, mode),
            WordSize::W64 => engine::<u128, u64, 8>(k, t, s, budget, &tmp, mode),
            WordSize::W128 => engine::<u128, u128, 4>(k, t, s, budget, &tmp, mode),
        }
        .unwrap()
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
    fn words_by_k() {
        // u32 to k 23, u64 to k 39 (to 32 below a u64 code, then 63 bits
        // below a u128's bucket), u128 above
        let w: Vec<WordSize> = [5usize, 23, 24, 32, 33, 38, 39, 40, 64].iter().map(|&k| word_size(k)).collect();
        use WordSize::*;
        assert_eq!(w, [W32, W32, W64, W64, W64, W64, W64, W128, W128]);
        assert_eq!((word_bits::<u64, u32>(), word_bits::<u64, u64>(), word_bits::<u128, u64>(), word_bits::<u128, u128>()), (32, 64, 63, 128));
    }

    #[test]
    fn matches_naive() {
        let mut seed = 11;
        let data: Vec<Vec<u8>> = (0..40).map(|i| lcg_seq(50 + i * 997 % 5000, &mut seed)).collect();
        let refs: Vec<&[u8]> = data.iter().map(|v| v.as_slice()).collect();
        for k in [5usize, 6, 12, 21, 31, 32, 33, 34, 38, 39, 40, 48, 63, 64] {
            let want = clipped(&refs, k);
            for threads in [1usize, 3, 12] {
                let c = Counter::new(k).unwrap().threads(threads).count_seqs(&refs).unwrap();
                assert_eq!(got(&c), want, "k={k} threads={threads}");
                assert_eq!(c.histogram().distinct() as usize, c.len());
                for &(x, n) in want.iter().step_by(7) {
                    assert_eq!(c.lookup(x) as usize, n);
                    assert_eq!(c.lookup(x ^ 1), want.binary_search_by_key(&(x ^ 1), |p| p.0).map_or(0, |i| want[i].1 as u16));
                    assert_eq!(c.get(Kmer::from_bits(x, k)), Some(n as u16));
                    assert_eq!(crate::KmerCounts::count_bits(&c, x) as usize, n);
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
        let pool = rayon::ThreadPoolBuilder::new().num_threads(3).build().unwrap();
        for k in [7usize, 16, 21, 23, 24, 31, 33, 38, 39, 40, 47, 64] {
            let want = clipped(&refs, k);
            for words in [WordSize::W32, WordSize::W64, WordSize::W128] {
                if !fits(words, k) {
                    continue;
                }
                for (mem, rescan, hash) in [(usize::MAX, false, None), (1 << 20, false, None), (1 << 20, false, Some(true)), (1 << 20, true, None)] {
                    let mode = Mode { rescan, hash };
                    let n = refs.iter().map(|s| s.len()).sum::<usize>();
                    let seqs: Sequences = refs.iter().collect();
                    // a budget of ~n/7 words forces several rounds
                    let w = if mem == usize::MAX { usize::MAX / 128 } else { (n / 7).max(64) };
                    let c = pool.install(|| engine_as(k, words, &seqs, Budget::words(w, bytes(words)), mode));
                    let tag = format!("k={k} words={words:?} mem={mem} rescan={rescan} hash={hash:?}");
                    assert!(got(&c) == want, "{tag}");
                    assert_eq!(c.histogram().distinct() as usize, c.len());
                    for &(x, n) in want.iter().step_by(11) {
                        assert_eq!(c.lookup(x) as usize, n, "{tag}");
                    }
                    let (lo, hi) = (want[want.len() / 3].0, want[2 * want.len() / 3].0);
                    let mut buf = crate::profile::SegmentBuf::<u128>::default();
                    let (ks, _) = c.segment(lo, hi, &mut buf);
                    let w: Vec<u128> = want.iter().map(|p| p.0).filter(|&x| x >= lo && x <= hi).collect();
                    assert_eq!(ks, &w[..], "segment {tag}");
                }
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
        // the poly-A k-mer 40,000 times, spread over two chunks of 64K
        // k-mers that are counted in separate fills (64-word budget), so
        // each fill sees fewer than 32,767: it is clipped only once the
        // fills are summed
        let mut seed = 3;
        let seqs: Sequences = (0..120)
            .map(|i| if i % 3 == 0 { vec![b'A'; 1003 + 40] } else { lcg_seq(1004, &mut seed) })
            .collect();
        let refs: Vec<&[u8]> = seqs.iter().collect();
        let pool = rayon::ThreadPoolBuilder::new().num_threads(2).build().unwrap();
        for k in [5usize, 40] {
            let want = naive(&refs, k);
            let total: usize = want.values().sum();
            assert_eq!(want.values().filter(|&&n| n >= 32767).count(), 1);
            let w: Vec<(u128, usize)> = want.iter().map(|(&x, &n)| (x, n.min(32767))).collect();
            let over = over_of(&refs, k);
            for (rescan, hash) in [(false, None), (false, Some(true)), (true, None)] {
                let mode = Mode { rescan, hash };
                let words = if k <= 32 { WordSize::W64 } else { WordSize::W128 };
                let c = pool.install(|| engine_as(k, words, &seqs, Budget::words(64, bytes(words)), mode));
                assert!(got(&c) == w, "k={k} rescan={rescan} hash={hash:?}");
                assert_eq!(c.histogram().get(32767), 1);
                assert_eq!(c.histogram().instances() as usize, total);
                assert_eq!(over_got(c.overflow()), over, "k={k} rescan={rescan} hash={hash:?}: true counts");
            }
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
            // tables of odd sizes; each drained (a spill) and filled again,
            // grown to a size of no particular form in between
            let mut packed = PackedAcc::with_slots(5, cb);
            let mut wide = HashAcc::<u64>::with_slots(5);
            for round in 0..2 {
                let mut want: BTreeMap<u64, u64> = BTreeMap::new();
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
                let ((pk, pc), (wk, wc)) = if round == 0 {
                    let got = (packed.drain_sorted::<u64>(bits), wide.drain_sorted(bits));
                    assert!(packed.len == 0 && packed.big.is_empty() && wide.len == 0, "cb {cb}: drained");
                    packed.grow_to(packed.slots.len() + 12_347);
                    wide.grow_to(wide.slots.len() + 12_347);
                    got
                } else {
                    (std::mem::replace(&mut packed, PackedAcc::with_slots(8, cb)).into_sorted::<u64>(bits), std::mem::replace(&mut wide, HashAcc::with_slots(8)).into_sorted(bits))
                };
                let wk2: Vec<u64> = want.keys().copied().collect();
                let wc2: Vec<u32> = want.values().map(|&c| c as u32).collect();
                assert_eq!(pk, wk2, "cb {cb} round {round}: keys");
                assert_eq!(pc, wc2, "cb {cb} round {round}: counts");
                assert_eq!((pk, pc), (wk, wc), "cb {cb} round {round}: packed vs wide");
            }
        }
    }

    #[test]
    fn u128_slots_hold_their_keys() {
        // the probe's test, the high half first: against `s >> cb == x` on
        // full slots, false on empty ones (the key 0 included), keys that
        // differ only in the low half (below and above the count bits) or
        // only in the high half, every count
        for (bits, cb) in [(68u32, 32u32), (116, 12), (120, 8)] {
            let top = low::<u128>(bits);
            let keys = [0u128, 1, 2, top, top - 1, 1 << (bits - 1), (1 << (bits - 1)) | 1, top ^ (1 << (63 - cb)), top ^ (1 << (64 - cb)), 1 << (64 - cb), 1 << (63 - cb)];
            let full = (1u128 << cb) - 1;
            for &x in &keys {
                assert!(!u128::holds(0, x, x << cb, cb), "bits {bits}: {x:#x} in an empty slot");
                for &y in &keys {
                    for c in [1, 2, full - 1, full] {
                        let s = y << cb | c;
                        assert_eq!(u128::holds(s, x, x << cb, cb), x == y, "bits {bits}: slot of {y:#x} count {c} for {x:#x}");
                    }
                }
            }
        }
    }

    #[test]
    fn packed_u128_tables_count_exactly() {
        // 16-byte slots (k >= 40): keys below 2^bits for k 40, 48 and 64
        // below 12 bucket bits (68, 84 and 116 bits: 32, 32 and 12 count
        // bits) and k64 below 8 (120 bits: the fewest count bits, 8), spread
        // over every bit (the all-ones key and the top bit alone among them),
        // a few very common among many rare, growing from a tiny table;
        // counts added whole past the count bits and past u32::MAX
        // (saturating, as the wide table's); drained (a spill), grown to a
        // size of no particular form and filled again, then given up
        let mut r = 7u64;
        let mut next = move || {
            r ^= r << 13;
            r ^= r >> 7;
            r ^= r << 17;
            r
        };
        for (k, bbits, cb) in [(40u32, 12u32, 32u32), (48, 12, 32), (64, 12, 12), (64, 8, 8)] {
            let bits = 2 * k - bbits;
            assert_eq!(Hash::<u128>::count_bits(bits), cb, "k{k}");
            assert!(Hash::<u128>::packs(bits) && Hash::<u128>::slot_bytes(bits) == 16, "k{k} bits {bits}: packs");
            let keymask = low::<u128>(bits);
            let mut rand = || ((next() as u128) << 64 | next() as u128) & keymask;
            let rare: Vec<u128> = (0..50_000).map(|_| rand()).collect();
            let common: Vec<u128> = (0..20).map(|_| rand()).chain([0, keymask, 1 << (bits - 1), keymask >> 1]).collect();
            let full = (1u64 << cb) - 1;
            let mut packed = PackedAcc::<u128>::with_slots(5, cb);
            let mut wide = HashAcc::<u128>::with_slots(5);
            for round in 0..2 {
                let mut want: BTreeMap<u128, u64> = BTreeMap::new();
                let mut xs = Vec::new();
                for i in 0..300_000 {
                    let x = if i % 3 == 0 { common[(next() % common.len() as u64) as usize] } else { rare[(next() % rare.len() as u64) as usize] };
                    xs.push(x);
                    *want.entry(x).or_insert(0) += 1;
                }
                packed.add_all(&xs);
                wide.add_all(&xs);
                let whole = [(common[0], full), (common[1], full + 1), (keymask, 70_000), (common[2], u32::MAX as u64), (common[2], u32::MAX as u64), (1 << (bits - 1), 300_000_000), (rare[0], full - 1)];
                for &(x, c) in &whole {
                    let c = c.min(u32::MAX as u64);
                    packed.add(x, c);
                    wide.add(x, c as u32);
                    *want.entry(x).or_insert(0) += c;
                }
                assert!(!packed.big.is_empty(), "k{k} cb {cb}: no carries tested");
                let ((pk, pc), (wk, wc)) = if round == 0 {
                    let got = (packed.drain_sorted::<u128>(bits), wide.drain_sorted(bits));
                    assert!(packed.len == 0 && packed.big.is_empty() && wide.len == 0, "k{k} cb {cb}: drained");
                    packed.grow_to(packed.slots.len() + 12_347);
                    wide.grow_to(wide.slots.len() + 12_347);
                    got
                } else {
                    (std::mem::replace(&mut packed, PackedAcc::with_slots(8, cb)).into_sorted::<u128>(bits), std::mem::replace(&mut wide, HashAcc::with_slots(8)).into_sorted(bits))
                };
                let wk2: Vec<u128> = want.keys().copied().collect();
                let wc2: Vec<u32> = want.values().map(|&c| c.min(u32::MAX as u64) as u32).collect();
                let tag = format!("k{k} bits {bits} cb {cb} round {round}");
                assert!(pk == wk2, "{tag}: keys");
                assert!(pc == wc2, "{tag}: counts");
                assert!((pk, pc) == (wk, wc), "{tag}: packed vs wide");
            }
        }
        // k <= 39 keeps its slots: 8-byte packed u64 ones where they fit,
        // 12-byte wide ones where not (k39: 63 bits below 15 bucket bits)
        assert!(Hash::<u64>::packs(50) && Hash::<u64>::slot_bytes(50) == 8);
        assert!(!Hash::<u64>::packs(63) && Hash::<u64>::slot_bytes(63) == 12);
        assert!(!Hash::<u32>::packs(20) && Hash::<u32>::slot_bytes(20) == 8 && Hash::<u32>::sorts_in_place(20));
        // too few count bits left (k64 below 4 bucket bits): 20-byte wide
        // slots, sorted in buffers
        assert!(!Hash::<u128>::packs(124) && Hash::<u128>::slot_bytes(124) == 20 && !Hash::<u128>::sorts_in_place(124));
    }

    #[test]
    fn sorts_pairs() {
        fn check<W: Word>(n: usize, bits: u32, seed: &mut u64) {
            let ks: Vec<W> = (0..n)
                .map(|_| {
                    *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    let x = ((*seed as u128) << 64) ^ ((*seed >> 7) as u128).wrapping_mul(0x9E37_79B9_7F4A_7C15);
                    W::from_u128(x) & low::<W>(bits)
                })
                .collect();
            let cs: Vec<u32> = (0..n as u32).collect();
            let mut want: Vec<(W, u32)> = ks.iter().copied().zip(cs.iter().copied()).collect();
            want.sort();
            let (sk, sc) = sort_pairs(ks, cs, bits);
            let got: Vec<(W, u32)> = sk.into_iter().zip(sc).collect();
            assert!(got == want, "{} bits: n={n} bits={bits}", W::BITS);
        }
        let mut seed = 5u64;
        for (n, bits) in [(0usize, 50u32), (1, 50), (1000, 50), (5000, 20), (3000, 3), (70_000, 62), (4000, 32), (2000, 1)] {
            check::<u64>(n, bits, &mut seed);
        }
        for (n, bits) in [(1usize, 100u32), (5000, 66), (70_000, 124), (3000, 128), (4000, 64), (2000, 3)] {
            check::<u128>(n, bits, &mut seed);
        }
    }

    #[test]
    fn sorts_in_place() {
        let mut seed = 11u64;
        let mut tmp = Vec::new();
        for (n, bits) in [(0usize, 50u32), (1, 50), (IN_PLACE_SMALL + 1, 64), (100_000, 40), (70_000, 9), (50_000, 3), (40_000, 0)] {
            let mut v: Vec<u64> = (0..n)
                .map(|_| {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    seed & 1u64.checked_shl(bits).map_or(u64::MAX, |m| m - 1)
                })
                .collect();
            let mut want = v.clone();
            want.sort_unstable();
            sort_in_place(&mut v, &mut tmp, bits);
            assert!(v == want, "n={n} bits={bits}");
        }
        assert!(tmp.len() <= IN_PLACE_SMALL);
        // u128 slots (k >= 40): keys and counts up to every bit
        let mut tmp = Vec::new();
        for (n, bits) in [(1usize, 100u32), (IN_PLACE_SMALL + 1, 128), (100_000, 100), (70_000, 72), (60_000, 65), (50_000, 3)] {
            let mut v: Vec<u128> = (0..n)
                .map(|_| {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    let hi = seed;
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    ((hi as u128) << 64 | seed as u128) & low::<u128>(bits)
                })
                .collect();
            let mut want = v.clone();
            want.sort_unstable();
            sort_in_place(&mut v, &mut tmp, bits);
            assert!(v == want, "u128 n={n} bits={bits}");
        }
        assert!(tmp.len() <= IN_PLACE_SMALL);
    }

    #[test]
    fn tables_sort_out_in_place() {
        // packed tables (with carries; u64 slots, and u128 ones for k 40,
        // 48 and 64), wide ones of u32 words (sorted in their slots) and of
        // u64 and u128 words (in buffers): emptied for a spill and filled
        // again, then given up for the final merge
        fn check<W: Storable>(mut h: Hash<W>, bits: u32, carry: bool) {
            let mut seed = 3u64;
            let mut d = Drain::<W>::default();
            let in_place = matches!(h, Hash::Packed(_)) || W::BITS == 32;
            // keys spread over all the bits (the top ones for u128 words),
            // the all-ones key among them
            let spread = |x: u64| W::from_u128((x as u128).rotate_right(bits.min(64)) ^ x as u128) & low::<W>(bits);
            for keep in [true, false] {
                let mut want: BTreeMap<W, u64> = BTreeMap::new();
                let mut xs = Vec::new();
                for i in 0..200_000u64 {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    let x = if i % 1000 == 1 { low::<W>(bits) } else { spread(if i % 4 == 0 { (seed >> 40) % 7 } else { (seed >> 20) % 60_000 }) };
                    xs.push(x);
                    *want.entry(x).or_insert(0) += 1;
                }
                h.add_all(&xs);
                if carry {
                    // past 8 count bits, and past 32 (and u32::MAX) twice
                    for (x, c) in [(spread(5), 300_000u32), (spread(6), u32::MAX), (spread(6), u32::MAX), (low::<W>(bits), u32::MAX)] {
                        h.add(x, c);
                        *want.entry(x).or_insert(0) += c as u64;
                    }
                }
                let want: Vec<(W, u64)> = want.into_iter().map(|(x, c)| (x, c.min(u32::MAX as u64))).collect();
                h.sort_out(bits, keep, &mut d);
                assert_eq!(d.slots.is_some(), in_place, "{} bits {bits} keep {keep}: sorted in place", W::BITS);
                let got: Vec<(W, u64)> = h.sorted(&d).collect();
                assert!(got == want, "{} bits {bits} keep {keep}", W::BITS);
                if keep {
                    h.clear_sorted(&d);
                    assert_eq!(h.len(), 0);
                }
            }
            if in_place {
                // the small groups' scratch only
                assert!(d.tmp.len() <= IN_PLACE_SMALL && d.ks.capacity() == 0, "{} bits {bits}: buffers", W::BITS);
            }
        }
        check::<u64>(Hash::Packed(PackedAcc::with_slots(1 << 10, 8)), 56, true);
        check::<u64>(Hash::Packed(PackedAcc::with_slots(1 << 10, 30)), 34, true);
        check::<u32>(Hash::Wide(HashAcc::with_slots(1 << 10)), 20, false);
        check::<u64>(Hash::Wide(HashAcc::with_slots(1 << 10)), 60, false);
        check::<u128>(Hash::Wide(HashAcc::with_slots(1 << 10)), 116, false);
        // as made for k64 below 4 bucket bits (4 count bits left: wide)
        let h = Hash::<u128>::with_slots(1 << 10, 124);
        assert!(matches!(h, Hash::Wide(_)));
        check::<u128>(h, 124, true);
        // 16-byte slots: k40, k48 and k64 below 12 bucket bits, k64 below 8
        for bits in [68u32, 84, 116, 120] {
            let h = Hash::<u128>::with_slots(1 << 10, bits);
            assert!(matches!(&h, Hash::Packed(p) if p.cb == Hash::<u128>::count_bits(bits)), "bits {bits}");
            check::<u128>(h, bits, true);
        }
    }

    /// Reads at 30x of a 20 kb genome (2 kb each), and the same reads after
    /// two unrelated 150 kb sequences.
    fn genome_reads(seed: &mut u64) -> (Vec<Vec<u8>>, [Vec<u8>; 2]) {
        let genome = lcg_seq(20_000, seed);
        let reads = (0..300)
            .map(|_| {
                *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                let at = (*seed >> 33) as usize % (genome.len() - 2000);
                genome[at..at + 2000].to_vec()
            })
            .collect();
        (reads, [lcg_seq(150_000, seed), lcg_seq(150_000, seed)])
    }

    #[test]
    fn reads_switch_to_hash_tables() {
        // in fills of about 24K k-mers, the second finds most k-mers of the
        // reads already counted, so later fills go into hash tables; the
        // counts must still be exact. The unrelated sequences first fill
        // the first two fills with k-mers seen once: the switch comes later
        let mut seed = 17;
        let (reads, other) = genome_reads(&mut seed);
        let late: Vec<&[u8]> = other.iter().map(|v| v.as_slice()).chain(reads.iter().map(|v| v.as_slice())).collect();
        let refs: Vec<&[u8]> = reads.iter().map(|v| v.as_slice()).collect();
        let pool = rayon::ThreadPoolBuilder::new().num_threads(3).build().unwrap();
        for (what, refs) in [("reads", &refs), ("late", &late)] {
            let seqs: Sequences = refs.iter().collect();
            for k in [21usize, 31, 36, 40, 64] {
                let want = clipped(refs, k);
                for hash in [None, Some(false), Some(true)] {
                    let mode = Mode { rescan: false, hash };
                    let w = word_size(k);
                    let (c, at) = pool.install(|| {
                        SWITCHED_AT.with(|c| c.set(0));
                        let c = engine_as(k, w, &seqs, Budget::words(25_000, bytes(w)), mode);
                        (c, SWITCHED_AT.with(|c| c.get()))
                    });
                    let tag = format!("{what} k={k} hash={hash:?}");
                    match (hash, what) {
                        (Some(false), _) => assert_eq!(at, 0, "{tag}: switched"),
                        (Some(true), _) => assert_eq!(at, 1, "{tag}: switch"),
                        (None, "reads") => assert_eq!(at, 2, "{tag}: switch"),
                        _ => assert!(at > 2, "{tag}: switched at fill {at}"),
                    }
                    assert!(got(&c) == want, "{tag}");
                    assert_eq!(c.histogram().distinct() as usize, c.len());
                    for &(x, n) in want.iter().step_by(13) {
                        assert_eq!(c.lookup(x) as usize, n);
                    }
                }
            }
        }
    }

    /// [`count_streamed`] with the words and code [`word_size`] picks for k.
    fn streamed_as(k: usize, mem: usize, mode: Mode, input: &Path, pool: &rayon::ThreadPool, ending: Ending) -> Ended {
        let opts = crate::ReadOptions { threads: pool.current_num_threads(), ..Default::default() };
        let (tmp, f) = (test_tmp(), [input]);
        match word_size(k) {
            WordSize::W32 => count_streamed::<u64, u32, 16, _>(k, Budget::new(mem, 4, opts.threads), &tmp, mode, &f, &opts, pool, ending),
            WordSize::W64 if k <= 32 => count_streamed::<u64, u64, 8, _>(k, Budget::new(mem, 8, opts.threads), &tmp, mode, &f, &opts, pool, ending),
            WordSize::W64 => count_streamed::<u128, u64, 8, _>(k, Budget::new(mem, 8, opts.threads), &tmp, mode, &f, &opts, pool, ending),
            WordSize::W128 => count_streamed::<u128, u128, 4, _>(k, Budget::new(mem, 16, opts.threads), &tmp, mode, &f, &opts, pool, ending),
        }
        .unwrap()
        .0
    }

    #[test]
    fn writes_tables_as_it_merges() {
        // counted from a file on budgets small enough to spill, the table
        // written as it is merged must be the one the in-memory counts
        // write, byte for byte (index width guessed right and wrong; one
        // part and several), and the histograms the same
        let mut seed = 31;
        let (reads, other) = genome_reads(&mut seed);
        let mut fa = String::new();
        for (i, s) in other.iter().enumerate() {
            fa += &format!(">r{i}\n{}\n", String::from_utf8_lossy(s));
        }
        for (i, r) in reads.iter().enumerate() {
            fa += &format!(">g{i}\n{}\n", String::from_utf8_lossy(r));
        }
        for i in 0..40 {
            fa += &format!(">a{i}\n{}\n", "A".repeat(1004));
        }
        let dir = test_tmp().join(format!("disk-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let input = dir.join("in.fa");
        std::fs::write(&input, fa).unwrap();
        let pool = rayon::ThreadPoolBuilder::new().num_threads(3).build().unwrap();
        let files = |p: &Path, parts: usize| -> Vec<Vec<u8>> {
            let (stub, hidden) = crate::fastk::ktab_paths(p, parts);
            let mut v = vec![std::fs::read(stub).unwrap(), std::fs::read(p.with_extension("hist")).unwrap()];
            v.extend(hidden.iter().map(|h| std::fs::read(h).unwrap()));
            // the side file of true counts (the poly-A k-mer's)
            v.push(std::fs::read(crate::over::side_path(p)).unwrap());
            v
        };
        // (k 40, 45 and 64 in 16-byte packed slots, but k64 in wide ones at
        // the smallest budget: 4 bucket bits leave 4 count bits)
        for k in [21usize, 31, 36, 40, 45, 64] {
            for (mem, hash) in [(64 << 10, None), (64 << 10, Some(true)), (1 << 20, None), (4 << 20, None)] {
                let mode = Mode { rescan: false, hash };
                let run = |ending: Ending| streamed_as(k, mem, mode, &input, &pool, ending);
                let disk = |ending: Ending| match run(ending) {
                    Ended::Disk(h) => h,
                    Ended::Counts(_) => panic!("k={k} mem={mem}: counted in one batch"),
                };
                let c = run(Ending::Counts).counts();
                assert_eq!(c.overflow().get(Kmer::from_bits(0, k)), Some(40 * (1005 - k as u64)), "k={k} mem={mem} hash={hash:?}: poly-A");
                assert_eq!(&disk(Ending::Disk(None)), c.histogram(), "k={k} mem={mem} hash={hash:?}: no table");
                for (min_count, parts) in [(1u16, 1usize), (2, 3), (1, 4)] {
                    let tag = format!("k={k} mem={mem} hash={hash:?} -t{min_count} parts={parts}");
                    let t = TableOptions { min_count, parts, threads: 3 };
                    let (a, b) = (dir.join("mem"), dir.join("disk"));
                    c.write_table(&a, &t).unwrap();
                    c.write_hist(&a).unwrap();
                    let h = disk(Ending::Disk(Some((&b, &t))));
                    h.write(&b).unwrap();
                    assert_eq!(&h, c.histogram(), "{tag}");
                    assert!(files(&a, parts) == files(&b, parts), "{tag}");
                    let tb = crate::Table::open(&b).unwrap();
                    assert_eq!(tb.overflow().unwrap().as_ref(), Some(c.overflow()), "{tag}: side file");
                }
            }
        }
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn spills_and_merges_exactly() {
        // reads at 30x of a 20 kb genome after 300 kb seen once, counted on
        // budgets so small that the counts are spilled many times, in every
        // mode: the merged counts must equal a naive count
        let mut seed = 29;
        let (reads, other) = genome_reads(&mut seed);
        let mut data: Vec<Vec<u8>> = other.into_iter().chain(reads).collect();
        // one k-mer past the clip, spread over runs
        data.extend((0..40).map(|_| vec![b'A'; 1004 + 40]));
        let refs: Vec<&[u8]> = data.iter().map(|v| v.as_slice()).collect();
        let seqs: Sequences = refs.iter().collect();
        let pool = rayon::ThreadPoolBuilder::new().num_threads(3).build().unwrap();
        for k in [21usize, 31, 36, 40, 45, 48, 64] {
            let want = clipped(&refs, k);
            let total: usize = naive(&refs, k).values().sum();
            let over = over_of(&refs, k);
            let w = word_size(k);
            for (mem, hash) in [(64 << 10, None), (64 << 10, Some(true)), (64 << 10, Some(false)), (1 << 20, None)] {
                let mode = Mode { rescan: false, hash };
                let (c, runs) = pool.install(|| {
                    let c = engine_as(k, w, &seqs, Budget::new(mem, bytes(w), 3), mode);
                    (c, SPILLED.with(|c| c.get()))
                });
                let tag = format!("k={k} mem={mem} hash={hash:?}");
                if k >= 40 {
                    // 8 bucket bits: u128 k-mers in 16-byte packed slots
                    // (k64: the fewest count bits, the poly-A k-mer carried)
                    let bits = 2 * k as u32 - c.bbits;
                    assert!(c.bbits == 8 && Hash::<u128>::packs(bits) && Hash::<u128>::count_bits(bits) == if k == 64 { 8 } else { 32 }, "{tag}: bucket bits {}", c.bbits);
                }
                assert!(runs > 1, "{tag}: {runs} runs");
                assert!(got(&c) == want, "{tag}");
                assert_eq!(c.histogram().distinct() as usize, c.len(), "{tag}");
                assert_eq!(c.histogram().get(32767), 1, "{tag}");
                assert_eq!(c.histogram().instances() as usize, total, "{tag}");
                assert_eq!(over_got(c.overflow()), over, "{tag}: true counts");
                for &(x, n) in want.iter().step_by(17) {
                    assert_eq!(c.lookup(x) as usize, n, "{tag}");
                    assert_eq!(c.lookup(x ^ 2), want.binary_search_by_key(&(x ^ 2), |p| p.0).map_or(0, |i| want[i].1 as u16), "{tag}");
                }
                let mut buf = crate::profile::SegmentBuf::<u128>::default();
                let (lo, hi) = (want[want.len() / 4].0, want[3 * want.len() / 4].0);
                let (ks, _) = c.segment(lo, hi, &mut buf);
                let w: Vec<u128> = want.iter().map(|p| p.0).filter(|&x| x >= lo && x <= hi).collect();
                assert_eq!(ks, &w[..], "{tag}: segment");
                let pieces: usize = c.pieces::<u128>().iter().map(|p| p.counts.len()).sum();
                assert_eq!(pieces, want.len(), "{tag}: pieces");
            }
        }
    }

    #[test]
    fn clips_at_32767() {
        for k in [5usize, 33, 64] {
            let s = vec![b'A'; 40000];
            let c = Counter::new(k).unwrap().threads(2).count_seqs([&s]).unwrap();
            assert_eq!(c.len(), 1);
            assert_eq!(c.iter().next().unwrap().1, 32767);
            assert_eq!(c.histogram().get(32767), 1);
            assert_eq!(c.histogram().instances(), 40000 - k as i64 + 1);
            assert_eq!(over_got(c.overflow()), [(0u128, 40000 - k as u64 + 1)]);
        }
    }
}
