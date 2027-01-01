//! Reading k-mer tables written by mmkt or FastK, and Tabex-style listing.

use std::io::Write;
use std::ops::{Bound, Range, RangeBounds};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use rayon::prelude::*;

use crate::error::IoContext;
use crate::fastk::ktab::{EntryReader, Stream, TAIL};
use crate::fastk::{split_name, FastkTable};
use crate::kmer::{push_bases, with_code, Code, Kmer, ENCODE};
use crate::radix::Word;
use crate::profile::{ProfileOptions, SegmentBuf};
use crate::util::comma;
use crate::{Error, Result, MAX_COUNT};

/// Bytes of entries [`read_counts`] reads at once at most (more only for
/// one index prefix that big).
pub(crate) const READ_WINDOW: usize = 8 << 20;

/// The least gap, in bytes of entries, between two prefixes queried that
/// [`read_counts`] reads through rather than skip.
const READ_GAP: usize = 64 << 10;

/// The mean spacing of queries in the table, in bytes of entries, up to
/// which [`read_gap`] has them read as one stream. On Lustre, with the
/// table out of the page cache, a read that skips ahead costs tens of
/// milliseconds and reading on about 1 GB/s: on a 28 GB table (3 threads),
/// 1k queries (28 MB apart) took 17 s reading a prefix each and 32 s
/// reading through gaps of up to 16 MB; 10k (2.8 MB apart) 123-187 s a
/// prefix each or through gaps of up to 4 MB, and 23-27 s through gaps of
/// up to 16 MB, reading the whole table. From the page cache, reading the
/// whole table costs 4 s.
const STREAM_SPACING: usize = 8 << 20;

/// The gap [`read_counts`] reads through for the sorted codes `xs`: 16
/// times their mean spacing in the entries they span, if that is at most
/// [`STREAM_SPACING`], so the reads run on through the table with hardly a
/// skip; else [`READ_GAP`], so they read the prefixes queried alone.
pub(crate) fn read_gap<C: Code>(t: &FastkTable, g: u32, xs: &[C]) -> usize {
    let (Some(&first), Some(&last)) = (xs.first(), xs.last()) else {
        return READ_GAP;
    };
    let span = t.prefix_entries((last >> g).index()).1 - t.prefix_entries((first >> g).index()).0;
    let spacing = span as usize * t.entry_bytes() / xs.len();
    if spacing <= STREAM_SPACING { (16 * spacing).max(READ_GAP) } else { READ_GAP }
}

/// Writes the counts of the sorted k-mer codes `xs` into `out`, from the
/// entries of the index prefixes they fall in (`g`: the table's
/// [`prefix_shift`](FastkTable::prefix_shift)), read from the table's files
/// into `raw` with `pread`. Prefixes less than `gap` bytes apart are read
/// together, `window` bytes at a time at most ([`read_gap`],
/// [`READ_WINDOW`]), each read starting where the last ended, so that with
/// a gap well over the queries' spacing the reads run through the table
/// from start to end, and with a small one read a prefix each. Each k-mer is then
/// binary-searched among its prefix's entries. (Through the memory map,
/// every 4 KB page costs a page fault, slow on Lustre even from the page
/// cache, see [`EntryReader`], and stays in the process's resident memory
/// until given back.)
pub(crate) fn read_counts<C: Code>(rd: &EntryReader<'_>, g: u32, xs: &[C], out: &mut [u16], raw: &mut Vec<u8>, (gap, window): (usize, usize)) {
    let t = rd.table();
    let eb = t.entry_bytes();
    let below = crate::radix::low::<C>(g);
    let (gap, window) = ((gap / eb) as u64, (window / eb).max(1) as u64);
    // where the last read ended
    let mut end = None;
    let mut j = 0;
    while j < xs.len() {
        // the k-mers j..e and the entries lo..hi of their prefixes, read on
        // from the last read when that ended near, so the reads follow one
        // another through the files
        let (a, mut hi) = t.prefix_entries((xs[j] >> g).index());
        let lo = match end {
            Some(mut from) if a >= from && a - from <= gap => {
                // (a window at a time, so raw stays small)
                while a - from > window {
                    let n = window as usize * eb;
                    if raw.len() < n {
                        raw.resize(n, 0);
                    }
                    rd.read(from, from + window, &mut raw[..n]);
                    from += window;
                }
                from
            }
            _ => a,
        };
        let mut e = j + 1;
        while e < xs.len() {
            let (a, b) = t.prefix_entries((xs[e] >> g).index());
            // (a k-mer in the last prefix read always joins)
            if b > hi && (a > hi + gap || b - lo > window) {
                break;
            }
            hi = b;
            e += 1;
        }
        let n = (hi - lo) as usize;
        if raw.len() < n * eb + TAIL {
            raw.resize(n * eb + TAIL, 0);
        }
        rd.read(lo, hi, &mut raw[..n * eb]);
        for (&x, o) in xs[j..e].iter().zip(&mut out[j..e]) {
            let (a, b) = t.prefix_entries((x >> g).index());
            // (the bytes past entry b are TAIL for the search's loads)
            *o = t.search_keys_n(&raw[(a - lo) as usize * eb..], (b - a) as usize, [t.key(x & below)])[0];
        }
        end = Some(hi);
        j = e;
    }
}

impl crate::KmerCounts for Table {
    fn k(&self) -> usize {
        self.inner.k()
    }
    #[inline]
    fn count_bits(&self, canonical: u128) -> u16 {
        with_code!(self.k(), C => self.inner.count_bits(C::from_u128(canonical)))
    }
    fn len(&self) -> usize {
        self.inner.len() as usize
    }
}

impl crate::profile::Sealed for Table {
    fn count_many64(&self, kmers: &[u64], out: &mut [u16]) {
        for (o, &x) in out.iter_mut().zip(kmers) {
            *o = self.inner.count_bits(x);
        }
    }

    fn segment64<'a>(&'a self, lo: u64, last: u64, buf: &'a mut SegmentBuf<u64>) -> (&'a [u64], &'a [u16]) {
        self.segment(lo, last, buf)
    }

    fn segment128<'a>(&'a self, lo: u128, last: u128, buf: &'a mut SegmentBuf<u128>) -> (&'a [u128], &'a [u16]) {
        self.segment(lo, last, buf)
    }

    fn fastk(&self) -> Option<&FastkTable> {
        Some(&self.inner)
    }
}

impl Table {
    /// The k-mers with codes in `lo..=last` and their counts, decoded
    /// into `buf`.
    fn segment<'a, C: Code>(&'a self, lo: C, last: C, buf: &'a mut SegmentBuf<C>) -> (&'a [C], &'a [u16]) {
        let t = &self.inner;
        let i = t.lower_bound(lo);
        let j = if last >= C::mask(t.k()) { t.len() } else { t.lower_bound(last + C::from_u64(1)) };
        buf.clear();
        t.decode_into(i, j, &mut buf.kmers, &mut buf.counts);
        // segments are read once each, in order: keep RSS down
        t.release(i, j);
        (&buf.kmers, &buf.counts)
    }
}

/// A sorted table of canonical k-mers and their counts, on disk, in
/// FastK's `.ktab` layout: written by [`Counts::write_table`](crate::Counts::write_table),
/// [`combine`](crate::combine::combine), [`merge`](crate::merge::merge), or
/// by FastK itself. Memory-mapped, so opening is instant and only the pages
/// used are read. Cloning is cheap: clones share the mapped file.
///
/// The pages read stay mapped until the table is dropped (or the kernel
/// wants the memory back), and reports of a process's resident memory
/// (RSS: `ps`, `/usr/bin/time`'s maximum resident set size) count them. So
/// k-mers looked up all over a big table with [`get`](Table::get) make the
/// RSS grow towards the table's size, though the pages are the file's, in
/// the kernel's page cache, not memory the process allocated; a scheduler
/// may charge them otherwise (one job's lookups showed 6.3 GB in
/// `/usr/bin/time` where LSF charged 0.5-2 GB). To look up many k-mers,
/// use [`lookup`](Table::lookup): it reads the entries they fall among from
/// the table's files, in order, without mapping them. ([`count_matrix`](crate::matrix::count_matrix),
/// for several tables, reads each through the map, once, in order, and
/// gives the pages back as it goes.)
///
/// Indices are `usize`, 0-based, in table order; counts are `u16`.
///
/// ```
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
/// # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-table", std::process::id()));
/// # std::fs::create_dir_all(&dir)?;
/// use mmkt::{Counter, Table, TableOptions};
///
/// let counts = Counter::new(5)?.threads(2).count_seqs(["ACGTACGTAC", "AAAAAA", "CCCCCG"])?;
/// counts.write_table(dir.join("x"), &TableOptions::default())?;
///
/// let t = Table::open(dir.join("x"))?; // x.ktab; the extension may be left off
/// assert_eq!((t.name(), t.k(), t.len(), t.min_count()), ("x", 5, 5, 1));
/// assert_eq!(t.get("cgggg".parse()?), Some(1)); // either orientation (= ccccg)
///
/// // the k-mers in table order, by index
/// let all: Vec<String> = t.iter().map(|(x, n)| format!("{x}:{n}")).collect();
/// assert_eq!(all, ["aaaaa:2", "acgta:3", "ccccc:1", "ccccg:1", "cgtac:3"]);
/// assert_eq!(t.entry(1).map(|(x, n)| (x.to_string(), n)), Some(("acgta".into(), 3)));
/// assert_eq!(t.entry(5), None); // past the end
///
/// // the k-mers starting "cc": from the first >= ccaaa to the first >= cgaaa
/// let (from, to) = (t.lower_bound("ccaaa".parse()?), t.lower_bound("cgaaa".parse()?));
/// assert_eq!((from..to), t.prefix_range("cc")?);
/// let cc: Vec<String> = t.range(from..to).map(|(x, _)| x.to_string()).collect();
/// assert_eq!(cc, ["ccccc", "ccccg"]);
/// assert_eq!(t.instances(), 2 + 3 + 1 + 1 + 3); // the sum of the counts
/// # std::fs::remove_dir_all(&dir)?;
/// # Ok(()) }
/// ```
#[derive(Clone)]
pub struct Table {
    inner: Arc<FastkTable>,
    name: String,
}

impl std::fmt::Debug for Table {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Table")
            .field("name", &self.name)
            .field("path", &self.inner.path())
            .field("k", &self.k())
            .field("len", &self.len())
            .field("min_count", &self.min_count())
            .finish()
    }
}

impl Table {
    /// Opens a table from its path (with or without `.ktab`). Its
    /// [name](Table::name) is the file name without `.ktab`.
    ///
    /// Some tables FastK wrote hold a k-mer in more than one entry, each
    /// with part of its count: FastK's count before April 2021 split k-mers
    /// over neighbouring entries (FastK bug FK-50), and a table Fastmerge
    /// made from 2 or 3 tables holds an entry out of order at the start of
    /// each part, which may be the first part of a k-mer split in two
    /// (FK-34). Such a table is read as it should be: each entry in its
    /// place, and a k-mer's entries as one, their counts added (capped at
    /// 32767), every way it is read ([`get`](Table::get),
    /// [`lookup`](Table::lookup), [`iter`](Table::iter) and the rest).
    /// [`mended`](Table::mended) says how many entries were out of order,
    /// and [`split_kmers`](Table::split_kmers) whether the table showed k-mers split by
    /// FastK's count when opened. Positions in the table
    /// ([`len`](Table::len), [`entry`](Table::entry), [`range`](Table::range))
    /// count entries: a split k-mer is at the position of its first entry,
    /// and [`range`](Table::range) holds it whole if that is in the range.
    pub fn open(path: impl AsRef<Path>) -> Result<Table> {
        let name = split_name(path.as_ref(), "ktab").1;
        Ok(Table { inner: Arc::new(FastkTable::open(path)?), name })
    }

    /// Opens a table as its files hold it, without putting in their places
    /// the entries FastK's Fastmerge left out of order, or reading a k-mer
    /// split over entries as one ([`Table::open`]): to print it or check
    /// its order as FastK's Tabex does.
    pub fn open_as_stored(path: impl AsRef<Path>) -> Result<Table> {
        let name = split_name(path.as_ref(), "ktab").1;
        Ok(Table { inner: Arc::new(FastkTable::open_as_stored(path)?), name })
    }

    /// How many entries the files hold out of order (FastK bug FK-34, see
    /// [`Table::open`]), now read in their places; 0 for a sound table.
    pub fn mended(&self) -> usize {
        self.inner.mended()
    }

    /// Whether the table showed k-mers split over neighbouring entries, as
    /// FastK's count wrote them before April 2021 (FastK bug FK-50, see
    /// [`Table::open`]): such k-mers are read as one, their counts added.
    /// It is looked for in the first entries of each part when the table is
    /// opened; split k-mers elsewhere are read as one too.
    pub fn split_kmers(&self) -> bool {
        self.inner.split_kmers()
    }

    /// The true counts of the k-mers the table holds at
    /// [`MAX_COUNT`](crate::MAX_COUNT), from its side file
    /// (`.ROOT.ktab.over`, see [`over`](crate::over)), which `mmkt count`
    /// writes beside a table with such k-mers; `None` if there is none
    /// (FastK's tables, and tables with no k-mer at the cap). Read afresh
    /// at each call.
    ///
    /// # Errors
    ///
    /// If the side file cannot be read, is not one, or was written for
    /// another table (another k or number of entries).
    pub fn overflow(&self) -> Result<Option<crate::over::Overflow>> {
        crate::over::Overflow::read_at(&crate::over::side_path(self.inner.path()), self.k(), self.len() as u64)
    }

    /// The table's name, which labels it in the output of
    /// [`shared`](crate::shared::shared), [`windows`](crate::windows) and
    /// [`enrich`](crate::enrich): the file name without `.ktab`
    /// (`kmers/hap1.ktab` is `hap1`) unless set with
    /// [`with_name`](Table::with_name).
    pub fn name(&self) -> &str {
        &self.name
    }

    /// The table with its name set to `name`. Tables are cheap to clone
    /// (the file is mapped once), so one table can go under several names.
    ///
    /// ```no_run
    /// # fn main() -> mmkt::Result<()> {
    /// // kmers/sample1/reads.ktab and kmers/sample2/reads.ktab: both "reads" by default
    /// let s1 = mmkt::Table::open("kmers/sample1/reads")?.with_name("sample1");
    /// let s2 = mmkt::Table::open("kmers/sample2/reads")?.with_name("sample2");
    /// # Ok(()) }
    /// ```
    pub fn with_name(mut self, name: impl Into<String>) -> Table {
        self.name = name.into();
        self
    }

    /// K-mer length.
    pub fn k(&self) -> usize {
        self.inner.k()
    }

    /// The count cutoff the table was made with (k-mers below it are absent).
    pub fn min_count(&self) -> u16 {
        self.inner.min_count().min(MAX_COUNT as u32) as u16
    }

    /// Number of entries: of k-mers, but in a table holding k-mers split
    /// over entries ([`Table::open`]).
    pub fn len(&self) -> usize {
        self.inner.len() as usize
    }

    /// Whether it holds no k-mers.
    pub fn is_empty(&self) -> bool {
        self.inner.is_empty()
    }

    /// Count of a k-mer (either orientation), if present. The pages read
    /// count in the process's resident memory until the table is dropped:
    /// see [`Table`] on lookups all over a big table, and
    /// [`lookup`](Table::lookup) for many k-mers at once.
    ///
    /// # Panics
    ///
    /// If `kmer.k()` is not the table's k.
    pub fn get(&self, kmer: Kmer) -> Option<u16> {
        assert_eq!(kmer.k(), self.k(), "k-mer length differs from the table's k");
        with_code!(self.k(), C => self.inner.get(kmer.canonical().code::<C>()))
    }

    /// The counts of many k-mers (either orientation), in their order, 0
    /// for those the table lacks: what [`get`](Table::get) gives each. The
    /// k-mers are sorted, and the entries among which they fall are read
    /// from the table's files in order, in reads of up to 8 MB, without
    /// the memory map: so however big the table, the process's resident
    /// memory grows by about the queries' own, some 20 bytes a k-mer at
    /// k <= 32 and 36 above, and 8 MB a thread. (Looking each k-mer up with
    /// `get` instead makes it grow towards the table's size: see [`Table`].)
    /// From some thousands of k-mers on, the reads run through the whole
    /// table in sequence: on Lustre, 10M k-mers in a 28 GB table took 36 s
    /// with the table out of the page cache and 4 s with it cached (3
    /// threads, peak RSS 0.67 GB). Runs on rayon's current pool: the global
    /// one, or the pool whose `install` it is called in.
    ///
    /// # Errors
    ///
    /// If a k-mer's length is not the table's k.
    ///
    /// ```
    /// # fn main() -> Result<(), Box<dyn std::error::Error>> {
    /// # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-lookup", std::process::id()));
    /// # std::fs::create_dir_all(&dir)?;
    /// use mmkt::{Counter, Kmer, Table, TableOptions};
    ///
    /// // aaaaa 2, acgta 3, ccccc 1, ccccg 1, cgtac 3
    /// let counts = Counter::new(5)?.threads(2).count_seqs(["ACGTACGTAC", "AAAAAA", "CCCCCG"])?;
    /// counts.write_table(dir.join("x"), &TableOptions::default())?;
    /// let t = Table::open(dir.join("x"))?;
    ///
    /// let kmers: Vec<Kmer> = ["cgggg", "ttttt", "acgta", "taaaa", "acgta"].iter().map(|s| s.parse::<Kmer>()).collect::<Result<_, _>>()?;
    /// assert_eq!(t.lookup(&kmers)?, [1, 2, 3, 0, 3]); // taaaa is absent
    /// # std::fs::remove_dir_all(&dir)?;
    /// # Ok(()) }
    /// ```
    pub fn lookup(&self, kmers: &[Kmer]) -> Result<Vec<u16>> {
        if let Some(x) = kmers.iter().find(|x| x.k() != self.k()) {
            return Err(Error::Invalid(format!("k-mer {x} has k = {}, but table {} has k = {}", x.k(), self.name, self.k())));
        }
        Ok(with_code!(self.k(), C => self.lookup_as::<C>(kmers)))
    }

    /// [`Table::lookup`], with the k-mers as `C` codes.
    fn lookup_as<C: Code>(&self, kmers: &[Kmer]) -> Vec<u16> {
        // sorted k-mers a task answers: PIECE, or fewer so that a few
        // thousand still keep every thread reading
        const PIECE: usize = 1 << 12;
        let piece = kmers.len().div_ceil(4 * rayon::current_num_threads()).clamp(1, PIECE);
        let (t, k) = (&*self.inner, self.k());
        let mut q: Vec<(C, usize)> = kmers.par_iter().enumerate().map(|(i, x)| (x.canonical().code::<C>(), i)).collect();
        q.par_sort_unstable();
        let mut counts = vec![0u16; q.len()];
        // the files, where entries are grouped by index prefix (else, as
        // for tables of tiny k, through the memory map)
        let rd = t.prefix_shift::<C>().and_then(|g| Some((g, EntryReader::new(t)?)));
        counts.par_chunks_mut(piece).zip(q.par_chunks(piece)).for_each_init(
            || (Vec::new(), Vec::new(), Vec::new(), Vec::new()),
            |(xs, ks, cs, raw), (out, qs)| {
                xs.clear();
                xs.extend(qs.iter().map(|&(x, _)| x));
                match &rd {
                    Some((g, rd)) => read_counts(rd, *g, xs, out, raw, (read_gap(t, *g, xs), READ_WINDOW)),
                    None => {
                        crate::matrix::lookup(t, k, xs, 0, 1, out, ks, cs);
                    }
                }
            },
        );
        let mut res = vec![0u16; kmers.len()];
        for (&(_, i), &c) in q.iter().zip(&counts) {
            res[i] = c;
        }
        res
    }

    /// The k-mer of the `i`th entry in table order (0-based) and its count
    /// (of all its entries, where it is split over several: see
    /// [`Table::open`]); `None` if `i >= len()`.
    pub fn entry(&self, i: usize) -> Option<(Kmer, u16)> {
        (i < self.len()).then(|| {
            let (x, c) = self.inner.entry::<u128>(i as u64);
            (Kmer::from_bits(x, self.k()), c)
        })
    }

    /// Index of the first entry of the first k-mer `>= kmer` in table order
    /// (`kmer` is taken as it is, not made canonical); `len()` if there is
    /// none.
    pub fn lower_bound(&self, kmer: Kmer) -> usize {
        self.inner.lower_bound(kmer.bits()) as usize
    }

    /// The indices of the k-mers that start with `prefix` (up to k bases
    /// of a, c, g, t in either case; empty = every k-mer), for
    /// [`range`](Table::range) or [`print_table`].
    ///
    /// ```
    /// # fn main() -> Result<(), Box<dyn std::error::Error>> {
    /// # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-prefix", std::process::id()));
    /// # std::fs::create_dir_all(&dir)?;
    /// use mmkt::{Counter, Table, TableOptions};
    /// // aaaaa 2, acgta 3, ccccc 1, ccccg 1, cgtac 3
    /// let counts = Counter::new(5)?.threads(2).count_seqs(["ACGTACGTAC", "AAAAAA", "CCCCCG"])?;
    /// counts.write_table(dir.join("x"), &TableOptions::default())?;
    /// let t = Table::open(dir.join("x"))?;
    ///
    /// assert_eq!(t.prefix_range("cc")?, 2..4);
    /// assert_eq!(t.prefix_range("CCCCG")?, 3..4);
    /// assert_eq!(t.prefix_range("gg")?, 5..5); // none: empty, at where they would be
    /// assert!(t.prefix_range("cn").is_err());
    /// # std::fs::remove_dir_all(&dir)?;
    /// # Ok(()) }
    /// ```
    pub fn prefix_range(&self, prefix: &str) -> Result<Range<usize>> {
        let k = self.k();
        let mut code = Vec::with_capacity(k);
        for &b in prefix.as_bytes() {
            match ENCODE[b as usize] {
                c @ 0..=3 => code.push(c),
                _ => return Err(Error::Invalid(format!("prefix {prefix:?} is not DNA (a, c, g, t)"))),
            }
        }
        if code.len() > k {
            return Err(Error::Invalid(format!("prefix {prefix} is longer than the table's k ({k})")));
        }
        let at = |code: &[u8]| {
            // (an empty prefix at k 64 would shift by all 128 bits)
            let bits = code.iter().fold(0u128, |a, &c| (a << 2) | c as u128).checked_shl(2 * (k - code.len()) as u32).unwrap_or(0);
            self.lower_bound(Kmer::from_bits(bits, k))
        };
        let start = at(&code);
        // the end: the first k-mer past the prefix (the prefix plus one,
        // carrying over trailing t's); none if the prefix is all t's
        while code.last() == Some(&3) {
            code.pop();
        }
        let end = match code.last_mut() {
            None => self.len(),
            Some(c) => {
                *c += 1;
                at(&code)
            }
        };
        Ok(start..end)
    }

    /// Every k-mer and count, in order.
    pub fn iter(&self) -> impl Iterator<Item = (Kmer, u16)> + '_ {
        self.range(..)
    }

    /// The k-mers whose (first) entries have indices in `range`, and their
    /// counts, in order. The range is clipped to the table (`t.range(10..)`,
    /// `t.range(..)`).
    pub fn range(&self, range: impl RangeBounds<usize>) -> impl Iterator<Item = (Kmer, u16)> + '_ {
        let k = self.k();
        let r = self.clip(range);
        self.inner.range::<u128>(r.start as u64, r.end as u64).map(move |(x, c)| (Kmer::from_bits(x, k), c))
    }

    /// `range` as indices within the table.
    pub(crate) fn clip(&self, range: impl RangeBounds<usize>) -> Range<usize> {
        let n = self.len();
        let end = match range.end_bound() {
            Bound::Included(&e) => e.saturating_add(1),
            Bound::Excluded(&e) => e,
            Bound::Unbounded => n,
        }
        .min(n);
        let start = match range.start_bound() {
            Bound::Included(&s) => s,
            Bound::Excluded(&s) => s.saturating_add(1),
            Bound::Unbounded => 0,
        }
        .min(end);
        start..end
    }

    /// The number of k-mer instances: the sum of the counts (the default
    /// normaliser of [`enrich`](crate::enrich)). A parallel scan of the
    /// whole table on rayon's current pool: the global one, or the pool
    /// whose `install` it is called in. (A quick sum, so it takes no
    /// thread count.)
    pub fn instances(&self) -> u64 {
        with_code!(self.k(), C => self.instances_as::<C>())
    }

    /// [`Table::instances`], decoding the k-mers as `C` codes.
    fn instances_as<C: Code>(&self) -> u64 {
        let f = &*self.inner;
        let n = f.len();
        let chunks = (n >> 20).clamp(1, 4096);
        (0..chunks)
            .into_par_iter()
            .map(|c| {
                let (a, b) = (n * c / chunks, n * (c + 1) / chunks);
                let mut s = Stream::<C>::new(f, a, b);
                let mut sum = 0u64;
                while s.live() {
                    sum += s.head().1 as u64;
                    s.advance();
                }
                sum
            })
            .sum()
    }

    /// Writes the profiles of `seqs` against this table (FastK's
    /// `-p:TABLE`; `mmkt profile`) as `<prefix>.prof` plus hidden part
    /// pairs (see [`ProfileOptions`]). Returns the stub's path. For one
    /// sequence, [`KmerCounts::profile`](crate::KmerCounts::profile)
    /// gives the profile without files.
    pub fn write_profiles(&self, seqs: &crate::Sequences, prefix: impl AsRef<Path>, opts: &ProfileOptions) -> Result<PathBuf> {
        crate::profile::write_profiles(self, seqs, prefix.as_ref(), opts)
    }

    /// Writes the profiles of the sequences in files (read as `read`
    /// says) against this table, as [`write_profiles`](Table::write_profiles)
    /// does for sequences in memory, with the same files as a result. The
    /// files are read in batches, never held whole (stdin, `-`, is). With
    /// more than one part they are read twice: first for the number of
    /// sequences and their bases, which FastK's split into parts needs.
    ///
    /// ```
    /// # fn main() -> Result<(), Box<dyn std::error::Error>> {
    /// # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-tprofiles", std::process::id()));
    /// # std::fs::create_dir_all(&dir)?;
    /// use mmkt::{Counter, ProfileOptions, Profiles, ReadOptions, Table, TableOptions};
    /// std::fs::write(dir.join("r.fa"), ">a\nACGTACGTAC\n>b\nTTACGTACG\n")?;
    /// let counts = Counter::new(5)?.threads(2).count_file(dir.join("r.fa"))?;
    /// counts.write_table(dir.join("t"), &TableOptions::default())?;
    /// let table = Table::open(dir.join("t"))?;
    /// let opts = ProfileOptions { parts: 2, threads: 2 };
    /// table.write_profiles_files(&[dir.join("r.fa")], &ReadOptions::default(), dir.join("r"), &opts)?;
    /// let p = Profiles::open(dir.join("r"))?;
    /// assert_eq!(p.get(1)?, [1, 5, 5, 5, 5]);
    /// # std::fs::remove_dir_all(&dir)?;
    /// # Ok(()) }
    /// ```
    pub fn write_profiles_files<P: AsRef<Path>>(&self, paths: &[P], read: &crate::ReadOptions, prefix: impl AsRef<Path>, opts: &ProfileOptions) -> Result<PathBuf> {
        let read = crate::ReadOptions { threads: crate::util::threads_or_default(read.threads), ..read.clone() };
        if paths.iter().any(|p| p.as_ref() == Path::new("-")) {
            let seqs = crate::Sequences::read_files_with(paths, &read)?;
            return self.write_profiles(&seqs, prefix, opts);
        }
        let pool = crate::util::pool(opts.threads)?;
        let batch = crate::profile::Batching::of(crate::default_memory());
        crate::profile::write_profiles_files(self, paths, &read, prefix.as_ref(), opts.parts, None, batch, &pool)
    }

    /// The underlying FastK-layout table.
    pub(crate) fn as_fastk(&self) -> &FastkTable {
        &self.inner
    }
}

/// How [`print_table`] (`mmkt table`, Tabex) prints a table.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum TableStyle {
    /// Tabex's default: a header, then ` index: kmer = count` lines.
    #[default]
    Report,
    /// `-A`: `kmer<TAB>count` lines.
    Ascii,
    /// `-C`: check the table is sorted.
    Check,
}

/// Prints the k-mers of `table` with indices in `range` (clipped to the
/// table; `..` for all) byte for byte as Tabex does (`mmkt table`),
/// leaving out those with counts below `min_count` (Tabex `-t`).
/// [`Table::prefix_range`] gives the range of a DNA prefix.
///
/// ```
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
/// # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-printtable", std::process::id()));
/// # std::fs::create_dir_all(&dir)?;
/// use mmkt::{print_table, Counter, Table, TableOptions, TableStyle};
///
/// // aaaaa 2, acgta 3, ccccc 1, ccccg 1, cgtac 3
/// let counts = Counter::new(5)?.threads(2).count_seqs(["ACGTACGTAC", "AAAAAA", "CCCCCG"])?;
/// counts.write_table(dir.join("x"), &TableOptions::default())?;
/// let t = Table::open(dir.join("x"))?;
/// let text = |range: std::ops::Range<usize>, min_count, style| -> mmkt::Result<String> {
///     let mut out = Vec::new();
///     print_table(&mut out, &t, range, min_count, style)?;
///     Ok(String::from_utf8(out).unwrap())
/// };
///
/// // Tabex -A x cc: the k-mers starting cc
/// assert_eq!(text(t.prefix_range("cc")?, 1, TableStyle::Ascii)?, "ccccc\t1\nccccg\t1\n");
/// // Tabex -t2 x 1-4: entries 1 to 4 with count >= 2
/// assert_eq!(
///     text(1..5, 2, TableStyle::Report)?,
///     "Opening 5-mer table with 5 entries\n         1: acgta =     3\n         4: cgtac =     3\n"
/// );
/// // Tabex -C x: check the order
/// assert_eq!(text(0..t.len(), 1, TableStyle::Check)?, "\nTable is OK\n");
/// # std::fs::remove_dir_all(&dir)?;
/// # Ok(()) }
/// ```
pub fn print_table(w: &mut impl Write, table: &Table, range: impl RangeBounds<usize>, min_count: u16, style: TableStyle) -> Result<()> {
    let r = table.clip(range);
    with_code!(table.k(), C => print_range::<C>(w, table, r.start as u64, r.end as u64, min_count, style))
}

/// [`print_table`] of entries `bidx..eidx`, decoded as `C` codes.
fn print_range<C: Code>(w: &mut impl Write, table: &Table, bidx: u64, eidx: u64, min_count: u16, style: TableStyle) -> Result<()> {
    let cut = min_count as u32;
    let out = Path::new("<stdout>");
    let mut w = std::io::BufWriter::with_capacity(1 << 20, w);
    let k = table.k();
    let mut line = Vec::with_capacity(k + 32);
    match style {
        TableStyle::Check => {
            let mut last: Option<C> = None;
            for (i, (x, _)) in table.as_fastk().range::<C>(bidx, eidx).enumerate() {
                if let Some(l) = last {
                    if x <= l {
                        writeln!(w, "\nOut of Order at entry {}", bidx + i as u64).at(out)?;
                        return w.flush().at(out);
                    }
                }
                last = Some(x);
            }
            write!(w, "\nTable is OK\n").at(out)?;
        }
        TableStyle::Ascii => {
            for (x, c) in table.as_fastk().range::<C>(bidx, eidx) {
                if c as u32 >= cut {
                    line.clear();
                    push_bases(&mut line, x, k);
                    line.push(b'\t');
                    line.extend_from_slice(itoa(c as u64).as_bytes());
                    line.push(b'\n');
                    w.write_all(&line).at(out)?;
                }
            }
        }
        TableStyle::Report => {
            write!(w, "Opening {}-mer table with {} entries", k, comma(table.len() as i64)).at(out)?;
            if table.min_count() > 1 {
                write!(w, " occuring {}-or-more times", table.min_count()).at(out)?;
            }
            writeln!(w).at(out)?;
            for (i, (x, c)) in table.as_fastk().range::<C>(bidx, eidx).enumerate() {
                if c as u32 >= cut {
                    writeln!(w, " {:9}: {} = {:5}", bidx + i as u64, Kmer::of_code(x, k), c).at(out)?;
                }
            }
        }
    }
    w.flush().at(out)
}

fn itoa(n: u64) -> String {
    n.to_string()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Counter, TableOptions};

    /// `read_counts` gives the counts `get` gives however its reads are
    /// joined or split (a prefix a read, a window of a few entries, no gap
    /// or a big one), at k on both sides of 32 (keys of up to 8 bytes, and
    /// more).
    #[test]
    fn read_counts_in_any_reads() {
        let d = std::env::temp_dir().join(format!("mmkt-table-reads-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let mut seed = 7u64;
        let mut next = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 33) as usize
        };
        let seq: String = (0..50_000).map(|_| b"ACGT"[next() % 4] as char).collect();
        let seq = format!("{seq}{}", &seq[..10_000]); // (counts of 2)
        for k in [21, 40] {
            let p = d.join(format!("t{k}"));
            Counter::new(k).unwrap().count_seqs([seq.as_str()]).unwrap().write_table(&p, &TableOptions { parts: 2, ..Default::default() }).unwrap();
            let t = Table::open(&p).unwrap();
            // every other k-mer of the table, and as many random ones
            let mut xs: Vec<Kmer> = t.iter().map(|(x, _)| x).step_by(2).collect();
            for _ in 0..xs.len() {
                let s: String = (0..k).map(|_| b"ACGT"[next() % 4] as char).collect();
                xs.push(Kmer::from_bytes(s.as_bytes()).unwrap());
            }
            let want: Vec<u16> = xs.iter().map(|&x| t.get(x).unwrap_or(0)).collect();
            assert!(want.contains(&0) && want.contains(&2));
            with_code!(k, C => {
                let f = t.as_fastk();
                let g = f.prefix_shift::<C>().unwrap();
                let rd = EntryReader::new(f).unwrap();
                let mut q: Vec<(C, usize)> = xs.iter().enumerate().map(|(i, x)| (x.canonical().code::<C>(), i)).collect();
                q.sort_unstable();
                let codes: Vec<C> = q.iter().map(|&(x, _)| x).collect();
                let eb = f.entry_bytes();
                for (gap, window) in [(0, eb), (0, 3 * eb), (5 * eb, 400 * eb), (300 * eb, 50 * eb), (64 * eb, 2 * eb), (READ_GAP, READ_WINDOW), (read_gap(f, g, &codes), READ_WINDOW)] {
                    let mut out = vec![0u16; codes.len()];
                    read_counts(&rd, g, &codes, &mut out, &mut Vec::new(), (gap, window));
                    let mut got = vec![0u16; xs.len()];
                    for (&(_, i), &c) in q.iter().zip(&out) {
                        got[i] = c;
                    }
                    assert!(got == want, "k = {k}, gap {gap}, window {window}");
                }
            });
        }
        std::fs::remove_dir_all(&d).unwrap();
    }
}
