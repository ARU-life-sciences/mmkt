//! A count matrix: the counts of a given set of k-mers in each of many
//! tables, or of read sets, one row per k-mer and one column per table or
//! read set (`mmkt matrix`). There is no FastK program for this; per table
//! it is what `Tabex TABLE KMER ...` prints for each k-mer of the set.
//!
//! The set is a [`KmerList`] or the k-mers of a [`Table`]; every k-mer of
//! it gets a row, in table order, with a count of 0 in the tables that
//! lack it. The set is split into chunks done in parallel, enough of them to
//! keep every thread busy; per chunk, each table's entries over the chunk's
//! k-mers are read from its files as [`Table::lookup`] reads them, in order
//! and without the memory map, and the k-mers searched among them.
//!
//! Reads are counted straight from their files, without a table, by
//! [`Counter::count_set`](crate::Counter::count_set): one pass, in memory
//! about the set's, with the counts `mmkt count` would give them. Such
//! counts go in a matrix as a [`Column::Counts`].
//!
//! ```
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-matrixmod", std::process::id()));
//! # std::fs::create_dir_all(&dir)?;
//! use mmkt::list::{KmerList, ListOptions};
//! use mmkt::matrix::{count_matrix, KmerSet, MatrixOptions};
//! use mmkt::{Counter, Table, TableOptions};
//!
//! // a: aaaaa 6, acgta 3, cgtac 3; b: acgta 3, cgtac 3, ccccc 2
//! let mut tables = Vec::new();
//! for (name, seqs) in [("a", ["AAAAAAAAAA", "ACGTACGTAC"]), ("b", ["ACGTACGTAC", "CCCCCC"])] {
//!     Counter::new(5)?.threads(2).count_seqs(seqs)?.write_table(dir.join(name), &TableOptions::default())?;
//!     tables.push(Table::open(dir.join(name))?);
//! }
//! let set = KmerList::parse("CCCCC\nTTTTT\nggggg\n".as_bytes(), "set", &ListOptions::default())?;
//! let mut out = Vec::new();
//! let st = count_matrix(KmerSet::List(&set), &tables, &MatrixOptions::default(), &mut out)?;
//! assert_eq!(String::from_utf8(out)?, "kmer\ta\tb\naaaaa\t6\t0\nccccc\t0\t2\n");
//! assert_eq!((st.kmers, st.found), (2, vec![1, 1]));
//! # std::fs::remove_dir_all(&dir)?;
//! # Ok(()) }
//! ```

use std::io::Write;
use std::path::Path;
use std::sync::atomic::{AtomicU32, Ordering::Relaxed};

use rayon::prelude::*;

use crate::fastk::ktab::{EntryReader, Stream};
use crate::fastk::FastkTable;
use crate::kmer::{for_each_canonical, push_bases, with_code, Code};
use crate::list::KmerList;
use crate::seqs::Batcher;
use crate::table::{read_counts, read_gap, READ_WINDOW};
use crate::{Error, Kmer, Result, Sequences, Table, MAX_COUNT};

/// The k-mers of a count matrix's rows.
#[derive(Clone, Copy, Debug)]
pub enum KmerSet<'a> {
    /// The k-mers of a list.
    List(&'a KmerList),
    /// The k-mers of a table (whatever their counts).
    Table(&'a Table),
}

impl KmerSet<'_> {
    /// The k-mers' length.
    pub fn k(&self) -> usize {
        match self {
            KmerSet::List(l) => l.k(),
            KmerSet::Table(t) => t.k(),
        }
    }

    /// The number of k-mers (of a table, its [`len`](Table::len) less the
    /// entries that go on with the k-mer before, where one is split over
    /// entries: see [`Table::open`]; in a table that shows k-mers split by
    /// FastK's count, FK-50, finding those reads the whole table once).
    pub fn len(&self) -> usize {
        match self {
            KmerSet::List(l) => l.len(),
            KmerSet::Table(t) => t.len() - t.as_fastk().dropped_before(u64::MAX) as usize,
        }
    }

    /// The positions of the set's k-mers: in the list, or the table's
    /// entries, [`codes`](Self::codes) taking ranges of them.
    fn span(&self) -> usize {
        match self {
            KmerSet::List(l) => l.len(),
            KmerSet::Table(t) => t.len(),
        }
    }

    /// The row of the k-mer at position `at`, or of the first after it.
    fn row_of(&self, at: usize) -> usize {
        match self {
            KmerSet::List(_) => at,
            KmerSet::Table(t) => at - t.as_fastk().dropped_before(at as u64) as usize,
        }
    }

    /// Whether it has no k-mers.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The k-mers at positions `from..to` of the set as `C` codes, into
    /// `xs`.
    fn codes<C: Code>(&self, from: usize, to: usize, xs: &mut Vec<C>) {
        xs.clear();
        match self {
            KmerSet::List(l) => xs.extend(l.codes()[from..to].iter().map(|&x| C::from_u128(x))),
            KmerSet::Table(t) => {
                // read from the files, not through the memory map (see
                // EntryReader): no page faults, and no pages left mapped
                let mut s = Stream::<C>::new(t.as_fastk(), from as u64, to as u64);
                xs.reserve(to - from);
                while s.live() {
                    xs.push(s.head().0);
                    s.advance();
                }
            }
        }
    }
}

/// A column of a count matrix.
#[derive(Clone, Copy, Debug)]
pub enum Column<'a> {
    /// A table's counts of the set's k-mers (0 for those it lacks), headed
    /// by its [`Table::name`].
    Table(&'a Table),
    /// Counts made already, one per k-mer of the set in its order (as
    /// [`Counter::count_set`](crate::Counter::count_set) gives them),
    /// headed by `name`.
    Counts {
        /// The column's heading.
        name: &'a str,
        /// The counts.
        counts: &'a [u16],
    },
}

impl Column<'_> {
    /// The column's heading.
    pub fn name(&self) -> &str {
        match self {
            Column::Table(t) => t.name(),
            Column::Counts { name, .. } => name,
        }
    }
}

/// Settings of a count matrix.
#[derive(Clone, Debug, Default)]
pub struct MatrixOptions {
    /// Threads (0 = all available, [`default_threads`](crate::default_threads)).
    pub threads: usize,
}

/// What a count matrix held.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct MatrixStats {
    /// Rows: the k-mers of the set.
    pub kmers: u64,
    /// Per table, the k-mers of the set it holds.
    pub found: Vec<u64>,
}

/// K-mers of the set per chunk at most: a chunk's rows are 2 bytes per
/// table.
const CHUNK: usize = 1 << 16;

/// Writes the count matrix as text: a header (`kmer`, then each table's
/// [`Table::name`]), then per k-mer of `set`, in order, the k-mer and its
/// count in each table (0 if absent), tab-separated. See the [module
/// docs](self) for an example.
pub fn count_matrix(set: KmerSet, tables: &[Table], opts: &MatrixOptions, out: &mut impl Write) -> Result<MatrixStats> {
    let cols: Vec<Column> = tables.iter().map(Column::Table).collect();
    count_matrix_columns(set, &cols, opts, out)
}

/// Writes the count matrix of `columns` as text, as
/// [`count_matrix`] does that of tables: a column can also be counts made
/// already, such as a read set's from
/// [`Counter::count_set`](crate::Counter::count_set).
///
/// ```
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
/// # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-matrixcols", std::process::id()));
/// # std::fs::create_dir_all(&dir)?;
/// use mmkt::list::{KmerList, ListOptions};
/// use mmkt::matrix::{count_matrix_columns, Column, KmerSet, MatrixOptions};
/// use mmkt::{Counter, Table, TableOptions};
///
/// std::fs::write(dir.join("r.fa"), ">r1\nAAAAAAAAAA\n>r2\nACGTACGTAC\n")?;
/// let counter = Counter::new(5)?.threads(2);
/// counter.count_file(dir.join("r.fa"))?.write_table(dir.join("t"), &TableOptions::default())?;
/// let table = Table::open(dir.join("t"))?;
/// let set = KmerList::parse("AAAAA\nCCCCC\nACGTA\n".as_bytes(), "set", &ListOptions::default())?;
/// // the same reads, counted without a table
/// let reads = counter.count_set(KmerSet::List(&set), &[dir.join("r.fa")])?;
/// let cols = [Column::Table(&table), Column::Counts { name: "reads", counts: &reads }];
/// let mut out = Vec::new();
/// count_matrix_columns(KmerSet::List(&set), &cols, &MatrixOptions::default(), &mut out)?;
/// assert_eq!(String::from_utf8(out)?, "kmer\tt\treads\naaaaa\t6\t6\nacgta\t3\t3\nccccc\t0\t0\n");
/// # std::fs::remove_dir_all(&dir)?;
/// # Ok(()) }
/// ```
pub fn count_matrix_columns(set: KmerSet, columns: &[Column], opts: &MatrixOptions, out: &mut impl Write) -> Result<MatrixStats> {
    let k = set.k();
    let mut head = b"kmer".to_vec();
    for c in columns {
        head.push(b'\t');
        head.extend_from_slice(c.name().as_bytes());
    }
    head.push(b'\n');
    out.write_all(&head).map_err(|e| Error::io("output", e))?;
    let mut err = None;
    let st = with_code!(k, C => scan::<C, _, _>(set, columns, opts, |xs: &[C], rows: &[u16]| {
        let n = columns.len();
        let mut buf = Vec::with_capacity(xs.len() * (k + 1 + 6 * n));
        for (i, &x) in xs.iter().enumerate() {
            push_bases(&mut buf, x, k);
            for &c in &rows[i * n..(i + 1) * n] {
                buf.push(b'\t');
                push_count(&mut buf, c);
            }
            buf.push(b'\n');
        }
        buf
    }, |buf: Vec<u8>| {
        if err.is_none() {
            err = out.write_all(&buf).err();
        }
    }))?;
    if let Some(e) = err {
        return Err(Error::io("output", e));
    }
    out.flush().map_err(|e| Error::io("output", e))?;
    Ok(st)
}

/// Appends `c` in decimal.
fn push_count(buf: &mut Vec<u8>, c: u16) {
    let mut d = [0u8; 5];
    let (mut i, mut c) = (5, c);
    loop {
        i -= 1;
        d[i] = b'0' + (c % 10) as u8;
        c /= 10;
        if c == 0 {
            break;
        }
    }
    buf.extend_from_slice(&d[i..]);
}

/// Calls `f(kmer, counts)` for every k-mer of `set`, in order, with its
/// count in each table (0 if absent): the rows of the count matrix, for
/// use in memory.
///
/// ```
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
/// # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-matrixeach", std::process::id()));
/// # std::fs::create_dir_all(&dir)?;
/// use mmkt::matrix::{count_matrix_each, KmerSet, MatrixOptions};
/// use mmkt::{Counter, Table, TableOptions};
///
/// Counter::new(5)?.threads(2).count_seqs(["AAAAAAAA", "CCCCC"])?.write_table(dir.join("a"), &TableOptions::default())?;
/// Counter::new(5)?.threads(2).count_seqs(["CCCCCC"])?.write_table(dir.join("b"), &TableOptions::default())?;
/// let tables = [Table::open(dir.join("a"))?, Table::open(dir.join("b"))?];
/// // the k-mers of a, counted in a and b
/// let mut rows = Vec::new();
/// count_matrix_each(KmerSet::Table(&tables[0]), &tables, &MatrixOptions::default(), |x, c| rows.push((x.to_string(), c.to_vec())))?;
/// assert_eq!(rows, [("aaaaa".to_string(), vec![4, 0]), ("ccccc".to_string(), vec![1, 2])]);
/// # std::fs::remove_dir_all(&dir)?;
/// # Ok(()) }
/// ```
pub fn count_matrix_each(set: KmerSet, tables: &[Table], opts: &MatrixOptions, mut f: impl FnMut(Kmer, &[u16])) -> Result<MatrixStats> {
    let k = set.k();
    let n = tables.len();
    let cols: Vec<Column> = tables.iter().map(Column::Table).collect();
    with_code!(k, C => scan::<C, _, _>(set, &cols, opts, |xs: &[C], rows: &[u16]| (xs.to_vec(), rows.to_vec()), |(xs, rows): (Vec<C>, Vec<u16>)| {
        for (i, &x) in xs.iter().enumerate() {
            f(Kmer::of_code(x, k), &rows[i * n..(i + 1) * n]);
        }
    }))
}

/// Splits the set into chunks of [`CHUNK`] k-mers, looks them up in every
/// column in parallel, `per(kmers, rows)` making something of each chunk
/// (rows: the counts, row-major, one per column), then hands those to
/// `sink` in order.
fn scan<C: Code, T: Send, P>(set: KmerSet, cols: &[Column], opts: &MatrixOptions, per: P, mut sink: impl FnMut(T)) -> Result<MatrixStats>
where
    P: Fn(&[C], &[u16]) -> T + Sync,
{
    let k = set.k();
    // (counted, for a table set, only for a column of counts: it may read
    // the whole table)
    let total = if cols.iter().any(|c| matches!(c, Column::Counts { .. })) { set.len() } else { 0 };
    for c in cols {
        match c {
            Column::Table(t) if t.k() != k => {
                return Err(Error::Invalid(format!("The k-mers have k = {k}, but table {} has k = {}", t.name(), t.k())));
            }
            Column::Counts { name, counts } if counts.len() != total => {
                return Err(Error::Invalid(format!("Column {name} has {} counts for {total} k-mers", counts.len())));
            }
            _ => {}
        }
    }
    let pool = crate::util::pool(opts.threads)?;
    let fx: Vec<Option<&FastkTable>> = cols
        .iter()
        .map(|c| match c {
            Column::Table(t) => Some(t.as_fastk()),
            Column::Counts { .. } => None,
        })
        .collect();
    let n = fx.len();
    // the tables' files, read with pread where entries are grouped by index
    // prefix (else, for tables of tiny k, through the memory map)
    let readers: Vec<Option<(u32, EntryReader)>> =
        fx.iter().map(|t| t.and_then(|t| t.prefix_shift::<C>().and_then(|g| Some((g, EntryReader::new(t)?))))).collect();
    // chunks of CHUNK k-mers, or fewer so that a small set still keeps every
    // thread reading
    let span = set.span();
    let chunk = span.div_ceil(4 * pool.current_num_threads()).clamp(1, CHUNK);
    let chunks: Vec<(usize, usize)> = (0..span.div_ceil(chunk)).map(|i| (i * chunk, ((i + 1) * chunk).min(span))).collect();
    let mut st = MatrixStats { kmers: 0, found: vec![0; n] };
    // a few chunks per thread at a time, so the output keeps up
    let batch = 4 * pool.current_num_threads();
    for group in chunks.chunks(batch) {
        let parts: Vec<(T, Vec<u64>, usize)> = pool.install(|| {
            group
                .par_iter()
                .map(|&(from, to)| {
                    let mut xs = Vec::new();
                    set.codes::<C>(from, to, &mut xs);
                    let mut rows = vec![0u16; xs.len() * n];
                    let mut found = vec![0u64; n];
                    let (mut ks, mut kc, mut raw, mut got) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
                    for (j, (t, c)) in fx.iter().zip(cols).enumerate() {
                        found[j] = match (t, c) {
                            (Some(t), _) => match &readers[j] {
                                Some((g, rd)) => {
                                    got.clear();
                                    got.resize(xs.len(), 0u16);
                                    read_counts(rd, *g, &xs, &mut got, &mut raw, (read_gap(t, *g, &xs), READ_WINDOW));
                                    let mut f = 0;
                                    for (i, &c) in got.iter().enumerate() {
                                        rows[i * n + j] = c;
                                        f += (c > 0) as u64;
                                    }
                                    f
                                }
                                None => lookup(t, k, &xs, j, n, &mut rows, &mut ks, &mut kc),
                            },
                            (None, Column::Counts { counts, .. }) => {
                                let r = set.row_of(from);
                                let counts = &counts[r..r + xs.len()];
                                for (i, &c) in counts.iter().enumerate() {
                                    rows[i * n + j] = c;
                                }
                                counts.iter().filter(|&&c| c > 0).count() as u64
                            }
                            (None, Column::Table(_)) => unreachable!("tables have their FastK view"),
                        };
                    }
                    (per(&xs, &rows), found, xs.len())
                })
                .collect()
        });
        for (t, found, kmers) in parts {
            st.kmers += kmers as u64;
            for (a, b) in st.found.iter_mut().zip(found) {
                *a += b;
            }
            sink(t);
        }
    }
    Ok(st)
}

/// Writes the counts in `t` of the sorted k-mers `xs` into column `col` of
/// the row-major `rows` (`n` columns); returns how many it holds. Decodes
/// the table over the k-mers' range when that holds at most 16 entries per
/// k-mer, and searches it per k-mer otherwise; then gives the range's pages
/// back, as callers go through a table in order and do not come back.
#[allow(clippy::too_many_arguments)]
pub(crate) fn lookup<C: Code>(t: &FastkTable, k: usize, xs: &[C], col: usize, n: usize, rows: &mut [u16], ks: &mut Vec<C>, cs: &mut Vec<u16>) -> u64 {
    let (Some(&first), Some(&last)) = (xs.first(), xs.last()) else { return 0 };
    let lo = t.lower_bound(first);
    let hi = if last >= C::mask(k) { t.len() } else { t.lower_bound(last + C::from_u64(1)) };
    let mut found = 0;
    if hi - lo <= 16 * xs.len() as u64 {
        ks.clear();
        cs.clear();
        t.decode_into(lo, hi, ks, cs);
        let mut j = 0;
        for (i, &x) in xs.iter().enumerate() {
            while j < ks.len() && ks[j] < x {
                j += 1;
            }
            if j < ks.len() && ks[j] == x {
                rows[i * n + col] = cs[j];
                found += 1;
            }
        }
    } else {
        for (i, &x) in xs.iter().enumerate() {
            let c = t.count_bits(x);
            rows[i * n + col] = c;
            found += (c > 0) as u64;
        }
    }
    t.release(lo, hi);
    found
}

/// Bases a batch of reads: the batch and the set are all the memory taken.
const READ_BATCH: usize = 1 << 27;

/// Bases a piece of a sequence is looked up in at most (plus k - 1), so a
/// few long sequences (an assembly's) still keep every thread busy.
const PIECE: usize = 1 << 16;

/// The counts of `set`'s k-mers in sequence files, in the set's order:
/// [`Counter::count_set`](crate::Counter::count_set).
pub(crate) fn count_in_files<P: AsRef<Path>>(set: KmerSet, paths: &[P], opts: &crate::ReadOptions, pool: &rayon::ThreadPool) -> Result<Vec<u16>> {
    let cs = with_code!(set.k(), C => count_in::<C, P>(set, paths, opts, pool, READ_BATCH, PIECE, MAX_COUNT as u32))?;
    Ok(cs.into_iter().map(|c| c as u16).collect())
}

/// The counts of `set`'s k-mers in sequence files, in the set's order,
/// with no cap: [`Counter::count_set_exact`](crate::Counter::count_set_exact).
pub(crate) fn count_in_files_exact<P: AsRef<Path>>(set: KmerSet, paths: &[P], opts: &crate::ReadOptions, pool: &rayon::ThreadPool) -> Result<Vec<u32>> {
    with_code!(set.k(), C => count_in::<C, P>(set, paths, opts, pool, READ_BATCH, PIECE, u32::MAX))
}

/// The counts of `set`'s k-mers in sequences held in memory, in the set's
/// order: [`Counter::count_set_seqs`](crate::Counter::count_set_seqs).
/// They are taken from `seqs` in batches of about [`READ_BATCH`] bases,
/// each looked up before the next is taken, so sequences that `seqs` makes
/// as it goes (read from a file, say) are held a batch at a time.
pub(crate) fn count_in_seqs<I, S>(set: KmerSet, seqs: I, pool: &rayon::ThreadPool) -> Result<Vec<u16>>
where
    I: IntoIterator<Item = S>,
    S: AsRef<[u8]>,
{
    count_seqs_batched(set, seqs, pool, READ_BATCH, PIECE)
}

/// [`count_in_seqs`] in batches of `batch` bases (the last sequence taken
/// may pass it) and pieces of `piece`.
fn count_seqs_batched<I, S>(set: KmerSet, seqs: I, pool: &rayon::ThreadPool, batch: usize, piece: usize) -> Result<Vec<u16>>
where
    I: IntoIterator<Item = S>,
    S: AsRef<[u8]>,
{
    let mut seqs = seqs.into_iter();
    let cs = with_code!(set.k(), C => count_with::<C>(set, piece, MAX_COUNT as u32, |work| {
        let mut held: Vec<S> = Vec::new();
        loop {
            let mut bases = 0;
            for s in seqs.by_ref() {
                bases += s.as_ref().len();
                held.push(s);
                if bases >= batch {
                    break;
                }
            }
            if held.is_empty() {
                return Ok(());
            }
            let refs: Vec<&[u8]> = held.iter().map(|s| s.as_ref()).collect();
            pool.install(|| work(&refs));
            drop(refs);
            held.clear();
        }
    }))?;
    Ok(cs.into_iter().map(|c| c as u16).collect())
}

/// [`count_in_files`], `C` holding the set's k-mers, the files read in
/// batches of about `batch` bases, looked up in pieces of `piece`, counts
/// stopping at `cap`.
#[allow(clippy::too_many_arguments)]
fn count_in<C: Code, P: AsRef<Path>>(set: KmerSet, paths: &[P], opts: &crate::ReadOptions, pool: &rayon::ThreadPool, batch: usize, piece: usize, cap: u32) -> Result<Vec<u32>> {
    let k = set.k();
    count_with::<C>(set, piece, cap, |work| {
        // a record cut at a batch's end goes on in the next with its last
        // k - 1 bases again: every k-mer is in one batch
        fn all(s: &Sequences) -> Vec<&[u8]> {
            (0..s.len()).map(|i| s.get(i)).collect()
        }
        let mut sink = |s: Sequences, _cut: bool| -> anyhow::Result<Sequences> {
            pool.install(|| work(&all(&s)));
            Ok(s)
        };
        let mut b = Batcher { target: batch, then: batch, overlap: k - 1, sink: &mut sink, handed: 0 };
        let last = Sequences::read_files_batched(paths, opts, &mut b)?;
        pool.install(|| work(&all(&last)));
        Ok(())
    })
}

/// The counts of `set`'s k-mers in the sequences `feed` hands to the
/// `work` it is given (on the pool it installs), stopping at `cap`. Each
/// sequence is looked up in pieces of `piece` bases and the k - 1 after, so
/// every k-mer is in one piece.
fn count_with<C: Code>(set: KmerSet, piece: usize, cap: u32, feed: impl FnOnce(&WorkFn) -> Result<()>) -> Result<Vec<u32>> {
    let k = set.k();
    let mut codes = Vec::new();
    set.codes::<C>(0, set.span(), &mut codes);
    let index = SetIndex::new(&codes)?;
    let counts: Vec<AtomicU32> = (0..codes.len()).map(|_| AtomicU32::new(0)).collect();
    // every k-mer of the sequences, as counting reads them, looked up in the
    // set (a count stops a little past the cap: a few threads may pass the
    // check at once)
    let work = |seqs: &[&[u8]]| {
        let mut pieces = Vec::with_capacity(seqs.len());
        for s in seqs {
            let mut at = 0;
            loop {
                pieces.push(&s[at..(at + piece + k - 1).min(s.len())]);
                at += piece;
                if at + k > s.len() {
                    break;
                }
            }
        }
        pieces.par_iter().with_min_len(16).for_each(|s| {
            for_each_canonical::<C>(s, k, |_, x| {
                if let Some(j) = index.find(x) {
                    let c = &counts[j];
                    if c.load(Relaxed) < cap {
                        c.fetch_add(1, Relaxed);
                    }
                }
            });
        });
    };
    feed(&work)?;
    Ok(counts.into_iter().map(|c| c.into_inner().min(cap)).collect())
}

/// What [`count_with`] hands its feed: looks up the k-mers of sequences.
type WorkFn<'a> = dyn Fn(&[&[u8]]) + Sync + 'a;

/// murmur3's 64-bit finaliser.
#[inline(always)]
fn fmix64(mut x: u64) -> u64 {
    x ^= x >> 33;
    x = x.wrapping_mul(0xff51_afd7_ed55_8ccd);
    x ^= x >> 33;
    x = x.wrapping_mul(0xc4ce_b9fe_1a85_ec53);
    x ^ (x >> 33)
}

/// A code's hash (for a 64-bit code, its high half is 0, and so is its
/// term).
#[inline(always)]
fn hash<C: Code>(x: C) -> u64 {
    let v = x.to_u128();
    fmix64(v as u64 ^ fmix64((v >> 64) as u64))
}

/// Where each k-mer of a set is, for looking up every k-mer of reads, most
/// of which are not in it: a filter of 16 bits a k-mer (with one bit set
/// per k-mer, it turns away about 94% of absent k-mers in one look), then
/// a table at most half full, open addressing, each slot the top half of
/// the hash and the k-mer's place + 1 (0: empty).
struct SetIndex<'a, C> {
    codes: &'a [C],
    filter: Vec<u64>,
    fmask: u64,
    slots: Vec<u64>,
    smask: u64,
}

impl<'a, C: Code> SetIndex<'a, C> {
    fn new(codes: &'a [C]) -> Result<SetIndex<'a, C>> {
        let n = codes.len();
        if n >= u32::MAX as usize {
            return Err(Error::Invalid(format!("{n} k-mers in the set: at most {} can be counted in reads", u32::MAX - 1)));
        }
        let nf = (16 * n).next_power_of_two().max(64);
        let ns = (2 * n).next_power_of_two().max(16);
        let mut ix = SetIndex { codes, filter: vec![0; nf / 64], fmask: nf as u64 - 1, slots: vec![0; ns], smask: ns as u64 - 1 };
        for (j, &x) in codes.iter().enumerate() {
            let h = hash(x);
            let b = (h >> 16) & ix.fmask;
            ix.filter[(b >> 6) as usize] |= 1 << (b & 63);
            let mut i = h & ix.smask;
            while ix.slots[i as usize] != 0 {
                i = (i + 1) & ix.smask;
            }
            ix.slots[i as usize] = (h >> 32) << 32 | (j as u64 + 1);
        }
        Ok(ix)
    }

    /// The place of `x` in the set, if there.
    #[inline(always)]
    fn find(&self, x: C) -> Option<usize> {
        let h = hash(x);
        let b = (h >> 16) & self.fmask;
        if self.filter[(b >> 6) as usize] >> (b & 63) & 1 == 0 {
            return None;
        }
        let mut i = h & self.smask;
        loop {
            let s = self.slots[i as usize];
            if s == 0 {
                return None;
            }
            if s >> 32 == h >> 32 {
                let j = (s as u32 - 1) as usize;
                if self.codes[j] == x {
                    return Some(j);
                }
            }
            i = (i + 1) & self.smask;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Counter;

    /// Counting the set from reads in batches small enough that records
    /// are cut between them, or in small pieces, or from the sequences held
    /// in memory, gives the counts of counting them whole.
    #[test]
    fn reads_in_small_batches() {
        let d = std::env::temp_dir().join(format!("mmkt-matrix-batches-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let mut seed = 3u64;
        let mut next = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            seed >> 33
        };
        let mut fa = String::new();
        let mut set = Vec::new();
        for i in 0..200 {
            let n = 1 + next() as usize % 900;
            // an N in 40
            let s: String = (0..n).map(|_| b"NACGTACGTACGTACGTACGTACGTACGTACGTACGTACG"[next() as usize % 40] as char).collect();
            // (a third of them twice, for counts above 1)
            let s = if i % 3 == 0 { format!("{s}{s}") } else { s };
            fa.push_str(&format!(">r{i}\n{s}\n"));
            set.push(s);
        }
        let path = d.join("r.fa");
        std::fs::write(&path, fa).unwrap();
        let pool = crate::util::pool(3).unwrap();
        for k in [21, 64] {
            let mut xs = Vec::new();
            for s in &set {
                for w in s.as_bytes().windows(k).step_by(7) {
                    if let Ok(x) = Kmer::from_bytes(w) {
                        xs.push((x, 1));
                    }
                }
            }
            let list = KmerList::from_kmers(k, xs).unwrap();
            let opts = crate::ReadOptions { threads: 3, ..Default::default() };
            let counts = Counter::new(k).unwrap().threads(3).count_file(&path).unwrap();
            let want: Vec<u16> = list.iter().map(|(x, _)| counts.get(x).unwrap_or(0)).collect();
            assert!(want.iter().filter(|&&c| c > 1).count() > 10, "k {k}");
            // records cut between batches, and sequences into pieces
            for (batch, piece) in [(READ_BATCH, PIECE), (5000, 100), (150, 7), (5000, 1)] {
                let got = with_code!(k, C => count_in::<C, _>(KmerSet::List(&list), &[&path], &opts, &pool, batch, piece, MAX_COUNT as u32)).unwrap();
                assert!(got.iter().map(|&c| c as u16).eq(want.iter().copied()), "k {k}, batches of {batch}, pieces of {piece}");
            }
            // the same sequences held in memory, whole and in pieces
            assert_eq!(count_in_seqs(KmerSet::List(&list), &set, &pool).unwrap(), want, "k {k}, in memory");
            // taken in batches from an iterator of owned sequences
            for batch in [1, 150, 5000] {
                let owned = set.iter().map(|s| s.as_bytes().to_vec());
                let got = count_seqs_batched(KmerSet::List(&list), owned, &pool, batch, 100).unwrap();
                assert_eq!(got, want, "k {k}, in memory, batches of {batch}");
            }
            let seqs: Vec<&[u8]> = set.iter().map(|s| s.as_bytes()).collect();
            for piece in [1, 13, 500] {
                let got = with_code!(k, C => count_with::<C>(KmerSet::List(&list), piece, MAX_COUNT as u32, |work| {
                    pool.install(|| work(&seqs));
                    Ok(())
                }))
                .unwrap();
                assert!(got.iter().map(|&c| c as u16).eq(want.iter().copied()), "k {k}, in memory, pieces of {piece}");
            }
        }
        std::fs::remove_dir_all(&d).unwrap();
    }

    /// The index finds every k-mer of the set and nothing else.
    #[test]
    fn set_index_finds_its_own() {
        let mut seed = 11u64;
        for n in [0usize, 1, 2, 100, 5000] {
            let mut codes: Vec<u128> = (0..2 * n)
                .map(|_| {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    (seed as u128) << 40 ^ seed as u128
                })
                .collect();
            codes.sort_unstable();
            codes.dedup();
            let (inside, outside) = codes.split_at(codes.len() / 2);
            let ix = SetIndex::new(inside).unwrap();
            for (j, &x) in inside.iter().enumerate() {
                assert_eq!(ix.find(x), Some(j));
            }
            for &x in outside {
                assert_eq!(ix.find(x), None);
            }
        }
    }
}
