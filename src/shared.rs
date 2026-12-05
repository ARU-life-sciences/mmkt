//! K-mers shared by every pair of N tables, in one streaming pass (`mmkt
//! shared`).
//!
//! For each table, the number of distinct k-mers it holds; for each pair,
//! the number both hold. From these come Jaccard indices, containments and
//! Mash distances. The tables are merged in k-mer order (never loaded
//! whole), so N tables cost one read of each. With FastK the same numbers
//! take a Logex run per group of pairs (`A &. B`) and a Histex sum per pair:
//! for 24 tables, 50 Logex runs (94.9 s) against one pass (15.2 s).
//!
//! ```
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-sharedmod", std::process::id()));
//! # std::fs::create_dir_all(&dir)?;
//! use mmkt::shared::{shared, MatrixStat, SharedOptions};
//! use mmkt::{Counter, Table, TableOptions};
//!
//! // three random 1 kb segments; table a holds s1 and s2, b s2 and s3, c s3
//! let mut x = 3u64;
//! let mut segment = || -> Vec<u8> {
//!     (0..1000)
//!         .map(|_| {
//!             x ^= x << 13;
//!             x ^= x >> 7;
//!             x ^= x << 17;
//!             b"ACGT"[(x >> 32) as usize % 4]
//!         })
//!         .collect()
//! };
//! let (s1, s2, s3) = (segment(), segment(), segment());
//! for (name, seqs) in [("a", vec![&s1, &s2]), ("b", vec![&s2, &s3]), ("c", vec![&s3])] {
//!     Counter::new(21)?.threads(2).count_seqs(seqs)?.write_table(dir.join(name), &TableOptions::default())?;
//! }
//! // named a, b, c after their files
//! let tables = ["a", "b", "c"].map(|n| Table::open(dir.join(n))).into_iter().collect::<mmkt::Result<Vec<_>>>()?;
//!
//! let s = shared(&tables, &SharedOptions { threads: 2, ..Default::default() })?;
//! // a segment of 1000 bases has 980 21-mers
//! assert_eq!((s.kmers(0), s.kmers(1), s.kmers(2)), (1960, 1960, 980));
//! assert_eq!((s.shared(0, 1), s.shared(0, 2), s.shared(1, 2)), (980, 0, 980));
//! assert_eq!(s.jaccard(0, 1), 980.0 / 2940.0);
//! assert_eq!((s.containment(2, 1), s.containment(1, 2)), (1.0, 0.5));
//! assert_eq!(s.union(), 2940);
//!
//! let mut pairs = Vec::new();
//! s.write_pairs(&mut pairs)?;
//! assert_eq!(
//!     String::from_utf8(pairs)?,
//!     "a\tb\tkmers_a\tkmers_b\tshared\tjaccard\tmash\n\
//!      a\tb\t1960\t1960\t980\t0.333333\t0.033007\n\
//!      a\tc\t1960\t980\t0\t0.000000\t1.000000\n\
//!      b\tc\t1960\t980\t980\t0.500000\t0.019308\n"
//! );
//!
//! let mut m = Vec::new();
//! s.write_matrix(&mut m, MatrixStat::Containment)?; // row's k-mers found in column
//! assert_eq!(
//!     String::from_utf8(m)?,
//!     "containment\ta\tb\tc\n\
//!      a\t1.000000\t0.500000\t0.000000\n\
//!      b\t0.500000\t1.000000\t0.500000\n\
//!      c\t0.000000\t1.000000\t1.000000\n"
//! );
//! # std::fs::remove_dir_all(&dir)?;
//! # Ok(()) }
//! ```
//!
//! [`SharedOptions`] can drop k-mers by their count in each table: a k-mer
//! counts for a table only if its count there is in
//! `min_count..=max_count`. For example `max_count: 1` compares the k-mers
//! that are single-copy in each table, leaving out repeats.

use std::collections::HashMap;
use std::io::Write;
use std::sync::Mutex;

use rayon::prelude::*;

use crate::fastk::FastkTable;
use crate::kmer::with_code;
use crate::union::{chunk_bounds, merge_union};
use crate::{Error, Result, Table};

/// Which k-mers count for a table, and threads. The default counts every
/// k-mer in it, on all available threads.
///
/// ```
/// use mmkt::shared::SharedOptions;
/// // single-copy k-mers only
/// let unique = SharedOptions { max_count: 1, ..Default::default() };
/// // k-mers seen at least 3 times (in read tables: leaves out errors)
/// let solid = SharedOptions { min_count: 3, ..Default::default() };
/// # let _ = (unique, solid);
/// ```
#[derive(Clone, Debug)]
pub struct SharedOptions {
    /// A k-mer counts for a table only if its count there is at least this
    /// (default 1: every k-mer in the table).
    pub min_count: u16,
    /// ... and at most this (0 = no cap).
    pub max_count: u16,
    /// Threads (0 = all available, [`default_threads`](crate::default_threads)).
    pub threads: usize,
}

impl Default for SharedOptions {
    fn default() -> Self {
        SharedOptions { min_count: 1, max_count: 0, threads: 0 }
    }
}

/// Distinct and shared k-mer counts of N tables, from [`shared`]. Tables
/// are referred to by their index in the input.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Shared {
    names: Vec<String>,
    k: usize,
    union: u64,
    /// n x n, symmetric; the diagonal holds each table's distinct k-mers
    counts: Vec<u64>,
}

/// The value [`Shared::write_matrix`] writes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MatrixStat {
    /// K-mers in both (the diagonal: in the table).
    Shared,
    /// |A ∩ B| / |A ∪ B|.
    Jaccard,
    /// Share of the row table's k-mers that are in the column table.
    Containment,
    /// Mash distance from the Jaccard index.
    Mash,
}

impl Shared {
    /// The tables' names, in input order.
    pub fn names(&self) -> &[String] {
        &self.names
    }

    /// The k-mer length.
    pub fn k(&self) -> usize {
        self.k
    }

    /// Number of tables.
    pub fn len(&self) -> usize {
        self.names.len()
    }

    /// Whether there are no tables.
    pub fn is_empty(&self) -> bool {
        self.names.is_empty()
    }

    /// Distinct k-mers that count for at least one table.
    pub fn union(&self) -> u64 {
        self.union
    }

    /// Distinct k-mers that count for table `i`.
    pub fn kmers(&self, i: usize) -> u64 {
        self.counts[i * self.len() + i]
    }

    /// K-mers that count for both `i` and `j` ([`kmers`](Self::kmers) if
    /// `i == j`).
    pub fn shared(&self, i: usize, j: usize) -> u64 {
        self.counts[i * self.len() + j]
    }

    /// Jaccard index |i ∩ j| / |i ∪ j| (0 if both are empty).
    pub fn jaccard(&self, i: usize, j: usize) -> f64 {
        let s = self.shared(i, j);
        let u = self.kmers(i) + self.kmers(j) - s;
        if u == 0 { 0.0 } else { s as f64 / u as f64 }
    }

    /// Share of `i`'s k-mers that `j` also holds (0 if `i` is empty).
    pub fn containment(&self, i: usize, j: usize) -> f64 {
        let a = self.kmers(i);
        if a == 0 { 0.0 } else { self.shared(i, j) as f64 / a as f64 }
    }

    /// Mash distance `-ln(2J / (1 + J)) / k` (1 when nothing is shared, as
    /// Mash reports it).
    pub fn mash_distance(&self, i: usize, j: usize) -> f64 {
        mash(self.jaccard(i, j), self.k)
    }

    /// One line per pair `i < j`: `a, b, kmers_a, kmers_b, shared, jaccard,
    /// mash`, after a header.
    pub fn write_pairs(&self, out: &mut impl Write) -> Result<()> {
        let e = |e| Error::io("output", e);
        writeln!(out, "a\tb\tkmers_a\tkmers_b\tshared\tjaccard\tmash").map_err(e)?;
        for i in 0..self.len() {
            for j in i + 1..self.len() {
                writeln!(
                    out,
                    "{}\t{}\t{}\t{}\t{}\t{:.6}\t{:.6}",
                    self.names[i],
                    self.names[j],
                    self.kmers(i),
                    self.kmers(j),
                    self.shared(i, j),
                    self.jaccard(i, j),
                    self.mash_distance(i, j)
                )
                .map_err(e)?;
            }
        }
        out.flush().map_err(e)
    }

    /// A square matrix with a header row and a name column.
    pub fn write_matrix(&self, out: &mut impl Write, stat: MatrixStat) -> Result<()> {
        let e = |e| Error::io("output", e);
        write!(out, "{}", stat_name(stat)).map_err(e)?;
        for n in &self.names {
            write!(out, "\t{n}").map_err(e)?;
        }
        writeln!(out).map_err(e)?;
        for i in 0..self.len() {
            write!(out, "{}", self.names[i]).map_err(e)?;
            for j in 0..self.len() {
                match stat {
                    MatrixStat::Shared => write!(out, "\t{}", self.shared(i, j)),
                    MatrixStat::Jaccard => write!(out, "\t{:.6}", if i == j { 1.0 } else { self.jaccard(i, j) }),
                    MatrixStat::Containment => write!(out, "\t{:.6}", self.containment(i, j)),
                    MatrixStat::Mash => write!(out, "\t{:.6}", if i == j { 0.0 } else { self.mash_distance(i, j) }),
                }
                .map_err(e)?;
            }
            writeln!(out).map_err(e)?;
        }
        out.flush().map_err(e)
    }
}

fn stat_name(s: MatrixStat) -> &'static str {
    match s {
        MatrixStat::Shared => "shared",
        MatrixStat::Jaccard => "jaccard",
        MatrixStat::Containment => "containment",
        MatrixStat::Mash => "mash",
    }
}

/// Mash distance from a Jaccard index `j` of k-mers: `-ln(2j / (1 + j)) /
/// k`, 1 for `j = 0` (as Mash reports it) and 0 for `j = 1`.
///
/// ```
/// use mmkt::shared::mash;
/// assert_eq!(mash(1.0, 21), 0.0);
/// assert_eq!(mash(0.0, 21), 1.0);
/// assert!((mash(1.0 / 3.0, 21) - 2f64.ln() / 21.0).abs() < 1e-12);
/// ```
pub fn mash(j: f64, k: usize) -> f64 {
    if j <= 0.0 {
        1.0
    } else if j >= 1.0 {
        0.0
    } else {
        -(2.0 * j / (1.0 + j)).ln() / k as f64
    }
}

/// K-mers held by more tables than this go through a map of presence
/// patterns (counted once per pattern, expanded into pairs at the end)
/// rather than one increment per pair.
const PATTERN_MIN: usize = 16;
/// Patterns kept before they are expanded and the map cleared.
const PATTERN_FLUSH: usize = 1 << 20;

/// One thread's counts.
struct Acc {
    n: usize,
    union: u64,
    /// n x n; pairs at [i * n + j], i < j; tables at [i * n + i]
    counts: Vec<u64>,
    patterns: HashMap<Box<[usize]>, u64>,
}

impl Acc {
    fn new(n: usize) -> Acc {
        Acc { n, union: 0, counts: vec![0; n * n], patterns: HashMap::new() }
    }

    /// A k-mer counted by the tables in `hit` (ascending).
    #[inline]
    fn add(&mut self, hit: &[usize]) {
        if hit.is_empty() {
            return;
        }
        self.union += 1;
        if hit.len() > PATTERN_MIN {
            if let Some(c) = self.patterns.get_mut(hit) {
                *c += 1;
            } else {
                self.patterns.insert(hit.into(), 1);
                if self.patterns.len() >= PATTERN_FLUSH {
                    self.flush();
                }
            }
            return;
        }
        self.pairs(hit, 1);
    }

    fn pairs(&mut self, hit: &[usize], c: u64) {
        let n = self.n;
        for (a, &i) in hit.iter().enumerate() {
            let row = &mut self.counts[i * n..i * n + n];
            row[i] += c;
            for &j in &hit[a + 1..] {
                row[j] += c;
            }
        }
    }

    fn flush(&mut self) {
        let pats = std::mem::take(&mut self.patterns);
        for (p, c) in pats {
            self.pairs(&p, c);
        }
    }
}

/// Counts the distinct k-mers of every table and those shared by every
/// pair, merging the tables in parallel. The output names each table by
/// its [`Table::name`]. Errors if there are no tables or they differ in k.
/// See the [module docs](self) for an example.
pub fn shared(tables: &[Table], opts: &SharedOptions) -> Result<Shared> {
    crate::util::with_threads(opts.threads, || shared_here(tables, opts))?
}

fn shared_here(tables: &[Table], opts: &SharedOptions) -> Result<Shared> {
    let n = tables.len();
    if n == 0 {
        return Err(Error::Invalid("no tables given".into()));
    }
    let k = tables[0].k();
    for t in tables {
        if t.k() != k {
            return Err(Error::Invalid(format!("Tables differ in k: {} has k = {}, {} has k = {}", tables[0].name(), k, t.name(), t.k())));
        }
    }
    let fx: Vec<&FastkTable> = tables.iter().map(|t| t.as_fastk()).collect();
    let bounds = with_code!(k, C => chunk_bounds::<C>(&fx));
    let threads = rayon::current_num_threads();
    let accs: Vec<Mutex<Acc>> = (0..threads + 1).map(|_| Mutex::new(Acc::new(n))).collect();
    let (lo, hi) = (opts.min_count.max(1), if opts.max_count == 0 { u16::MAX } else { opts.max_count });
    let all = lo <= 1 && hi == u16::MAX;
    let ranges: Vec<(&Vec<u64>, &Vec<u64>)> = bounds.iter().zip(&bounds[1..]).collect();
    ranges.par_iter().for_each(|(from, to)| {
        // each thread only ever locks its own accumulator
        let t = rayon::current_thread_index().map_or(threads, |t| t.min(threads));
        let mut acc = accs[t].lock().unwrap();
        let mut keep = Vec::with_capacity(n);
        let mut add = |counts: &[u16], hit: &[usize]| {
            if all {
                acc.add(hit);
            } else {
                keep.clear();
                keep.extend(hit.iter().copied().filter(|&i| (lo..=hi).contains(&counts[i])));
                acc.add(&keep);
            }
        };
        with_code!(k, C => merge_union::<C>(&fx, from, to, |_, counts, hit| add(counts, hit)));
    });
    let mut total = Acc::new(n);
    for a in accs {
        let mut a = a.into_inner().unwrap();
        a.flush();
        total.union += a.union;
        for (x, y) in total.counts.iter_mut().zip(&a.counts) {
            *x += y;
        }
    }
    let mut counts = total.counts;
    for i in 0..n {
        for j in i + 1..n {
            counts[j * n + i] = counts[i * n + j];
        }
    }
    Ok(Shared { names: tables.iter().map(|t| t.name().to_string()).collect(), k, union: total.union, counts })
}
