//! K-mer enrichment between tables: for every k-mer in the union of the
//! tables (count 0 where absent),
//!
//! ```text
//! E(x) = log2((a + α) / N_A) - log2((b + α) / N_B)
//! ```
//!
//! with `a`, `b` its counts in tables A and B, `α` a pseudocount and `N_A`,
//! `N_B` normalisers (by default each table's sum of counts). The tables are
//! streamed in k-mer order and merged, never loaded whole.
//!
//! Made for separating the subgenomes of an allopolyploid (high-copy k-mers
//! that differ between homeologous chromosomes): unlike filtering each table
//! at a count floor before joining, k-mers absent or rare on one side are
//! kept, as they are the strongest markers. The floor is applied to the
//! larger count ([`EnrichOptions::min_max`]). There is no FastK program for
//! this; the commands are `mmkt enrich pair` ([`enrich_pair`]) and `mmkt
//! enrich matrix` ([`enrich_matrix`]).
//!
//! Example: a 100 bp segment `rx` is in four copies in A and one in B, over
//! a shared single-copy background `bg` of 1 kb.
//!
//! ```
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-enrichmod", std::process::id()));
//! # std::fs::create_dir_all(&dir)?;
//! use mmkt::enrich::{enrich_pair, EnrichOptions};
//! use mmkt::{Counter, Table, TableOptions};
//!
//! let mut x = 5u64;
//! let mut random = |n: usize| -> Vec<u8> {
//!     (0..n)
//!         .map(|_| {
//!             x ^= x << 13;
//!             x ^= x >> 7;
//!             x ^= x << 17;
//!             b"ACGT"[(x >> 32) as usize % 4]
//!         })
//!         .collect()
//! };
//! let (rx, bg) = (random(100), random(1000)); // 80 and 980 21-mers
//! let opts = TableOptions::default();
//! Counter::new(21)?.threads(2).count_seqs([&rx, &rx, &rx, &rx, &bg])?.write_table(dir.join("a"), &opts)?;
//! Counter::new(21)?.threads(2).count_seqs([&rx, &bg])?.write_table(dir.join("b"), &opts)?;
//! let (a, b) = (Table::open(dir.join("a"))?, Table::open(dir.join("b"))?);
//!
//! // the normalisers by default: the sums of the counts
//! assert_eq!((a.instances(), b.instances()), (4 * 80 + 980, 80 + 980));
//!
//! let mut out = Vec::new();
//! let opts = EnrichOptions { threads: 2, ..Default::default() }; // |E| >= 1
//! let st = enrich_pair(&a, &b, &opts, &mut out)?;
//! assert_eq!((st.union, st.kept, st.saturated), (1060, 80, 0)); // X's k-mers only
//!
//! let text = String::from_utf8(out)?;
//! let first: Vec<&str> = text.lines().nth(1).unwrap().split('\t').collect();
//! let e = (5.0f64 / 1300.0).log2() - (2.0f64 / 1060.0).log2(); // (4 + 1) / N_A vs (1 + 1) / N_B
//! assert_eq!(first[1..], ["4", "1", format!("{e:.6}").as_str(), "."]);
//! assert!(text.starts_with("kmer\tcount_A\tcount_B\tE\tsaturated\n"));
//! # std::fs::remove_dir_all(&dir)?;
//! # Ok(()) }
//! ```
//!
//! On real tables, with a floor on the larger count. Here `kmers/chr12` and
//! `kmers/chr19` are the tables of two homeologous chromosomes of an
//! allopolyploid, each made by `mmkt count -k 21 -t` from one chromosome's
//! FASTA:
//!
//! ```no_run
//! # fn main() -> mmkt::Result<()> {
//! use mmkt::enrich::{enrich_pair, EnrichOptions};
//! use mmkt::Table;
//! let a = Table::open("kmers/chr12")?;
//! let b = Table::open("kmers/chr19")?;
//! // normalised by chromosome length (bp) rather than k-mer total
//! let opts = EnrichOptions { min_max: 100, norms: vec![61.2e6, 58.9e6], ..Default::default() };
//! let stats = enrich_pair(&a, &b, &opts, &mut std::io::stdout().lock())?;
//! eprintln!("{} of {} k-mers kept", stats.kept, stats.union);
//! # Ok(()) }
//! ```
//!
//! Counts in FastK tables stop at 32767 ([`MAX_COUNT`]); k-mers at that
//! count are flagged in the output and counted in [`EnrichStats::saturated`],
//! as their ratios are bounds rather than values.

use std::io::Write;

use rayon::prelude::*;

use crate::fastk::FastkTable;
use crate::union::{chunk_bounds, merge_union};
use crate::hist::MAX_COUNT;
use crate::kmer::{push_bases, with_code, Code};
use crate::{Error, Result, Table};

/// Filters and constants of an enrichment run. The default keeps every
/// k-mer at least two-fold enriched (`|E| >= 1`), with pseudocount 1 and
/// no count floor.
#[derive(Clone, Debug)]
pub struct EnrichOptions {
    /// α, added to every count (default 1).
    pub pseudocount: f64,
    /// Keep a k-mer only if its largest count (over the pair, or over all
    /// tables in a matrix) is at least this (0 = no floor).
    pub min_max: u16,
    /// Keep a k-mer only if `a + b` is at least this (per pair; 0 = off).
    pub min_sum: u32,
    /// Keep a k-mer only if `|E| >=` this (default 1: two-fold).
    pub min_abs_log2: f64,
    /// Matrix: require `|E| >= min_abs_log2` (and `min_sum`) in every pair
    /// rather than in at least one.
    pub require_all_pairs: bool,
    /// The normalisers `N`, one per table in the order given (for a pair:
    /// A, B); empty (the default) = every table's sum of counts
    /// ([`Table::instances`]), and a 0 = that table's sum.
    pub norms: Vec<f64>,
    /// Threads (0 = all available, [`default_threads`](crate::default_threads)).
    pub threads: usize,
}

impl Default for EnrichOptions {
    fn default() -> Self {
        EnrichOptions {
            pseudocount: 1.0,
            min_max: 0,
            min_sum: 0,
            min_abs_log2: 1.0,
            require_all_pairs: false,
            norms: Vec::new(),
            threads: 0,
        }
    }
}

/// A table with its normaliser.
struct Source<'a> {
    name: &'a str,
    table: &'a Table,
    norm: f64,
}

/// The tables with their normalisers (`opts.norms`, else their totals).
fn sources<'a>(tables: &[&'a Table], opts: &EnrichOptions, pool: &rayon::ThreadPool) -> Result<Vec<Source<'a>>> {
    if !opts.norms.is_empty() && opts.norms.len() != tables.len() {
        return Err(Error::Invalid(format!("{} normalisers given for {} tables", opts.norms.len(), tables.len())));
    }
    tables
        .iter()
        .enumerate()
        .map(|(i, &table)| {
            let given = opts.norms.get(i).copied().unwrap_or(0.0);
            let norm = if given == 0.0 { pool.install(|| table.instances()) as f64 } else { given };
            if !(norm > 0.0 && norm.is_finite()) {
                return Err(Error::Invalid(format!("Normaliser of {} must be a positive number, not {norm}", table.name())));
            }
            Ok(Source { name: table.name(), table, norm })
        })
        .collect()
}

/// What an enrichment run saw.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct EnrichStats {
    /// Distinct k-mers in the union of the tables.
    pub union: u64,
    /// K-mers written.
    pub kept: u64,
    /// K-mers written with a count at the cap (32767) in some table.
    pub saturated: u64,
}

/// Pairwise mode: writes `kmer, count_A, count_B, E, saturated` (a header,
/// then one line per kept k-mer of the union of `a` and `b`, in k-mer
/// order). `saturated` is `.`, `A`, `B` or `AB`: the tables where the count
/// is at the cap. See the [module docs](self) for an example.
pub fn enrich_pair(a: &Table, b: &Table, opts: &EnrichOptions, out: &mut impl Write) -> Result<EnrichStats> {
    let pool = crate::util::pool(opts.threads)?;
    let k = check_tables(&[a, b])?;
    let srcs = sources(&[a, b], opts, &pool)?;
    let lt = log_tables(&srcs, opts.pseudocount);
    out.write_all(b"kmer\tcount_A\tcount_B\tE\tsaturated\n").map_err(|e| Error::io("output", e))?;
    union_scan(&srcs, k, &pool, out, |x, c, buf, st| {
        let (ca, cb) = (c[0], c[1]);
        let max = ca.max(cb);
        if max < opts.min_max || (ca as u32 + cb as u32) < opts.min_sum {
            return;
        }
        let e = lt[0][ca as usize] - lt[1][cb as usize];
        if e.abs() < opts.min_abs_log2 {
            return;
        }
        st.kept += 1;
        let sat = match (ca == MAX_COUNT, cb == MAX_COUNT) {
            (false, false) => ".",
            (true, false) => "A",
            (false, true) => "B",
            (true, true) => "AB",
        };
        if sat != "." {
            st.saturated += 1;
        }
        push_kmer(buf, x, k);
        let _ = writeln!(buf, "\t{ca}\t{cb}\t{e:.6}\t{sat}");
    })
}

/// Matrix mode: for `tables` and `groups` of homeologs (indices into
/// `tables`; every pair within a group is compared), keeps a k-mer if
/// its largest count over all tables is at least `min_max`, and `|E| >=
/// min_abs_log2` (with `a + b >= min_sum`) in at least one pair, or in every
/// pair with `require_all_pairs`. Writes `kmer`, then `log2((count + α) /
/// N)` per table (headed by its [`Table::name`]), then `saturated` (the
/// names of the tables where the count is at the cap, comma-separated, or
/// `.`).
///
/// ```
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
/// # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-enrichmatrix", std::process::id()));
/// # std::fs::create_dir_all(&dir)?;
/// use mmkt::enrich::{enrich_matrix, EnrichOptions};
/// use mmkt::{Counter, Table, TableOptions};
///
/// // a: aaaaa 6, acgta 3, cgtac 3 (N = 12); b: aaaaa 1, acgta 3, cgtac 3 (N = 7);
/// // c: acgta 3, cgtac 3, ccccc 2 (N = 8)
/// let data = [("a", ["AAAAAAAAAA", "ACGTACGTAC"]), ("b", ["AAAAA", "ACGTACGTAC"]), ("c", ["ACGTACGTAC", "CCCCCC"])];
/// let mut tables = Vec::new();
/// for (name, seqs) in data {
///     Counter::new(5)?.threads(2).count_seqs(seqs)?.write_table(dir.join(name), &TableOptions::default())?;
///     tables.push(Table::open(dir.join(name))?); // named a, b, c after the files
/// }
/// let groups = [vec![0, 1, 2]]; // one group: pairs a-b, a-c, b-c
///
/// // two-fold in at least one pair: aaaaa (a vs b) and ccccc (c vs a)
/// let mut out = Vec::new();
/// let st = enrich_matrix(&tables, &groups, &EnrichOptions::default(), &mut out)?;
/// assert_eq!((st.union, st.kept), (4, 2));
/// let text = String::from_utf8(out)?;
/// let l2 = |x: f64| format!("{:.6}", x.log2());
/// assert_eq!(text.lines().next(), Some("kmer\ta\tb\tc\tsaturated"));
/// assert_eq!(text.lines().nth(1), Some(format!("aaaaa\t{}\t{}\t{}\t.", l2(7.0 / 12.0), l2(2.0 / 7.0), l2(1.0 / 8.0)).as_str()));
///
/// // two-fold in every pair: aaaaa only
/// let all = EnrichOptions { require_all_pairs: true, ..Default::default() };
/// let st = enrich_matrix(&tables, &groups, &all, &mut Vec::new())?;
/// assert_eq!(st.kept, 1);
/// # std::fs::remove_dir_all(&dir)?;
/// # Ok(()) }
/// ```
pub fn enrich_matrix(tables: &[Table], groups: &[Vec<usize>], opts: &EnrichOptions, out: &mut impl Write) -> Result<EnrichStats> {
    let pool = crate::util::pool(opts.threads)?;
    let refs: Vec<&Table> = tables.iter().collect();
    let k = check_tables(&refs)?;
    let srcs = sources(&refs, opts, &pool)?;
    let mut pairs = Vec::new();
    for g in groups {
        if g.len() < 2 {
            return Err(Error::Invalid("A group of homeologs needs at least two tables".into()));
        }
        if let Some(&i) = g.iter().find(|&&i| i >= srcs.len()) {
            return Err(Error::Invalid(format!("Group refers to table {i}, but there are {}", srcs.len())));
        }
        for (x, &i) in g.iter().enumerate() {
            for &j in &g[x + 1..] {
                if i == j {
                    return Err(Error::Invalid(format!("Table {} is paired with itself", srcs[i].name)));
                }
                pairs.push((i, j));
            }
        }
    }
    if pairs.is_empty() {
        return Err(Error::Invalid("No pairs of tables to compare".into()));
    }
    let lt = log_tables(&srcs, opts.pseudocount);
    let mut head = b"kmer".to_vec();
    for s in &srcs {
        head.push(b'\t');
        head.extend_from_slice(s.name.as_bytes());
    }
    head.extend_from_slice(b"\tsaturated\n");
    out.write_all(&head).map_err(|e| Error::io("output", e))?;
    union_scan(&srcs, k, &pool, out, |x, c, buf, st| {
        let max = c.iter().copied().max().unwrap_or(0);
        if max < opts.min_max {
            return;
        }
        let pass = |&(i, j): &(usize, usize)| {
            (c[i] as u32 + c[j] as u32) >= opts.min_sum && (lt[i][c[i] as usize] - lt[j][c[j] as usize]).abs() >= opts.min_abs_log2
        };
        let keep = if opts.require_all_pairs { pairs.iter().all(pass) } else { pairs.iter().any(pass) };
        if !keep {
            return;
        }
        st.kept += 1;
        push_kmer(buf, x, k);
        for (i, &n) in c.iter().enumerate() {
            let _ = write!(buf, "\t{:.6}", lt[i][n as usize]);
        }
        buf.push(b'\t');
        let mut any = false;
        for (i, &n) in c.iter().enumerate() {
            if n == MAX_COUNT {
                if any {
                    buf.push(b',');
                }
                buf.extend_from_slice(srcs[i].name.as_bytes());
                any = true;
            }
        }
        if any {
            st.saturated += 1;
        } else {
            buf.push(b'.');
        }
        buf.push(b'\n');
    })
}

/// `lt[i][c] = log2((c + α) / N_i)` for every count c.
fn log_tables(srcs: &[Source], alpha: f64) -> Vec<Vec<f64>> {
    srcs.iter().map(|s| (0..=MAX_COUNT).map(|c| ((c as f64 + alpha) / s.norm).log2()).collect()).collect()
}

/// The common k; errors if there are no tables or they differ in k.
fn check_tables(tables: &[&Table]) -> Result<usize> {
    let Some(first) = tables.first() else {
        return Err(Error::Invalid("no tables given".into()));
    };
    let k = first.k();
    for t in tables {
        if t.k() != k {
            return Err(Error::Invalid(format!(
                "Tables differ in k: {} has k = {}, {} has k = {}",
                first.name(),
                k,
                t.name(),
                t.k()
            )));
        }
    }
    Ok(k)
}

fn push_kmer(buf: &mut Vec<u8>, x: u128, k: usize) {
    push_bases(buf, x, k);
}

/// Calls `f(kmer, counts, out, stats)` for every k-mer of the union of the
/// tables (its code as a `u128`), in order (counts per table, 0 where
/// absent), in parallel over ranges of k-mers; writes what `f` appends to
/// `out` in k-mer order. Errors if a table holds a k-mer that is not
/// canonical.
fn union_scan<F>(srcs: &[Source], k: usize, pool: &rayon::ThreadPool, out: &mut impl Write, f: F) -> Result<EnrichStats>
where
    F: Fn(u128, &[u16], &mut Vec<u8>, &mut EnrichStats) + Sync,
{
    with_code!(k, C => union_scan_as::<C, F>(srcs, k, pool, out, f))
}

/// [`union_scan`], the tables decoded as `C` codes.
fn union_scan_as<C: Code, F>(srcs: &[Source], k: usize, pool: &rayon::ThreadPool, out: &mut impl Write, f: F) -> Result<EnrichStats>
where
    F: Fn(u128, &[u16], &mut Vec<u8>, &mut EnrichStats) + Sync,
{
    let fx: Vec<&FastkTable> = srcs.iter().map(|s| s.table.as_fastk()).collect();
    let n = fx.len();
    let bounds = pool.install(|| chunk_bounds::<C>(&fx));

    let mut stats = EnrichStats::default();
    let batch = 4 * pool.current_num_threads();
    let ranges: Vec<(&Vec<u64>, &Vec<u64>)> = bounds.iter().zip(&bounds[1..]).collect();
    for group in ranges.chunks(batch) {
        let parts: Vec<(Vec<u8>, EnrichStats)> = pool.install(|| {
            group
            .par_iter()
            .map(|(from, to)| {
                let mut buf = Vec::new();
                let mut st = EnrichStats::default();
                let mut bad = None;
                merge_union::<C>(&fx, from, to, |x, c, _| {
                    st.union += 1;
                    if x.revcomp(k) < x {
                        bad.get_or_insert(x);
                    }
                    f(x.to_u128(), c, &mut buf, &mut st);
                });
                if let Some(x) = bad {
                    let i = (0..n).find(|&i| fx[i].get(x).is_some()).unwrap_or(0);
                    let mut s = Vec::new();
                    push_bases(&mut s, x, k);
                    return Err(Error::Invalid(format!(
                        "Table {} holds {}, which is not canonical: only canonical tables (as FastK writes) can be compared",
                        srcs[i].name,
                        String::from_utf8_lossy(&s)
                    )));
                }
                Ok((buf, st))
            })
            .collect::<Result<_>>()
        })?;
        for (buf, st) in parts {
            out.write_all(&buf).map_err(|e| Error::io("output", e))?;
            stats.union += st.union;
            stats.kept += st.kept;
            stats.saturated += st.saturated;
        }
    }
    out.flush().map_err(|e| Error::io("output", e))?;
    Ok(stats)
}

