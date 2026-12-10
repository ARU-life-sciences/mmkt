//! A count matrix: the counts of a given set of k-mers in each of many
//! tables, one row per k-mer and one column per table (`mmkt matrix`).
//! There is no FastK program for this; per table it is what `Tabex TABLE
//! KMER ...` prints for each k-mer of the set.
//!
//! The set is a [`KmerList`] or the k-mers of a [`Table`]; every k-mer of
//! it gets a row, in table order, with a count of 0 in the tables that
//! lack it. The set is split into chunks done in parallel; per chunk, each
//! table is decoded over the chunk's range of k-mers when that range holds
//! few more entries than the chunk, and searched k-mer by k-mer otherwise.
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

use rayon::prelude::*;

use crate::fastk::FastkTable;
use crate::kmer::{push_bases, with_code, Code};
use crate::list::KmerList;
use crate::{Error, Kmer, Result, Table};

/// The k-mers of a count matrix's rows.
#[derive(Clone, Copy, Debug)]
pub enum KmerSet<'a> {
    /// The k-mers of a list.
    List(&'a KmerList),
    /// The k-mers of a table (whatever their counts).
    Table(&'a Table),
}

impl KmerSet<'_> {
    fn k(&self) -> usize {
        match self {
            KmerSet::List(l) => l.k(),
            KmerSet::Table(t) => t.k(),
        }
    }

    fn len(&self) -> usize {
        match self {
            KmerSet::List(l) => l.len(),
            KmerSet::Table(t) => t.len(),
        }
    }

    /// The k-mers `from..to` of the set as `C` codes, into `xs`.
    fn codes<C: Code>(&self, from: usize, to: usize, xs: &mut Vec<C>, cs: &mut Vec<u16>) {
        xs.clear();
        match self {
            KmerSet::List(l) => xs.extend(l.codes()[from..to].iter().map(|&x| C::from_u128(x))),
            KmerSet::Table(t) => {
                cs.clear();
                t.as_fastk().decode_into(from as u64, to as u64, xs, cs);
            }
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

/// K-mers of the set per chunk: a chunk's rows are 2 bytes per table.
const CHUNK: usize = 1 << 16;

/// Writes the count matrix as text: a header (`kmer`, then each table's
/// [`Table::name`]), then per k-mer of `set`, in order, the k-mer and its
/// count in each table (0 if absent), tab-separated. See the [module
/// docs](self) for an example.
pub fn count_matrix(set: KmerSet, tables: &[Table], opts: &MatrixOptions, out: &mut impl Write) -> Result<MatrixStats> {
    let k = set.k();
    let mut head = b"kmer".to_vec();
    for t in tables {
        head.push(b'\t');
        head.extend_from_slice(t.name().as_bytes());
    }
    head.push(b'\n');
    out.write_all(&head).map_err(|e| Error::io("output", e))?;
    let mut err = None;
    let st = with_code!(k, C => scan::<C, _, _>(set, tables, opts, |xs: &[C], rows: &[u16]| {
        let n = tables.len();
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
    with_code!(k, C => scan::<C, _, _>(set, tables, opts, |xs: &[C], rows: &[u16]| (xs.to_vec(), rows.to_vec()), |(xs, rows): (Vec<C>, Vec<u16>)| {
        for (i, &x) in xs.iter().enumerate() {
            f(Kmer::of_code(x, k), &rows[i * n..(i + 1) * n]);
        }
    }))
}

/// Splits the set into chunks of [`CHUNK`] k-mers, looks them up in every
/// table in parallel, `per(kmers, rows)` making something of each chunk
/// (rows: the counts, row-major, one per table), then hands those to
/// `sink` in order.
fn scan<C: Code, T: Send, P>(set: KmerSet, tables: &[Table], opts: &MatrixOptions, per: P, mut sink: impl FnMut(T)) -> Result<MatrixStats>
where
    P: Fn(&[C], &[u16]) -> T + Sync,
{
    let k = set.k();
    if let Some(t) = tables.iter().find(|t| t.k() != k) {
        return Err(Error::Invalid(format!("The k-mers have k = {k}, but table {} has k = {}", t.name(), t.k())));
    }
    let pool = crate::util::pool(opts.threads)?;
    let fx: Vec<&FastkTable> = tables.iter().map(|t| t.as_fastk()).collect();
    let n = fx.len();
    let total = set.len();
    let chunks: Vec<(usize, usize)> = (0..total.div_ceil(CHUNK)).map(|i| (i * CHUNK, ((i + 1) * CHUNK).min(total))).collect();
    let mut st = MatrixStats { kmers: total as u64, found: vec![0; n] };
    // a few chunks per thread at a time, so the output keeps up
    let batch = 4 * pool.current_num_threads();
    for group in chunks.chunks(batch) {
        let parts: Vec<(T, Vec<u64>)> = pool.install(|| {
            group
                .par_iter()
                .map(|&(from, to)| {
                    let (mut xs, mut cs) = (Vec::new(), Vec::new());
                    set.codes::<C>(from, to, &mut xs, &mut cs);
                    let mut rows = vec![0u16; xs.len() * n];
                    let mut found = vec![0u64; n];
                    let (mut ks, mut kc) = (Vec::new(), Vec::new());
                    for (j, t) in fx.iter().enumerate() {
                        found[j] = lookup(t, k, &xs, j, n, &mut rows, &mut ks, &mut kc);
                    }
                    (per(&xs, &rows), found)
                })
                .collect()
        });
        for (t, found) in parts {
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
/// k-mer, and searches it per k-mer otherwise.
#[allow(clippy::too_many_arguments)]
fn lookup<C: Code>(t: &FastkTable, k: usize, xs: &[C], col: usize, n: usize, rows: &mut [u16], ks: &mut Vec<C>, cs: &mut Vec<u16>) -> u64 {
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
    found
}
