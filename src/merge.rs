//! Merging the k-mer tables of separate runs, as FastK's Fastmerge (`mmkt
//! merge`): each k-mer's counts are added (and clipped at 32767), giving
//! the table and histogram that counting all the data at once would.
//!
//! Use it to count a large data set in pieces (per sequencing lane, per
//! batch of files) and combine the results, or to add one run to an
//! existing table. Each source is a [`Table`] (`PREFIX.ktab`); for the
//! histogram, the `PREFIX.hist` next to each is read too, for the instances
//! of k-mers it clipped at 32767.
//!
//! ```
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-mergemod", std::process::id()));
//! # std::fs::create_dir_all(&dir)?;
//! use mmkt::merge::{merge, MergeOptions};
//! use mmkt::{Counter, Histogram, Table, TableOptions};
//!
//! // 150 bp reads every 50 bases along a random 3 kb genome: two lanes
//! let mut x = 7u64;
//! let genome: Vec<u8> = (0..3000)
//!     .map(|_| {
//!         x ^= x << 13;
//!         x ^= x >> 7;
//!         x ^= x << 17;
//!         b"ACGT"[(x >> 32) as usize % 4]
//!     })
//!     .collect();
//! let reads: Vec<&[u8]> = (0..58).map(|i| &genome[50 * i..50 * i + 150]).collect();
//! let lane1: Vec<&[u8]> = reads.iter().step_by(2).copied().collect();
//! let lane2: Vec<&[u8]> = reads.iter().skip(1).step_by(2).copied().collect();
//!
//! for (name, lane) in [("lane1", &lane1), ("lane2", &lane2)] {
//!     let c = Counter::new(21)?.threads(2).count_seqs(lane)?;
//!     c.write_hist(dir.join(name))?;
//!     c.write_table(dir.join(name), &TableOptions::default())?;
//! }
//! let lanes = [Table::open(dir.join("lane1"))?, Table::open(dir.join("lane2"))?];
//! let opts = MergeOptions { threads: 2, ..Default::default() };
//! let m = merge(dir.join("all"), &lanes, &opts)?;
//!
//! // the same as counting both lanes together
//! let both = Counter::new(21)?.threads(2).count_seqs(&reads)?;
//! assert_eq!(m.kmers, both.len() as u64);
//! assert_eq!(m.histogram.as_ref(), Some(both.histogram()));
//! assert_eq!(&Histogram::open(dir.join("all"))?, both.histogram());
//! assert!(Table::open(dir.join("all"))?.iter().eq(both.iter()));
//! # std::fs::remove_dir_all(&dir)?;
//! # Ok(()) }
//! ```
//!
//! The output is laid out as Fastmerge's (`threads * parts_per_thread`
//! table parts cut
//! at the same k-mers), with deliberate differences where Fastmerge is
//! wrong:
//! - Fastmerge starts every table at the first index prefix of the largest
//!   one, so k-mers that sort before it and occur only in other tables are
//!   lost; mmkt keeps them.
//! - Fastmerge writes duplicated or out-of-order k-mers when merging two or
//!   three sources; mmkt merges any number correctly.
//! - A merged k-mer whose summed count is exactly 32767 is clipped as FastK's
//!   counter does (`>= 32767`), so its instances are added to the
//!   histogram's count of clipped instances; Fastmerge (`> 32767`) leaves
//!   them out.
//! - Every part file is written even when a thread has fewer k-mers than
//!   parts (Fastmerge then leaves some missing).

use std::fs::File;
use std::os::unix::fs::FileExt;
use std::path::{Path, PathBuf};

use rayon::prelude::*;

use crate::error::IoContext;
use crate::fastk::ktab::{kmer_bytes, Stream};
use crate::kmer::{with_code, Code};
use crate::fastk::{begin_output, check_not_input, check_output_dir, fastk_path, ktab_paths, remove_stale_parts, write_atomic, FastkTable};
use crate::hist::{Histogram, MAX_COUNT};
use crate::{Error, Result, Table};

/// What [`merge`] writes and how. The default writes both the table and
/// the histogram, on 4 threads (`Fastmerge -ht`).
///
/// | Fastmerge | `MergeOptions` |
/// |---|---|
/// | `-t` | `{ table: true, histogram: false, .. }` |
/// | `-h` | `{ table: false, histogram: true, .. }` |
/// | `-T8 -#2` | `{ threads: 8, parts_per_thread: 2, .. }` (16 parts) |
/// | `-S2of4` | `{ slice: (2, 4), .. }` |
#[derive(Clone, Debug)]
pub struct MergeOptions {
    /// Write the merged table, `<target>.ktab` (Fastmerge `-t`).
    pub table: bool,
    /// Write the merged histogram, `<target>.hist` (Fastmerge `-h`).
    pub histogram: bool,
    /// Threads (0 = all available, [`default_threads`](crate::default_threads);
    /// Fastmerge `-T`). Each thread merges one range of k-mers and writes
    /// it as `parts_per_thread` part files. Default 4, Fastmerge's.
    pub threads: usize,
    /// Table part files per thread (Fastmerge `-#`). Default 1.
    pub parts_per_thread: usize,
    /// Merge only slice `n` of `d` of the k-mers, `(n, d)` with `1 <= n <=
    /// d` (Fastmerge `-S<n>of<d>`); `(1, 1)` is everything.
    pub slice: (usize, usize),
}

impl Default for MergeOptions {
    fn default() -> Self {
        MergeOptions { table: true, histogram: true, threads: 4, parts_per_thread: 1, slice: (1, 1) }
    }
}

/// The result of [`merge`].
#[derive(Clone, Debug)]
pub struct Merged {
    /// The k-mer length.
    pub k: usize,
    /// Distinct k-mers in the merge (of the slice).
    pub kmers: u64,
    /// The merged histogram, if asked for.
    pub histogram: Option<Histogram>,
    /// False when no source had a `.hist`: the histogram's count of
    /// instances of clipped k-mers (count 32767) then lacks those clipped
    /// in the sources (Fastmerge warns "overflow count low").
    pub overflow_exact: bool,
}

/// Merges the tables `sources` into `target`, writing `<target>.ktab` with
/// its parts and/or `<target>.hist` as `opts` says. For the histogram, the
/// `.hist` next to each source is read for the instances of k-mers it
/// clipped: all must have one, or none. Existing outputs are replaced.
/// The sources' side files of true counts past the cap
/// ([`over`](crate::over)) are not carried over: the merged table has none.
pub fn merge(target: impl AsRef<Path>, sources: &[Table], opts: &MergeOptions) -> Result<Merged> {
    let threads = crate::util::threads_or_default(opts.threads);
    let target = target.as_ref();
    // k-mers decoded as codes of the first table's k (checked to be every
    // table's below)
    let k = sources.first().map_or(0, |t| t.k());
    crate::util::with_threads(threads, || with_code!(k, C => merge_here::<C>(target, sources, opts, threads)))?
}

fn merge_here<C: Code>(target: &Path, tabs: &[Table], opts: &MergeOptions, threads: usize) -> Result<Merged> {
    let roots: Vec<PathBuf> = tabs.iter().map(|t| strip_ext(t.as_fastk().path())).collect();
    if !opts.table && !opts.histogram {
        return Err(Error::Invalid("At least one of -h or -t must be set".into()));
    }
    if roots.is_empty() {
        return Err(Error::Invalid("No tables to merge".into()));
    }
    let (sn, sd) = opts.slice;
    if sd < 1 {
        return Err(Error::Invalid(format!("Fraction denominator {sd} is not positive")));
    }
    if sn < 1 || sn > sd {
        return Err(Error::Invalid(format!("Fraction numerator {sn} is out of range")));
    }
    let fx: Vec<&FastkTable> = tabs.iter().map(|t| t.as_fastk()).collect();
    let k = fx[0].k();
    if fx.iter().any(|t| t.k() != k) {
        return Err(Error::Invalid("K-mer tables do not involve the same K".into()));
    }

    // instances of the k-mers each source clipped, from its histogram
    let mut overflow_exact = false;
    let mut clipped_in = 0u64;
    if opts.histogram {
        let have: Vec<bool> = roots.iter().map(|r| fastk_path(r, "hist").exists()).collect();
        if have.iter().any(|&h| h) {
            if let Some(i) = have.iter().position(|&h| !h) {
                return Err(Error::Invalid(format!("Cannot open histogram {}", fastk_path(&roots[i], "hist").display())));
            }
            for r in &roots {
                let mut h = Histogram::open(r)?;
                if h.high() != MAX_COUNT as u32 {
                    return Err(Error::Invalid(format!(
                        "Histogram {} stops at {}, not {MAX_COUNT}",
                        fastk_path(r, "hist").display(),
                        h.high()
                    )));
                }
                h.set_unique(false);
                clipped_in += h.get(MAX_COUNT as u32).max(0) as u64;
            }
            overflow_exact = true;
        }
    }

    // outputs: directories checked and old stubs removed before any work
    let per = opts.parts_per_thread.max(1);
    let nparts = threads * per;
    if opts.histogram {
        check_output_dir(&fastk_path(target, "hist"))?;
    }
    let paths = if opts.table {
        check_not_input(&fastk_path(target, "ktab"), &fx)?;
        begin_output(&fastk_path(target, "ktab"))?;
        remove_stale_parts(target, "ktab", nparts);
        ktab_paths(target, nparts).1
    } else {
        Vec::new()
    };

    // Layout as Fastmerge: index bytes from the total of the sources, and
    // thread ranges at quantiles of the largest table (the first of the
    // largest), rounded down to an output prefix.
    let n = fx.len();
    let pivot = (0..n).fold(0, |p, a| if fx[a].len() > fx[p].len() { a } else { p });
    let tels: u64 = fx.iter().map(|t| t.len()).sum();
    let kbyte = kmer_bytes(k);
    let ibyte = (if tels >= 0x800_0000 {
        3
    } else if tels >= 0x8_0000 {
        2
    } else {
        1
    })
    .min(kbyte);
    let hbyte = kbyte - ibyte;
    let pad = 8 * kbyte as u32 - 2 * k as u32;
    let prefix_of = move |x: C| ((x << pad) >> (8 * hbyte as u32)).index();
    let plen = fx[pivot].len();
    let ranges: Vec<Vec<u64>> = (0..=threads)
        .map(|t| {
            let p = (plen as u128 * ((sn - 1) * threads + t) as u128 / (threads * sd) as u128) as u64;
            if p >= plen {
                fx.iter().map(|tab| tab.len()).collect()
            } else if p == 0 {
                vec![0; n]
            } else {
                let x = fx[pivot].entry::<C>(p).0;
                let boundary = (C::from_u64(prefix_of(x) as u64) << (8 * hbyte as u32)) >> pad;
                fx.iter().map(|tab| tab.lower_bound(boundary)).collect()
            }
        })
        .collect();

    let outs: Vec<ThreadOut> = (0..threads)
        .into_par_iter()
        .with_max_len(1)
        .map(|t| {
            let (from, to) = (&ranges[t], &ranges[t + 1]);
            let mut out = ThreadOut { hist: vec![0u64; MAX_COUNT as usize + 1], clipped: 0, runs: Vec::new(), entries: 0 };
            let mut part = None;
            let (mut npr, mut pend) = (1usize, 0u64);
            let (bidx, eidx) = (from[pivot], to[pivot]);
            let part_end = |npr: usize| bidx + (eidx - bidx) * npr as u64 / per as u64;
            if opts.table {
                part = Some(PartWriter::create(&paths[t * per], k)?);
                pend = part_end(1);
            }
            merge_range(&fx, from, to, pivot, |x, sum, small, piv| {
                out.entries += 1;
                if sum >= MAX_COUNT as u64 {
                    out.hist[MAX_COUNT as usize] += 1;
                    out.clipped += small;
                } else {
                    out.hist[sum as usize] += 1;
                }
                if let Some(w) = part.as_mut() {
                    let pre = prefix_of(x);
                    match out.runs.last_mut() {
                        Some((p, c)) if *p == pre => *c += 1,
                        _ => out.runs.push((pre, 1)),
                    }
                    let mut be = [0u8; 16];
                    // SAFETY: be holds 16 bytes, at least C::BYTES
                    unsafe { (x << pad).store_be(be.as_mut_ptr()) };
                    w.push(&be[C::BYTES - hbyte..C::BYTES], sum.min(MAX_COUNT as u64) as u16)?;
                    // a new part once the largest table's cursor passes
                    // the part's share of it (as Fastmerge)
                    if piv >= pend && npr < per {
                        part.take().unwrap().finish()?;
                        npr += 1;
                        pend = part_end(npr);
                        part = Some(PartWriter::create(&paths[t * per + npr - 1], k)?);
                    }
                }
                Ok(())
            })?;
            if let Some(w) = part {
                w.finish()?;
                for q in npr + 1..=per {
                    PartWriter::create(&paths[t * per + q - 1], k)?.finish()?;
                }
            }
            Ok(out)
        })
        .collect::<Result<_>>()?;

    let kmers = outs.iter().map(|o| o.entries).sum();
    if opts.table {
        let mut index = vec![0u64; 1 << (8 * ibyte)];
        for o in &outs {
            for &(p, c) in &o.runs {
                index[p] += c;
            }
        }
        let minval = fx.iter().map(|t| t.min_count()).min().unwrap_or(0) as i32;
        let mut s = Vec::with_capacity(16 + 8 * index.len());
        for v in [k as i32, nparts as i32, minval, ibyte as i32] {
            s.extend_from_slice(&v.to_le_bytes());
        }
        let mut acc = 0u64;
        for v in &index {
            acc += v;
            s.extend_from_slice(&(acc as i64).to_le_bytes());
        }
        write_atomic(&fastk_path(target, "ktab"), &s)?;
    }
    let histogram = if opts.histogram {
        let mut unique = vec![0u64; MAX_COUNT as usize + 1];
        let mut clipped = clipped_in;
        for o in &outs {
            unique.iter_mut().zip(&o.hist).for_each(|(a, b)| *a += b);
            clipped += o.clipped;
        }
        let h = Histogram::from_unique(k, &unique, clipped);
        h.write(target)?;
        Some(h)
    } else {
        None
    };
    Ok(Merged { k, kmers, histogram, overflow_exact })
}

/// `x.ktab` or `x.hist` -> `x`.
fn strip_ext(p: &Path) -> PathBuf {
    let s = p.to_string_lossy();
    for e in [".ktab", ".hist"] {
        if s.len() > e.len() && s.ends_with(e) {
            return PathBuf::from(&s[..s.len() - e.len()]);
        }
    }
    p.to_path_buf()
}

/// One thread's results.
struct ThreadOut {
    /// distinct merged k-mers by (clipped) count
    hist: Vec<u64>,
    /// instances, summed in this merge, of k-mers clipped by it
    clipped: u64,
    /// (output prefix, entries) in order
    runs: Vec<(usize, u64)>,
    entries: u64,
}

/// A table part being written: header `k : i32, n : i64`, then entries.
struct PartWriter {
    file: File,
    path: PathBuf,
    buf: Vec<u8>,
    nels: i64,
}

impl PartWriter {
    fn create(path: &Path, k: usize) -> Result<PartWriter> {
        let file = File::create(path).at(path)?;
        let mut buf = Vec::with_capacity(1 << 20);
        buf.extend_from_slice(&(k as i32).to_le_bytes());
        buf.extend_from_slice(&0i64.to_le_bytes());
        Ok(PartWriter { file, path: path.to_path_buf(), buf, nels: 0 })
    }

    #[inline]
    fn push(&mut self, suffix: &[u8], count: u16) -> Result<()> {
        self.buf.extend_from_slice(suffix);
        self.buf.extend_from_slice(&count.to_le_bytes());
        self.nels += 1;
        if self.buf.len() >= 1 << 20 {
            use std::io::Write;
            self.file.write_all(&self.buf).at(&self.path)?;
            self.buf.clear();
        }
        Ok(())
    }

    fn finish(mut self) -> Result<()> {
        use std::io::Write;
        self.file.write_all(&self.buf).at(&self.path)?;
        self.file.write_all_at(&self.nels.to_le_bytes(), 4).at(&self.path)
    }
}

/// Merges entries `from[i]..to[i]` of every table in k-mer order, calling
/// `out(kmer, summed count, sum of the counts below 32767, index of the
/// pivot table's first entry >= kmer)` for each distinct k-mer.
fn merge_range<C: Code>(
    tabs: &[&FastkTable],
    from: &[u64],
    to: &[u64],
    pivot: usize,
    mut out: impl FnMut(C, u64, u64, u64) -> Result<()>,
) -> Result<()> {
    let mut cur: Vec<Stream<C>> = (0..tabs.len()).map(|i| Stream::new(tabs[i], from[i], to[i])).collect();
    let small = |c: u16| if c < MAX_COUNT { c as u64 } else { 0 };
    if cur.len() == 2 {
        // two tables: a plain two-way merge
        let (a, b) = cur.split_at_mut(1);
        let (a, b) = (&mut a[0], &mut b[0]);
        while a.live() && b.live() {
            let piv = if pivot == 0 { a.idx } else { b.idx };
            let ((x, c), (y, d)) = (a.head(), b.head());
            if x < y {
                out(x, c as u64, small(c), piv)?;
                a.advance();
            } else if y < x {
                out(y, d as u64, small(d), piv)?;
                b.advance();
            } else {
                out(x, c as u64 + d as u64, small(c) + small(d), piv)?;
                a.advance();
                b.advance();
            }
        }
    }
    loop {
        let mut best = None;
        for c in &cur {
            if c.live() {
                let x = c.head().0;
                if best.is_none_or(|b| x < b) {
                    best = Some(x);
                }
            }
        }
        let Some(x) = best else { return Ok(()) };
        let piv = cur[pivot].idx;
        let (mut sum, mut low) = (0u64, 0u64);
        for c in cur.iter_mut() {
            if c.live() && c.head().0 == x {
                let n = c.head().1;
                sum += n as u64;
                low += small(n);
                c.advance();
            }
        }
        out(x, sum, low, piv)?;
    }
}
