//! K-mer counts of sequences, summed over windows, against one or more
//! tables, without writing profiles (`mmkt windows`).
//!
//! For each window of each sequence, the output has one line:
//!
//! | Column | Value |
//! |---|---|
//! | `#seq` | the sequence's name (a FASTA/FASTQ record's ID) |
//! | `start`, `end` | the window, as k-mer start positions, 0-based, half-open |
//! | `kmers` | positions in the window whose k-mer is made of a/c/g/t only |
//! | one column per table | positions whose k-mer's count in that table is in `min_count..=max_count` (with [`WindowOptions::sum`]: the sum of those counts) |
//!
//! This is what `FastK -p:TABLE`, then `Profex -z`, then summing the runs
//! over windows gives, in one pass and for several tables at once.
//!
//! The window `start..end` holds the k-mers starting at `start..end`,
//! which cover the bases `start..end + k - 1`. A sequence of length L has
//! `L - k + 1` positions; windows start at `0, step, 2 step, ...` while the
//! start is below that, and the last ones are cut short at the end of the
//! sequence (drop them with [`WindowOptions::min_len`]).
//!
//! Example: a sequence with a 200 bp repeat in two copies, against a table
//! of its own k-mers. Inside the repeats the k-mers have count 2, so
//! `max_count: 1` counts only single-copy k-mers.
//!
//! ```
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-windowsmod", std::process::id()));
//! # std::fs::create_dir_all(&dir)?;
//! use mmkt::windows::{windows_seqs, WindowOptions};
//! use mmkt::{Counter, Table, TableOptions};
//!
//! let mut x = 11u64;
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
//! // 1000 random, repeat (bases 1000..1200), 1000 random, repeat (2200..2400), 600 random
//! let rep = random(200);
//! let chr: Vec<u8> = [random(1000), rep.clone(), random(1000), rep, random(600)].concat();
//! Counter::new(21)?.threads(2).count_seqs([&chr])?.write_table(dir.join("chr"), &TableOptions::default())?;
//! let table = Table::open(dir.join("chr"))?; // named "chr", after its file
//!
//! // 3000 bases, 2980 positions: windows 0..1000, 1000..2000, 2000..2980
//! let mut out = Vec::new();
//! let unique = WindowOptions { window: 1000, max_count: 1, threads: 2, ..Default::default() };
//! windows_seqs([("chr", &chr)], &[table.clone().with_name("single")], &unique, &mut out)?;
//! assert_eq!(
//!     String::from_utf8(out)?,
//!     "#seq\tstart\tend\tkmers\tsingle\n\
//!      chr\t0\t1000\t1000\t1000\n\
//!      chr\t1000\t2000\t1000\t820\n\
//!      chr\t2000\t2980\t980\t800\n"
//! ); // 180 k-mers lie wholly in each repeat copy
//!
//! // the sum of the counts, every k-mer: 820 + 2 * 180 = 1180
//! let mut out = Vec::new();
//! let sums = WindowOptions { window: 1000, sum: true, threads: 2, ..Default::default() };
//! windows_seqs([("chr", &chr)], &[table.with_name("all")], &sums, &mut out)?;
//! assert!(String::from_utf8(out)?.contains("chr\t1000\t2000\t1000\t1180\n"));
//! # std::fs::remove_dir_all(&dir)?;
//! # Ok(()) }
//! ```
//!
//! From files, every record of FASTA/FASTQ/GenBank input (any
//! compression) is read and named by its ID. Here `fa/chr1_hap1.fa` is
//! chromosome 1 of a diploid's first haplotype assembly, and
//! `kmers/chr1_hap1`, `kmers/chr1_hap2` are the tables of that chromosome
//! in each haplotype (`mmkt count -k 21 -t`). The output has one line per
//! 100 kb window, every 50 kb: how many of its k-mers occur 1-3 times in
//! each haplotype.
//!
//! ```no_run
//! # fn main() -> mmkt::Result<()> {
//! use mmkt::windows::{windows_files, WindowOptions};
//! use mmkt::Table;
//! let own = Table::open("kmers/chr1_hap1")?.with_name("own");
//! let other = Table::open("kmers/chr1_hap2")?.with_name("other");
//! let opts = WindowOptions { window: 100_000, step: 50_000, max_count: 3, ..Default::default() };
//! windows_files(&["fa/chr1_hap1.fa"], &[own, other], &opts, &mut std::io::stdout().lock())?;
//! # Ok(()) }
//! ```

use std::collections::VecDeque;
use std::io::Write;
use std::path::Path;

use rayon::prelude::*;

use crate::profile::profile_arena;
use crate::{Error, Result, Sequences, Table};

/// Window layout and what to count. The default: windows of 10,000
/// positions side by side, counting every k-mer present in a table.
#[derive(Clone, Debug)]
pub struct WindowOptions {
    /// Window length in k-mer positions.
    pub window: usize,
    /// Distance between window starts (0 = `window`: windows side by side).
    pub step: usize,
    /// A position counts for a table if its k-mer's count there is at least
    /// this (default 1: the k-mer is in the table) ...
    pub min_count: u16,
    /// ... and at most this (0 = no cap; e.g. 3 leaves out repeats).
    pub max_count: u16,
    /// Leave out windows with fewer positions than this (the short windows
    /// at the end of a sequence). Default 1.
    pub min_len: usize,
    /// Per table, write the sum of the counts that pass instead of the
    /// number of positions.
    pub sum: bool,
    /// Bases profiled at once (memory is about 7 bytes per base). Default
    /// 64 Mb; longer sequences are profiled in pieces.
    pub batch: usize,
    /// Threads (0 = all available, [`default_threads`](crate::default_threads)).
    pub threads: usize,
}

impl Default for WindowOptions {
    fn default() -> Self {
        WindowOptions { window: 10_000, step: 0, min_count: 1, max_count: 0, min_len: 1, sum: false, batch: 1 << 26, threads: 0 }
    }
}

/// What a windows run saw.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct WindowStats {
    /// Sequences read.
    pub sequences: u64,
    /// Windows written.
    pub windows: u64,
    /// K-mer positions of all sequences (`len - k + 1` each).
    pub positions: u64,
}

/// [`windows_seqs`] over every record of FASTA/FASTQ/GenBank files (any
/// compression; `-` is stdin); names are the records' IDs.
pub fn windows_files<P: AsRef<Path>>(
    inputs: &[P],
    tables: &[Table],
    opts: &WindowOptions,
    out: &mut impl Write,
) -> Result<WindowStats> {
    // every input must be there before anything is written
    for p in inputs {
        let p = p.as_ref();
        if p != Path::new("-")
            && let Err(e) = std::fs::metadata(p)
        {
            return Err(Error::io(p, e));
        }
    }
    let mut files = inputs.iter();
    let mut reader: Option<(std::path::PathBuf, mmft::Reader)> = None;
    // the bytes read, on the run log's "reading" line
    let mut progress = Some(crate::seqs::reading(inputs));
    let next = move || -> Result<Option<(String, Vec<u8>)>> {
        loop {
            if reader.is_none() {
                let Some(p) = files.next() else {
                    if let Some(p) = progress.take() {
                        p.finish();
                    }
                    return Ok(None);
                };
                let p = p.as_ref();
                let opener = progress.as_ref().map(|g| g.opener(4)).unwrap_or_default();
                let r = opener.open(p).map_err(|e| Error::Input { path: p.to_path_buf(), source: e })?;
                reader = Some((p.to_path_buf(), r));
            }
            let (p, r) = reader.as_mut().unwrap();
            match r.next().map_err(|e| Error::Input { path: p.clone(), source: e })? {
                Some(rec) => {
                    let mut bases = Vec::new();
                    crate::seqs::push_bases(&rec, &mut bases);
                    return Ok(Some((String::from_utf8_lossy(rec.id()).into_owned(), bases)));
                }
                None => reader = None,
            }
        }
    };
    run(next, tables, opts, out)
}

/// Windows of named sequences against `tables`: writes a header
/// (`#seq, start, end, kmers`, then each table's [`Table::name`]) and one
/// line per window, in input order.
pub fn windows_seqs<I, N, S>(records: I, tables: &[Table], opts: &WindowOptions, out: &mut impl Write) -> Result<WindowStats>
where
    I: IntoIterator<Item = (N, S)>,
    N: Into<String>,
    S: AsRef<[u8]>,
{
    let mut it = records.into_iter();
    run(move || Ok(it.next().map(|(n, s)| (n.into(), s.as_ref().to_vec()))), tables, opts, out)
}

/// A sequence whose windows are being filled.
struct Rec {
    name: String,
    /// window bounds, sorted and unique: segment s is bnd[s]..bnd[s+1]
    bnd: Vec<usize>,
    wins: Vec<(usize, usize)>,
    /// per segment: positions with a k-mer
    valid: Vec<u64>,
    /// per table, per segment
    vals: Vec<Vec<u64>>,
    /// pieces not yet profiled
    left: usize,
}

/// Positions `off..off + len` of record `rec` (absolute index), at `at` in
/// the batch arena.
#[derive(Clone, Copy)]
struct Piece {
    rec: usize,
    off: usize,
    len: usize,
    at: usize,
}

fn layout(npos: usize, opts: &WindowOptions) -> (Vec<(usize, usize)>, Vec<usize>) {
    let step = if opts.step == 0 { opts.window } else { opts.step };
    let mut wins = Vec::new();
    let mut s = 0;
    while s < npos {
        let e = (s + opts.window).min(npos);
        if e - s >= opts.min_len.max(1) {
            wins.push((s, e));
        }
        s += step;
    }
    let mut bnd: Vec<usize> = wins.iter().flat_map(|&(s, e)| [s, e]).collect();
    bnd.sort_unstable();
    bnd.dedup();
    (wins, bnd)
}

static ACGT: [bool; 256] = {
    let mut t = [false; 256];
    let b = b"ACGTacgt";
    let mut i = 0;
    while i < b.len() {
        t[b[i] as usize] = true;
        i += 1;
    }
    t
};

/// Sums a value per position over the pieces, per segment of their
/// records: `(record, first segment, sums)` per sub-range, in parallel.
/// `make(piece, a)` gives the value function of a sub-range starting at
/// position `a` of the piece, called for `a, a + 1, ...` in turn.
fn bin_piece<F: FnMut(usize) -> u64>(
    recs: &VecDeque<Rec>,
    first: usize,
    pieces: &[Piece],
    make: &(impl Fn(&Piece, usize) -> F + Sync),
) -> Vec<(usize, usize, Vec<u64>)> {
    const SUB: usize = 1 << 20;
    let subs: Vec<(usize, usize, usize)> = pieces
        .iter()
        .enumerate()
        .flat_map(|(i, p)| (0..p.len).step_by(SUB).map(move |a| (i, a, (a + SUB).min(p.len))))
        .collect();
    subs.par_iter()
        .map(|&(i, a, b)| {
            let p = &pieces[i];
            let bnd = &recs[p.rec - first].bnd;
            let mut seg = bnd.partition_point(|&x| x <= p.off + a).saturating_sub(1);
            let seg0 = seg;
            let mut value = make(p, a);
            let mut sums = vec![0u64];
            for q in a..b {
                let g = p.off + q;
                while seg + 1 < bnd.len() && g >= bnd[seg + 1] {
                    seg += 1;
                    sums.push(0);
                }
                if seg + 1 >= bnd.len() {
                    break;
                }
                *sums.last_mut().unwrap() += value(q);
            }
            (p.rec, seg0, sums)
        })
        .collect()
}

fn run(
    mut next: impl FnMut() -> Result<Option<(String, Vec<u8>)>>,
    tables: &[Table],
    opts: &WindowOptions,
    out: &mut impl Write,
) -> Result<WindowStats> {
    if tables.is_empty() {
        return Err(Error::Invalid("no tables given".into()));
    }
    if opts.window == 0 {
        return Err(Error::Invalid("the window length must be positive".into()));
    }
    let k = tables[0].k();
    for t in tables {
        if t.k() != k {
            return Err(Error::Invalid(format!("Tables differ in k: {} has k = {}, {} has k = {}", tables[0].name(), k, t.name(), t.k())));
        }
    }
    let pool = crate::util::pool(opts.threads)?;
    let werr = |e| Error::io("output", e);
    write!(out, "#seq\tstart\tend\tkmers").map_err(werr)?;
    for t in tables {
        write!(out, "\t{}", t.name()).map_err(werr)?;
    }
    writeln!(out).map_err(werr)?;

    let (lo, hi) = (opts.min_count.max(1), if opts.max_count == 0 { u16::MAX } else { opts.max_count });
    let batch = opts.batch.max(1 << 16).max(4 * k);
    let mut stats = WindowStats::default();
    let mut recs: VecDeque<Rec> = VecDeque::new();
    let mut first = 0usize; // absolute index of recs[0]
    let mut seqs = Sequences::new();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut done = false;
    while !done {
        // fill a batch
        while seqs.total_bases() < batch {
            let Some((name, bases)) = next()? else {
                done = true;
                break;
            };
            stats.sequences += 1;
            let npos = (bases.len() + 1).saturating_sub(k);
            stats.positions += npos as u64;
            let (wins, bnd) = layout(npos, opts);
            let segs = bnd.len().saturating_sub(1);
            let ri = first + recs.len();
            let mut rec = Rec { name, bnd, wins, valid: vec![0; segs], vals: vec![vec![0; segs]; tables.len()], left: 0 };
            // positions past the last window are not profiled
            let used = rec.bnd.last().copied().unwrap_or(0);
            let mut off = 0;
            while off < used {
                let room = batch.saturating_sub(seqs.total_bases()).max(1 << 16);
                let len = (used - off).min(room);
                pieces.push(Piece { rec: ri, off, len, at: seqs.total_bases() });
                seqs.push(&bases[off..off + len + k - 1]);
                rec.left += 1;
                off += len;
                if seqs.total_bases() >= batch && off < used {
                    // the batch is full mid-sequence: profile it, go on
                    recs.push_back(rec);
                    pool.install(|| profile_batch(&mut recs, first, &seqs, &pieces, tables, k, lo, hi, opts.sum));
                    rec = recs.pop_back().unwrap();
                    seqs = Sequences::new();
                    pieces.clear();
                }
            }
            recs.push_back(rec);
        }
        if !pieces.is_empty() {
            pool.install(|| profile_batch(&mut recs, first, &seqs, &pieces, tables, k, lo, hi, opts.sum));
        }
        seqs = Sequences::new();
        pieces.clear();
        // write the finished sequences, in order
        while recs.front().is_some_and(|r| r.left == 0) {
            let r = recs.pop_front().unwrap();
            first += 1;
            stats.windows += write_rec(&r, out)?;
        }
    }
    debug_assert!(recs.is_empty());
    out.flush().map_err(werr)?;
    Ok(stats)
}

#[allow(clippy::too_many_arguments)]
fn profile_batch(
    recs: &mut VecDeque<Rec>,
    first: usize,
    seqs: &Sequences,
    pieces: &[Piece],
    tables: &[Table],
    k: usize,
    lo: u16,
    hi: u16,
    sum: bool,
) {
    let arena = seqs.arena();
    // positions with a k-mer: k acgt bases from the position on (a run
    // of acgt bases ending at the k-mer's last base)
    let valid = |p: &Piece, a: usize| {
        let at = p.at;
        let mut run = 0usize;
        for i in a..a + k - 1 {
            run = if ACGT[arena[at + i] as usize] { run + 1 } else { 0 };
        }
        move |q: usize| -> u64 {
            run = if ACGT[arena[at + q + k - 1] as usize] { run + 1 } else { 0 };
            (run >= k) as u64
        }
    };
    for (rec, seg0, sums) in bin_piece(recs, first, pieces, &valid) {
        let r = &mut recs[rec - first];
        for (s, v) in sums.into_iter().enumerate() {
            r.valid[seg0 + s] += v;
        }
    }
    for (t, table) in tables.iter().enumerate() {
        let prof = profile_arena(table, seqs);
        let prof = &prof[..];
        let value = |p: &Piece, _a: usize| {
            let at = p.at;
            move |q: usize| -> u64 {
                let c = prof[at + q];
                if c < lo || c > hi {
                    0
                } else if sum {
                    c as u64
                } else {
                    1
                }
            }
        };
        for (rec, seg0, sums) in bin_piece(recs, first, pieces, &value) {
            let r = &mut recs[rec - first];
            for (s, v) in sums.into_iter().enumerate() {
                r.vals[t][seg0 + s] += v;
            }
        }
    }
    for p in pieces {
        recs[p.rec - first].left -= 1;
    }
}

fn write_rec(r: &Rec, out: &mut impl Write) -> Result<u64> {
    let werr = |e| Error::io("output", e);
    let mut line = Vec::with_capacity(256);
    for &(s, e) in &r.wins {
        let (a, b) = (r.bnd.binary_search(&s).unwrap(), r.bnd.binary_search(&e).unwrap());
        line.clear();
        let v: u64 = r.valid[a..b].iter().sum();
        write!(line, "{}\t{s}\t{e}\t{v}", r.name).map_err(werr)?;
        for t in &r.vals {
            let v: u64 = t[a..b].iter().sum();
            write!(line, "\t{v}").map_err(werr)?;
        }
        line.push(b'\n');
        out.write_all(&line).map_err(werr)?;
    }
    Ok(r.wins.len() as u64)
}
