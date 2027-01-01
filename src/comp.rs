//! Reads against assemblies: consensus quality (QV), completeness and
//! copy-number spectra from the reads' k-mer table, as MerquryFK makes them
//! (`mmkt comp`).
//!
//! An assembly's k-mers that the reads never show are errors in it, or in
//! the reads' coverage; read k-mers the assembly lacks are sequence it
//! missed (or read errors). [`comp_files`] counts each assembly's k-mers,
//! merges them with the reads' table in one pass, then walks the
//! assemblies' sequences, and writes MerquryFK's files, byte for byte as
//! MerquryFK run with one thread writes them (`-k` for the spectra):
//!
//! | File | Holds |
//! |---|---|
//! | `PREFIX.qv` | per assembly: k-mer positions not in the reads (`No Support`), all positions (`Total`), the error rate (%) and QV; with two assemblies a `both` row |
//! | `PREFIX.ASM.qv` | the same per sequence, in input order, without names (the error rate as a fraction, as MerquryFK writes it) |
//! | `PREFIX.ASM_only.bed` | runs of positions whose k-mers are not in the reads: the sequence's 0-based ordinal, start, end (overlapping or touching k-mers merged) |
//! | `PREFIX.completeness.stats` | solid read k-mers (count at least the threshold) found in the assembly, of all solid read k-mers |
//! | `PREFIX.ASM.spectra-cn.cni` | the copy-number spectrum: seven FastK histograms (read counts of k-mers in the reads only, in the assembly 1, 2, 3, 4 and 5 or more times, then assembly counts of k-mers not in the reads) |
//! | `PREFIX.spectra-cn.cni` | with two assemblies: the same for both together (counts summed) |
//! | `PREFIX.spectra-asm.asmi` | the assembly spectrum, with the assemblies' names |
//!
//! `ASM` is the assembly's name ([`assembly_name`] gives MerquryFK's).
//! Sequences are numbered from 0 in input order. A sequence shorter than k,
//! or an empty record, has no positions, and its line is `0 0 -nan -nan`.
//!
//! FastK 1.2 reads the line after an empty record's header as sequence,
//! even when it is the next record's header, so the two records become one
//! (fixed in FastK after 1.2). MerquryFK run on FastK 1.2 then has no line
//! for the empty record, numbers the records after it one lower, and puts
//! positions in the next record too high by the length of its header line.
//! mmkt gives what MerquryFK gives on a FastK with the fix.
//!
//! The QV is `-10 log10(1 - (1 - unsupported / total)^(1/k))`, over k-mer
//! positions (a k-mer twice in the assembly counts twice). The solid
//! threshold is MerquryFK's: the first count after the reads' histogram
//! stops falling ([`solid_threshold`]).
//!
//! A reads table made with a count cutoff (`-t N`, N > 1) lacks the k-mers
//! below it, so they count as not in the reads, as in MerquryFK.
//!
//! With [`CompOptions::copy`], `comp` also makes the copy-number track
//! ([`track`]): at every position of the assemblies, the reads' count of
//! its k-mer against its copies in the assemblies, in windows and cut into
//! collapsed and expanded segments ([`segments`]). [`comp_files_with`]
//! hands the track to a function of the caller's, piece by piece.
//!
//! ```
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-comp", std::process::id()));
//! # std::fs::create_dir_all(&dir)?;
//! use mmkt::comp::{comp_files, CompOptions};
//! use mmkt::{Counter, Histogram, Table, TableOptions};
//!
//! let mut x = 7u64;
//! let genome: Vec<u8> = (0..2000)
//!     .map(|_| {
//!         x ^= x << 13;
//!         x ^= x >> 7;
//!         x ^= x << 17;
//!         b"ACGT"[(x >> 32) as usize % 4]
//!     })
//!     .collect();
//! // reads: the genome three times over
//! let reads = Counter::new(21)?.threads(2).count_seqs([&genome, &genome, &genome])?;
//! reads.write_table(dir.join("reads"), &TableOptions::default())?;
//! reads.write_hist(dir.join("reads"))?;
//!
//! // the assembly: the genome with one base wrong
//! let mut asm = genome.clone();
//! asm[1000] = if asm[1000] == b'A' { b'C' } else { b'A' };
//! std::fs::write(dir.join("asm.fa"), [b">ctg1\n".as_slice(), &asm, b"\n"].concat())?;
//!
//! let (table, hist) = (Table::open(dir.join("reads"))?, Histogram::open(dir.join("reads"))?);
//! let opts = CompOptions { threads: 2, temp_dir: Some(dir.clone()), ..Default::default() };
//! let c = comp_files(&table, &hist, &[("asm", dir.join("asm.fa"))], dir.join("out"), &opts)?;
//! let a = &c.assemblies[0];
//! assert_eq!((a.unsupported, a.kmers), (21, 1980)); // the 21 k-mers over the wrong base
//! assert_eq!(std::fs::read_to_string(dir.join("out.asm_only.bed"))?, "0\t980\t1021\n");
//! assert_eq!(
//!     std::fs::read_to_string(dir.join("out.qv"))?,
//!     "Assembly\tNo Support\tTotal\tError %\tQV\nasm\t21\t1980\t0.0508\t32.9\n"
//! );
//! # std::fs::remove_dir_all(&dir)?;
//! # Ok(()) }
//! ```

use std::io::Write;
use std::path::{Path, PathBuf};

use rayon::prelude::*;

use crate::fastk::ktab::{Chunk, KtabStream, Stream, TempTable};
use crate::fastk::{split_name, FastkTable};
use crate::kmer::{for_each_canonical, with_code, Code};
use crate::list::KmerList;
use crate::matrix::KmerSet;
use crate::over::Overflow;
use crate::runlog::{detail, warning, Progress, Unit};
use crate::{Counter, Error, Histogram, Kmer, Result, Table, TableOptions, MAX_COUNT};

pub mod organelle;
pub mod segments;
pub mod track;

use track::{CopyOptions, CopyTrack, CopyWriter, TrackPiece};

/// How [`CompOptions::recount`]'s files matched the reads' table when they
/// were close to the reads it was made from, not the same
/// ([`CopyTrack::recount`](track::CopyTrack::recount)): their true counts
/// past the cap were divided by [`ratio`](Self::ratio).
///
/// The files are close when `ratio` is within 1% of 1 and at least 75% of
/// the k-mers checked below the cap are within 1% of the table's counts.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RecountMatch {
    /// The k-mers counted again: those at the cap and the solid ones
    /// below it that check the files.
    pub checked: u64,
    /// Those with other counts in the files: below the cap, another count;
    /// at the cap, a lower one.
    pub differ: u64,
    /// The files' counts over the table's at the median, over the k-mers
    /// checked below the cap (the higher middle value).
    pub ratio: f64,
    /// The share of those within 1% of the table's counts, 0 to 1.
    pub within: f64,
}

impl RecountMatch {
    /// From the files' and the table's counts of the k-mers checked below
    /// the cap; `None` with none.
    fn of(counts: impl Iterator<Item = (u32, u32)>, checked: u64, differ: u64) -> Option<RecountMatch> {
        let mut ratios: Vec<f64> = counts.map(|(files, table)| files as f64 / table as f64).collect();
        if ratios.is_empty() {
            return None;
        }
        ratios.sort_unstable_by(f64::total_cmp);
        let near = ratios.iter().filter(|q| (*q - 1.).abs() <= 0.01).count();
        Some(RecountMatch { checked, differ, ratio: ratios[ratios.len() / 2], within: near as f64 / ratios.len() as f64 })
    }

    /// Whether the files are close enough to take.
    fn close(&self) -> bool {
        (self.ratio - 1.).abs() <= 0.01 && self.within >= 0.75
    }

    /// The true count of a k-mer at the cap the files count `n` times: `n`
    /// over the ratio, never below the cap.
    fn true_count(&self, n: u32) -> u64 {
        ((n as f64 / self.ratio).round() as u64).max(MAX_COUNT as u64)
    }
}

/// The spectra's top count: counts of 1000 or more share its entry, as in
/// MerquryFK's (Logex `-H1000`).
pub const SPECTRUM_TOP: u32 = 1000;

/// Options for [`comp_files`]. The default: all threads, the default
/// counting memory, temporary tables in `$TMPDIR` (else `/tmp`), 64 Mb of
/// assembly scanned at a time, no copy-number track.
#[derive(Clone, Debug)]
pub struct CompOptions {
    /// Threads (0 = all available, [`default_threads`](crate::default_threads)).
    pub threads: usize,
    /// Memory for counting each assembly's k-mers, in bytes (0 =
    /// [`default_memory`](crate::default_memory); [`Counter::memory`]).
    pub memory: usize,
    /// Directory for each assembly's k-mer table while it is compared
    /// (about 7 bytes per distinct k-mer at k up to 32), and for counting's
    /// own temporary files. `None`: `$TMPDIR`, else `/tmp`.
    pub temp_dir: Option<PathBuf>,
    /// Bases of an assembly held at once while its sequences are scanned.
    pub batch: usize,
    /// The copy-number track to make as well ([`track`]), or `None`.
    pub copy: Option<CopyOptions>,
    /// A line the track's text files start with (`mmkt comp` gives its
    /// provenance line, `#mm {...}`); MerquryFK's files never have one.
    pub header: Option<String>,
    /// Read files to count the reads' k-mers at the cap (32,767) again in,
    /// for the copy-number track: the files the reads' table was made from
    /// (FASTA, FASTQ, SAM/BAM as [`Counter::count_set_exact`] reads them),
    /// checked on some 2,000 solid k-mers below the cap, which must get the
    /// table's counts. Files close to those reads are taken too (reads
    /// trimmed or filtered since the table was made): the files' counts
    /// within 1% of the table's at the median, and at least 75% of the
    /// k-mers checked within 1%; their true counts are then divided by that
    /// median, never below the cap ([`RecountMatch`]). Other files are
    /// refused. Empty (the default): the true counts in the reads
    /// table's side file ([`Table::overflow`]) if it has one, else counts
    /// that stop at the cap. MerquryFK's files never change.
    pub recount: Vec<PathBuf>,
}

impl Default for CompOptions {
    fn default() -> Self {
        CompOptions { threads: 0, memory: 0, temp_dir: None, batch: 1 << 26, copy: None, header: None, recount: Vec::new() }
    }
}

/// What [`comp_files`] found for one assembly.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct AssemblyComp {
    /// Its name, as given.
    pub name: String,
    /// Sequences read, empty records included.
    pub sequences: u64,
    /// K-mer positions made of a/c/g/t only (`Total` in `.qv`).
    pub kmers: u64,
    /// Those whose k-mer is not in the reads' table (`No Support`).
    pub unsupported: u64,
    /// Distinct k-mers.
    pub distinct: u64,
    /// Distinct k-mers with a read count of at least the solid threshold
    /// (`Found` in `.completeness.stats`).
    pub found: u64,
    /// The copy-number spectrum (`.spectra-cn.cni`): seven histograms over
    /// counts 1 to [`SPECTRUM_TOP`].
    pub spectra_cn: Vec<Histogram>,
}

impl AssemblyComp {
    /// The assembly's error rate (a fraction) and QV, as [`qv`] gives them.
    pub fn qv(&self, k: usize) -> Option<(f64, f64)> {
        qv(self.unsupported, self.kmers, k)
    }
}

/// What [`comp_files`] found: the solid threshold, each assembly's numbers
/// and the spectra, with writers for MerquryFK's summary files.
#[derive(Clone, Debug)]
pub struct Comp {
    /// The k-mer length.
    pub k: usize,
    /// The reads' name (`Region` in `.completeness.stats`).
    pub reads: String,
    /// The read count from which a k-mer is solid ([`solid_threshold`]).
    pub solid_threshold: u32,
    /// Solid k-mers in the reads (`Total` in `.completeness.stats`).
    pub solid_kmers: u64,
    /// One per assembly, in the order given.
    pub assemblies: Vec<AssemblyComp>,
    /// With two assemblies: the solid read k-mers in either.
    pub union_found: Option<u64>,
    /// With two assemblies: the copy-number spectrum of both together, by
    /// their summed count (seven histograms; empty with one assembly).
    pub union_spectra_cn: Vec<Histogram>,
    /// The assembly spectrum (`.spectra-asm.asmi`): with one assembly, read
    /// counts of k-mers in the reads only and in both, then assembly counts
    /// of k-mers in the assembly only; with two, read counts of k-mers in
    /// neither, the first only, the second only and both, then assembly
    /// counts (summed for both) of those not in the reads.
    pub spectra_asm: Vec<Histogram>,
    /// The copy-number track's totals, if it was made ([`CompOptions::copy`]).
    pub copy: Option<CopyTrack>,
}

/// MerquryFK's error rate (a fraction) and QV for `unsupported` of `total`
/// k-mer positions: `e = 1 - (1 - unsupported / total)^(1/k)`, `QV = -10
/// log10(e)` (infinite when every k-mer is in the reads). `None` when
/// `total` is 0 (MerquryFK prints `-nan`).
///
/// ```
/// let (e, q) = mmkt::comp::qv(21, 1980, 21).unwrap();
/// assert!((e - 0.000508).abs() < 1e-6 && (q - 32.94).abs() < 0.01);
/// assert_eq!(mmkt::comp::qv(0, 1980, 21).unwrap().1, f64::INFINITY);
/// assert_eq!(mmkt::comp::qv(0, 0, 21), None);
/// ```
pub fn qv(unsupported: u64, total: u64, k: usize) -> Option<(f64, f64)> {
    if total == 0 {
        return None;
    }
    let err = 1. - (1. - (1. * unsupported as f64) / total as f64).powf(1. / k as f64);
    Some((err, -10. * err.log10()))
}

/// MerquryFK's solid threshold and solid k-mers from the reads' histogram
/// (unique counts): the first count above the bottom one whose entry is no
/// smaller than the one before it (the end of the error k-mers' fall; the
/// top count if it never stops falling), and the number of k-mers counted
/// that often or more.
///
/// ```
/// let h = mmkt::Histogram::from_counts(21, [(1, 900), (2, 300), (3, 100), (4, 120), (5, 200), (6, 150)])?;
/// assert_eq!(mmkt::comp::solid_threshold(&h), (4, 470));
/// # Ok::<(), mmkt::Error>(())
/// ```
pub fn solid_threshold(h: &Histogram) -> (u32, u64) {
    let mut u = h.clone();
    u.set_unique(true);
    let (low, high) = (u.low(), u.high());
    let mut k = low + 1;
    if k > high {
        return (k, 0);
    }
    while u.get(k) < u.get(k - 1) {
        if k >= high {
            break;
        }
        k += 1;
    }
    (k, (k..=high).map(|c| u.get(c).max(0) as u64).sum())
}

/// MerquryFK's name for an assembly file: the path without `.gz`, `.fa`,
/// `.fq`, `.fasta`, `.fastq`, `.db`, `.dam`, `.sam`, `.bam` and `.cram`
/// (each checked once, in that order), then without its directory.
///
/// ```
/// use mmkt::comp::assembly_name;
/// assert_eq!(assembly_name("asm/hap1.fa.gz".as_ref()), "hap1");
/// assert_eq!(assembly_name("asm/hap1.fasta.gz".as_ref()), "hap1");
/// assert_eq!(assembly_name("ilXxx1.1.primary.fa".as_ref()), "ilXxx1.1.primary");
/// ```
pub fn assembly_name(path: &Path) -> String {
    let mut s = path.to_string_lossy().into_owned();
    for suffix in [".gz", ".fa", ".fq", ".fasta", ".fastq", ".db", ".dam", ".sam", ".bam", ".cram"] {
        if s.ends_with(suffix) {
            s.truncate(s.len() - suffix.len());
        }
    }
    match s.rfind('/') {
        Some(i) => s[i + 1..].to_string(),
        None => s,
    }
}

/// The reads' table `ROOT.ktab` and histogram `ROOT.hist` for `path`
/// (`ROOT` or `ROOT.ktab`), the table named as MerquryFK names it: the file
/// name without `.ktab`.
///
/// # Errors
///
/// Either file missing or not FastK's, or their k differ.
pub fn open_reads(path: impl AsRef<Path>) -> Result<(Table, Histogram)> {
    let (dir, root) = split_name(path.as_ref(), "ktab");
    let table = Table::open(dir.join(format!("{root}.ktab")))?.with_name(root.clone());
    let hist = Histogram::open(dir.join(format!("{root}.hist")))?;
    if hist.k() != table.k() {
        return Err(Error::Invalid(format!("K-mer size of {root}.hist ({}) doesn't match {root}.ktab ({})", hist.k(), table.k())));
    }
    Ok((table, hist))
}

/// Compares `assemblies` (one or two `(name, FASTA/FASTQ file)` pairs, any
/// compression) with the reads' table and histogram, and writes MerquryFK's
/// files under `prefix` (see the [module docs](self)). Each assembly's k-mers
/// are counted into a table in [`CompOptions::temp_dir`], removed when done.
///
/// # Errors
///
/// No assembly or more than two, two of one name, an assembly from stdin
/// (each is read twice), the histogram's k not the table's, an input that
/// cannot be read, or an output that cannot be written (the output
/// directory must exist).
pub fn comp_files<N: AsRef<str>, P: AsRef<Path>>(
    reads: &Table,
    hist: &Histogram,
    assemblies: &[(N, P)],
    prefix: impl AsRef<Path>,
    opts: &CompOptions,
) -> Result<Comp> {
    comp_files_with(reads, hist, assemblies, prefix, opts, None)
}

/// What [`comp_files_with`] tells the function it hands the track to,
/// with each piece.
#[derive(Clone, Copy, Debug, PartialEq)]
#[non_exhaustive]
pub struct TrackInfo {
    /// The assembly's number, in the order given, from 0.
    pub assembly: usize,
    /// The read count of one copy: [`CopyOptions::depth`] when given, else
    /// chosen from the reads' histogram and a sample of the assemblies'
    /// k-mers (see [`track`]); `None` when neither gives one (the reads'
    /// histogram has no peak). For both haplotypes of a diploid, that of
    /// one haplotype.
    pub depth: Option<f64>,
    /// The complete haplotypes the assemblies hold ([`track::haplotypes`]):
    /// 2 for both haplotypes of a diploid, else 1. `depth` times this is
    /// the read count of a k-mer on every haplotype, the nuclear depth.
    pub haplotypes: usize,
    /// Whether the pieces' read counts are all true counts: past the cap
    /// (32,767) where the reads' table holds k-mers at it, from
    /// [`CompOptions::recount`] or the table's side file, or the table
    /// holds none. Otherwise a count of 32,767 is a least value.
    pub true_counts: bool,
}

/// The function [`comp_files_with`] hands the copy-number track to: what
/// the track is of ([`TrackInfo`]) and a piece of one of the assembly's
/// sequences.
pub type TrackFn<'a> = &'a mut dyn FnMut(&TrackInfo, &TrackPiece) -> Result<()>;

/// [`comp_files`], handing each assembly's copy-number track to `each`, in
/// order, a piece at a time ([`TrackPiece`]), whether or not
/// [`CompOptions::copy`] makes the track's files.
///
/// ```
/// # fn main() -> Result<(), Box<dyn std::error::Error>> {
/// # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-compwith", std::process::id()));
/// # std::fs::create_dir_all(&dir)?;
/// use mmkt::comp::{comp_files_with, CompOptions};
/// use mmkt::{Counter, Histogram, Table, TableOptions};
///
/// let genome = b"ACGTTGCATGCATCGATCGGGATCATTACGATCAGCATCATTTACGAGCAGCTACGACTAGC".repeat(3);
/// let reads = Counter::new(21)?.threads(2).count_seqs([&genome, &genome])?;
/// reads.write_table(dir.join("reads"), &TableOptions::default())?;
/// reads.write_hist(dir.join("reads"))?;
/// std::fs::write(dir.join("asm.fa"), [b">c\n".as_slice(), &genome[..80], b"\n"].concat())?;
/// let (table, hist) = (Table::open(dir.join("reads"))?, Histogram::open(dir.join("reads"))?);
/// let opts = CompOptions { threads: 2, temp_dir: Some(dir.clone()), ..Default::default() };
/// // the highest read count over the assembly's positions
/// let mut most = 0;
/// comp_files_with(&table, &hist, &[("asm", dir.join("asm.fa"))], dir.join("out"), &opts, Some(&mut |_, p| {
///     most = most.max(p.reads.iter().copied().max().unwrap_or(0));
///     Ok(())
/// }))?;
/// assert_eq!(most, 6); // the 63 bp unit is in the genome 3 times, read twice
/// # std::fs::remove_dir_all(&dir)?;
/// # Ok(()) }
/// ```
///
/// # Errors
///
/// As [`comp_files`]; also, with [`CompOptions::copy`], a window length of
/// 0, a depth not positive, or no depth given and none found in the
/// histogram ([`track::one_copy_depth`]); and any error of `each`.
pub fn comp_files_with<N: AsRef<str>, P: AsRef<Path>>(
    reads: &Table,
    hist: &Histogram,
    assemblies: &[(N, P)],
    prefix: impl AsRef<Path>,
    opts: &CompOptions,
    each: Option<TrackFn>,
) -> Result<Comp> {
    let prefix = prefix.as_ref();
    if assemblies.is_empty() || assemblies.len() > 2 {
        return Err(Error::Invalid(format!("comp takes one or two assemblies, not {}", assemblies.len())));
    }
    if assemblies.len() == 2 && assemblies[0].0.as_ref() == assemblies[1].0.as_ref() {
        return Err(Error::Invalid(format!("Two assemblies have the same name {}", assemblies[0].0.as_ref())));
    }
    let k = reads.k();
    if hist.k() != k {
        return Err(Error::Invalid(format!("the histogram's k ({}) is not the table's ({k})", hist.k())));
    }
    crate::fastk::check_output_dir(&with_suffix(prefix, ".qv"))?;
    for (_, p) in assemblies {
        let p = p.as_ref();
        if p == Path::new("-") {
            return Err(Error::Invalid("assemblies are read twice: give files, not stdin ('-')".into()));
        }
        if let Err(e) = std::fs::metadata(p) {
            return Err(Error::io(p, e));
        }
    }
    let (solid, solid_kmers) = solid_threshold(hist);
    detail!("solid k-mers: read count {solid} or more, {solid_kmers} of them");
    if let Some(co) = &opts.copy {
        if co.window == 0 {
            return Err(Error::Invalid("the window length must be positive".into()));
        }
        match co.depth {
            Some(d) if !(d > 0. && d.is_finite()) => {
                return Err(Error::Invalid(format!("the depth of one copy must be positive, not {d}")));
            }
            None if hist.copy_depth().is_none() => {
                return Err(Error::Invalid("Cannot find the depth of one copy in the reads' histogram (it has no peak): give it (--depth)".into()));
            }
            _ => {}
        }
    }

    let pool = crate::util::pool(opts.threads)?;
    let threads = pool.current_num_threads();
    let temp = opts.temp_dir.clone().unwrap_or_else(std::env::temp_dir);
    let memory = if opts.memory == 0 { crate::default_memory() } else { opts.memory };
    let mut temps = Vec::with_capacity(assemblies.len());
    let mut tabs = Vec::with_capacity(assemblies.len());
    let mut ahists = Vec::with_capacity(assemblies.len());
    for (name, path) in assemblies {
        let t = TempTable::new(&temp)?;
        detail!("counting the {k}-mers of {}", name.as_ref());
        let table = TableOptions { min_count: 1, parts: 1, threads };
        ahists.push(Counter::new(k)?.threads(threads).memory(memory).temp_dir(&temp).count_files_to(&[path.as_ref()], t.prefix(), Some(&table))?);
        tabs.push(Table::open(t.prefix())?);
        temps.push(t);
    }
    // the depth of one copy, once the assemblies' sizes say whether they
    // are both haplotypes
    let kmers: Vec<u64> = tabs.iter().map(|t| t.as_fastk().len()).collect();
    let haps = track::haplotypes(&kmers);
    let depth = if opts.copy.is_some() || each.is_some() {
        match opts.copy.as_ref().and_then(|co| co.depth) {
            Some(d) => Some(d),
            None => {
                let asms: Vec<&FastkTable> = tabs.iter().map(|t| t.as_fastk()).collect();
                let sample = pool.install(|| with_code!(k, C => copy_sample::<C>(reads.as_fastk(), &asms)));
                track::sampled_depth(hist, &ahists, &sample)
            }
        }
    } else {
        None
    };
    let copy = opts.copy.as_ref().map(|co| {
        let depth = depth.unwrap_or(1.);
        let what = if haps == 2 { "both haplotypes" } else if assemblies.len() == 2 { "a primary and its haplotigs, as one" } else { "one assembly" };
        detail!("one copy: read count {depth:.2} ({what}); collapsed at {:.2} times the copies assembled", track::collapse_cutoff(depth));
        (co, depth, haps)
    });
    // the assemblies' k-mers with their read counts, and those in two or
    // more copies with their copies, for the track
    let tables = if copy.is_some() || each.is_some() { Some((TempTable::new(&temp)?, TempTable::new(&temp)?)) } else { None };
    let names: Vec<String> = assemblies.iter().map(|(n, _)| n.as_ref().to_string()).collect();
    let paths: Vec<&Path> = assemblies.iter().map(|(_, p)| p.as_ref()).collect();
    // a batch's profiles take some 13 bytes a base
    let batch = match copy {
        Some((co, _, _)) if co.batch > 0 => co.batch,
        _ => memory / 16,
    };
    let track = Track { copy, depth, haplotypes: haps, tables: tables.as_ref().map(|(r, c)| (r.prefix(), c.prefix())), batch, each };
    let c = with_code!(k, C => run::<C>(reads, &tabs, &names, &paths, prefix, (solid, solid_kmers), &pool, opts, track))?;
    drop(tabs);
    drop(temps);
    drop(tables);
    Ok(c)
}

/// What [`run`] makes of the copy-number track: the files, with their
/// options, depth and complete haplotypes; the depth of one copy and the
/// complete haplotypes for the caller's function; the tables to write for
/// it (when there is a track), of the assemblies' k-mers with their read
/// counts and of those in two or more copies with their copies; the bases
/// to profile at once; the caller's function.
struct Track<'a, 'f> {
    copy: Option<(&'a CopyOptions, f64, usize)>,
    depth: Option<f64>,
    haplotypes: usize,
    tables: Option<(&'a Path, &'a Path)>,
    batch: usize,
    each: Option<TrackFn<'f>>,
}

/// `prefix` with `s` appended to its last component.
fn with_suffix(prefix: &Path, s: &str) -> PathBuf {
    let mut p = prefix.as_os_str().to_os_string();
    p.push(s);
    PathBuf::from(p)
}

#[allow(clippy::too_many_arguments)]
fn run<C: Code>(
    reads: &Table,
    tabs: &[Table],
    names: &[String],
    paths: &[&Path],
    prefix: &Path,
    (solid, solid_kmers): (u32, u64),
    pool: &rayon::ThreadPool,
    opts: &CompOptions,
    mut track: Track,
) -> Result<Comp> {
    let k = reads.k();
    let asms: Vec<&FastkTable> = tabs.iter().map(|t| t.as_fastk()).collect();
    detail!("merging the reads' table with the assemblies'");
    let rounded = track.copy.map(|(_, d, _)| track::copies_rounded(d));
    let mut streams = match track.tables {
        Some((r, c)) => {
            let guess: u64 = asms.iter().map(|t| t.len()).sum();
            Some((KtabStream::create(r, k, 1, 1, guess)?, KtabStream::create(c, k, 1, 1, guess / 8)?))
        }
        None => None,
    };
    let check_every = if track.tables.is_some() { (solid_kmers / CHECK_KMERS).max(1) } else { 0 };
    let mut m = pool.install(|| merge::<C>(reads.as_fastk(), &asms, solid, pool.current_num_threads(), streams.as_mut().map(|(r, c)| (r, c)), rounded.as_deref(), check_every))?;
    if let Some((r, c)) = streams {
        r.finish()?;
        c.finish()?;
    }
    // the true counts of the reads' k-mers at the cap, for the track, and
    // the copies missing that they change
    let (capped, check) = (std::mem::take(&mut m.capped), std::mem::take(&mut m.check));
    let (over, recount) = if track.tables.is_some() {
        true_counts::<C>(reads, &capped, &check, opts, pool.current_num_threads())?.map_or((None, None), |(o, m)| (Some(o), m))
    } else {
        (None, None)
    };
    let exact = capped.is_empty() || over.is_some();
    if let (Some(o), Some((_, depth, _))) = (&over, track.copy) {
        let old = (MAX_COUNT as f64 / depth).round() as u64;
        for &(x, a) in &capped {
            let new = (o.get_bits(x.to_u128()).unwrap_or(MAX_COUNT as u64) as f64 / depth).round() as u64;
            let a = a as u64;
            if a == 0 {
                m.unassembled = m.unassembled + new - old;
            } else {
                m.missing_in = m.missing_in + new.saturating_sub(a) - old.saturating_sub(a);
            }
        }
    }
    let n = names.len();
    let mut out = Comp {
        k,
        reads: reads.name().to_string(),
        solid_threshold: solid,
        solid_kmers,
        assemblies: Vec::with_capacity(n),
        union_found: (n == 2).then(|| m.found[2]),
        union_spectra_cn: if n == 2 { m.cn[2].iter().map(|s| s.histogram(k)).collect() } else { Vec::new() },
        spectra_asm: if n == 2 {
            m.asm.iter().map(|s| s.histogram(k)).collect()
        } else {
            let mut shared = Spectrum::new();
            for s in &m.cn[0][1..6] {
                shared.absorb(s);
            }
            [&m.cn[0][0], &shared, &m.cn[0][6]].iter().map(|s| s.histogram(k)).collect()
        },
        copy: None,
    };
    let Merged { cn, found, distinct, ao, missing_in, unassembled, .. } = m;
    for (i, ao) in ao.into_iter().enumerate() {
        let lookup = Lookup::new(ao, k);
        let (qv_path, bed_path) = (with_suffix(prefix, &format!(".{}.qv", names[i])), with_suffix(prefix, &format!(".{}_only.bed", names[i])));
        let mut qvs = create(&qv_path)?;
        let mut bed = create(&bed_path)?;
        detail!("scanning the sequences of {}", names[i]);
        let s = pool.install(|| scan::<C>(paths[i], k, &lookup, opts.batch, (&mut qvs, &qv_path), (&mut bed, &bed_path)))?;
        finish(qvs, &qv_path)?;
        finish(bed, &bed_path)?;
        out.assemblies.push(AssemblyComp {
            name: names[i].clone(),
            sequences: s.sequences,
            kmers: s.kmers,
            unsupported: s.unsupported,
            distinct: distinct[i],
            found: found[i],
            spectra_cn: cn[i].iter().map(|s| s.histogram(k)).collect(),
        });
    }
    write_file(&with_suffix(prefix, ".qv"), |w| out.write_qv(w))?;
    write_file(&with_suffix(prefix, ".completeness.stats"), |w| out.write_completeness(w))?;
    for (i, name) in names.iter().enumerate() {
        write_file(&with_suffix(prefix, &format!(".{name}.spectra-cn.cni")), |w| out.write_spectra_cn(Some(i), w))?;
    }
    if n == 2 {
        write_file(&with_suffix(prefix, ".spectra-cn.cni"), |w| out.write_spectra_cn(None, w))?;
    }
    write_file(&with_suffix(prefix, ".spectra-asm.asmi"), |w| out.write_spectra_asm(w))?;
    if let Some((rp, cp)) = track.tables {
        let (ar, ac) = (Table::open(rp)?, Table::open(cp)?);
        let mut summaries = Vec::with_capacity(n);
        for (i, name) in names.iter().enumerate() {
            detail!("the copy-number track of {name}");
            let (each, info) = (&mut track.each, TrackInfo { assembly: i, depth: track.depth, haplotypes: track.haplotypes, true_counts: exact });
            let mut hand = |p: &TrackPiece| match each {
                Some(f) => f(&info, p),
                None => Ok(()),
            };
            let Some((co, depth, _)) = track.copy else {
                track::walk(paths[i], k, (&ar, &ac), over.as_ref(), track.batch, pool, &mut hand)?;
                continue;
            };
            let (wp, bp) = (with_suffix(prefix, &format!(".{name}.windows.tsv")), with_suffix(prefix, &format!(".{name}.copy.bed")));
            let (mut ww, mut bw) = (create(&wp)?, create(&bp)?);
            let mut cw = CopyWriter::new(name, k, depth, exact, co, opts.header.as_deref(), (&mut ww, &wp), (&mut bw, &bp))?;
            track::walk(paths[i], k, (&ar, &ac), over.as_ref(), track.batch, pool, &mut |p| {
                cw.piece(p)?;
                hand(p)
            })?;
            summaries.push(cw.finish()?);
            finish(ww, &wp)?;
            finish(bw, &bp)?;
        }
        if let Some((_, depth, haplotypes)) = track.copy {
            let t = CopyTrack {
                depth,
                haplotypes,
                cutoff: track::collapse_cutoff(depth),
                assemblies: summaries,
                assembled_missing: missing_in,
                unassembled,
                at_cap: capped.len() as u64,
                true_counts: exact,
                recount,
            };
            write_file(&with_suffix(prefix, ".copy.stats"), |w| {
                if let Some(h) = &opts.header {
                    writeln!(w, "{}", h.trim_end())?;
                }
                t.write_stats(w)
            })?;
            out.copy = Some(t);
        }
    }
    Ok(out)
}

fn create(path: &Path) -> Result<std::io::BufWriter<std::fs::File>> {
    let f = std::fs::File::create(path).map_err(|e| Error::io(path, e))?;
    Ok(std::io::BufWriter::with_capacity(1 << 20, f))
}

fn finish(mut w: std::io::BufWriter<std::fs::File>, path: &Path) -> Result<()> {
    w.flush().map_err(|e| Error::io(path, e))
}

/// Writes the file at `path` with `f`.
fn write_file(path: &Path, f: impl FnOnce(&mut std::io::BufWriter<std::fs::File>) -> std::io::Result<()>) -> Result<()> {
    let mut w = create(path)?;
    f(&mut w).map_err(|e| Error::io(path, e))?;
    finish(w, path)
}

/// `x` as C's `printf("%.<prec>f")` prints it: `inf`, `-inf`, `nan`, `-nan`.
fn c_float(x: f64, prec: usize) -> String {
    if x.is_nan() {
        if x.is_sign_negative() { "-nan" } else { "nan" }.to_string()
    } else if x.is_infinite() {
        if x > 0. { "inf" } else { "-inf" }.to_string()
    } else {
        format!("{x:.prec$}")
    }
}

/// The error rate (times `scale`) and QV columns; 0 of 0 gives `-nan`, as
/// MerquryFK's 0.0/0.0 does on x86-64.
fn qv_columns(unsupported: u64, total: u64, k: usize, scale: f64) -> String {
    match qv(unsupported, total, k) {
        Some((err, q)) => format!("{}\t{}", c_float(scale * err, 4), c_float(q, 1)),
        None => "-nan\t-nan".to_string(),
    }
}

impl Comp {
    /// Writes `.qv`: a header, then per assembly its name, unsupported and
    /// total k-mer positions, error rate (%) and QV; with two assemblies a
    /// `both` row of the sums.
    ///
    /// # Errors
    ///
    /// Writing fails.
    pub fn write_qv(&self, w: &mut impl Write) -> std::io::Result<()> {
        writeln!(w, "Assembly\tNo Support\tTotal\tError %\tQV")?;
        let (mut miss, mut tots) = (0, 0);
        for a in &self.assemblies {
            writeln!(w, "{}\t{}\t{}\t{}", a.name, a.unsupported, a.kmers, qv_columns(a.unsupported, a.kmers, self.k, 100.))?;
            miss += a.unsupported;
            tots += a.kmers;
        }
        if self.assemblies.len() == 2 {
            writeln!(w, "both\t{miss}\t{tots}\t{}", qv_columns(miss, tots, self.k, 100.))?;
        }
        Ok(())
    }

    /// Writes `.completeness.stats`: a header, then per assembly (and for
    /// both together, `NAME1+NAME2`) the solid read k-mers found in it, all
    /// solid read k-mers and the percentage.
    ///
    /// # Errors
    ///
    /// Writing fails.
    pub fn write_completeness(&self, w: &mut impl Write) -> std::io::Result<()> {
        writeln!(w, "Assembly\tRegion\tFound\tTotal\t% Covered")?;
        let total = self.solid_kmers;
        let pct = |found: u64| match total {
            // C's found / 0.0
            0 if found == 0 => "-nan".to_string(),
            0 => "inf".to_string(),
            _ => c_float(found as f64 / (0.01 * total as f64), 2),
        };
        for a in &self.assemblies {
            writeln!(w, "{}\t{}\t{}\t{total}\t{}", a.name, self.reads, a.found, pct(a.found))?;
        }
        if let Some(found) = self.union_found {
            let (a, b) = (&self.assemblies[0].name, &self.assemblies[1].name);
            writeln!(w, "{a}+{b}\t{}\t{found}\t{total}\t{}", self.reads, pct(found))?;
        }
        Ok(())
    }

    /// Writes a copy-number spectrum as `.spectra-cn.cni`: its seven
    /// histograms in FastK's layout, one after another. `Some(i)` is
    /// assembly `i`'s, `None` both assemblies'.
    ///
    /// # Errors
    ///
    /// Writing fails.
    pub fn write_spectra_cn(&self, which: Option<usize>, w: &mut impl Write) -> std::io::Result<()> {
        let hs = match which {
            Some(i) => &self.assemblies[i].spectra_cn,
            None => &self.union_spectra_cn,
        };
        for h in hs {
            h.write_to(&mut *w)?;
        }
        Ok(())
    }

    /// Writes the assembly spectrum as `.spectra-asm.asmi`: the number of
    /// k-mer classes (2 or 4, as an `i32`), the two assemblies' names (the
    /// one assembly's twice), each as an `i32` length and its bytes, then the
    /// histograms.
    ///
    /// # Errors
    ///
    /// Writing fails.
    pub fn write_spectra_asm(&self, w: &mut impl Write) -> std::io::Result<()> {
        let n = self.assemblies.len();
        let nhist: i32 = if n == 2 { 4 } else { 2 };
        w.write_all(&nhist.to_le_bytes())?;
        for a in [&self.assemblies[0], &self.assemblies[n - 1]] {
            w.write_all(&(a.name.len() as i32).to_le_bytes())?;
            w.write_all(a.name.as_bytes())?;
        }
        for h in &self.spectra_asm {
            h.write_to(&mut *w)?;
        }
        Ok(())
    }
}

/// A histogram over counts 1 to [`SPECTRUM_TOP`], binned as Logex bins:
/// counts at the top or above in its entry, 1 in the bottom one, each end
/// also summing the counts it holds.
#[derive(Clone)]
struct Spectrum {
    /// entries 1..=TOP (0 unused)
    h: Vec<u64>,
    ilow: u64,
    ihigh: u64,
}

impl Spectrum {
    const TOP: usize = SPECTRUM_TOP as usize;

    fn new() -> Spectrum {
        Spectrum { h: vec![0; Self::TOP + 1], ilow: 0, ihigh: 0 }
    }

    #[inline]
    fn add(&mut self, c: u32) {
        let c = c as usize;
        if c >= Self::TOP {
            self.h[Self::TOP] += 1;
            self.ihigh += c as u64;
        } else if c <= 1 {
            self.h[1] += 1;
            self.ilow += c as u64;
        } else {
            self.h[c] += 1;
        }
    }

    fn absorb(&mut self, o: &Spectrum) {
        for (a, b) in self.h.iter_mut().zip(&o.h) {
            *a += b;
        }
        self.ilow += o.ilow;
        self.ihigh += o.ihigh;
    }

    fn histogram(&self, k: usize) -> Histogram {
        let body = self.h[1..].iter().map(|&x| x as i64).collect();
        Histogram::from_parts(k, 1, SPECTRUM_TOP, body, self.ilow as i64, self.ihigh as i64)
    }
}

/// The merge's tallies: per assembly (then both together, with two) the
/// copy-number spectrum, the solid k-mers found and the distinct k-mers;
/// per assembly its k-mers not in the reads, in order; with two, the
/// assembly spectrum; for the copy-number track, the copies missing from
/// the assemblies of the k-mers they have and of those they lack, the
/// reads' k-mers at the cap with their copies in the assemblies, and some
/// solid k-mers below it with their read counts (to check a recount on).
struct Merged<C> {
    cn: Vec<Vec<Spectrum>>,
    found: Vec<u64>,
    distinct: Vec<u64>,
    ao: Vec<Vec<C>>,
    asm: Vec<Spectrum>,
    missing_in: u64,
    unassembled: u64,
    capped: Vec<(C, u32)>,
    check: Vec<(C, u16)>,
}

impl<C: Code> Merged<C> {
    fn new(n: usize) -> Merged<C> {
        let sets = if n == 2 { 3 } else { n };
        Merged {
            cn: vec![vec![Spectrum::new(); 7]; sets],
            found: vec![0; sets],
            distinct: vec![0; sets],
            ao: (0..n).map(|_| Vec::new()).collect(),
            asm: if n == 2 { vec![Spectrum::new(); 7] } else { Vec::new() },
            missing_in: 0,
            unassembled: 0,
            capped: Vec::new(),
            check: Vec::new(),
        }
    }

    /// One k-mer: `cs` holds its count in the reads, then in each assembly
    /// (0 where absent); `rounded[r]` is `round(r / c)` for the track.
    #[inline]
    fn add(&mut self, x: C, cs: &[u16], solid: u32, rounded: Option<&[u32]>) {
        let r = cs[0] as u32;
        let n = self.ao.len();
        if let Some(rounded) = rounded {
            let a: u32 = cs[1..].iter().map(|&a| a as u32).sum();
            let want = rounded[r as usize];
            if a == 0 {
                self.unassembled += want as u64;
            } else {
                self.missing_in += want.saturating_sub(a) as u64;
            }
        }
        for i in 0..n {
            let a = cs[1 + i] as u32;
            self.tally(i, r, a, solid);
            if a > 0 && r == 0 {
                self.ao[i].push(x);
            }
        }
        if n == 2 {
            let (a1, a2) = (cs[1] as u32, cs[2] as u32);
            // the union table's count, clipped as tables are
            self.tally(2, r, (a1 + a2).min(MAX_COUNT as u32), solid);
            let sp = &mut self.asm;
            if r > 0 {
                sp[(a1 > 0) as usize + 2 * (a2 > 0) as usize].add(r);
            } else if a1 > 0 && a2 > 0 {
                // a histogram bins the sum unclipped
                sp[4].add(a1 + a2);
            } else if a1 > 0 {
                sp[5].add(a1);
            } else if a2 > 0 {
                sp[6].add(a2);
            }
        }
    }

    /// MerquryFK's copy-number classes: reads only by read count, in the
    /// assembly 1-4 and 5+ times by read count, assembly only by its count.
    #[inline]
    fn tally(&mut self, set: usize, r: u32, a: u32, solid: u32) {
        let cn = &mut self.cn[set];
        if a == 0 {
            if r > 0 {
                cn[0].add(r);
            }
            return;
        }
        self.distinct[set] += 1;
        if r == 0 {
            cn[6].add(a);
        } else {
            cn[a.min(5) as usize].add(r);
            if r >= solid {
                self.found[set] += 1;
            }
        }
    }

    /// Adds the tallies of the next range of k-mer space.
    fn absorb(&mut self, o: Merged<C>) {
        for (a, b) in self.cn.iter_mut().zip(&o.cn) {
            for (x, y) in a.iter_mut().zip(b) {
                x.absorb(y);
            }
        }
        for (a, b) in self.found.iter_mut().zip(&o.found) {
            *a += b;
        }
        for (a, b) in self.distinct.iter_mut().zip(&o.distinct) {
            *a += b;
        }
        for (a, b) in self.ao.iter_mut().zip(o.ao) {
            a.extend(b);
        }
        for (x, y) in self.asm.iter_mut().zip(&o.asm) {
            x.absorb(y);
        }
        self.missing_in += o.missing_in;
        self.unassembled += o.unassembled;
        self.capped.extend(o.capped);
        self.check.extend(o.check);
    }
}

/// Entry bounds of `units` ranges of k-mer space (fewer for small tables),
/// cut at quantiles of the largest table: range `u` is `b[u][i]..b[u+1][i]`
/// in table `i`. Bounds that would not increase are left out (an FK-34
/// table's misplaced entry may sit at a quantile).
fn unit_bounds<C: Code>(fx: &[&FastkTable], units: usize) -> Vec<Vec<u64>> {
    let pivot = (0..fx.len()).fold(0, |p, a| if fx[a].len() > fx[p].len() { a } else { p });
    let plen = fx[pivot].len();
    let mut bounds: Vec<Vec<u64>> = vec![vec![0; fx.len()]];
    let mut last: Option<C> = None;
    let ends: Vec<u64> = fx.iter().map(|t| t.len()).collect();
    for u in 1..units {
        let p = (plen as u128 * u as u128 / units as u128) as u64;
        if p == 0 || p >= plen {
            continue;
        }
        let x = fx[pivot].entry::<C>(p).0;
        if last.is_some_and(|l| x <= l) {
            continue;
        }
        let b: Vec<u64> = fx.iter().map(|t| t.lower_bound(x)).collect();
        let prev = bounds.last().unwrap();
        if b.iter().zip(prev).any(|(a, p)| a < p) || b.iter().zip(&ends).any(|(a, e)| a > e) {
            continue;
        }
        last = Some(x);
        bounds.push(b);
    }
    bounds.push(ends);
    bounds.dedup();
    bounds
}

/// The reads' table merged with the assemblies', in ranges of k-mer space
/// on the current pool's threads, each reading its range in order with
/// its own file descriptors and big blocks (the reads' table may be tens of
/// GB on a network file system). With `out`, writes the assemblies' k-mers
/// in the reads with their read counts to the first table, and those in two
/// or more copies with their copies (summed) to the second, a wave of
/// ranges at a time; and keeps the reads' k-mers at the cap, and one in
/// about `check_every` of the solid ones below it ([`picked`]).
#[allow(clippy::too_many_arguments)]
fn merge<C: Code>(
    reads: &FastkTable,
    asms: &[&FastkTable],
    solid: u32,
    threads: usize,
    mut out: Option<(&mut KtabStream, &mut KtabStream)>,
    rounded: Option<&[u32]>,
    check_every: u64,
) -> Result<Merged<C>> {
    let mut tabs = vec![reads];
    tabs.extend_from_slice(asms);
    let biggest = tabs.iter().map(|t| t.len()).max().unwrap_or(0);
    // ranges of at least 4k entries, 16 per thread at most
    let mut units = ((biggest >> 12) as usize).clamp(1, 16 * threads.max(1));
    if out.is_some() {
        // ... and of at most about 4M assembly k-mers, whose entries for
        // `out` are held until their wave (two ranges a thread) is written
        let held: u64 = asms.iter().map(|t| t.len()).sum();
        units = units.max((held >> 22) as usize).min(1 << 16);
    }
    let bounds = unit_bounds::<C>(&tabs, units);
    let nunits = bounds.len() - 1;
    let wave = if out.is_some() { 2 * threads.max(1) } else { nunits.max(1) };
    let enc = out.as_ref().map(|(r, c)| (r.encoder(), c.encoder()));
    let eb = reads.entry_bytes() as u64;
    let progress = Progress::new("comparing", Some(reads.len() * eb), Unit::Bytes);
    let mut all = Merged::new(asms.len());
    for w in (0..nunits).step_by(wave) {
        let parts: Vec<(Merged<C>, Chunk, Chunk)> = (w..(w + wave).min(nunits))
            .into_par_iter()
            .map(|u| {
                let (from, to) = (&bounds[u], &bounds[u + 1]);
                let mut acc = Merged::new(asms.len());
                let (mut rb, mut rr, mut cb, mut cr) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
                merge_range::<C>(&tabs, from, to, |x, cs| {
                    acc.add(x, cs, solid, rounded);
                    if let Some((er, ec)) = &enc {
                        let a: u32 = cs[1..].iter().map(|&a| a as u32).sum();
                        if cs[0] > 0 && a > 0 {
                            er.put(x, cs[0], &mut rb, &mut rr);
                        }
                        if a >= 2 {
                            ec.put(x, a.min(MAX_COUNT as u32) as u16, &mut cb, &mut cr);
                        }
                        if cs[0] == MAX_COUNT {
                            acc.capped.push((x, a));
                        } else if cs[0] as u32 >= solid && picked(x, check_every) {
                            acc.check.push((x, cs[0]));
                        }
                    }
                });
                progress.add((to[0] - from[0]) * eb);
                (acc, (rb, rr), (cb, cr))
            })
            .collect();
        let (mut rs, mut cs) = (Vec::with_capacity(parts.len()), Vec::with_capacity(parts.len()));
        for (p, r, c) in parts {
            all.absorb(p);
            rs.push(r);
            cs.push(c);
        }
        if let Some((r, c)) = out.as_mut() {
            r.append(&rs)?;
            c.append(&cs)?;
        }
    }
    progress.finish();
    Ok(all)
}

/// Solid k-mers below the cap a recount is checked on (about as many).
const CHECK_KMERS: u64 = 2000;

/// Whether `x` is one of the k-mers kept one in `every` (0: none), by a
/// hash of its code, so the same whatever the ranges.
#[inline]
fn picked<C: Code>(x: C, every: u64) -> bool {
    let fmix = |mut h: u64| {
        h ^= h >> 33;
        h = h.wrapping_mul(0xff51_afd7_ed55_8ccd);
        h ^= h >> 33;
        h = h.wrapping_mul(0xc4ce_b9fe_1a85_ec53);
        h ^ (h >> 33)
    };
    let v = x.to_u128();
    every > 0 && fmix(v as u64 ^ fmix((v >> 64) as u64)).is_multiple_of(every)
}

/// The true counts of the reads' k-mers at the cap (`capped`, with their
/// copies): counted again in [`CompOptions::recount`], which must give
/// `check`'s k-mers (solid, below the cap) their table counts and `capped`'s
/// at least the cap, or be close to that ([`RecountMatch`], returned with
/// the counts then); else from the reads table's side file, which must hold
/// them all; `None` with neither, or with no k-mer at the cap.
fn true_counts<C: Code>(reads: &Table, capped: &[(C, u32)], check: &[(C, u16)], opts: &CompOptions, threads: usize) -> Result<Option<(Overflow, Option<RecountMatch>)>> {
    let k = reads.k();
    if capped.is_empty() {
        return Ok(None);
    }
    if opts.recount.is_empty() {
        let Some(o) = reads.overflow()? else {
            detail!(
                "{} read k-mers at the cap (32,767): their copies in the track are least values; give the read files with --recount for their true counts",
                capped.len()
            );
            return Ok(None);
        };
        let lack = capped.iter().filter(|(x, _)| o.get_bits(x.to_u128()).is_none()).count();
        if lack > 0 {
            return Err(Error::Invalid(format!(
                "the reads table's side file of true counts lacks {lack} of its {} k-mers at the cap: count the table again, or give its reads with --recount",
                capped.len()
            )));
        }
        detail!("true counts of the {} read k-mers at the cap from the table's side file", capped.len());
        return Ok(Some((o, None)));
    }
    detail!("counting the {} read k-mers at the cap again in the reads, with {} below it to check the files", capped.len(), check.len());
    let pairs = capped.iter().map(|&(x, _)| (x.to_u128(), 1)).chain(check.iter().map(|&(x, _)| (x.to_u128(), 1))).collect();
    let list = KmerList::from_codes(k, pairs);
    let counts = Counter::new(k)?.threads(threads).count_set_exact(KmerSet::List(&list), &opts.recount)?;
    let codes: Vec<u128> = list.iter().map(|(x, _)| x.bits()).collect();
    let at = |x: C| counts[codes.binary_search(&x.to_u128()).expect("a k-mer of the set")];
    let mut bad = check.iter().map(|&(x, r)| (x, r as u32, false)).chain(capped.iter().map(|&(x, _)| (x, MAX_COUNT as u32, true))).filter(|&(x, r, cap)| {
        let n = at(x);
        if cap { n < r } else { n != r }
    });
    let checked = (check.len() + capped.len()) as u64;
    let close = match bad.next() {
        None => None,
        Some((x, r, cap)) => {
            let differ = bad.count() as u64 + 1;
            let m = RecountMatch::of(check.iter().map(|&(x, r)| (at(x), r as u32)), checked, differ);
            if let Some(m) = m.filter(RecountMatch::close) {
                Some(m)
            } else {
                // how far off: the files' counts over the table's, below the cap
                let off = m.map_or(String::new(), |m| {
                    format!("; below the cap the files' counts are {:.4} times the table's at the median, {:.1}% of them within 1%", m.ratio, 100. * m.within)
                });
                return Err(Error::Invalid(format!(
                    "the --recount files are not the reads the table was made from, nor close to them: {differ} of the {checked} k-mers checked have other counts in them (e.g. {}: {}{r} in the table, {} in the files){off}; files are taken as close within 1% at the median with at least 75% of the k-mers within 1%",
                    Kmer::of_code(x, k),
                    if cap { "at least " } else { "" },
                    at(x)
                )));
            }
        }
    };
    let o = Overflow::from_pairs(k, capped.iter().map(|&(x, _)| (x.to_u128(), close.map_or(at(x) as u64, |m| m.true_count(at(x))))).collect());
    if let Some(m) = close {
        let low = capped.iter().filter(|&&(x, _)| at(x) < MAX_COUNT as u32).count();
        warning!(
            "the --recount files are close to the reads the table was made from, not the same: {} of the {} k-mers checked have other counts; below the cap the files' counts are {:.4} times the table's at the median, {:.1}% of them within 1%, so the true counts past the cap are divided by {:.4}{}",
            m.differ,
            m.checked,
            m.ratio,
            100. * m.within,
            m.ratio,
            if low > 0 { format!(" ({low} of them below the cap in the files stay at it)") } else { String::new() }
        );
    }
    let mut ns: Vec<u64> = o.iter().map(|(_, n)| n).collect();
    ns.sort_unstable();
    detail!(
        "true counts of the {} read k-mers at the cap: median {}, highest {} ({} k-mers below the cap checked)",
        ns.len(),
        ns[(ns.len() - 1) / 2],
        ns[ns.len() - 1],
        check.len()
    );
    Ok(Some((o, close)))
}

/// The ranges of k-mer space the depth of one copy is sampled from: 64,
/// each a 4096th of the largest table, so a 64th of its k-mers.
const SAMPLE_RANGES: (u64, u64) = (64, 4096);

/// Read counts of a sample of the assemblies' k-mers, by the copies they
/// hold (1 to 4, summed over the assemblies; [`track::CopySample`]): every
/// k-mer of 64 ranges of k-mer space, each a 4096th of the largest table,
/// at the middles of its 64 equal parts, on the current pool's threads (all
/// of it for small tables). Only the ranges' ends are looked up, a few
/// hundred reads of a table that may be cold on a network file system.
fn copy_sample<C: Code>(reads: &FastkTable, asms: &[&FastkTable]) -> track::CopySample {
    let mut tabs = vec![reads];
    tabs.extend_from_slice(asms);
    let (want, of) = SAMPLE_RANGES;
    let pivot = (0..tabs.len()).fold(0, |p, a| if tabs[a].len() > tabs[p].len() { a } else { p });
    let plen = tabs[pivot].len();
    let ranges: Vec<(Vec<u64>, Vec<u64>)> = if plen < want * of {
        vec![(vec![0; tabs.len()], tabs.iter().map(|t| t.len()).collect())]
    } else {
        (0..want)
            .filter_map(|j| {
                let p = plen / (2 * want) * (2 * j + 1);
                let (x, y) = (tabs[pivot].entry::<C>(p).0, tabs[pivot].entry::<C>(p + plen / of).0);
                // (a range starting at an entry's k-mer, not inside a split one)
                (x < y).then(|| (tabs.iter().map(|t| t.lower_bound(x)).collect(), tabs.iter().map(|t| t.lower_bound(y)).collect()))
            })
            .collect()
    };
    let empty = || vec![[0u64; 4]; MAX_COUNT as usize + 1];
    ranges
        .into_par_iter()
        .fold(empty, |mut acc, (from, to)| {
            merge_range::<C>(&tabs, &from, &to, |_, cs| {
                let a: u32 = cs[1..].iter().map(|&a| a as u32).sum();
                if cs[0] > 0 && (1..=4).contains(&a) {
                    acc[cs[0] as usize][a as usize - 1] += 1;
                }
            });
            acc
        })
        .reduce(empty, |mut a, b| {
            for (x, y) in a.iter_mut().zip(&b) {
                for (p, q) in x.iter_mut().zip(y) {
                    *p += q;
                }
            }
            a
        })
}

/// Merges entries `from[i]..to[i]` of up to three tables, calling `f(kmer,
/// counts)` once per distinct k-mer in order, with its count in each table
/// (0 where absent).
fn merge_range<C: Code>(tabs: &[&FastkTable], from: &[u64], to: &[u64], mut f: impl FnMut(C, &[u16])) {
    let n = tabs.len();
    debug_assert!(n <= 3);
    let mut cur: Vec<Stream<C>> = (0..n)
        .map(|i| {
            let block = if i == 0 { 1 << 17 } else { 1 << 15 };
            Stream::with_block(tabs[i], from[i], to[i], block).own_files()
        })
        .collect();
    let mut counts = [0u16; 3];
    loop {
        let mut best: Option<C> = None;
        for c in &cur {
            if c.live() {
                let x = c.head().0;
                if best.is_none_or(|b| x < b) {
                    best = Some(x);
                }
            }
        }
        let Some(x) = best else { return };
        for (i, c) in cur.iter_mut().enumerate() {
            if c.live() && c.head().0 == x {
                counts[i] = c.head().1;
                c.advance();
            } else {
                counts[i] = 0;
            }
        }
        f(x, &counts[..n]);
    }
}

/// A sorted set of k-mer codes with an index over their top bits, for
/// membership tests at every position of an assembly.
struct Lookup<C> {
    codes: Vec<C>,
    shift: u32,
    /// `starts[b]..starts[b + 1]`: the codes whose top bits are `b`
    starts: Vec<usize>,
}

impl<C: Code> Lookup<C> {
    fn new(codes: Vec<C>, k: usize) -> Lookup<C> {
        debug_assert!(codes.windows(2).all(|w| w[0] < w[1]));
        let bits = (usize::BITS - codes.len().leading_zeros()).clamp(1, 22).min(2 * k as u32);
        let shift = 2 * k as u32 - bits;
        let mut starts = vec![0usize; (1 << bits) + 1];
        for &x in &codes {
            starts[(x >> shift).index() + 1] += 1;
        }
        for b in 1..starts.len() {
            starts[b] += starts[b - 1];
        }
        Lookup { codes, shift, starts }
    }

    #[inline]
    fn contains(&self, x: C) -> bool {
        let b = (x >> self.shift).index();
        let (lo, hi) = (self.starts[b], self.starts[b + 1]);
        lo < hi && self.codes[lo..hi].binary_search(&x).is_ok()
    }
}

#[derive(Default)]
struct Scan {
    sequences: u64,
    kmers: u64,
    unsupported: u64,
}

/// A piece of a sequence: its valid positions, those not in the reads, and
/// their runs as BED intervals (k-mers that overlap or touch merged).
#[derive(Default)]
struct PieceScan {
    kmers: u64,
    unsupported: u64,
    runs: Vec<(u64, u64)>,
}

/// Positions of `seq`, the bases of positions `off..` of a sequence.
fn scan_piece<C: Code>(seq: &[u8], off: usize, k: usize, ao: &Lookup<C>) -> PieceScan {
    let mut s = PieceScan::default();
    let mut run: Option<(u64, u64)> = None;
    for_each_canonical::<C>(seq, k, |p, x| {
        s.kmers += 1;
        if ao.contains(x) {
            s.unsupported += 1;
            let x = (off + p) as u64;
            run = match run {
                Some((a, e)) if x <= e => Some((a, x + k as u64)),
                done => {
                    if let Some(r) = done {
                        s.runs.push(r);
                    }
                    Some((x, x + k as u64))
                }
            };
        }
    });
    if let Some(r) = run {
        s.runs.push(r);
    }
    s
}

/// Every sequence of the file at `path`: writes its line of `.ASM.qv` and
/// its runs of positions not in the reads to `_only.bed`, in batches of
/// about `batch` bases scanned on the current pool's threads.
fn scan<C: Code>(
    path: &Path,
    k: usize,
    ao: &Lookup<C>,
    batch: usize,
    (qvs, qv_path): (&mut dyn Write, &Path),
    (bed, bed_path): (&mut dyn Write, &Path),
) -> Result<Scan> {
    // positions per piece scanned by one thread: a batch in at least
    // 4 pieces per thread, each 4k to 1M
    let sub = (batch / (4 * rayon::current_num_threads())).clamp(1 << 12, 1 << 20);
    let progress = crate::seqs::reading(&[path]);
    let mut r = progress.opener(4).open(path).map_err(|e| Error::Input { path: path.to_path_buf(), source: e })?;
    let mut st = Scan::default();
    writeln!(qvs, "Assembly Only\tTotal\tError %\tQV").map_err(|e| Error::io(qv_path, e))?;
    let mut recs: Vec<Vec<u8>> = Vec::new();
    let mut done = false;
    while !done {
        let mut held = 0;
        while held < batch.max(1) {
            match r.next().map_err(|e| Error::Input { path: path.to_path_buf(), source: e })? {
                Some(rec) => {
                    let mut bases = Vec::new();
                    crate::seqs::push_bases(&rec, &mut bases);
                    // an empty record is a sequence with no positions, as
                    // in FastK since 059ec64 (1.2 merged it with the next)
                    held += bases.len();
                    recs.push(bases);
                }
                None => {
                    done = true;
                    break;
                }
            }
        }
        // pieces of at most `sub` positions: (record, first position, end)
        let pieces: Vec<(usize, usize, usize)> = recs
            .iter()
            .enumerate()
            .flat_map(|(i, s)| {
                let npos = (s.len() + 1).saturating_sub(k);
                (0..npos.max(1)).step_by(sub).map(move |a| (i, a, (a + sub).min(npos)))
            })
            .collect();
        let scans: Vec<PieceScan> = pieces
            .par_iter()
            .map(|&(i, a, b)| if a < b { scan_piece::<C>(&recs[i][a..b + k - 1], a, k, ao) } else { PieceScan::default() })
            .collect();
        let mut j = 0;
        for i in 0..recs.len() {
            let ord = st.sequences;
            let (mut kmers, mut miss) = (0u64, 0u64);
            let mut run: Option<(u64, u64)> = None;
            while j < pieces.len() && pieces[j].0 == i {
                let s = &scans[j];
                kmers += s.kmers;
                miss += s.unsupported;
                for &(a, e) in &s.runs {
                    run = match run {
                        Some((ra, re)) if a <= re => Some((ra, e)),
                        done => {
                            if let Some((ra, re)) = done {
                                writeln!(bed, "{ord}\t{ra}\t{re}").map_err(|e| Error::io(bed_path, e))?;
                            }
                            Some((a, e))
                        }
                    };
                }
                j += 1;
            }
            if let Some((ra, re)) = run {
                writeln!(bed, "{ord}\t{ra}\t{re}").map_err(|e| Error::io(bed_path, e))?;
            }
            writeln!(qvs, "{miss}\t{kmers}\t{}", qv_columns(miss, kmers, k, 1.)).map_err(|e| Error::io(qv_path, e))?;
            st.sequences += 1;
            st.kmers += kmers;
            st.unsupported += miss;
        }
        recs.clear();
    }
    progress.finish();
    Ok(st)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn recount_files_close_or_not() {
        // 9 of 10 agree, one 3% high: close, at ratio 1
        let m = RecountMatch::of((0..10).map(|i| (if i == 0 { 103 } else { 100 }, 100)), 12, 1).unwrap();
        assert!(m.close() && m.ratio == 1. && m.within == 0.9, "{m:?}");
        assert_eq!((m.true_count(40_000), m.true_count(32_000)), (40_000, MAX_COUNT as u64));
        // trimmed reads: every count 0.5% low, so the true counts go up by it
        let m = RecountMatch::of((0..10).map(|_| (995, 1000)), 10, 10).unwrap();
        assert!(m.close() && (m.ratio - 0.995).abs() < 1e-12, "{m:?}");
        assert_eq!(m.true_count(39_800), 40_000);
        // 2% low at the median: not close; nor with 70% within 1%
        assert!(!RecountMatch::of((0..10).map(|_| (98, 100)), 10, 10).unwrap().close());
        assert!(!RecountMatch::of((0..10).map(|i| (if i < 3 { 110 } else { 100 }, 100)), 10, 3).unwrap().close());
        assert_eq!(RecountMatch::of(std::iter::empty(), 5, 5), None);
    }

    #[test]
    fn c_style_floats() {
        assert_eq!(c_float(-f64::NAN, 4), "-nan");
        assert_eq!(c_float(f64::INFINITY, 1), "inf");
        assert_eq!(c_float(-10. * 1f64.log10(), 1), "-0.0");
        // (0.00025 is a little above the tie as a double: 0.0003 in C too)
        assert_eq!(c_float(0.000_25, 4), "0.0003");
        assert_eq!(qv_columns(0, 0, 31, 1.), "-nan\t-nan");
        assert_eq!(qv_columns(2970, 2970, 31, 1.), "1.0000\t-0.0");
        assert_eq!(qv_columns(0, 1, 31, 1.), "0.0000\tinf");
    }

    #[test]
    fn solid_threshold_stops_at_a_tie() {
        // MerquryFK stops where the histogram stops falling, a tie included
        let h = Histogram::from_counts(21, [(1, 50), (2, 20), (3, 20), (4, 30)]).unwrap();
        assert_eq!(solid_threshold(&h), (3, 50));
        // zeros tie too: a histogram that falls to empty entries stops there
        let h = Histogram::from_counts(21, [(1, 50), (2, 20)]).unwrap();
        assert_eq!(solid_threshold(&h), (4, 0));
    }

    #[test]
    fn names_as_merquryfk() {
        assert_eq!(assembly_name(Path::new("a/b/x.fa")), "x");
        assert_eq!(assembly_name(Path::new("x.fa.gz")), "x");
        assert_eq!(assembly_name(Path::new("x.fasta")), "x");
        // each suffix once, in order: .fa is checked before .fasta
        assert_eq!(assembly_name(Path::new("x.fasta.fa")), "x");
        assert_eq!(assembly_name(Path::new("x.fa.fasta")), "x.fa");
        assert_eq!(assembly_name(Path::new("x.FA")), "x.FA");
    }

    #[test]
    fn lookup_finds_its_codes() {
        let codes: Vec<u64> = (0..5000u64).map(|i| i * 7919 % (1 << 42)).collect::<std::collections::BTreeSet<_>>().into_iter().collect();
        let l = Lookup::new(codes.clone(), 21);
        for &x in &codes {
            assert!(l.contains(x));
            assert!(!l.contains(x + 1) || codes.binary_search(&(x + 1)).is_ok());
        }
        assert!(!Lookup::<u64>::new(Vec::new(), 21).contains(5));
    }

    /// A table past 64 ranges' worth of entries (262,144) is sampled in 64
    /// ranges, a 64th of its k-mers, each with its counts.
    #[test]
    fn copy_sample_takes_a_64th() {
        let dir = std::env::temp_dir().join(format!("mmkt-test-sample-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mut x = 7u64;
        let genome: Vec<u8> = (0..600_000)
            .map(|_| {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                b"ACGT"[(x >> 32) as usize % 4]
            })
            .collect();
        // read 3 times; the first 200 kb assembled once, the rest twice
        let asm = [&genome[..], &genome[200_000..]].concat();
        let reads = Counter::new(21).unwrap().threads(2).count_seqs([&genome, &genome, &genome]).unwrap();
        reads.write_table(dir.join("r"), &TableOptions::default()).unwrap();
        let held = Counter::new(21).unwrap().threads(2).count_seqs([&asm]).unwrap();
        held.write_table(dir.join("a"), &TableOptions::default()).unwrap();
        let (r, a) = (Table::open(dir.join("r")).unwrap(), Table::open(dir.join("a")).unwrap());
        let n = r.as_fastk().len();
        assert!(n > 2 * 262_144, "{n}");
        let s = copy_sample::<u64>(r.as_fastk(), &[a.as_fastk()]);
        let by: Vec<u64> = (0..4).map(|i| s.iter().map(|c| c[i]).sum()).collect();
        let total: u64 = by.iter().sum();
        assert!((total as f64 / (n as f64 / 64.) - 1.).abs() < 0.05, "{total} of {n}");
        assert_eq!(s[3][0] + s[3][1], total, "{by:?}");
        assert!((by[1] as f64 / by[0] as f64 - 2.).abs() < 0.3, "{by:?}");
        let _ = std::fs::remove_dir_all(&dir);
    }
}
