//! The copy-number track: at every k-mer position of the assemblies, the
//! k-mer's count in the reads against its copies in the assemblies, summed
//! over windows and cut into collapsed and expanded segments
//! (`mmkt comp --windows`).
//!
//! With `c` the depth of one copy, a k-mer seen `r` times in the reads is
//! in about `r / c` copies in the genome; with `a` copies in the
//! assemblies (one or both haplotypes, judged together), its *ratio*
//! `x = r / (c a)` is about 1 where the assemblies hold it as often as the
//! genome does, 2 or more where they hold fewer copies (collapsed: an rDNA
//! array or a satellite assembled as a few units, a duplication assembled
//! once) and about 0.5 where they hold more (expanded: a haplotype assembled
//! twice). This is Merfin's K\* (Formenti et al. 2022): with
//! `K_r = round(r / c)`, `K* = (K_r - a) / min(K_r, a)` is positive exactly
//! where `x` rounds above 1.
//!
//! [`comp_files`](super::comp_files) with [`CopyOptions`] writes, per
//! assembly `ASM`:
//!
//! | File | Holds |
//! |---|---|
//! | `PREFIX.ASM.windows.tsv` | one line per window of k-mer positions (as `mmkt windows`): the positions with a k-mer, those not in the reads, those at the count cap, the median copies `r / c` and ratio `x`, the share of positions with `x >= 2`, and the missing bases |
//! | `PREFIX.ASM.copy.bed` | the collapsed and expanded segments, 0-based, half-open, in bases: type, score, then the k-mers in it, their mean copies in the reads and in the assemblies, and its missing bases |
//!
//! and `PREFIX.copy.stats`, the totals per assembly. The text files start
//! with [`CompOptions::header`](super::CompOptions::header) if one is given.
//!
//! *Missing bases* are Merfin's: a k-mer the reads put in `K_r` copies and
//! the assemblies in `a < K_r` lacks `K_r - a` copies; each of its `a`
//! positions takes `(K_r - a) / a` of them, so the windows add up to the
//! copies missing from the assemblies of the k-mers they have. Read
//! k-mers in no assembly at all (`K_r` copies each, read errors having
//! `K_r = 0`) are in no window: `PREFIX.copy.stats` gives their sum.
//!
//! A position is *collapsed* if `x` is at least the cut-off `t =
//! max(1.5, 1 + 2 / sqrt(c))` ([`collapse_cutoff`]): halfway from one copy
//! to two, and at low depth two standard deviations of a one-copy count
//! above its mean. It is *expanded* if `x <= 1 / t`, the assemblies hold
//! its k-mer twice or more, and its read count is below the cap. A k-mer
//! held once is never expanded: a primary assembly of a heterozygous
//! genome holds each heterozygous k-mer once, read at half the depth of
//! its homozygous ones, and no depth fits both. A count at the cap is a
//! least value, so it can show a collapse, never an expansion (a satellite
//! the assembly holds a thousand times would otherwise look expanded).
//! Expanded segments are provisional: in high-copy repeats the reads can
//! fall short of the assembly's copies (HiFi reads under-represent some
//! repeats) with no copy too many. Each position scores +1 if it is
//! collapsed and -1 if not (a position with no k-mer, or none in the
//! reads, included), and the maximal scoring segments ([`Segmenter`])
//! scoring at least [`CopyOptions::min_score`] are the collapsed segments;
//! the same for expanded. A segment `s..e` of k-mer positions covers bases
//! `s..e + k - 1`.
//!
//! Judge both haplotypes of a diploid together (two assemblies): then a
//! k-mer on both haplotypes has `a = 2` and `r` about `2c`, one on one
//! haplotype `a = 1` and `r` about `c`, and `x` is about 1 for both. With
//! one assembly of a diploid, every k-mer the two haplotypes share would
//! look collapsed by half, so the depth for one assembly is that of all
//! its haplotypes together, as Merfin advises, and its heterozygous k-mers
//! (held once) have `x` about 0.5. A primary assembly with its haplotigs
//! (the second assembly with less than half the first's k-mers,
//! [`haplotypes`]) is judged as one assembly.
//!
//! The default depth is one of the candidates the reads' histogram gives,
//! its peaks' depths and their halves. [`one_copy_depth`] picks the one
//! nearest the read k-mers' total count over the assemblies' k-mers, so a
//! lone peak is taken for that of one haplotype or of both as the
//! assemblies say. [`comp_files`](super::comp_files) then reads a sample
//! of the assemblies' k-mers (a 64th of k-mer space, in 64 ranges across
//! it) with their read counts, and takes instead the candidate at which
//! the fewest of their positions would be collapsed or expanded, if that is
//! fewer by more than 2 points; twice the depth of one copy is a candidate
//! too. A histogram can mislead the first rule: in a heterozygous diploid
//! whose homozygous peak is too broad to be found (ToL's ieEcdTorr1), one
//! assembly's depth is twice the one peak's.
//!
//! Counts in a FastK table stop at 32,767, so `r / c` is too low for
//! k-mers past about 32,767 / c copies (some 1,000 at 30x): the `capped`
//! column counts the positions at the cap. With the true counts of the
//! reads' k-mers at the cap (from [`CompOptions::recount`](super::CompOptions::recount),
//! one more pass over the reads for a few thousand k-mers, or the table's
//! side file, [`over`](crate::over)), there are none: rDNA, satellites and
//! organelle DNA get their copies. Expect copy numbers to be right in rank
//! but 15-29% off in value (read-depth biases in repeats), and the collapse
//! cut-off to see a doubling at depth 15 and above.
//!
//! ```
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-track", std::process::id()));
//! # std::fs::create_dir_all(&dir)?;
//! use mmkt::comp::track::CopyOptions;
//! use mmkt::comp::{comp_files, CompOptions};
//! use mmkt::{Counter, Histogram, Table, TableOptions};
//!
//! let mut x = 3u64;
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
//! // a genome with a 1 kb repeat in 4 copies; the assembly has one
//! let rep = random(1000);
//! let (mut a, mut b, mut c, mut d, mut e) = (random(4000), random(3000), random(3000), random(3000), random(4000));
//! // distinct bases on either side of the copies (else k-mers across the
//! // repeat's ends are in several copies too)
//! for (s, x) in [(&mut a, b'A'), (&mut b, b'C'), (&mut c, b'G'), (&mut d, b'T')] {
//!     *s.last_mut().unwrap() = x;
//! }
//! for (s, x) in [(&mut b, b'A'), (&mut c, b'C'), (&mut d, b'G'), (&mut e, b'T')] {
//!     s[0] = x;
//! }
//! let genome = [&a, &rep, &b, &rep, &c, &rep, &d, &rep, &e].map(|s| s.as_slice()).concat();
//! let asm = [&a, &rep, &b, &c, &d, &e].map(|s| s.as_slice()).concat();
//! let reads = Counter::new(21)?.threads(2).count_seqs(vec![&genome; 10])?;
//! reads.write_table(dir.join("reads"), &TableOptions::default())?;
//! reads.write_hist(dir.join("reads"))?;
//! std::fs::write(dir.join("asm.fa"), [b">ctg1\n".as_slice(), &asm, b"\n"].concat())?;
//!
//! let (table, hist) = (Table::open(dir.join("reads"))?, Histogram::open(dir.join("reads"))?);
//! // one copy is seen 10 times; windows of 1000 positions
//! let copy = CopyOptions { window: 1000, depth: Some(10.), min_score: 100., ..Default::default() };
//! let opts = CompOptions { threads: 2, temp_dir: Some(dir.clone()), copy: Some(copy), ..Default::default() };
//! let c = comp_files(&table, &hist, &[("asm", dir.join("asm.fa"))], dir.join("out"), &opts)?;
//! // the repeat's 980 k-mers are collapsed 4-fold, 3 copies of each missing
//! let bed = std::fs::read_to_string(dir.join("out.asm.copy.bed"))?;
//! assert!(bed.ends_with("ctg1\t4000\t5000\tcollapsed\t980\t.\t980\t4.00\t1.00\t2940.0\n"), "{bed}");
//! let t = c.copy.unwrap();
//! assert_eq!((t.assemblies[0].collapsed_bases, t.assembled_missing), (1000, 2940));
//! let windows = std::fs::read_to_string(dir.join("out.asm.windows.tsv"))?;
//! assert!(windows.contains("\nctg1\t4000\t5000\t1000\t0\t0\t4.00\t4.000\t0.9800\t2940.0\n"), "{windows}");
//! # std::fs::remove_dir_all(&dir)?;
//! # Ok(()) }
//! ```

use std::io::Write;
use std::path::Path;

use rayon::prelude::*;

use super::segments::Segmenter;
use crate::profile::profile_arena;
use crate::over::Overflow;
use crate::{Error, Histogram, Kmer, Result, Sequences, Table, MAX_COUNT};

/// The value of [`TrackPiece::reads`] and [`TrackPiece::asm`] at a
/// position with no k-mer: a base other than a/c/g/t in its k bases.
pub const NO_KMER: u32 = u32::MAX;

/// A stretch of one sequence of an assembly with, at each k-mer position,
/// the k-mer's count in the reads and its copies in the assemblies. The
/// pieces of a sequence come in order and cover its positions; a sequence
/// with no positions (shorter than k) comes as one empty piece.
#[derive(Clone, Copy, Debug)]
pub struct TrackPiece<'a> {
    /// The sequence's number in its file, from 0.
    pub seq: usize,
    /// The sequence's name (its record's ID).
    pub name: &'a str,
    /// The sequence's length in bases.
    pub seq_len: usize,
    /// The k-mer position of the piece's first, from 0 in the sequence.
    pub offset: usize,
    /// At each position `offset + i`: the k-mer's count in the reads (0 if
    /// not there; at most 32,767 unless [`TrackInfo::true_counts`](super::TrackInfo::true_counts)),
    /// or [`NO_KMER`].
    pub reads: &'a [u32],
    /// At each position: the k-mer's count in each assembly (each at most
    /// 32,767), summed, at least 1; or [`NO_KMER`].
    pub asm: &'a [u32],
    /// The piece's bases as read (case kept, any letter): the
    /// `reads.len() + k - 1` from base `offset` on, so the next piece's
    /// first `k - 1` again; none in an empty piece.
    pub bases: &'a [u8],
}

/// What the copy-number track is made with ([`CompOptions::copy`](super::CompOptions::copy)).
/// The default: windows of 10,000 positions, the depth from the reads'
/// histogram, segments scoring at least 1,000, a sixteenth of
/// [`CompOptions::memory`](super::CompOptions::memory) in bases profiled
/// at once.
#[derive(Clone, Debug)]
pub struct CopyOptions {
    /// Window length in k-mer positions (windows side by side, the last of
    /// a sequence cut short).
    pub window: usize,
    /// The depth of one copy, `c`; `None`: chosen from the reads'
    /// histogram and a sample of the assemblies' k-mers (see the
    /// [module](self) docs).
    pub depth: Option<f64>,
    /// The least score of a segment written: its positions past the
    /// cut-off, less the others.
    pub min_score: f64,
    /// Bases of the assemblies looked up at once (0: a sixteenth of
    /// [`CompOptions::memory`](super::CompOptions::memory), as they take
    /// some 13 bytes each). Each batch reads the two temporary tables of
    /// the assemblies' k-mers through once, so larger batches are faster.
    pub batch: usize,
}

impl Default for CopyOptions {
    fn default() -> Self {
        CopyOptions { window: 10_000, depth: None, min_score: 1000., batch: 0 }
    }
}

/// The depth of one copy for assemblies with the k-mer histograms
/// `assemblies` (of their own k-mers, as [`Counter`](crate::Counter)
/// returns them): of one haplotype's copy for both haplotypes of a diploid
/// ([`haplotypes`] of their distinct k-mers is 2), of all haplotypes
/// together for one assembly.
///
/// The candidates are the depths of the reads' histogram's peaks
/// ([`Histogram::copy_depth`]) and their halves; the one chosen is the
/// nearest (on a log scale) to the read k-mers' total count (those past
/// the error valley and up to 2.5 times the highest peak, which leaves
/// out organelles and high-copy repeats) over the copies the haplotypes
/// hold of their k-mers in one or two copies (both assemblies' for two,
/// the larger's for one). In a diploid with both haplotypes and a lone
/// peak, that tells a homozygous peak (the depth is half of it) from a
/// heterozygous one (its homozygous peak too low to be found), and a
/// peak of duplicated k-mers from a homozygous one. `None` if the reads'
/// histogram has no peak.
///
/// ```
/// use mmkt::{comp::track::one_copy_depth, Histogram};
/// // a diploid: heterozygous k-mers at 15, homozygous at 30
/// let mut counts: Vec<(u64, u64)> = vec![(1, 5_000_000), (2, 400_000), (3, 50_000)];
/// for c in 4..120u64 {
///     let p = |m: f64, s: f64, n: f64| n * (-((c as f64 - m) / s).powi(2) / 2.).exp();
///     counts.push((c, (p(15., 4., 30_000.) + p(30., 5.5, 60_000.)) as u64 + 1));
/// }
/// let h = Histogram::from_counts(21, counts)?;
/// // each haplotype: the homozygous k-mers and half the heterozygous ones
/// let hap = Histogram::from_counts(21, [(1, 830_000 + 150_000), (2, 2_000)])?;
/// let both = one_copy_depth(&h, &[hap.clone(), hap.clone()]).unwrap();
/// let one = one_copy_depth(&h, &[hap]).unwrap();
/// assert!((14.0..16.5).contains(&both) && (one / both - 2.).abs() < 0.05, "{both} {one}");
/// # Ok::<(), mmkt::Error>(())
/// ```
pub fn one_copy_depth(hist: &Histogram, assemblies: &[Histogram]) -> Option<f64> {
    let cd = hist.copy_depth()?;
    let (cands, top) = candidates(&cd);
    let kmers: Vec<u64> = assemblies.iter().map(|h| h.distinct().max(0) as u64).collect();
    let haps = haplotypes(&kmers);
    // copies of the k-mers in one or two copies
    let low_copy = |h: &Histogram| {
        let mut u = h.clone();
        u.set_unique(true);
        (1..=2u32).filter(|&a| a >= u.low() && a < u.high()).map(|a| a as f64 * u.get(a).max(0) as f64).sum::<f64>()
    };
    let held = if haps == 2 {
        assemblies.iter().map(low_copy).sum()
    } else {
        assemblies.iter().zip(&kmers).max_by_key(|&(_, k)| *k).map_or(0., |(h, _)| low_copy(h))
    };
    let mut u = hist.clone();
    u.set_unique(true);
    let (solid, _) = super::solid_threshold(hist);
    let upper = 2.5 * top;
    let mass: f64 = u.iter().filter(|&(f, _)| f >= solid && f < u.high() && f as f64 <= upper).map(|(f, n)| f as f64 * n.max(0) as f64).sum();
    if held <= 0. || mass <= 0. {
        return Some(cd.depth * cd.highest_multiple(0.25) as f64 / haps as f64);
    }
    let want = mass / held;
    cands.into_iter().min_by(|a, b| (a / want).ln().abs().total_cmp(&(b / want).ln().abs()))
}

/// The candidates for the depth of one copy: the depths of the reads'
/// histogram's peaks and of one copy, and their halves; and the highest.
fn candidates(cd: &crate::peaks::CopyDepth) -> (Vec<f64>, f64) {
    let mut cands: Vec<f64> = cd.peaks.iter().filter_map(|&(_, m)| m).chain([1]).map(|m| cd.depth * m as f64).collect();
    let top = cands.iter().copied().fold(cd.depth, f64::max);
    cands.extend(cands.clone().into_iter().map(|c| c / 2.));
    (cands, top)
}

/// Read counts of a sample of the assemblies' k-mers by the copies the
/// assemblies hold: `n[r][a - 1]` k-mers read `r` times (up to the cap)
/// and held `a` times (1 to 4, summed over the assemblies).
pub(crate) type CopySample = Vec<[u64; 4]>;

/// With fewer sampled k-mers in the reads, [`one_copy_depth`]'s pick stands.
const MIN_SAMPLE: u64 = 10_000;

/// How much fewer positions off another candidate needs, as a share, to
/// replace [`one_copy_depth`]'s pick.
const MARGIN: f64 = 0.02;

/// The share of `sample`'s positions (a k-mer held `a` times is at `a`)
/// that would be collapsed or expanded at depth `c`, by the rules of
/// [`CopyWriter`].
pub(crate) fn off_share(sample: &[[u64; 4]], c: f64) -> f64 {
    let t = collapse_cutoff(c);
    let (mut off, mut all) = (0u64, 0u64);
    for (r, ns) in sample.iter().enumerate().skip(1) {
        for (i, &n) in ns.iter().enumerate() {
            let a = i as u64 + 1;
            let x = r as f64 / (c * a as f64);
            all += n * a;
            if x >= t || (a >= 2 && r < MAX_COUNT as usize && x <= 1. / t) {
                off += n * a;
            }
        }
    }
    if all == 0 { 0. } else { off as f64 / all as f64 }
}

/// The depth of one copy: [`one_copy_depth`]'s, or the candidate at which
/// the fewest of `sample`'s positions would be collapsed or expanded
/// ([`off_share`]) if fewer by more than [`MARGIN`]. The candidates are
/// [`one_copy_depth`]'s and twice the depth of one copy (a diploid's
/// homozygous peak, which a broad heterozygous one can hide). `None` if the
/// reads' histogram has no peak.
pub(crate) fn sampled_depth(hist: &Histogram, assemblies: &[Histogram], sample: &[[u64; 4]]) -> Option<f64> {
    let first = one_copy_depth(hist, assemblies)?;
    let n: u64 = sample.iter().skip(1).flatten().sum();
    let cd = hist.copy_depth()?;
    if n < MIN_SAMPLE {
        return Some(first);
    }
    let (mut cands, _) = candidates(&cd);
    cands.extend([first, 2. * cd.depth]);
    cands.sort_by(f64::total_cmp);
    cands.dedup_by(|a, b| (*a - *b).abs() < 1e-9);
    let shares: Vec<(f64, f64)> = cands.iter().map(|&c| (c, off_share(sample, c))).collect();
    let list: Vec<String> = shares.iter().map(|(c, s)| format!("{c:.2} ({:.1}%)", 100. * s)).collect();
    crate::runlog::detail!("depth of one copy: candidates, with the share of {n} sampled k-mers' positions off at each: {}", list.join(", "));
    let at_first = off_share(sample, first);
    let best = shares.iter().copied().min_by(|a, b| a.1.total_cmp(&b.1))?;
    Some(if at_first <= best.1 + MARGIN { first } else { best.0 })
}

/// The complete haplotypes in assemblies of `kmers` distinct k-mers each:
/// 2 for two of which the smaller has at least half the larger's k-mers
/// (both haplotypes of a diploid), else 1 (one assembly, or a primary with
/// its haplotigs).
///
/// ```
/// use mmkt::comp::track::haplotypes;
/// assert_eq!(haplotypes(&[3_100, 2_900]), 2);
/// assert_eq!(haplotypes(&[600, 70]), 1);
/// assert_eq!(haplotypes(&[600]), 1);
/// ```
pub fn haplotypes(kmers: &[u64]) -> usize {
    match kmers {
        [a, b] if 2 * (*a).min(*b) >= (*a).max(*b) && *a > 0 => 2,
        _ => 1,
    }
}

/// The collapse cut-off on the ratio `x` at depth `c`: `max(1.5, 1 + 2 /
/// sqrt(c))`. A position is expanded at `x` up to its inverse.
///
/// ```
/// use mmkt::comp::track::collapse_cutoff;
/// assert_eq!(collapse_cutoff(30.), 1.5);
/// assert_eq!(collapse_cutoff(4.), 2.);
/// ```
pub fn collapse_cutoff(depth: f64) -> f64 {
    (1. + 2. / depth.sqrt()).max(1.5)
}

/// The track's totals for one assembly ([`CopyTrack::assemblies`]).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct CopySummary {
    /// The assembly's name.
    pub name: String,
    /// Positions with a k-mer.
    pub kmers: u64,
    /// Those whose k-mer is not in the reads.
    pub unsupported: u64,
    /// Those whose k-mer's read count is at the cap (32,767), a least
    /// value: their copies are underestimated. None with true counts
    /// ([`CopyTrack::true_counts`]).
    pub capped: u64,
    /// The median ratio `x` over the positions, to 0.01 (the higher middle
    /// value; 20 for 20 or more), or `None` with no positions. About 1, or
    /// 0.5 to 0.8 in one assembly of a heterozygous genome (its
    /// heterozygous k-mers, held once, at 0.5).
    pub median_ratio: Option<f64>,
    /// Positions collapsed or expanded each on its own, before segments.
    /// More than a quarter of [`kmers`](Self::kmers) says the depth is not
    /// that of one copy.
    pub off: u64,
    /// Missing bases (the sum over the windows).
    pub missing: f64,
    /// Collapsed segments, and the bases they cover.
    pub collapsed: u64,
    /// The bases the collapsed segments cover.
    pub collapsed_bases: u64,
    /// Expanded segments.
    pub expanded: u64,
    /// The bases the expanded segments cover.
    pub expanded_bases: u64,
}

/// What the copy-number track found ([`Comp::copy`](super::Comp::copy)).
#[derive(Clone, Debug, PartialEq)]
pub struct CopyTrack {
    /// The depth of one copy used, `c`.
    pub depth: f64,
    /// The complete haplotypes the assemblies were judged to hold
    /// ([`haplotypes`]); `depth` is that of one of them.
    pub haplotypes: usize,
    /// The collapse cut-off on the ratio ([`collapse_cutoff`]).
    pub cutoff: f64,
    /// One per assembly.
    pub assemblies: Vec<CopySummary>,
    /// Copies missing from the assemblies of the k-mers they have: the sum
    /// of `K_r - a` over k-mers with `K_r > a >= 1` (the windows of all
    /// assemblies add up to it, but for rounding).
    pub assembled_missing: u64,
    /// Copies of the read k-mers in no assembly: the sum of `K_r` over them
    /// (Merfin's missing k-mers, read errors aside).
    pub unassembled: u64,
    /// The reads' k-mers at the cap (32,767) in their table.
    pub at_cap: u64,
    /// Whether their true counts were used (or there were none), from
    /// [`CompOptions::recount`](super::CompOptions::recount) or the table's
    /// side file; otherwise their copies, and the missing copies, are least
    /// values.
    pub true_counts: bool,
    /// How the [`--recount`](super::CompOptions::recount) files matched the
    /// reads' table when they were close to its reads, not the same, and
    /// the true counts were divided by their ratio; `None` when they matched
    /// exactly, or none were given.
    pub recount: Option<super::RecountMatch>,
}

impl CopyTrack {
    /// Writes `PREFIX.copy.stats`: a header, then per assembly its name,
    /// the depth and cut-off, the positions with a k-mer, not in the reads
    /// and at the count cap, the median ratio, the collapsed and expanded
    /// segments with the bases they cover, and the missing bases; then a
    /// line `(not assembled)` with the copies of the read k-mers in no
    /// assembly as its missing bases. With [`recount`](Self::recount), a
    /// line starting `#` before the header says how close the files were.
    ///
    /// # Errors
    ///
    /// Writing fails.
    pub fn write_stats(&self, w: &mut impl Write) -> std::io::Result<()> {
        if let Some(m) = &self.recount {
            writeln!(
                w,
                "# true counts past the cap from --recount files close to the table's reads, not the same: {} of {} k-mers checked differ; below the cap the files' counts are {:.4} times the table's at the median, {:.1}% within 1%; true counts divided by {:.4}",
                m.differ,
                m.checked,
                m.ratio,
                100. * m.within,
                m.ratio
            )?;
        }
        writeln!(
            w,
            "Assembly\tDepth\tCut-off\tK-mers\tNot in reads\tAt cap\tMedian ratio\tCollapsed\tCollapsed bp\tExpanded\tExpanded bp\tMissing"
        )?;
        for a in &self.assemblies {
            let med = a.median_ratio.map_or("NA".to_string(), |m| format!("{m:.2}"));
            writeln!(
                w,
                "{}\t{:.2}\t{:.2}\t{}\t{}\t{}\t{med}\t{}\t{}\t{}\t{}\t{:.0}",
                a.name, self.depth, self.cutoff, a.kmers, a.unsupported, a.capped, a.collapsed, a.collapsed_bases, a.expanded, a.expanded_bases, a.missing
            )?;
        }
        writeln!(w, "(not assembled)\t{:.2}\t{:.2}\t-\t-\t-\t-\t-\t-\t-\t-\t{}", self.depth, self.cutoff, self.unassembled)
    }
}

/// `round(r / c)` for every count `r` up to the cap.
pub(crate) fn copies_rounded(depth: f64) -> Vec<u32> {
    (0..=MAX_COUNT as u32).map(|r| (r as f64 / depth).round() as u32).collect()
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

/// Positions `off..off + len` of sequence `seq`, at `at` in the batch.
struct Piece {
    seq: usize,
    name: std::rc::Rc<str>,
    seq_len: usize,
    off: usize,
    len: usize,
    at: usize,
}

/// Every sequence of the file at `path` as [`TrackPiece`]s, in order: the
/// read counts from `ar` (the assemblies' k-mers in the reads, with their
/// read counts; those at the cap from `over` when given), the copies from
/// `ac` (those in two or more copies, with them; 1 for the others).
/// Profiles about `batch` bases at a time on `pool`; `each` runs on the
/// calling thread. Returns the number of sequences.
pub(crate) fn walk(
    path: &Path,
    k: usize,
    (ar, ac): (&Table, &Table),
    over: Option<&Overflow>,
    batch: usize,
    pool: &rayon::ThreadPool,
    each: &mut dyn FnMut(&TrackPiece) -> Result<()>,
) -> Result<u64> {
    let batch = batch.max(1 << 16).max(4 * k);
    let progress = crate::seqs::reading(&[path]);
    let ierr = |e| Error::Input { path: path.to_path_buf(), source: e };
    let mut r = progress.opener(4).open(path).map_err(ierr)?;
    let mut seqs = Sequences::new();
    let mut pieces: Vec<Piece> = Vec::new();
    let mut bufs = (Vec::new(), Vec::new());
    let mut nseq = 0usize;
    while let Some(rec) = r.next().map_err(ierr)? {
        let name: std::rc::Rc<str> = String::from_utf8_lossy(rec.id()).into();
        let mut bases = Vec::new();
        crate::seqs::push_bases(&rec, &mut bases);
        let seq = nseq;
        nseq += 1;
        let npos = (bases.len() + 1).saturating_sub(k);
        if npos == 0 {
            pieces.push(Piece { seq, name, seq_len: bases.len(), off: 0, len: 0, at: seqs.total_bases() });
            continue;
        }
        let mut off = 0;
        while off < npos {
            let room = batch.saturating_sub(seqs.total_bases()).max(1 << 16);
            let len = (npos - off).min(room);
            pieces.push(Piece { seq, name: name.clone(), seq_len: bases.len(), off, len, at: seqs.total_bases() });
            seqs.push(&bases[off..off + len + k - 1]);
            off += len;
            if seqs.total_bases() >= batch {
                run_batch(&seqs, &pieces, k, (ar, ac), over, pool, &mut bufs, each)?;
                seqs = Sequences::new();
                pieces.clear();
            }
        }
    }
    if !pieces.is_empty() {
        run_batch(&seqs, &pieces, k, (ar, ac), over, pool, &mut bufs, each)?;
    }
    progress.finish();
    Ok(nseq as u64)
}

/// Profiles a batch against the tables (counts at the cap from `over`) and
/// hands its pieces to `each`, in pieces of at most 16M positions.
#[allow(clippy::too_many_arguments)]
fn run_batch(
    seqs: &Sequences,
    pieces: &[Piece],
    k: usize,
    (ar, ac): (&Table, &Table),
    over: Option<&Overflow>,
    pool: &rayon::ThreadPool,
    (reads, asm): &mut (Vec<u32>, Vec<u32>),
    each: &mut dyn FnMut(&TrackPiece) -> Result<()>,
) -> Result<()> {
    const SUB: usize = 1 << 18;
    const MOST: usize = 1 << 24;
    let (rp, cp) = pool.install(|| (profile_arena(ar, seqs), profile_arena(ac, seqs)));
    let (rp, cp): (&[u16], &[u16]) = (&rp[..], &cp[..]);
    let arena = seqs.arena();
    for p in pieces {
        // an empty piece for a sequence with no positions
        let mut j = 0;
        loop {
            let len = (p.len - j).min(MOST);
            reads.clear();
            reads.resize(len, 0);
            asm.clear();
            asm.resize(len, 0);
            let pat = p.at + j;
            pool.install(|| {
                reads.par_chunks_mut(SUB).zip(asm.par_chunks_mut(SUB)).enumerate().for_each(|(ci, (rs, xs))| {
                    let at = pat + ci * SUB;
                    // a k-mer at q: k a/c/g/t bases from q on
                    let mut run = arena[at..at + k - 1].iter().fold(0usize, |n, &b| if ACGT[b as usize] { n + 1 } else { 0 });
                    for (i, (r, x)) in rs.iter_mut().zip(xs.iter_mut()).enumerate() {
                        run = if ACGT[arena[at + i + k - 1] as usize] { run + 1 } else { 0 };
                        if run >= k {
                            *r = rp[at + i] as u32;
                            if *r == MAX_COUNT as u32
                                && let Some(o) = over
                                && let Ok(y) = Kmer::from_bytes(&arena[at + i..at + i + k])
                            {
                                // (below NO_KMER)
                                *r = o.get_bits(y.canonical().bits()).map_or(*r, |n| n.min(NO_KMER as u64 - 1) as u32);
                            }
                            *x = (cp[at + i] as u32).max(1);
                        } else {
                            (*r, *x) = (NO_KMER, NO_KMER);
                        }
                    }
                })
            });
            let bases = if len == 0 { &arena[pat..pat] } else { &arena[pat..pat + len + k - 1] };
            each(&TrackPiece { seq: p.seq, name: &p.name, seq_len: p.seq_len, offset: p.off + j, reads, asm, bases })?;
            j += len;
            if j >= p.len {
                break;
            }
        }
    }
    Ok(())
}

/// A window being filled.
#[derive(Default)]
struct Window {
    kmers: u64,
    unsupported: u64,
    capped: u64,
    twice: u64,
    missing: f64,
    copies: Vec<f32>,
    ratios: Vec<f32>,
}

/// The sequence being read.
struct Current {
    seq: usize,
    name: String,
    npos: usize,
    /// The first position of the window being filled.
    start: usize,
    win: Window,
    collapsed: Segmenter,
    expanded: Segmenter,
}

/// Bins of the ratio, 0.01 wide, for its median (the last holds 20 and up).
const RATIO_BINS: usize = 2001;

/// Writes one assembly's windows and segments from its [`TrackPiece`]s.
pub(crate) struct CopyWriter<'w> {
    k: usize,
    window: usize,
    min_score: f64,
    cutoff: f32,
    /// `r / c` and `round(r / c)` by count, to the cap
    copies: Vec<f32>,
    rounded: Vec<u32>,
    depth: f64,
    /// whether counts are true counts, past the cap
    exact: bool,
    windows: (&'w mut dyn Write, &'w Path),
    bed: (&'w mut dyn Write, &'w Path),
    cur: Option<Current>,
    sum: CopySummary,
    ratio_bins: Vec<u64>,
}

impl<'w> CopyWriter<'w> {
    /// A writer for assembly `name` at one-copy depth `depth`, writing the
    /// header lines (after `header`, a provenance line, if given); `exact`
    /// if the pieces' read counts are true counts.
    #[allow(clippy::too_many_arguments)]
    pub(crate) fn new(
        name: &str,
        k: usize,
        depth: f64,
        exact: bool,
        opts: &CopyOptions,
        header: Option<&str>,
        windows: (&'w mut dyn Write, &'w Path),
        bed: (&'w mut dyn Write, &'w Path),
    ) -> Result<CopyWriter<'w>> {
        for (w, p, cols) in [
            (&mut *windows.0, windows.1, "#seq\tstart\tend\tkmers\tunsupported\tcapped\tcopies\tratio\tge2\tmissing"),
            (&mut *bed.0, bed.1, "#seq\tstart\tend\ttype\tscore\tstrand\tkmers\tcopies\tassembled\tmissing"),
        ] {
            if let Some(h) = header {
                writeln!(w, "{}", h.trim_end()).map_err(|e| Error::io(p, e))?;
            }
            writeln!(w, "{cols}").map_err(|e| Error::io(p, e))?;
        }
        Ok(CopyWriter {
            k,
            window: opts.window.max(1),
            min_score: opts.min_score,
            cutoff: collapse_cutoff(depth) as f32,
            copies: (0..=MAX_COUNT as u32).map(|r| (r as f64 / depth) as f32).collect(),
            rounded: copies_rounded(depth),
            depth,
            exact,
            windows,
            bed,
            cur: None,
            sum: CopySummary { name: name.to_string(), ..Default::default() },
            ratio_bins: vec![0; RATIO_BINS],
        })
    }

    /// Takes the next piece.
    pub(crate) fn piece(&mut self, p: &TrackPiece) -> Result<()> {
        if self.cur.as_ref().is_none_or(|c| c.seq != p.seq) {
            self.end_sequence()?;
            self.cur = Some(Current {
                seq: p.seq,
                name: p.name.to_string(),
                npos: (p.seq_len + 1).saturating_sub(self.k),
                start: 0,
                win: Window::default(),
                collapsed: Segmenter::new().min_score(self.min_score).sums(4),
                expanded: Segmenter::new().min_score(self.min_score).sums(4),
            });
        }
        let cur = self.cur.as_mut().unwrap();
        let (hi, lo) = (self.cutoff, 1. / self.cutoff);
        for (i, (&r, &a)) in p.reads.iter().zip(p.asm).enumerate() {
            let (col, exp, vals) = if r == NO_KMER {
                (-1., -1., [0.; 4])
            } else {
                let w = &mut cur.win;
                let a = a.max(1);
                let (copies, rounded) = match self.copies.get(r as usize) {
                    Some(&c) => (c, self.rounded[r as usize]),
                    // a true count past the cap
                    None => ((r as f64 / self.depth) as f32, (r as f64 / self.depth).round() as u32),
                };
                let ratio = copies / a as f32;
                let miss = rounded.saturating_sub(a) as f64 / a as f64;
                let capped = !self.exact && r >= MAX_COUNT as u32;
                w.kmers += 1;
                w.unsupported += (r == 0) as u64;
                w.capped += capped as u64;
                w.twice += (ratio >= 2.) as u64;
                w.missing += miss;
                w.copies.push(copies);
                w.ratios.push(ratio);
                self.ratio_bins[((ratio * 100.) as usize).min(RATIO_BINS - 1)] += 1;
                let col = if r > 0 && ratio >= hi { 1. } else { -1. };
                // held twice or more (a k-mer held once is never expanded),
                // its count not at the cap (a count at the cap is a least value)
                let exp = if r > 0 && !capped && a >= 2 && ratio <= lo { 1. } else { -1. };
                self.sum.off += (col > 0. || exp > 0.) as u64;
                (col, exp, [1., copies as f64, a as f64, miss])
            };
            cur.collapsed.push_values(col, &vals);
            cur.expanded.push_values(exp, &vals);
            let pos = p.offset + i;
            if pos + 1 - cur.start == self.window {
                write_window(&mut self.windows, &mut self.sum, &cur.name, cur.start, pos + 1, &mut cur.win)?;
                cur.start = pos + 1;
            }
        }
        Ok(())
    }

    /// Writes the last window and the segments of the sequence being read.
    fn end_sequence(&mut self) -> Result<()> {
        let Some(mut cur) = self.cur.take() else { return Ok(()) };
        if cur.start < cur.npos {
            write_window(&mut self.windows, &mut self.sum, &cur.name, cur.start, cur.npos, &mut cur.win)?;
        }
        let mut segs: Vec<(&str, _, Vec<f64>)> = Vec::new();
        segs.extend(cur.collapsed.finish_with_sums().into_iter().map(|(s, v)| ("collapsed", s, v)));
        segs.extend(cur.expanded.finish_with_sums().into_iter().map(|(s, v)| ("expanded", s, v)));
        segs.sort_by_key(|(_, s, _)| (s.start, s.end));
        let (w, path) = (&mut self.bed.0, self.bed.1);
        for (kind, s, v) in segs {
            let (start, end) = (s.start, s.end + self.k - 1);
            let n = v[0].max(1.);
            writeln!(w, "{}\t{start}\t{end}\t{kind}\t{:.0}\t.\t{}\t{:.2}\t{:.2}\t{:.1}", cur.name, s.score, v[0], v[1] / n, v[2] / n, v[3])
                .map_err(|e| Error::io(path, e))?;
            if kind == "collapsed" {
                self.sum.collapsed += 1;
                self.sum.collapsed_bases += (end - start) as u64;
            } else {
                self.sum.expanded += 1;
                self.sum.expanded_bases += (end - start) as u64;
            }
        }
        Ok(())
    }

    /// Ends the last sequence and gives the assembly's totals.
    pub(crate) fn finish(mut self) -> Result<CopySummary> {
        self.end_sequence()?;
        let n: u64 = self.ratio_bins.iter().sum();
        if n > 0 {
            let mut seen = 0;
            for (b, &c) in self.ratio_bins.iter().enumerate() {
                seen += c;
                if seen > n / 2 {
                    self.sum.median_ratio = Some(b as f64 / 100.);
                    break;
                }
            }
        }
        Ok(self.sum)
    }
}

/// The median of `v` (the higher middle value), reordering it.
fn median(v: &mut [f32]) -> Option<f32> {
    if v.is_empty() {
        return None;
    }
    let m = v.len() / 2;
    Some(*v.select_nth_unstable_by(m, |a, b| a.total_cmp(b)).1)
}

/// Writes window `start..end` of sequence `name` and starts the next.
fn write_window(out: &mut (&mut dyn Write, &Path), sum: &mut CopySummary, name: &str, start: usize, end: usize, w: &mut Window) -> Result<()> {
    let fmt = |x: Option<f32>, p: usize| x.map_or("NA".to_string(), |x| format!("{x:.p$}"));
    let twice = (w.kmers > 0).then(|| w.twice as f32 / w.kmers as f32);
    writeln!(
        out.0,
        "{name}\t{start}\t{end}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.1}",
        w.kmers,
        w.unsupported,
        w.capped,
        fmt(median(&mut w.copies), 2),
        fmt(median(&mut w.ratios), 3),
        fmt(twice, 4),
        w.missing
    )
    .map_err(|e| Error::io(out.1, e))?;
    sum.kmers += w.kmers;
    sum.unsupported += w.unsupported;
    sum.capped += w.capped;
    sum.missing += w.missing;
    let (copies, ratios) = (std::mem::take(&mut w.copies), std::mem::take(&mut w.ratios));
    *w = Window { copies, ratios, ..Default::default() };
    w.copies.clear();
    w.ratios.clear();
    Ok(())
}
