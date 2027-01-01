//! Organelle-level read depth in an assembly: the sequences the reads cover
//! as deeply as an organelle, the stretches of the other sequences they
//! cover so, and whether reads cross each stretch's ends.
//!
//! A cell holds tens to thousands of copies of its mitochondrion and
//! plastid, so their k-mers' read counts are tens to thousands of times
//! the nuclear depth: the read count of a k-mer on every haplotype, the
//! nuclear coverage (Oatk's README sets its coverage threshold at 5 to 10
//! times that) and mmom's depth over all copies.
//! Organelle DNA inside a nuclear sequence has the same counts where its
//! k-mers are also the organelle's. That is a young insertion (a NUMT or
//! NUPT, read from the organelle too), or organelle DNA the assembly joined
//! into a nuclear sequence, which no molecule has. The k-mers that cross
//! each end of such a stretch tell the two apart: reads from the place
//! itself hold them, at about the nuclear depth, for a real insertion; no
//! read holds them for a join the assembly made. mmom finds insertions by
//! their homology to the organelle and tests each end the same way; this
//! scan needs no alignment, so it also finds organelle DNA that is not
//! like the assembled organelle, and whole organelle copies among the
//! nuclear sequences.
//!
//! [`OrganelleScan`] takes the read count at every k-mer position,
//! sequence by sequence, in pieces ([`TrackPiece`], which carry their
//! bases):
//! - A position is at organelle level when its k-mer's read count is at
//!   least [`multiple`](OrganelleOptions::multiple) times the nuclear
//!   depth (5, the low end of Oatk's advice) and,
//!   when the organelles' sequences are known ([`Organelles`]), the k-mer is
//!   one of theirs. Without them, deep nuclear repeats (satellites, rDNA)
//!   are at organelle level too.
//! - Stretches are the maximal-scoring segments ([`Segmenter`]) of the
//!   positions with +1 for one at organelle level and minus
//!   [`penalty`](OrganelleOptions::penalty) for any other. A stretch never
//!   crosses a position with no k-mer (a run of N) or more than
//!   [`max_gap`](OrganelleOptions::max_gap) positions in a row not at
//!   organelle level (two insertions with nuclear sequence between them stay
//!   two), and is reported if it is at least
//!   [`min_bases`](OrganelleOptions::min_bases) long and not in an
//!   organelle's own sequence.
//! - Each end of a stretch is judged by the k - 1 k-mers that cross it
//!   ([`Junction`]), by mmom's rules: no join to test if fewer than half of
//!   them are k-mers (the stretch reaches the sequence's end or an N run);
//!   `unsupported` if a quarter or more of those are not in the reads; else
//!   `deep` if their median count is at organelle level, `supported` if
//!   below. The stretch is then `chimeric`, an `insertion`, `no_join` or
//!   `unclear` ([`StretchCall`]).
//! - Every sequence gets a row ([`SequenceDepth`]): its median read count,
//!   the share of its k-mers that are the organelles' and of its positions
//!   at organelle level, and a call ([`SequenceCall`]): an organelle's own
//!   sequence, one at organelle depth throughout (a copy of an organelle
//!   among the nuclear sequences), one as deep but not of organelle k-mers,
//!   or nuclear.
//!
//! FastK's counts stop at 32,767: a fifth of plant plastids have half their
//! k-mers there. Such counts still pass the organelle level, so the calls
//! hold; the medians are then lower bounds.
//!
//! ```
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! use std::collections::HashMap;
//! use mmkt::comp::organelle::{OrganelleOptions, OrganelleScan, Organelles, StretchCall};
//! use mmkt::comp::track::{TrackPiece, NO_KMER};
//! use mmkt::Kmer;
//!
//! let mut x = 7u64;
//! let mut random = |n: usize| -> Vec<u8> {
//!     (0..n).map(|_| { x ^= x << 13; x ^= x >> 7; x ^= x << 17; b"ACGT"[(x >> 32) as usize % 4] }).collect()
//! };
//! let (k, mito, left, right) = (21, random(4000), random(3000), random(3000));
//! // a nuclear sequence holding 1,000 bases of the mitochondrion
//! let nuclear = [&left[..], &mito[1000..2000], &right[..]].concat();
//!
//! // read counts: 30 for each copy of a nuclear k-mer, 3,000 for a mitochondrial one
//! let mut counts: HashMap<u128, u32> = HashMap::new();
//! for (seq, depth) in [(&nuclear, 30), (&mito, 3000)] {
//!     for w in seq.windows(k) {
//!         *counts.entry(Kmer::from_bytes(w)?.canonical().bits()).or_default() += depth;
//!     }
//! }
//! let reads: Vec<u32> = nuclear.windows(k).map(|w| counts[&Kmer::from_bytes(w).unwrap().canonical().bits()]).collect();
//! let asm = vec![1; reads.len()];
//!
//! let organelles = Organelles::from_seqs(k, [("chrM", "mito", &mito[..])])?;
//! let mut scan = OrganelleScan::new(k, 30.0, Some(&organelles), None, OrganelleOptions::default())?;
//! let piece = TrackPiece { seq: 0, name: "chr1", seq_len: nuclear.len(), offset: 0, reads: &reads, asm: &asm, bases: &nuclear };
//! scan.push(&piece)?;
//! let found = scan.finish();
//! assert_eq!(found.stretches.len(), 1);
//! let s = &found.stretches[0];
//! assert!(s.start.abs_diff(3000) <= 1 && s.end.abs_diff(4000) <= 1);
//! assert_eq!(s.call, StretchCall::Insertion); // the reads cross both ends
//! # let _ = NO_KMER;
//! # Ok(()) }
//! ```

use std::collections::{HashMap, VecDeque};
use std::fmt;
use std::io::Write;
use std::path::Path;

use super::segments::{Segment, Segmenter};
use super::track::{TrackPiece, NO_KMER};
use super::Lookup;
use crate::kmer::{check_k, for_each_canonical, Code};
use crate::{Error, Kmer, Result, MAX_COUNT};

/// The default organelle level, in multiples of the nuclear depth: the low
/// end of the 5 to 10 times the nuclear coverage Oatk's README advises for
/// its coverage threshold.
pub const MULTIPLE: f64 = 5.0;

/// The default score of a position not at organelle level (one at it
/// scores 1): a stretch holds over a fifth of its positions at organelle
/// level, so it runs on over the k-mers a substitution breaks.
pub const PENALTY: f64 = 0.25;

/// The default shortest stretch reported, in bases.
pub const MIN_BASES: usize = 100;

/// The default longest run of positions not at organelle level inside a
/// stretch: a longer one splits it.
pub const MAX_GAP: usize = 1000;

/// An end is `unsupported` when this share or more of its crossing k-mers
/// are not in the reads (mmom's rule).
pub const UNSUPPORTED: f64 = 0.25;

/// A sequence at organelle depth needs this share of its positions at
/// organelle level to be called a copy of an organelle.
pub const WHOLE: f64 = 0.5;

/// Settings of an [`OrganelleScan`]. The default: level 5 times the nuclear
/// depth, penalty 0.25, no more than 1,000 positions in a row below the
/// level inside a stretch, stretches of 100 bases or more.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OrganelleOptions {
    /// Organelle level: a read count of at least this many times the
    /// nuclear depth ([`MULTIPLE`]).
    pub multiple: f64,
    /// The score of a position not at organelle level, subtracted (one at
    /// it scores 1; [`PENALTY`]).
    pub penalty: f64,
    /// The shortest stretch reported, in bases ([`MIN_BASES`]).
    pub min_bases: usize,
    /// The longest run of k-mer positions not at organelle level inside a
    /// stretch ([`MAX_GAP`]): a longer one splits it, as a run of N does.
    pub max_gap: usize,
}

impl Default for OrganelleOptions {
    fn default() -> Self {
        OrganelleOptions { multiple: MULTIPLE, penalty: PENALTY, min_bases: MIN_BASES, max_gap: MAX_GAP }
    }
}

/// The organelle a FASTA header's description names, if any: `mito` for
/// mitochondrial names, `plastid` for plastid ones (chloroplast,
/// apicoplast and the like), else the name in lower case. INSDC releases,
/// ToL's among them, say `organelle: mitochondrion` or `organelle:
/// plastid:chloroplast`; other descriptions are read for the words
/// mitochondrion, mitochondrial, mitogenome, chloroplast, plastid or
/// plastome. These are mmom's rules.
///
/// ```
/// use mmkt::comp::organelle::organelle_of;
/// assert_eq!(organelle_of("Neogale vison genome assembly, organelle: mitochondrion").as_deref(), Some("mito"));
/// assert_eq!(organelle_of("Acer genome assembly, organelle: plastid:chloroplast").as_deref(), Some("plastid"));
/// assert_eq!(organelle_of("Homo sapiens mitochondrion, complete genome").as_deref(), Some("mito"));
/// assert_eq!(organelle_of("Acer genome assembly, chromosome: 10"), None);
/// ```
pub fn organelle_of(desc: &str) -> Option<String> {
    let lower = desc.to_ascii_lowercase();
    if let Some(i) = lower.find("organelle:") {
        let rest = lower[i + "organelle:".len()..].trim_start();
        let word = rest.split([',', ';']).next().unwrap_or("").split_whitespace().next().unwrap_or("");
        return (!word.is_empty()).then(|| canonical(word));
    }
    let (mut mito, mut plastid) = (false, false);
    for w in lower.split(|c: char| !c.is_ascii_alphanumeric()) {
        match w {
            "mitochondrion" | "mitochondrial" | "mitogenome" => mito = true,
            "chloroplast" | "plastid" | "plastome" => plastid = true,
            _ => {}
        }
    }
    match (mito, plastid) {
        (true, false) => Some("mito".into()),
        (false, true) => Some("plastid".into()),
        _ => None,
    }
}

/// `mito`, `plastid` or the name itself for an organelle's name; a
/// qualified name (`plastid:chloroplast`) goes by its first part.
fn canonical(name: &str) -> String {
    let lower = name.trim().to_ascii_lowercase();
    match lower.split(':').next().unwrap_or("").trim() {
        "mitochondrion" | "mitochondria" | "mitochondrial" | "mitogenome" | "mito" | "mt" | "mtdna" | "kinetoplast" => "mito".into(),
        "plastid" | "plastome" | "chloroplast" | "pltd" | "pt" | "cp" | "apicoplast" | "chromoplast" | "cyanelle" | "leucoplast" => {
            "plastid".into()
        }
        other => other.chars().map(|c| if c.is_ascii_alphanumeric() || c == '_' || c == '-' { c } else { '_' }).collect(),
    }
}

/// One organelle sequence of an [`Organelles`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct OrganelleRecord {
    /// The index of its file among those read (0 for
    /// [`from_seqs`](Organelles::from_seqs)).
    pub file: usize,
    /// Its ordinal in that file, from 0.
    pub seq: usize,
    /// Its name (the header up to the first space or tab).
    pub name: String,
    /// The organelle: `mito`, `plastid` or another name ([`organelle_of`]).
    pub organelle: String,
    /// Its length in bases.
    pub len: usize,
}

enum Codes {
    Small(Lookup<u64>),
    Large(Lookup<u128>),
}

/// The organelles' sequences, as the k-mers [`OrganelleScan`] tells
/// organelle DNA from other deep sequence by, and the records they came
/// from.
pub struct Organelles {
    k: usize,
    codes: Codes,
    distinct: usize,
    records: Vec<OrganelleRecord>,
}

impl fmt::Debug for Organelles {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Organelles").field("k", &self.k).field("distinct", &self.distinct).field("records", &self.records).finish()
    }
}

impl Organelles {
    /// The k-mers of `seqs`, each `(name, organelle, bases)` (any case;
    /// positions with other letters have no k-mer), as records of file 0
    /// numbered in order.
    ///
    /// # Errors
    ///
    /// If `k` is not one mmkt counts ([`MIN_K`](crate::MIN_K) to
    /// [`MAX_K`](crate::MAX_K)).
    pub fn from_seqs<'s>(k: usize, seqs: impl IntoIterator<Item = (&'s str, &'s str, &'s [u8])>) -> Result<Organelles> {
        check_k(k)?;
        let (mut records, mut bases) = (Vec::new(), Vec::new());
        for (i, (name, organelle, b)) in seqs.into_iter().enumerate() {
            records.push(OrganelleRecord { file: 0, seq: i, name: name.into(), organelle: organelle.into(), len: b.len() });
            bases.push(b.to_vec());
        }
        Ok(Organelles::build(k, &bases, records))
    }

    /// The organelle sequences of FASTA or FASTQ files (any compression):
    /// in each of `assemblies`, the records whose description names an
    /// organelle ([`organelle_of`]); in each of `extra`, every record (its
    /// organelle from its description, else `organelle`). Files are numbered
    /// in that order, `assemblies` first, for [`OrganelleRecord::file`] and
    /// [`OrganelleScan::new`].
    ///
    /// # Errors
    ///
    /// If `k` is not one mmkt counts, or a file cannot be read.
    pub fn read<P: AsRef<Path>, Q: AsRef<Path>>(k: usize, assemblies: &[P], extra: &[Q], threads: usize) -> Result<Organelles> {
        check_k(k)?;
        let files = assemblies.iter().map(|p| (p.as_ref(), false)).chain(extra.iter().map(|p| (p.as_ref(), true)));
        let (mut records, mut bases) = (Vec::new(), Vec::new());
        for (f, (path, all)) in files.enumerate() {
            let mut r = mmft::OpenOptions::new().threads(threads.max(1)).open(path).map_err(|e| Error::Input { path: path.to_path_buf(), source: e })?;
            let mut seq = 0;
            while let Some(rec) = r.next().map_err(|e| Error::Input { path: path.to_path_buf(), source: e })? {
                let desc = rec.desc().map(String::from_utf8_lossy).unwrap_or_default();
                let organelle = match organelle_of(&desc) {
                    Some(o) => Some(o),
                    None if all => Some("organelle".to_string()),
                    None => None,
                };
                if let Some(organelle) = organelle {
                    let mut b = Vec::new();
                    crate::seqs::push_bases(&rec, &mut b);
                    let name = String::from_utf8_lossy(rec.id()).into_owned();
                    records.push(OrganelleRecord { file: f, seq, name, organelle, len: b.len() });
                    bases.push(b);
                }
                seq += 1;
            }
        }
        Ok(Organelles::build(k, &bases, records))
    }

    fn build(k: usize, bases: &[Vec<u8>], records: Vec<OrganelleRecord>) -> Organelles {
        fn codes_of<C: Code>(k: usize, bases: &[Vec<u8>]) -> Vec<C> {
            let mut v = Vec::new();
            for b in bases {
                for_each_canonical::<C>(b, k, |_, x| v.push(x));
            }
            v.sort_unstable();
            v.dedup();
            v
        }
        let (codes, distinct) = if k <= 32 {
            let v = codes_of::<u64>(k, bases);
            let n = v.len();
            (Codes::Small(Lookup::new(v, k)), n)
        } else {
            let v = codes_of::<u128>(k, bases);
            let n = v.len();
            (Codes::Large(Lookup::new(v, k)), n)
        };
        Organelles { k, codes, distinct, records }
    }

    /// The k-mer length.
    pub fn k(&self) -> usize {
        self.k
    }

    /// Distinct k-mers (canonical) in the organelle sequences.
    pub fn distinct(&self) -> usize {
        self.distinct
    }

    /// The organelle sequences, in the order read.
    pub fn records(&self) -> &[OrganelleRecord] {
        &self.records
    }

    /// Whether there are no organelle k-mers (no organelle sequence found, or
    /// none of k bases or more).
    pub fn is_empty(&self) -> bool {
        self.distinct == 0
    }

    /// Whether a k-mer (either orientation) is an organelle's.
    ///
    /// # Panics
    ///
    /// If `kmer.k()` is not [`k`](Organelles::k).
    pub fn contains(&self, kmer: Kmer) -> bool {
        assert_eq!(kmer.k(), self.k, "k-mer length differs from the organelles' k");
        let x = kmer.canonical();
        match &self.codes {
            Codes::Small(l) => l.contains(x.code::<u64>()),
            Codes::Large(l) => l.contains(x.code::<u128>()),
        }
    }

    /// Whether the k-mer at each position of `bases` is an organelle's, into
    /// `out` (false for a position with no k-mer).
    fn mark(&self, bases: &[u8], out: &mut Vec<bool>) {
        out.clear();
        out.resize((bases.len() + 1).saturating_sub(self.k), false);
        match &self.codes {
            Codes::Small(l) => for_each_canonical::<u64>(bases, self.k, |p, x| out[p] = l.contains(x)),
            Codes::Large(l) => for_each_canonical::<u128>(bases, self.k, |p, x| out[p] = l.contains(x)),
        }
    }
}

/// How the reads see one end of a stretch ([`Junction::call`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum JunctionCall {
    /// The reads cross it below organelle level: a molecule has this join (a
    /// real insertion's end).
    Supported,
    /// A quarter or more of the crossing k-mers are not in the reads: no
    /// molecule has this join (one the assembly made).
    Unsupported,
    /// The crossing k-mers are at organelle level: the organelle-like
    /// sequence goes on past the stretch's end (a variant, organelle DNA the
    /// organelles' sequences lack, or a deep repeat beside it).
    Deep,
    /// No join to test: fewer than half of the crossing positions have a
    /// k-mer (the stretch reaches the sequence's end or a run of N).
    NoJoin,
}

impl JunctionCall {
    /// The name in the output: `supported`, `unsupported`, `deep` or `no_join`.
    pub fn name(self) -> &'static str {
        match self {
            JunctionCall::Supported => "supported",
            JunctionCall::Unsupported => "unsupported",
            JunctionCall::Deep => "deep",
            JunctionCall::NoJoin => "no_join",
        }
    }
}

impl fmt::Display for JunctionCall {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// One end of a stretch: its k - 1 crossing k-mers in the reads.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Junction {
    /// Crossing positions with a k-mer (at most k - 1).
    pub crossing: u32,
    /// Of those, the k-mers not in the reads.
    pub missing: u32,
    /// Their median read count (the lower middle of an even number), if
    /// any.
    pub median: Option<u32>,
    /// What they say.
    pub call: JunctionCall,
}

impl Junction {
    /// The end whose crossing positions have these read counts
    /// ([`NO_KMER`] for one with no k-mer), against organelle level `level`.
    fn of(values: impl IntoIterator<Item = u32>, k: usize, level: u32) -> Junction {
        let mut v: Vec<u32> = values.into_iter().filter(|&r| r != NO_KMER).collect();
        v.sort_unstable();
        let crossing = v.len() as u32;
        let missing = v.iter().take_while(|&&r| r == 0).count() as u32;
        let median = (!v.is_empty()).then(|| v[(v.len() - 1) / 2]);
        let call = if 2 * v.len() < k - 1 {
            JunctionCall::NoJoin
        } else if missing as f64 >= UNSUPPORTED * crossing as f64 {
            JunctionCall::Unsupported
        } else if median.is_some_and(|m| m >= level) {
            JunctionCall::Deep
        } else {
            JunctionCall::Supported
        };
        Junction { crossing, missing, median, call }
    }
}

/// What a stretch is, from its two ends ([`Stretch::call`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum StretchCall {
    /// An end is unsupported: no molecule has it; the assembly joined
    /// organelle DNA (a read, or a contig) to this sequence.
    Chimeric,
    /// The reads cross both ends below organelle level, or one with the
    /// other at no join: organelle DNA inserted in the nucleus (NUMT, NUPT),
    /// young enough that its k-mers are still the organelle's.
    Insertion,
    /// Neither end can be tested: the stretch fills its sequence, or the run
    /// between N runs it is in.
    NoJoin,
    /// Otherwise: an end at organelle level.
    Unclear,
}

impl StretchCall {
    /// The call for these two ends.
    pub fn of(left: JunctionCall, right: JunctionCall) -> StretchCall {
        use JunctionCall::*;
        match (left, right) {
            (Unsupported, _) | (_, Unsupported) => StretchCall::Chimeric,
            (NoJoin, NoJoin) => StretchCall::NoJoin,
            (Supported, Supported) | (Supported, NoJoin) | (NoJoin, Supported) => StretchCall::Insertion,
            _ => StretchCall::Unclear,
        }
    }

    /// The name in the output: `chimeric`, `insertion`, `no_join` or `unclear`.
    pub fn name(self) -> &'static str {
        match self {
            StretchCall::Chimeric => "chimeric",
            StretchCall::Insertion => "insertion",
            StretchCall::NoJoin => "no_join",
            StretchCall::Unclear => "unclear",
        }
    }
}

impl fmt::Display for StretchCall {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// A stretch of a sequence at organelle level.
#[derive(Clone, Debug, PartialEq)]
pub struct Stretch {
    /// The sequence's ordinal in its file, from 0.
    pub seq: usize,
    /// The sequence's name.
    pub name: String,
    /// The first base (0-based): the first k-mer's start.
    pub start: usize,
    /// One past the last base: the last k-mer's end.
    pub end: usize,
    /// Its k-mer positions.
    pub kmers: u64,
    /// Of those, the positions at organelle level.
    pub level_kmers: u64,
    /// The mean read count of those positions.
    pub mean_count: f64,
    /// The end at `start`.
    pub left: Junction,
    /// The end at `end`.
    pub right: Junction,
    /// What the two ends say.
    pub call: StretchCall,
}

/// What a sequence is, by its depth ([`SequenceDepth::call`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
#[non_exhaustive]
pub enum SequenceCall {
    /// One of the organelles' own sequences ([`Organelles`]).
    Organelle,
    /// Its median read count at organelle level, and half its positions or
    /// more at organelle level ([`WHOLE`]): a copy of an organelle among the
    /// nuclear sequences (an organelle contig not taken out, or a
    /// contaminant's organelle like this one).
    OrganelleDepth,
    /// Its median read count at organelle level, but not of the organelles'
    /// k-mers (or none known): a deep repeat (satellite, rDNA), a
    /// contaminant, or an organelle not among those given.
    Deep,
    /// Its median read count below organelle level.
    Nuclear,
    /// No k-mer positions (shorter than k, or all N).
    NoKmers,
}

impl SequenceCall {
    /// The name in the output: `organelle`, `organelle_depth`, `deep`,
    /// `nuclear` or `no_kmers`.
    pub fn name(self) -> &'static str {
        match self {
            SequenceCall::Organelle => "organelle",
            SequenceCall::OrganelleDepth => "organelle_depth",
            SequenceCall::Deep => "deep",
            SequenceCall::Nuclear => "nuclear",
            SequenceCall::NoKmers => "no_kmers",
        }
    }
}

impl fmt::Display for SequenceCall {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.name())
    }
}

/// One sequence's depth.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SequenceDepth {
    /// Its ordinal in its file, from 0.
    pub seq: usize,
    /// Its name.
    pub name: String,
    /// Its length in bases.
    pub len: usize,
    /// Its k-mer positions with a k-mer.
    pub kmers: u64,
    /// Their median read count (the lower middle of an even number; past
    /// [`MAX_COUNT`] only with true counts, [`TrackInfo::true_counts`](super::TrackInfo::true_counts)),
    /// if any.
    pub median: Option<u32>,
    /// Of its positions, those whose k-mer is an organelle's.
    pub organelle_kmers: u64,
    /// Of its positions, those at organelle level.
    pub organelle_level: u64,
    /// What it is.
    pub call: SequenceCall,
}

/// What an [`OrganelleScan`] found.
#[derive(Clone, Debug, PartialEq)]
pub struct OrganelleDepth {
    /// The k-mer length.
    pub k: usize,
    /// The nuclear depth given.
    pub depth: f64,
    /// The organelle level: the least read count at it.
    pub level: u32,
    /// Whether the organelles' k-mers were known (else depth alone made the
    /// level).
    pub organelle_kmers: bool,
    /// Every sequence the scan was given pieces of, in order.
    pub sequences: Vec<SequenceDepth>,
    /// The stretches, by sequence and start.
    pub stretches: Vec<Stretch>,
}

impl OrganelleDepth {
    /// Writes the sequences as TSV (`PREFIX.ASM.organelle.tsv`): a header
    /// line, then `seq length kmers median_count copies organelle_kmers
    /// organelle_level call` (copies the median over the nuclear depth;
    /// `organelle_kmers` and `organelle_level` as shares of `kmers`;
    /// `organelle_kmers` is `-` when the organelles' k-mers were not known).
    ///
    /// # Errors
    ///
    /// If `w` fails.
    pub fn write_sequences(&self, w: &mut impl Write) -> std::io::Result<()> {
        writeln!(w, "seq\tlength\tkmers\tmedian_count\tcopies\torganelle_kmers\torganelle_level\tcall")?;
        for s in &self.sequences {
            let share = |n: u64| if s.kmers == 0 { "-".to_string() } else { format!("{:.4}", n as f64 / s.kmers as f64) };
            let (median, copies) = match s.median {
                Some(m) => (m.to_string(), format!("{:.2}", m as f64 / self.depth)),
                None => ("-".into(), "-".into()),
            };
            let org = if self.organelle_kmers { share(s.organelle_kmers) } else { "-".into() };
            writeln!(w, "{}\t{}\t{}\t{median}\t{copies}\t{org}\t{}\t{}", s.name, s.len, s.kmers, share(s.organelle_level), s.call)?;
        }
        Ok(())
    }

    /// Writes the stretches as BED with more columns
    /// (`PREFIX.ASM.organelle.bed`): a `#` header line, then `seq start end
    /// call kmers level mean_count copies left left_count left_missing
    /// right right_count right_missing` (0-based, half-open; `level` the
    /// share of positions at organelle level; `copies` the mean count over
    /// the nuclear depth; each end's call, its crossing k-mers' median count
    /// and those of them not in the reads, `missing/crossing`).
    ///
    /// # Errors
    ///
    /// If `w` fails.
    pub fn write_stretches(&self, w: &mut impl Write) -> std::io::Result<()> {
        writeln!(
            w,
            "#seq\tstart\tend\tcall\tkmers\tlevel\tmean_count\tcopies\tleft\tleft_count\tleft_missing\tright\tright_count\tright_missing"
        )?;
        let end = |j: &Junction| {
            let m = j.median.map_or("-".to_string(), |m| m.to_string());
            format!("{}\t{m}\t{}/{}", j.call, j.missing, j.crossing)
        };
        for s in &self.stretches {
            writeln!(
                w,
                "{}\t{}\t{}\t{}\t{}\t{:.4}\t{:.1}\t{:.1}\t{}\t{}",
                s.name,
                s.start,
                s.end,
                s.call,
                s.kmers,
                s.level_kmers as f64 / s.kmers.max(1) as f64,
                s.mean_count,
                s.mean_count / self.depth,
                end(&s.left),
                end(&s.right)
            )?;
        }
        Ok(())
    }
}

/// The counts of one sequence's positions, for their median: one slot per
/// count to [`MAX_COUNT`], cleared slot by slot for reuse, and the true
/// counts past it as they are.
struct Median {
    counts: Vec<u64>,
    touched: Vec<u16>,
    past: Vec<u32>,
    n: u64,
}

impl Median {
    fn new() -> Median {
        Median { counts: vec![0; MAX_COUNT as usize + 1], touched: Vec::new(), past: Vec::new(), n: 0 }
    }

    fn add(&mut self, r: u32) {
        self.n += 1;
        if r > MAX_COUNT as u32 {
            self.past.push(r);
            return;
        }
        let r = r as usize;
        if self.counts[r] == 0 {
            self.touched.push(r as u16);
        }
        self.counts[r] += 1;
    }

    fn median(&mut self) -> Option<u32> {
        if self.n == 0 {
            return None;
        }
        self.touched.sort_unstable();
        let target = (self.n - 1) / 2;
        let mut seen = 0;
        for &c in &self.touched {
            seen += self.counts[c as usize];
            if seen > target {
                return Some(c as u32);
            }
        }
        let i = (target - seen) as usize;
        Some(*self.past.select_nth_unstable(i).1)
    }

    fn clear(&mut self) {
        for &c in &self.touched {
            self.counts[c as usize] = 0;
        }
        self.touched.clear();
        self.past.clear();
        self.n = 0;
    }
}

/// The scan's fixed settings, as one sequence's steps need them.
#[derive(Clone, Copy)]
struct Ctx {
    k: usize,
    level: u32,
    penalty: f64,
    max_gap: usize,
    with_kmers: bool,
}

/// A sequence being scanned.
struct SeqState {
    name: String,
    len: usize,
    npos: usize,
    organelle: bool,
    next: usize,
    kmers: u64,
    org: u64,
    at_level: u64,
    median: Median,
    /// The current run of positions with k-mers: its first position and
    /// its segmenter.
    run: Option<(usize, Segmenter)>,
    segs: Vec<Segment>,
    /// Whether the previous position was at organelle level.
    prev: bool,
    /// Positions with k-mers in a row below organelle level, up to now.
    miss: usize,
    /// The read counts of the last k - 1 positions.
    ring: VecDeque<u32>,
    /// The left end of each stretch of positions at organelle level, by its
    /// first position.
    lefts: HashMap<usize, Junction>,
    /// The right end of each, by the position after it.
    rights: HashMap<usize, Junction>,
    /// Right ends still collecting their crossing counts.
    caps: VecDeque<(usize, Vec<u32>)>,
    /// Each run of positions at organelle level: first, end, summed count.
    runs: Vec<(usize, usize, u64)>,
    cur: Option<(usize, u64)>,
}

impl SeqState {
    fn new(name: &str, len: usize, k: usize, organelle: bool, median: Median) -> SeqState {
        SeqState {
            name: name.to_string(),
            len,
            npos: (len + 1).saturating_sub(k),
            organelle,
            next: 0,
            kmers: 0,
            org: 0,
            at_level: 0,
            median,
            run: None,
            segs: Vec::new(),
            prev: false,
            miss: 0,
            ring: std::iter::repeat_n(NO_KMER, k - 1).collect(),
            lefts: HashMap::new(),
            rights: HashMap::new(),
            caps: VecDeque::new(),
            runs: Vec::new(),
            cur: None,
        }
    }

    fn end_run(&mut self) {
        if let Some((first, sg)) = self.run.take() {
            self.segs.extend(sg.finish().into_iter().map(|s| Segment { start: s.start + first, end: s.end + first, score: s.score }));
        }
    }

    fn step(&mut self, i: usize, r: u32, member: bool, c: &Ctx) {
        let valid = r != NO_KMER;
        let at = valid && (member || !c.with_kmers) && r >= c.level;
        if valid {
            self.kmers += 1;
            self.median.add(r);
            self.org += member as u64;
            self.at_level += at as u64;
            let (_, sg) = self.run.get_or_insert_with(|| (i, Segmenter::new()));
            sg.push(if at { 1.0 } else { -c.penalty });
            self.miss = if at { 0 } else { self.miss + 1 };
            if self.miss >= c.max_gap {
                // too long below the level: what follows is a new stretch
                self.end_run();
                self.miss = 0;
            }
        } else {
            self.end_run();
            self.miss = 0;
        }
        if at && !self.prev {
            self.lefts.insert(i, Junction::of(self.ring.iter().copied(), c.k, c.level));
            self.cur = Some((i, 0));
        }
        if let (true, Some((_, sum))) = (at, self.cur.as_mut()) {
            *sum += r as u64;
        }
        if !at && self.prev {
            self.caps.push_back((i, Vec::with_capacity(c.k - 1)));
            if let Some((first, sum)) = self.cur.take() {
                self.runs.push((first, i, sum));
            }
        }
        for (_, v) in self.caps.iter_mut() {
            v.push(r);
        }
        while self.caps.front().is_some_and(|(_, v)| v.len() >= c.k - 1) {
            let (e, v) = self.caps.pop_front().expect("front checked");
            self.rights.insert(e, Junction::of(v, c.k, c.level));
        }
        self.ring.pop_front();
        self.ring.push_back(r);
        self.prev = at;
        self.next = i + 1;
    }

    /// The sequence's row and its stretches; its median is cleared for reuse.
    fn finish(mut self, seq: usize, c: &Ctx, opts: &OrganelleOptions) -> (SequenceDepth, Vec<Stretch>, Median) {
        self.end_run();
        // right ends past the sequence's end: what they have
        for (e, v) in std::mem::take(&mut self.caps) {
            self.rights.insert(e, Junction::of(v, c.k, c.level));
        }
        if let Some((first, sum)) = self.cur.take() {
            self.runs.push((first, self.npos, sum));
            self.rights.insert(self.npos, Junction::of([], c.k, c.level));
        }
        let mut stretches = Vec::new();
        if !self.organelle {
            let none = Junction::of([], c.k, c.level);
            for s in &self.segs {
                let (start, end) = (s.start, s.end + c.k - 1);
                if end - start < opts.min_bases {
                    continue;
                }
                // a stretch starts and ends with a run at organelle level
                let from = self.runs.partition_point(|r| r.0 < s.start);
                let (mut n, mut sum) = (0u64, 0u64);
                for r in self.runs[from..].iter().take_while(|r| r.1 <= s.end) {
                    n += (r.1 - r.0) as u64;
                    sum += r.2;
                }
                let left = self.lefts.get(&s.start).copied().unwrap_or(none);
                let right = self.rights.get(&s.end).copied().unwrap_or(none);
                stretches.push(Stretch {
                    seq,
                    name: self.name.clone(),
                    start,
                    end,
                    kmers: (s.end - s.start) as u64,
                    level_kmers: n,
                    mean_count: if n == 0 { 0.0 } else { sum as f64 / n as f64 },
                    left,
                    right,
                    call: StretchCall::of(left.call, right.call),
                });
            }
        }
        let median = self.median.median();
        let call = if self.organelle {
            SequenceCall::Organelle
        } else {
            match median {
                None => SequenceCall::NoKmers,
                Some(m) if m >= c.level => {
                    if c.with_kmers && self.at_level as f64 >= WHOLE * self.kmers as f64 {
                        SequenceCall::OrganelleDepth
                    } else {
                        SequenceCall::Deep
                    }
                }
                Some(_) => SequenceCall::Nuclear,
            }
        };
        let row = SequenceDepth {
            seq,
            name: self.name,
            len: self.len,
            kmers: self.kmers,
            median,
            organelle_kmers: self.org,
            organelle_level: self.at_level,
            call,
        };
        let mut m = self.median;
        m.clear();
        (row, stretches, m)
    }
}

/// Finds the stretches and sequences at organelle level in one assembly's
/// track ([module docs](self)): give it every piece of every sequence
/// ([`push`](OrganelleScan::push)), then [`finish`](OrganelleScan::finish).
/// A sequence's pieces must come in order; pieces of different sequences may
/// alternate. A sequence is done once its last position has come.
pub struct OrganelleScan<'a> {
    ctx: Ctx,
    depth: f64,
    opts: OrganelleOptions,
    organelles: Option<&'a Organelles>,
    file: Option<usize>,
    open: HashMap<usize, SeqState>,
    member: Vec<bool>,
    pool: Vec<Median>,
    sequences: Vec<SequenceDepth>,
    stretches: Vec<Stretch>,
}

impl fmt::Debug for OrganelleScan<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("OrganelleScan").field("level", &self.ctx.level).field("open", &self.open.len()).field("done", &self.sequences.len()).finish()
    }
}

impl<'a> OrganelleScan<'a> {
    /// A scan of k-mers of length `k` against `depth`, the nuclear depth:
    /// the read count of a k-mer on every haplotype (for a diploid, twice
    /// the depth of one haplotype's copy; [`TrackInfo::depth`](super::TrackInfo::depth)
    /// times [`TrackInfo::haplotypes`](super::TrackInfo::haplotypes) for
    /// both haplotypes, or for one assembly of all its haplotypes).
    /// `organelles` gives the organelles' k-mers (`None`, or none in it:
    /// depth alone makes the level). `file` is the index of this assembly
    /// among the files [`Organelles::read`] was given: its sequences that are
    /// organelle records are the organelles' own, with a row but no
    /// stretches. `None`: none of its sequences is.
    ///
    /// # Errors
    ///
    /// If `k` is not one mmkt counts or not the organelles' k, `depth` is not
    /// positive and finite, or the options are not (`multiple` and
    /// `penalty` positive and finite).
    pub fn new(k: usize, depth: f64, organelles: Option<&'a Organelles>, file: Option<usize>, opts: OrganelleOptions) -> Result<OrganelleScan<'a>> {
        check_k(k)?;
        if let Some(o) = organelles.filter(|o| o.k() != k) {
            return Err(Error::Invalid(format!("the organelles' k-mers have k = {}, not {k}", o.k())));
        }
        if !(depth > 0.0 && depth.is_finite()) {
            return Err(Error::Invalid(format!("the nuclear depth must be positive, not {depth}")));
        }
        if !(opts.multiple > 0.0 && opts.multiple.is_finite() && opts.penalty > 0.0 && opts.penalty.is_finite() && opts.max_gap > 0) {
            return Err(Error::Invalid(format!(
                "organelle level {}, penalty {} and longest gap {} must be positive",
                opts.multiple, opts.penalty, opts.max_gap
            )));
        }
        let level = (opts.multiple * depth).ceil().clamp(1.0, MAX_COUNT as f64) as u32;
        let organelles = organelles.filter(|o| !o.is_empty() || !o.records.is_empty());
        let with_kmers = organelles.is_some_and(|o| !o.is_empty());
        Ok(OrganelleScan {
            ctx: Ctx { k, level, penalty: opts.penalty, max_gap: opts.max_gap, with_kmers },
            depth,
            opts,
            organelles,
            file,
            open: HashMap::new(),
            member: Vec::new(),
            pool: Vec::new(),
            sequences: Vec::new(),
            stretches: Vec::new(),
        })
    }

    /// The organelle level: the least read count at it.
    pub fn level(&self) -> u32 {
        self.ctx.level
    }

    /// The next piece of a sequence, with its bases in
    /// [`TrackPiece::bases`]: those of its positions and the k - 1 after
    /// the last (`piece.reads.len() + k - 1` of them; any for an empty
    /// piece).
    ///
    /// # Errors
    ///
    /// If the piece does not follow the sequence's last one, runs past its
    /// positions, or its counts or bases are not as long as it.
    pub fn push(&mut self, piece: &TrackPiece) -> Result<()> {
        let (k, n, bases) = (self.ctx.k, piece.reads.len(), piece.bases);
        if piece.asm.len() != n || (n > 0 && bases.len() != n + k - 1) {
            return Err(Error::Invalid(format!(
                "a piece of {} with {n} read counts, {} assembly counts and {} bases (k = {k})",
                piece.name,
                piece.asm.len(),
                bases.len()
            )));
        }
        let (file, organelles) = (self.file, self.organelles);
        let state = match self.open.entry(piece.seq) {
            std::collections::hash_map::Entry::Occupied(e) => e.into_mut(),
            std::collections::hash_map::Entry::Vacant(e) => {
                let organelle = organelles.is_some_and(|o| o.records.iter().any(|r| Some(r.file) == file && r.seq == piece.seq));
                let median = self.pool.pop().unwrap_or_else(Median::new);
                e.insert(SeqState::new(piece.name, piece.seq_len, k, organelle, median))
            }
        };
        if piece.offset != state.next || piece.offset + n > state.npos {
            return Err(Error::Invalid(format!(
                "a piece of {} at positions {}..{}: expected one from {} (of {})",
                piece.name,
                piece.offset,
                piece.offset + n,
                state.next,
                state.npos
            )));
        }
        match organelles.filter(|_| self.ctx.with_kmers) {
            Some(o) if n > 0 => o.mark(bases, &mut self.member),
            _ => {
                self.member.clear();
                self.member.resize(n, false);
            }
        }
        for (i, &r) in piece.reads.iter().enumerate() {
            state.step(piece.offset + i, r, self.member[i], &self.ctx);
        }
        if state.next == state.npos {
            let state = self.open.remove(&piece.seq).expect("open");
            self.done(piece.seq, state);
        }
        Ok(())
    }

    fn done(&mut self, seq: usize, state: SeqState) {
        let (row, stretches, median) = state.finish(seq, &self.ctx, &self.opts);
        self.sequences.push(row);
        self.stretches.extend(stretches);
        self.pool.push(median);
    }

    /// What the scan found: sequences still open (their last position never
    /// came) are finished with what they had.
    pub fn finish(mut self) -> OrganelleDepth {
        let mut open: Vec<(usize, SeqState)> = std::mem::take(&mut self.open).into_iter().collect();
        open.sort_by_key(|(s, _)| *s);
        for (seq, state) in open {
            self.done(seq, state);
        }
        self.sequences.sort_by_key(|s| s.seq);
        self.stretches.sort_by_key(|s| (s.seq, s.start));
        OrganelleDepth {
            k: self.ctx.k,
            depth: self.depth,
            level: self.ctx.level,
            organelle_kmers: self.ctx.with_kmers,
            sequences: self.sequences,
            stretches: self.stretches,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const K: usize = 21;
    /// One copy's depth, and an organelle's.
    const C: u32 = 30;
    const ORG: u32 = 3000;

    fn random(n: usize, seed: &mut u64) -> Vec<u8> {
        (0..n)
            .map(|_| {
                *seed ^= *seed << 13;
                *seed ^= *seed >> 7;
                *seed ^= *seed << 17;
                b"ACGT"[(*seed >> 32) as usize % 4]
            })
            .collect()
    }

    /// A random flank whose first base is not `first` and last not `last`,
    /// so no k-mer across a junction is the insert's by chance.
    fn flank(n: usize, seed: &mut u64, first: u8, last: u8) -> Vec<u8> {
        let mut v = random(n, seed);
        let other = |b: u8| if b == b'A' { b'C' } else { b'A' };
        if v[0] == first {
            v[0] = other(first);
        }
        if v[n - 1] == last {
            v[n - 1] = other(last);
        }
        v
    }

    fn canon(w: &[u8]) -> u128 {
        Kmer::from_bytes(w).unwrap().canonical().bits()
    }

    /// Each canonical k-mer's read count: `depth` per occurrence in each
    /// sequence of the genome.
    fn count(genome: &[(&[u8], u32)]) -> HashMap<u128, u32> {
        let mut m = HashMap::new();
        for &(s, d) in genome {
            for w in s.windows(K).filter(|w| w.iter().all(|b| b"ACGT".contains(b))) {
                *m.entry(canon(w)).or_default() += d;
            }
        }
        m
    }

    /// The read count at each position of `seq`.
    fn track(seq: &[u8], counts: &HashMap<u128, u32>) -> Vec<u32> {
        seq.windows(K)
            .map(|w| if w.iter().all(|b| b"ACGT".contains(b)) { counts.get(&canon(w)).copied().unwrap_or(0) } else { NO_KMER })
            .collect()
    }

    /// Every sequence to a scan in pieces of `piece` positions (`None`:
    /// whole), or the pieces of all sequences in turn (`interleave`).
    fn scan(seqs: &[(&str, Vec<u8>)], counts: &HashMap<u128, u32>, organelles: Option<&Organelles>, piece: usize, interleave: bool) -> OrganelleDepth {
        let mut s = OrganelleScan::new(K, C as f64, organelles, Some(0), OrganelleOptions::default()).unwrap();
        let tracks: Vec<Vec<u32>> = seqs.iter().map(|(_, b)| track(b, counts)).collect();
        let asms: Vec<Vec<u32>> = tracks.iter().map(|t| vec![1; t.len()]).collect();
        // (sequence, first position, end) of each piece, sequence by sequence
        let mut pieces = Vec::new();
        for (i, t) in tracks.iter().enumerate() {
            let starts: Vec<usize> = if t.is_empty() { vec![0] } else { (0..t.len()).step_by(piece).collect() };
            pieces.push(starts.into_iter().map(|a| (i, a, (a + piece).min(t.len()))).collect::<Vec<_>>());
        }
        let order: Vec<(usize, usize, usize)> = if interleave {
            let most = pieces.iter().map(Vec::len).max().unwrap_or(0);
            (0..most).flat_map(|j| pieces.iter().filter_map(move |p| p.get(j).copied())).collect()
        } else {
            pieces.concat()
        };
        for (i, a, b) in order {
            let (name, bases) = (&seqs[i].0, &seqs[i].1);
            let piece_bases = if a < b { &bases[a..b + K - 1] } else { &[][..] };
            let p = TrackPiece { seq: i, name, seq_len: bases.len(), offset: a, reads: &tracks[i][a..b], asm: &asms[i][a..b], bases: piece_bases };
            s.push(&p).unwrap();
        }
        s.finish()
    }

    struct Model {
        seqs: Vec<(&'static str, Vec<u8>)>,
        counts: HashMap<u128, u32>,
        mito: Vec<u8>,
    }

    /// The mitochondrion (an organelle record, first); `real` with 2,000 of
    /// its bases inserted (reads cross both ends); `chimera` with 1,500
    /// joined in that no read has; `gapped` with 700 after a run of N (the
    /// reads hold the right end); `copy`, a whole copy of it; `satellite`
    /// with a collapsed satellite array (deep, not the organelle's).
    fn model() -> Model {
        let seed = &mut 11u64;
        let mito = random(6000, seed);
        let ins = |a: usize, b: usize, seed: &mut u64| (flank(8000, seed, b'N', mito[a - 1]), flank(8000, seed, mito[b], b'N'));
        let (l1, r1) = ins(1000, 3000, seed);
        let (l2, r2) = ins(3500, 5000, seed);
        let (l3, r3) = ins(200, 900, seed);
        let gap_truth = random(200, seed);
        let unit = random(50, seed);
        let (l5, r5) = (flank(8000, seed, b'N', unit[49]), flank(8000, seed, unit[0], b'N'));
        let real = [&l1[..], &mito[1000..3000], &r1].concat();
        let chimera = [&l2[..], &mito[3500..5000], &r2].concat();
        let gapped = [&l3[..], &[b'N'; 200], &mito[200..900], &r3].concat();
        let satellite = [&l5[..], &unit.repeat(20), &r5].concat();
        let genome: Vec<(Vec<u8>, u32)> = vec![
            (real.clone(), C),
            ([&l2[..], &r2].concat(), C),
            ([&l3[..], &gap_truth, &mito[200..900], &r3].concat(), C),
            ([&l5[..], &unit.repeat(400), &r5].concat(), C),
            (mito.clone(), ORG),
        ];
        let counts = count(&genome.iter().map(|(s, d)| (&s[..], *d)).collect::<Vec<_>>());
        let seqs = vec![("chrM", mito.clone()), ("real", real), ("chimera", chimera), ("gapped", gapped), ("copy", mito.clone()), ("satellite", satellite)];
        Model { seqs, counts, mito }
    }

    fn spans(d: &OrganelleDepth) -> Vec<(&str, usize, usize, StretchCall)> {
        d.stretches.iter().map(|s| (s.name.as_str(), s.start, s.end, s.call)).collect()
    }

    #[test]
    fn insertion_chimera_gap_and_copy() {
        let m = model();
        let org = Organelles::from_seqs(K, [("chrM", "mito", &m.mito[..])]).unwrap();
        assert_eq!(org.distinct(), 6000 - K + 1);
        let d = scan(&m.seqs, &m.counts, Some(&org), usize::MAX, false);
        assert_eq!((d.level, d.organelle_kmers), (150, true));
        assert_eq!(
            spans(&d),
            [
                ("real", 8000, 10000, StretchCall::Insertion),
                ("chimera", 8000, 9500, StretchCall::Chimeric),
                ("gapped", 8200, 8900, StretchCall::Insertion),
                ("copy", 0, 6000, StretchCall::NoJoin),
            ]
        );
        let real = &d.stretches[0];
        let both = Junction { crossing: 20, missing: 0, median: Some(C), call: JunctionCall::Supported };
        assert_eq!((real.left, real.right), (both, both));
        assert_eq!((real.kmers, real.level_kmers, real.mean_count), (1980, 1980, (ORG + C) as f64));
        let chimera = &d.stretches[1];
        let none = Junction { crossing: 20, missing: 20, median: Some(0), call: JunctionCall::Unsupported };
        assert_eq!(chimera.left, none);
        // 2 of the right end's k-mers, mostly flank, are the true join's by chance
        assert_eq!((chimera.right.call, chimera.right.missing), (JunctionCall::Unsupported, 18));
        let gapped = &d.stretches[2];
        assert_eq!((gapped.left.call, gapped.left.crossing, gapped.right), (JunctionCall::NoJoin, 0, both));

        let calls: Vec<(&str, Option<u32>, SequenceCall)> = d.sequences.iter().map(|s| (s.name.as_str(), s.median, s.call)).collect();
        assert_eq!(
            calls,
            [
                ("chrM", Some(ORG), SequenceCall::Organelle),
                ("real", Some(C), SequenceCall::Nuclear),
                ("chimera", Some(C), SequenceCall::Nuclear),
                ("gapped", Some(C), SequenceCall::Nuclear),
                ("copy", Some(ORG), SequenceCall::OrganelleDepth),
                ("satellite", Some(C), SequenceCall::Nuclear),
            ]
        );
        let copy = &d.sequences[4];
        assert_eq!((copy.kmers, copy.organelle_kmers, copy.organelle_level), (5980, 5980, 5980));
        let gapped = &d.sequences[3];
        assert_eq!(gapped.kmers as usize, gapped.len - K + 1 - (200 + K - 1));
    }

    #[test]
    fn without_organelles_depth_alone() {
        let m = model();
        let d = scan(&m.seqs, &m.counts, None, usize::MAX, false);
        assert!(!d.organelle_kmers);
        let s = spans(&d);
        assert!(s.contains(&("satellite", 8000, 9000, StretchCall::Insertion)), "{s:?}");
        assert!(s.contains(&("chrM", 0, 6000, StretchCall::NoJoin)), "{s:?}");
        assert_eq!((d.sequences[0].call, d.sequences[4].call), (SequenceCall::Deep, SequenceCall::Deep));
        let mut out = Vec::new();
        d.write_sequences(&mut out).unwrap();
        let text = String::from_utf8(out).unwrap();
        assert_eq!(text.lines().nth(1), Some("chrM\t6000\t5980\t3000\t100.00\t-\t1.0000\tdeep"));
    }

    #[test]
    fn long_gaps_split_stretches() {
        let seed = &mut 5u64;
        let mito = random(6000, seed);
        let (l, r) = (flank(8000, seed, b'N', mito[999]), flank(8000, seed, mito[4000], b'N'));
        let mid = flank(3000, seed, mito[2000], mito[2999]);
        let two = [&l[..], &mito[1000..2000], &mid, &mito[3000..4000], &r].concat();
        let counts = count(&[(&two, C), (&mito, ORG)]);
        let o = Organelles::from_seqs(K, [("chrM", "mito", &mito[..])]).unwrap();
        let reads = track(&two, &counts);
        let asm = vec![1; reads.len()];
        let piece = TrackPiece { seq: 0, name: "two", seq_len: two.len(), offset: 0, reads: &reads, asm: &asm, bases: &two };
        let run = |max_gap| {
            let opts = OrganelleOptions { max_gap, ..OrganelleOptions::default() };
            let mut s = OrganelleScan::new(K, C as f64, Some(&o), None, opts).unwrap();
            s.push(&piece).unwrap();
            s.finish().stretches.iter().map(|s| (s.start, s.end, s.call)).collect::<Vec<_>>()
        };
        // 3,020 positions below the level cost 755, less than either insertion scores
        assert_eq!(run(5000), [(8000, 13000, StretchCall::Insertion)]);
        assert_eq!(run(MAX_GAP), [(8000, 9000, StretchCall::Insertion), (12000, 13000, StretchCall::Insertion)]);
        let opts = OrganelleOptions { max_gap: 0, ..OrganelleOptions::default() };
        assert!(OrganelleScan::new(K, C as f64, None, None, opts).is_err());
    }

    #[test]
    fn pieces_and_order_do_not_matter() {
        let m = model();
        let org = Organelles::from_seqs(K, [("chrM", "mito", &m.mito[..])]).unwrap();
        let whole = scan(&m.seqs, &m.counts, Some(&org), usize::MAX, false);
        for piece in [1, 7, 20, 1000] {
            assert_eq!(scan(&m.seqs, &m.counts, Some(&org), piece, false), whole, "pieces of {piece}");
            assert_eq!(scan(&m.seqs, &m.counts, Some(&org), piece, true), whole, "pieces of {piece}, interleaved");
        }
    }

    #[test]
    fn writes_tsv_and_bed() {
        let m = model();
        let org = Organelles::from_seqs(K, [("chrM", "mito", &m.mito[..])]).unwrap();
        let d = scan(&m.seqs, &m.counts, Some(&org), usize::MAX, false);
        let (mut tsv, mut bed) = (Vec::new(), Vec::new());
        d.write_sequences(&mut tsv).unwrap();
        d.write_stretches(&mut bed).unwrap();
        let (tsv, bed) = (String::from_utf8(tsv).unwrap(), String::from_utf8(bed).unwrap());
        assert_eq!(tsv.lines().count(), 1 + m.seqs.len());
        assert_eq!(tsv.lines().nth(5), Some("copy\t6000\t5980\t3000\t100.00\t1.0000\t1.0000\torganelle_depth"));
        assert_eq!(
            bed.lines().nth(1),
            Some("real\t8000\t10000\tinsertion\t1980\t1.0000\t3030.0\t101.0\tsupported\t30\t0/20\tsupported\t30\t0/20")
        );
        assert_eq!(
            bed.lines().nth(2),
            Some("chimera\t8000\t9500\tchimeric\t1480\t1.0000\t3000.0\t100.0\tunsupported\t0\t20/20\tunsupported\t0\t18/20")
        );
    }

    #[test]
    fn ends_by_mmoms_rules() {
        let j = |v: &[u32]| Junction::of(v.iter().copied(), K, 150);
        let mut v = vec![C; 20];
        assert_eq!(j(&v), Junction { crossing: 20, missing: 0, median: Some(C), call: JunctionCall::Supported });
        v[..4].fill(0);
        assert_eq!(j(&v).call, JunctionCall::Supported); // 4 of 20 missing
        v[4] = 0;
        assert_eq!((j(&v).missing, j(&v).call), (5, JunctionCall::Unsupported)); // a quarter
        assert_eq!(j(&[200; 20]).call, JunctionCall::Deep);
        let mut gap = vec![NO_KMER; 11];
        gap.extend([C; 9]);
        assert_eq!((j(&gap).crossing, j(&gap).call), (9, JunctionCall::NoJoin)); // under half
        gap[0] = C;
        assert_eq!(j(&gap).call, JunctionCall::Supported);
        assert_eq!(j(&[]).call, JunctionCall::NoJoin);
    }

    #[test]
    fn median_is_the_lower_middle() {
        let mut m = Median::new();
        assert_eq!(m.median(), None);
        for r in [5, 1, 9, 3] {
            m.add(r);
        }
        assert_eq!(m.median(), Some(3));
        m.add(40_000); // past the cap: counted as the cap
        assert_eq!(m.median(), Some(5));
        m.clear();
        m.add(7);
        assert_eq!(m.median(), Some(7));
    }

    #[test]
    fn bad_pieces_are_refused() {
        let mut s = OrganelleScan::new(K, 30.0, None, None, OrganelleOptions::default()).unwrap();
        let (reads, asm, bases) = (vec![30u32; 10], vec![1u32; 10], vec![b'A'; 10 + K - 1]);
        let p = |offset, bases| TrackPiece { seq: 0, name: "s", seq_len: 100, offset, reads: &reads, asm: &asm, bases };
        assert!(s.push(&p(5, &bases)).is_err()); // not from 0
        assert!(s.push(&p(0, &bases[1..])).is_err()); // bases short
        s.push(&p(0, &bases)).unwrap();
        assert!(s.push(&p(0, &bases)).is_err()); // again
        assert!(OrganelleScan::new(K, 0.0, None, None, OrganelleOptions::default()).is_err());
        assert!(OrganelleScan::new(4, 30.0, None, None, OrganelleOptions::default()).is_err());
        let o = Organelles::from_seqs(31, [("m", "mito", &b"ACGT".repeat(20)[..])]).unwrap();
        assert!(OrganelleScan::new(K, 30.0, Some(&o), None, OrganelleOptions::default()).is_err());
        // an unfinished sequence still gets its row
        let d = s.finish();
        assert_eq!((d.sequences.len(), d.sequences[0].kmers), (1, 10));
    }

    #[test]
    fn reads_organelles_from_headers() {
        let dir = std::env::temp_dir().join(format!("mmkt-organelle-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let seed = &mut 5u64;
        let (nuc, mt, pt) = (random(300, seed), random(200, seed), random(250, seed));
        let asm = dir.join("asm.fa");
        let text = format!(
            ">OZ1.1 Aus bus genome assembly, chromosome: 1\n{}\n>OZ2.1 Aus bus genome assembly, organelle: mitochondrion\n{}\n",
            String::from_utf8_lossy(&nuc),
            String::from_utf8_lossy(&mt)
        );
        std::fs::write(&asm, text).unwrap();
        let extra = dir.join("pt.fa");
        std::fs::write(&extra, format!(">cp\n{}\n", String::from_utf8_lossy(&pt))).unwrap();
        let o = Organelles::read(K, &[&asm], &[&extra], 2).unwrap();
        let recs: Vec<(usize, usize, &str, &str, usize)> = o.records().iter().map(|r| (r.file, r.seq, r.name.as_str(), r.organelle.as_str(), r.len)).collect();
        assert_eq!(recs, [(0, 1, "OZ2.1", "mito", 200), (1, 0, "cp", "organelle", 250)]);
        let kmer = |s: &[u8]| Kmer::from_bytes(&s[..K]).unwrap();
        assert!(o.contains(kmer(&mt)) && o.contains(kmer(&pt).reverse_complement()) && !o.contains(kmer(&nuc)));
        assert_eq!(o.distinct(), (200 - K + 1) + (250 - K + 1));
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn segments_are_maximal() {
        let segs = |xs: &[f64]| {
            let mut s = Segmenter::new();
            xs.iter().for_each(|&x| s.push(x));
            s.finish().iter().map(|g| (g.start, g.end, g.score)).collect::<Vec<_>>()
        };
        assert_eq!(segs(&[-1.0, 2.0, -1.0, 2.0, -5.0, 1.0]), [(1, 4, 3.0), (5, 6, 1.0)]);
        assert_eq!(segs(&[1.0, -2.0, 1.0]), [(0, 1, 1.0), (2, 3, 1.0)]);
        assert_eq!(segs(&[3.0, -1.0, -1.0, 1.0, 1.0]), [(0, 1, 3.0), (3, 5, 2.0)]); // a tie does not merge
        assert_eq!(segs(&[3.0, -1.0, -1.0, 1.0, 1.5]), [(0, 5, 3.5)]);
        assert!(segs(&[-1.0, -0.25]).is_empty());
    }
}
