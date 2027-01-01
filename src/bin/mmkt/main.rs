//! `mmkt`: the command-line tool. Every command is a subcommand of `mmkt`
//! (no FastK program names); `mmkt compat` runs FastK command lines with
//! FastK's own arguments (compat.rs).

mod compat;
mod help;
mod lists;

use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::ExitCode;
use std::time::Instant;

use anyhow::Context;
use clap::{Args, Parser, Subcommand};
use mmio::log::step;
use mmkt::{Counter, HistOptions, HistStyle, Histogram, ProfStyle, ProfileOptions, Profiles, Table, TableOptions, TableStyle};

#[derive(Parser)]
#[command(
    name = "mmkt",
    version,
    long_version = concat!(env!("CARGO_PKG_VERSION"), " (based on FastK, https://github.com/thegenemyers/FASTK; same files, same results)"),
    about = help::ABOUT,
    long_about = help::LONG_ABOUT,
    after_help = "'mmkt --help' maps FastK's programs to mmkt's commands; 'mmkt <command> --help' explains a command.",
    after_long_help = help::AFTER_LONG,
    arg_required_else_help = true,
    max_term_width = 100
)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
    #[command(flatten)]
    log: mmio::log::LogArgs,
}

#[derive(Subcommand)]
enum Cmd {
    /// Count k-mers: write PREFIX.hist, and the table and profiles if asked (FastK)
    #[command(long_about = help::COUNT, after_long_help = help::COUNT_AFTER)]
    Count(CountArgs),
    /// Profile sequences against a k-mer table: write PREFIX.prof (FastK -p:TABLE)
    #[command(long_about = help::PROFILE, after_long_help = help::PROFILE_AFTER)]
    Profile(ProfileArgs),
    /// Print a histogram file, as Histex
    #[command(long_about = help::HIST, after_long_help = help::HIST_AFTER)]
    Hist(HistArgs),
    /// Print a k-mer table, as Tabex
    #[command(long_about = help::TABLE, after_long_help = help::TABLE_AFTER)]
    Table(TableArgs),
    /// Print profiles, as Profex
    #[command(long_about = help::PROF, after_long_help = help::PROF_AFTER)]
    Prof(ProfArgs),
    /// Set operations on tables: intersections, unions, differences, count filters (Logex)
    #[command(long_about = help::COMBINE, after_long_help = help::COMBINE_AFTER, override_usage = "mmkt combine [OPTIONS] NAME=EXPR... TABLE...")]
    Combine(CombineArgs),
    /// Merge the tables of separate runs over one data set, summing counts (Fastmerge)
    #[command(long_about = help::MERGE, after_long_help = help::MERGE_AFTER)]
    Merge(MergeArgs),
    /// Distinct and shared k-mers of every pair of tables, in one pass: Jaccard, Mash distance
    #[command(long_about = help::SHARED, after_long_help = help::SHARED_AFTER)]
    Shared(SharedArgs),
    /// K-mers of each window of sequences found in tables, without profile files
    #[command(long_about = help::WINDOWS, after_long_help = help::WINDOWS_AFTER)]
    Windows(WindowsArgs),
    /// Assemblies against their reads: QV, completeness and copy-number spectra (MerquryFK)
    #[command(long_about = help::COMP, after_long_help = help::COMP_AFTER)]
    Comp(CompArgs),
    /// K-mers enriched in one table over another: log2 ratios of normalised counts
    #[command(subcommand, long_about = help::ENRICH, after_long_help = help::ENRICH_AFTER)]
    Enrich(EnrichCmd),
    /// Counts of a set of k-mers in tables or reads: one row per k-mer, one column per table or read set
    #[command(long_about = help::MATRIX, after_long_help = help::MATRIX_AFTER)]
    Matrix(MatrixArgs),
    /// Make a k-mer table from a list of k-mers: PREFIX.ktab
    #[command(long_about = help::BUILD, after_long_help = help::BUILD_AFTER)]
    Build(BuildArgs),
    /// Run a FastK command line unchanged: FastK's own arguments, defaults and output
    #[command(subcommand, long_about = help::COMPAT, after_long_help = help::COMPAT_AFTER)]
    Compat(CompatCmd),
}

/// The provenance line (mm-io's convention), for the commands that write it.
#[derive(Args, Clone, Copy)]
#[command(next_help_heading = "Provenance")]
struct ProvArgs {
    /// Leave out the provenance line (as MM_NO_PROVENANCE=1 does)
    ///
    /// Text written to a file (-o FILE, or stdout redirected to an empty file) starts with one
    /// line, '#mm {json}': mmkt's version and git commit, the command line, and each input's size
    /// and a fingerprint of its first and last MiB. Pipes and the terminal never get it. 'count',
    /// 'profile' and 'build' write FastK's binary files, which have no room for it: they print it
    /// on stderr with -v. 'hist' and 'compat' never write it (GenomeScope stops at a '#' line, and
    /// compat's output is FastK's), nor 'comp' in MerquryFK's files (only in its --windows files).
    /// The run log (--log FILE) starts with it.
    #[arg(long)]
    no_provenance: bool,
    /// Fingerprint whole input files for the provenance line, not their first and last MiB
    #[arg(long)]
    provenance_full: bool,
}

impl ProvArgs {
    /// The record for `inputs`, fingerprinted now: before any output is
    /// created, so an output that replaces an input records it as read.
    fn record<P: AsRef<Path>>(self, inputs: impl IntoIterator<Item = P>) -> mmio::Provenance {
        mmio::provenance!().args(std::env::args_os().skip(1)).off(self.no_provenance).full(self.provenance_full).inputs(inputs)
    }

    /// Puts the record in the run log as a detail (`-v`, and `--log`), for
    /// the commands that write binary files, unless it is turned off.
    fn report<P: AsRef<Path>>(self, inputs: impl IntoIterator<Item = P>) {
        if !mmio::log::enabled(mmio::log::Level::Verbose) {
            return;
        }
        let r = self.record(inputs);
        if r.is_on() {
            mmio::log::detail!("{}", r.table_line().trim_end());
        }
    }
}

/// The file a FastK name gives: `reads` or `reads.ktab` is `reads.ktab`.
fn fastk_file(p: &Path, ext: &str) -> PathBuf {
    if p.extension().is_some_and(|e| e.eq_ignore_ascii_case(ext)) {
        p.to_path_buf()
    } else {
        let mut s = p.as_os_str().to_os_string();
        s.push(".");
        s.push(ext);
        PathBuf::from(s)
    }
}

#[derive(Args)]
struct CountArgs {
    /// K-mer length, 5 to 64
    #[arg(short, value_parser = parse_k)]
    k: usize,
    /// Also write PREFIX.ktab, the table of k-mers and their counts
    ///
    /// With a value, only the k-mers seen at least N times: -t=3, -t3 or --table=3 (FastK -t3). A
    /// bare -t keeps every k-mer.
    #[arg(short, long, value_name = "N", num_args = 0..=1, require_equals = true, default_missing_value = "1", value_parser = parse_count)]
    table: Option<u16>,
    /// Also write PREFIX.prof: each input sequence's k-mer count profile (FastK -p)
    ///
    /// A sequence's profile is the count, in this data set, of the k-mer at each of its
    /// positions (0 where the k-mer touches a non-acgt base). Print it with 'mmkt prof'.
    #[arg(short, long)]
    profile: bool,
    /// Output prefix [default: the first input's path without its extension]
    ///
    /// A trailing .hist, .ktab or .prof is dropped. The directory must exist. Reading stdin
    /// ('-') needs --out.
    #[arg(short, long, value_name = "PREFIX")]
    out: Option<PathBuf>,
    /// Threads [default: $LSB_DJOB_NUMPROC, else all cores]
    #[arg(short = 'T', long, default_value_t = 0, hide_default_value = true, value_parser = parse_threads)]
    threads: usize,
    /// GB of memory for counting [default: 12, or 3/4 of the memory free if less]
    ///
    /// FastK's -M. With -p from k 21, and without it above k 32, the input is read once and
    /// written to --tmp as super-mers (runs of k-mers with the same minimizer, as FastK does), and
    /// these are counted a group of minimizer bins at a time, each group sized to fit with its
    /// counts and the threads' work; each distinct super-mer's profile is made once and the
    /// profiles are put together read by read. Otherwise k-mers are counted as they are read: data
    /// with more k-mers than fit are counted a part at a time, counts that would pass it are
    /// spilled to --tmp and merged back at the end, and with -p the input is read again and
    /// profiled against the table on disk (one of every k-mer, in --tmp, if there is no table or it
    /// has a cutoff); input that fits in one batch, or comes from stdin, is profiled against counts
    /// held in memory, and if those cannot fit in the memory left the count stops with a message
    /// giving the memory it needs. Either way the table is written as it is merged, never held,
    /// so the count, the program's own 32 MB and the reader's buffers included, takes about this
    /// much however big the table. Under LSF, the memory free is the job's -M.
    #[arg(long, value_name = "GB")]
    mem: Option<f64>,
    /// Directory for temporary files [default: $TMPDIR, else /tmp]
    ///
    /// FastK's -P. Files there are removed as soon as they are made, so nothing is left behind
    /// however the count ends. Counting through super-mers (see --mem), the input's super-mers go
    /// there, about a byte a base (1.5 at k 21), with the table's runs (about its size) and, with
    /// -p, the profiles' pieces: for 26.8 Gb of HiFi reads they peaked at 61 GB at k48 with -t -p
    /// and 87 GB at k21. Otherwise counts that would pass --mem are spilled there, and with -p and
    /// no table, or a table with a cutoff, a table of every k-mer is written there for the profiles
    /// (as big as such a table).
    #[arg(long, value_name = "DIR")]
    tmp: Option<PathBuf>,
    /// Hidden part files the table and profiles are split into
    ///
    /// FastK writes one per thread; give FastK's -T to get the same part files as FastK. More
    /// parts are no faster to read, but are written faster on Lustre (8 parts: about 2.5x).
    #[arg(long, default_value_t = 1, value_name = "N", value_parser = parse_parts)]
    parts: usize,
    /// Reference FASTA for CRAM input [default: as samtools: the @SQ UR file, or REF_PATH]
    ///
    /// CRAM stores mapped reads' bases as differences from the reference. Plain, gzip or BGZF;
    /// read through its .fai if it has one, else into memory.
    #[arg(long, value_name = "FASTA")]
    reference: Option<PathBuf>,
    /// Homopolymer-compress every sequence before counting (FastK -c)
    ///
    /// Each run of one letter becomes one letter: AAAACGG is counted as ACG, and --profile gives
    /// the profiles of the compressed sequences. As FastK: case matters (AaAa is not a run), and a
    /// run of Ns becomes one N.
    #[arg(long)]
    hoco: bool,
    /// Ignore the first N bases of every sequence, such as bar codes (FastK -bc)
    ///
    /// With --hoco, the first N of the compressed sequence, as FastK does. A sequence of N bases or
    /// fewer has no k-mers (and an empty profile).
    #[arg(long, value_name = "N", default_value_t = 0, hide_default_value = true)]
    skip: usize,
    /// Sequence files: FASTA, FASTQ, GenBank/EMBL (plain, gzip, BGZF or zstd; '-' is stdin), SAM,
    /// BAM or CRAM
    #[arg(required = true, value_name = "SEQS")]
    inputs: Vec<PathBuf>,
    #[command(flatten)]
    prov: ProvArgs,
}

#[derive(Args)]
struct ProfileArgs {
    /// The table to look k-mers up in (PREFIX or PREFIX.ktab); k is the table's
    #[arg(short, long, value_name = "TABLE")]
    table: PathBuf,
    /// Output prefix [default: the first input's path without its extension]
    ///
    /// Writes PREFIX.prof and its hidden parts. A trailing .prof is dropped. Reading stdin ('-')
    /// needs --out.
    #[arg(short, long, value_name = "PREFIX")]
    out: Option<PathBuf>,
    /// Threads [default: $LSB_DJOB_NUMPROC, else all cores]
    #[arg(short = 'T', long, default_value_t = 0, hide_default_value = true, value_parser = parse_threads)]
    threads: usize,
    /// Hidden part-file pairs the profiles are split into
    ///
    /// FastK writes one pair per thread; give FastK's -T to get the same part files as FastK.
    #[arg(long, default_value_t = 1, value_name = "N", value_parser = parse_parts)]
    parts: usize,
    /// Reference FASTA for CRAM input [default: as samtools: the @SQ UR file, or REF_PATH]
    ///
    /// CRAM stores mapped reads' bases as differences from the reference. Plain, gzip or BGZF;
    /// read through its .fai if it has one, else into memory.
    #[arg(long, value_name = "FASTA")]
    reference: Option<PathBuf>,
    /// Homopolymer-compress every sequence before profiling it (FastK -c)
    ///
    /// Each run of one letter becomes one letter (case-sensitive; a run of Ns becomes one N), and
    /// the profile is of the compressed sequence. For a table counted with 'count --hoco'.
    #[arg(long)]
    hoco: bool,
    /// Ignore the first N bases of every sequence, such as bar codes (FastK -bc)
    ///
    /// With --hoco, the first N of the compressed sequence. The profile starts after them; a
    /// sequence of N bases or fewer has an empty profile.
    #[arg(long, value_name = "N", default_value_t = 0, hide_default_value = true)]
    skip: usize,
    /// Sequence files: FASTA, FASTQ, GenBank/EMBL (plain, gzip, BGZF or zstd; '-' is stdin), SAM,
    /// BAM or CRAM
    #[arg(required = true, value_name = "SEQS")]
    inputs: Vec<PathBuf>,
    #[command(flatten)]
    prov: ProvArgs,
}

#[derive(Args)]
struct HistArgs {
    /// Count range LOW:HIGH, or HIGH for 1:HIGH [default: 1:100]
    ///
    /// Counts above HIGH are added to HIGH's row and counts below LOW to LOW's (Histex -h).
    #[arg(short, long, value_name = "[LOW:]HIGH", value_parser = parse_range)]
    range: Option<(u32, u32)>,
    /// Tab-separated 'freq count' lines (Histex -A)
    #[arg(short = 'A', long)]
    ascii: bool,
    /// The form GeneScope.FK reads (Histex -G): every count from 1 to at least 1000
    #[arg(short = 'G', long, conflicts_with_all = ["ascii", "instances"])]
    genescope: bool,
    /// Count k-mer instances (count x k-mers) rather than distinct k-mers (Histex -k)
    #[arg(short, long)]
    instances: bool,
    /// Print the peaks and the depth of one copy instead of the histogram
    ///
    /// A 'depth D' line, then a 'peak AT HEIGHT MULTIPLE' line for each peak, lowest first:
    /// its top, its height over the highest peak's, and the multiple of D it is on (- for none).
    #[arg(long, conflicts_with_all = ["range", "ascii", "genescope", "instances"])]
    peaks: bool,
    /// The histogram: PREFIX or PREFIX.hist
    #[arg(value_name = "HIST")]
    hist: PathBuf,
}

#[derive(Args)]
struct TableArgs {
    /// Tab-separated 'kmer count' lines, no header (Tabex -A)
    #[arg(short = 'A', long)]
    ascii: bool,
    /// Check the k-mers are in order instead of printing them (Tabex -C)
    #[arg(short = 'C', long, conflicts_with_all = ["ascii", "min_count"])]
    check: bool,
    /// Only k-mers with count N or more (Tabex -t)
    #[arg(short = 't', long, value_name = "N", default_value_t = 0, hide_default_value = true)]
    min_count: u32,
    /// The table: PREFIX or PREFIX.ktab
    #[arg(value_name = "TABLE")]
    table: PathBuf,
    /// Part of the table: an index, a k-mer prefix, or FROM-TO of either [default: all]
    ///
    /// Indices count from 0; a prefix picks every k-mer starting with it (acg); FROM-TO
    /// includes both ends (3-10, acg-act, 0-acc).
    #[arg(value_name = "ADDRESS")]
    address: Option<String>,
    #[command(flatten)]
    prov: ProvArgs,
}

#[derive(Args)]
struct ProfArgs {
    /// Tab-separated output (Profex -A)
    #[arg(short = 'A', long)]
    ascii: bool,
    /// Runs of equal non-zero counts instead of every position (Profex -z)
    #[arg(short = 'z', long)]
    runs: bool,
    /// The profiles: PREFIX or PREFIX.prof
    #[arg(value_name = "PROF")]
    profiles: PathBuf,
    /// Sequences to print, numbered from 1: N, N-M, or N-# (to the last) [default: all]
    #[arg(value_name = "READS")]
    reads: Vec<String>,
    #[command(flatten)]
    prov: ProvArgs,
}

#[derive(Args)]
struct CombineArgs {
    /// Also write NAME.hist for each output, over counts LOW:HIGH [default range: 1:32767]
    ///
    /// Give the range with '=': --hist=1:1000 (Logex -h1:1000). A bare --hist is 1:32767.
    #[arg(long, value_name = "[LOW:]HIGH", num_args = 0..=1, require_equals = true, default_missing_value = "1:32767", value_parser = parse_range)]
    hist: Option<(u32, u32)>,
    /// Write only the histograms, no tables (Logex -H); --hist=RANGE sets their range
    #[arg(long)]
    hist_only: bool,
    /// Threads; each output table is written in this many part files
    #[arg(short = 'T', long, default_value_t = 4, value_parser = parse_threads)]
    threads: usize,
    /// One or more assignments NAME=EXPR, then up to 10 tables: PREFIX or PREFIX.ktab (A, B, ... in EXPR)
    #[arg(required = true, value_name = "ARGS")]
    args: Vec<String>,
}

#[derive(Args)]
struct MergeArgs {
    /// Output prefix: writes OUT.ktab (and parts) and OUT.hist
    #[arg(short, long, value_name = "OUT")]
    out: PathBuf,
    /// Write only the histogram, OUT.hist (Fastmerge -h)
    #[arg(long, conflicts_with = "table_only")]
    hist_only: bool,
    /// Write only the table, OUT.ktab (Fastmerge -t)
    #[arg(long)]
    table_only: bool,
    /// Threads; the table has THREADS x PARTS part files
    #[arg(short = 'T', long, default_value_t = 4, value_parser = parse_threads)]
    threads: usize,
    /// Table part files per thread (Fastmerge -#)
    #[arg(long, default_value_t = 1, value_name = "N", value_parser = parse_parts)]
    parts: usize,
    /// Merge only slice N of D equal slices of the k-mers, as N/D (Fastmerge -SNofD)
    ///
    /// For splitting a large merge into D jobs, each writing its own output.
    #[arg(long, value_name = "N/D", value_parser = parse_slice)]
    slice: Option<(usize, usize)>,
    /// Tables to merge: PREFIX or PREFIX.ktab (their PREFIX.hist are read for the histogram)
    #[arg(required = true, value_name = "TABLE")]
    tables: Vec<PathBuf>,
}

/// Tables named on the command line and/or listed in a TSV.
#[derive(Args)]
struct TableList {
    /// TSV of tables, one per line: PATH, or NAME<TAB>PATH (NAME heads the table's column)
    ///
    /// Without a name a table is named after its file, without .ktab. Names must be unique.
    #[arg(long, value_name = "TSV")]
    tables: Option<PathBuf>,
}

#[derive(Clone, Copy, clap::ValueEnum)]
enum MatrixStatArg {
    /// K-mers in both tables (on the diagonal: in the table)
    Shared,
    /// shared / (kmers_a + kmers_b - shared)
    Jaccard,
    /// Share of the row table's k-mers found in the column table
    Containment,
    /// Mash distance, -ln(2J / (1 + J)) / k
    Mash,
}

#[derive(Args)]
struct SharedArgs {
    /// Tables: PREFIX or PREFIX.ktab, all of one k
    #[arg(value_name = "TABLE")]
    table: Vec<PathBuf>,
    #[command(flatten)]
    list: TableList,
    /// A k-mer counts for a table only if its count there is at least C
    #[arg(long, default_value_t = 1, value_name = "C", value_parser = parse_count)]
    min_count: u16,
    /// ... and at most C [default: no limit]
    #[arg(long, value_name = "C", value_parser = parse_count)]
    max_count: Option<u16>,
    /// Write a square matrix of one value instead of one line per pair
    #[arg(long, value_enum, value_name = "STAT")]
    matrix: Option<MatrixStatArg>,
    /// Output file [default: stdout]
    #[arg(short, long, value_name = "FILE")]
    out: Option<PathBuf>,
    /// Threads [default: $LSB_DJOB_NUMPROC, else all cores]
    #[arg(short = 'T', long, default_value_t = 0, hide_default_value = true, value_parser = parse_threads)]
    threads: usize,
    #[command(flatten)]
    prov: ProvArgs,
}

#[derive(Args)]
struct CompArgs {
    /// The reads' table: PREFIX or PREFIX.ktab, with its histogram PREFIX.hist next to it
    #[arg(value_name = "READS")]
    reads: PathBuf,
    /// One or two assemblies: FASTA or FASTQ; plain, gzip, BGZF or zstd (files, not stdin)
    #[arg(value_name = "ASM", required = true, num_args = 1..=2)]
    asm: Vec<PathBuf>,
    /// Output prefix: PREFIX.qv, PREFIX.completeness.stats, ... (its directory must exist)
    #[arg(short, long, value_name = "PREFIX")]
    out: PathBuf,
    /// Memory for counting each assembly's k-mers, in GB [default: as 'mmkt count']
    #[arg(long, value_name = "GB")]
    mem: Option<f64>,
    /// Directory for the assemblies' k-mer tables while they are compared [default: $TMPDIR, else /tmp]
    #[arg(long, value_name = "DIR")]
    tmp: Option<PathBuf>,
    /// Bases of an assembly scanned at a time
    #[arg(long, default_value = "64M", value_parser = parse_size, value_name = "LEN")]
    batch: usize,
    /// Threads [default: $LSB_DJOB_NUMPROC, else all cores]
    #[arg(short = 'T', long, default_value_t = 0, hide_default_value = true, value_parser = parse_threads)]
    threads: usize,
    /// Also write the copy-number track, in windows of LEN k-mer positions (10k, 1M allowed):
    /// PREFIX.ASM.windows.tsv, PREFIX.ASM.copy.bed (collapsed and expanded segments), PREFIX.copy.stats
    #[arg(long, value_parser = parse_size, value_name = "LEN", help_heading = "Copy-number track")]
    windows: Option<usize>,
    /// The read count of one copy (for both haplotypes, of one haplotype's), for --windows and
    /// --organelle [default: a peak of READS.hist or half of one, chosen with a sample of the
    /// assemblies' k-mers]
    #[arg(long, value_name = "C", help_heading = "Copy-number track")]
    depth: Option<f64>,
    /// The least score of a segment: its collapsed (or expanded) positions less the others
    #[arg(long, default_value_t = 1000.0, value_name = "N", requires = "windows", help_heading = "Copy-number track")]
    min_score: f64,
    /// The read files the reads' table was made from (comma-separated, or repeated): the k-mers at
    /// the count cap (32,767) are counted again in them, one more pass over the reads, for their
    /// true counts in --windows and --organelle; checked on some 2,000 k-mers below the cap, which
    /// must match, or be close (within 1% at the median, 75% of them within 1%: counts scaled)
    /// [default: the true counts in the table's side file, if it has one]
    #[arg(long, value_name = "FILES", value_delimiter = ',', help_heading = "Copy-number track")]
    recount: Vec<PathBuf>,
    /// Also find organelle DNA by read depth, with no homology search: PREFIX.ASM.organelle.tsv
    /// (each sequence's depth) and PREFIX.ASM.organelle.bed (stretches at organelle depth, each end
    /// tested for reads that cross it). Organelle sequences: the assemblies' records whose headers
    /// name an organelle, and --organelle-seqs
    #[arg(long, help_heading = "Organelle depth")]
    organelle: bool,
    /// More organelle sequences (FASTA or FASTQ, any compression), e.g. the assembled
    /// mitochondrion and plastid; implies --organelle; may be repeated
    #[arg(long, value_name = "FILE", help_heading = "Organelle depth")]
    organelle_seqs: Vec<PathBuf>,
    #[command(flatten)]
    prov: ProvArgs,
}

#[derive(Args)]
struct WindowsArgs {
    /// Sequences: FASTA, FASTQ or GenBank/EMBL; plain, gzip, BGZF or zstd; '-' is stdin
    #[arg(value_name = "SEQS")]
    seqs: PathBuf,
    /// Tables: PREFIX or PREFIX.ktab, all of one k; one output column each
    #[arg(value_name = "TABLE")]
    table: Vec<PathBuf>,
    #[command(flatten)]
    list: TableList,
    /// Window length in k-mer positions; 10k, 1M (powers of 1000) allowed
    #[arg(short, long, value_parser = parse_size, value_name = "LEN")]
    window: usize,
    /// Distance between window starts [default: the window length, no overlap]
    #[arg(short, long, value_parser = parse_size, value_name = "LEN")]
    step: Option<usize>,
    /// A position counts for a table if its k-mer's count there is at least C
    #[arg(long, default_value_t = 1, value_name = "C", value_parser = parse_count)]
    min_count: u16,
    /// ... and at most C, e.g. 1 for single-copy k-mers [default: no limit]
    #[arg(long, value_name = "C", value_parser = parse_count)]
    max_count: Option<u16>,
    /// Leave out windows with fewer positions than this (the short ones at sequence ends)
    #[arg(long, default_value = "1", value_parser = parse_size, value_name = "LEN")]
    min_len: usize,
    /// Per table, write the sum of the counts that pass instead of the number of positions
    #[arg(long)]
    sum: bool,
    /// Bases profiled at a time; memory is about 7 bytes per base
    #[arg(long, default_value = "64M", value_parser = parse_size, value_name = "LEN")]
    batch: usize,
    /// Output file [default: stdout]
    #[arg(short, long, value_name = "FILE")]
    out: Option<PathBuf>,
    /// Threads [default: $LSB_DJOB_NUMPROC, else all cores]
    #[arg(short = 'T', long, default_value_t = 0, hide_default_value = true, value_parser = parse_threads)]
    threads: usize,
    #[command(flatten)]
    prov: ProvArgs,
}

#[derive(Args)]
#[command(group = clap::ArgGroup::new("set").required(true))]
struct MatrixArgs {
    /// The k-mers: a list, one per line, as for 'mmkt build' ('-' is stdin)
    #[arg(long, value_name = "FILE", group = "set")]
    kmers: Option<PathBuf>,
    /// The k-mers: those of a table, PREFIX or PREFIX.ktab
    #[arg(long, value_name = "TABLE", group = "set")]
    kmer_table: Option<PathBuf>,
    /// Tables to count in: PREFIX or PREFIX.ktab, of the k-mers' k; one output column each
    #[arg(value_name = "TABLE")]
    table: Vec<PathBuf>,
    #[command(flatten)]
    list: TableList,
    /// Reads to count the k-mers in, without a table: [NAME=]FILE[,FILE...]; one column each
    ///
    /// Sequence files as for 'mmkt count' (FASTA, FASTQ, GenBank/EMBL, plain or compressed; '-' is
    /// stdin; SAM, BAM or CRAM), read once, counted as 'mmkt count' counts them. The column is
    /// NAME, else the first file's name without its extensions. Repeat for more read sets.
    #[arg(long, value_name = "[NAME=]FILES")]
    reads: Vec<String>,
    /// With --reads: reference FASTA for CRAM input, as for 'mmkt count'
    #[arg(long, value_name = "FASTA", requires = "reads")]
    reference: Option<PathBuf>,
    /// With --reads: homopolymer-compress every sequence first, as 'mmkt count --hoco'
    #[arg(long, requires = "reads")]
    hoco: bool,
    /// With --reads: ignore the first N bases of every sequence, as 'mmkt count --skip'
    #[arg(long, value_name = "N", default_value_t = 0, hide_default_value = true, requires = "reads")]
    skip: usize,
    /// Output file [default: stdout]
    #[arg(short, long, value_name = "FILE")]
    out: Option<PathBuf>,
    /// Threads [default: $LSB_DJOB_NUMPROC, else all cores]
    #[arg(short = 'T', long, default_value_t = 0, hide_default_value = true, value_parser = parse_threads)]
    threads: usize,
    #[command(flatten)]
    prov: ProvArgs,
}

#[derive(Args)]
struct BuildArgs {
    /// List of k-mers, one per line ('-' is stdin); other fields after the k-mer are ignored
    #[arg(value_name = "LIST")]
    list: PathBuf,
    /// The table to write: PREFIX.ktab and its hidden part files
    #[arg(short, long, value_name = "PREFIX")]
    out: PathBuf,
    /// Take each line's second field as its k-mer's count [default: every line counts 1]
    #[arg(long)]
    counts: bool,
    /// K-mer length, 5 to 64 [default: the first k-mer's]; needed for an empty list
    #[arg(short, value_parser = parse_k)]
    k: Option<usize>,
    /// Keep only the k-mers with a count of at least N (FastK -tN)
    #[arg(long, default_value_t = 1, value_name = "N", value_parser = parse_count)]
    min_count: u16,
    /// Hidden part files to write the table in
    #[arg(long, default_value_t = 1, value_name = "N", value_parser = parse_parts)]
    parts: usize,
    /// Threads [default: $LSB_DJOB_NUMPROC, else all cores]
    #[arg(short = 'T', long, default_value_t = 0, hide_default_value = true, value_parser = parse_threads)]
    threads: usize,
    #[command(flatten)]
    prov: ProvArgs,
}

#[derive(Subcommand)]
enum EnrichCmd {
    /// Two tables, A and B: kmer, count_A, count_B, E, saturated
    #[command(long_about = help::ENRICH_PAIR)]
    Pair {
        /// Table A: PREFIX or PREFIX.ktab
        #[arg(value_name = "A")]
        a: PathBuf,
        /// Table B, of the same k
        #[arg(value_name = "B")]
        b: PathBuf,
        #[command(flatten)]
        o: EnrichOpts,
    },
    /// Many tables and groups of homeologs: kmer, log2((count+α)/N) per table, saturated
    #[command(long_about = help::ENRICH_MATRIX)]
    Matrix {
        /// TSV of tables, one per line: PATH, NAME<TAB>PATH or NAME<TAB>PATH<TAB>NORMALISER
        #[arg(long, value_name = "TSV")]
        tables: PathBuf,
        /// TSV of homeolog groups: two or more table names per line, every pair compared
        #[arg(long, value_name = "TSV")]
        pairs: PathBuf,
        /// Keep a k-mer only if it is enriched in every compared pair, not just one
        #[arg(long)]
        require_all_pairs: bool,
        #[command(flatten)]
        o: EnrichOpts,
    },
}

#[derive(Args)]
struct EnrichOpts {
    /// Pseudocount α added to every count
    #[arg(long, default_value_t = 1.0, value_name = "α")]
    pseudocount: f64,
    /// TSV of normalisers, TABLE<TAB>N (e.g. lengths in bp) [default: each table's sum of counts]
    #[arg(long, value_name = "TSV")]
    norm: Option<PathBuf>,
    /// Keep k-mers whose largest count (over the pair, or over all tables) is at least T
    #[arg(long, default_value_t = 0, value_name = "T")]
    min_max: u32,
    /// Keep k-mers with count_A + count_B >= T (per pair)
    #[arg(long, default_value_t = 0, value_name = "T")]
    min_sum: u32,
    /// Keep k-mers with |E| >= t (1 = two-fold)
    #[arg(long, default_value_t = 1.0, value_name = "t")]
    min_abs_log2: f64,
    /// Output file [default: stdout]
    #[arg(short, long, value_name = "FILE")]
    out: Option<PathBuf>,
    /// Threads [default: $LSB_DJOB_NUMPROC, else all cores]
    #[arg(short = 'T', long, default_value_t = 0, hide_default_value = true, value_parser = parse_threads)]
    threads: usize,
    #[command(flatten)]
    prov: ProvArgs,
}

/// FastK's arguments, passed through untouched. main() hands valid
/// `mmkt compat CMD ...` calls to compat.rs before clap sees them (clap
/// would take FastK's -h as help); these definitions give the help, with
/// --help only (-h is Histex's and Logex's range).
#[derive(Args)]
struct FastkArgs {
    /// The FastK program's arguments, as FastK takes them
    #[arg(trailing_var_arg = true, allow_hyphen_values = true, value_name = "ARGS")]
    args: Vec<String>,
    /// Print help
    #[arg(long, action = clap::ArgAction::Help)]
    help: Option<bool>,
}

#[derive(Subcommand)]
enum CompatCmd {
    /// FastK: count k-mers, or profile against a table (-p:TABLE)
    #[command(disable_help_flag = true, long_about = help::COMPAT_COUNT)]
    Count(FastkArgs),
    /// Histex: print a histogram
    #[command(disable_help_flag = true, long_about = help::COMPAT_HIST)]
    Hist(FastkArgs),
    /// Tabex: print a table
    #[command(disable_help_flag = true, long_about = help::COMPAT_TABLE)]
    Table(FastkArgs),
    /// Profex: print profiles
    #[command(disable_help_flag = true, long_about = help::COMPAT_PROF)]
    Prof(FastkArgs),
    /// Logex: set operations on tables
    #[command(disable_help_flag = true, long_about = help::COMPAT_COMBINE)]
    Combine(FastkArgs),
    /// Fastmerge: merge the tables of separate runs
    #[command(disable_help_flag = true, long_about = help::COMPAT_MERGE)]
    Merge(FastkArgs),
}

/// A k-mer length.
fn parse_k(s: &str) -> Result<usize, String> {
    match s.parse::<usize>() {
        Ok(k) if (mmkt::MIN_K..=mmkt::MAX_K).contains(&k) => Ok(k),
        Ok(k) => Err(format!("k must be {} to {} ({k})", mmkt::MIN_K, mmkt::MAX_K)),
        Err(_) => Err(format!("{s:?} is not a k-mer length")),
    }
}

/// A count, 1 to 32767 (FastK's counts stop there).
fn parse_count(s: &str) -> Result<u16, String> {
    match s.parse::<u32>() {
        Ok(c) if (1..=mmkt::MAX_COUNT as u32).contains(&c) => Ok(c as u16),
        Ok(c) => Err(format!("counts are 1 to {} ({c})", mmkt::MAX_COUNT)),
        Err(_) => Err(format!("{s:?} is not a count")),
    }
}

/// A number of part files, 1 to 4096.
fn parse_parts(s: &str) -> Result<usize, String> {
    match s.parse::<usize>() {
        Ok(n) if (1..=4096).contains(&n) => Ok(n),
        Ok(n) => Err(format!("parts are 1 to 4096 ({n})")),
        Err(_) => Err(format!("{s:?} is not a number of parts")),
    }
}

/// A count range: `HIGH` (1:HIGH) or `LOW:HIGH`, 1 <= LOW <= HIGH <= 32767.
fn parse_range(s: &str) -> Result<(u32, u32), String> {
    let num = |t: &str| t.trim().parse::<u32>().map_err(|_| format!("{s:?} is not a range LOW:HIGH or HIGH"));
    let (low, high) = match s.split_once(':') {
        Some((l, h)) => (num(l)?, num(h)?),
        None => (1, num(s)?),
    };
    if low < 1 || high > mmkt::MAX_COUNT as u32 || low > high {
        return Err(format!("the range must be within 1:{} with LOW <= HIGH ({s})", mmkt::MAX_COUNT));
    }
    Ok((low, high))
}

/// A merge slice `N/D`, 1 <= N <= D.
fn parse_slice(s: &str) -> Result<(usize, usize), String> {
    let bad = || format!("{s:?} is not a slice N/D (1 <= N <= D)");
    let (n, d) = s.split_once('/').ok_or_else(bad)?;
    let (n, d): (usize, usize) = (n.trim().parse().map_err(|_| bad())?, d.trim().parse().map_err(|_| bad())?);
    if n < 1 || n > d {
        return Err(bad());
    }
    Ok((n, d))
}

/// A thread count: 0 (the default number) to 4096.
fn parse_threads(s: &str) -> Result<usize, String> {
    match s.parse::<usize>() {
        Ok(n) if n <= 4096 => Ok(n),
        Ok(_) => Err("at most 4096 threads".into()),
        Err(_) => Err(format!("{s:?} is not a number of threads")),
    }
}

/// A size such as 1000, 10k, 1.5M or 2G (powers of 1000).
fn parse_size(s: &str) -> Result<usize, String> {
    let t = s.trim();
    let (num, mult) = match t.chars().last() {
        Some('k' | 'K') => (&t[..t.len() - 1], 1e3),
        Some('m' | 'M') => (&t[..t.len() - 1], 1e6),
        Some('g' | 'G') => (&t[..t.len() - 1], 1e9),
        _ => (t, 1.0),
    };
    let v: f64 = num.parse().map_err(|_| format!("{s:?} is not a size (e.g. 5000, 10k, 1M)"))?;
    let v = v * mult;
    if !(v >= 0.0 && v.fract() == 0.0 && v < 1e18) {
        return Err(format!("{s:?} is not a whole number of positions"));
    }
    Ok(v as usize)
}

/// Opens the tables given as arguments and in `--tables`, named (uniquely)
/// by the TSV or else after their files. Also gives the files read, for the
/// provenance line: each table's .ktab, then the TSV.
fn open_tables(args: &[PathBuf], list: &TableList) -> anyhow::Result<(Vec<Table>, Vec<PathBuf>)> {
    let mut listed: Vec<lists::Listed> = args.iter().map(|p| lists::Listed { name: None, path: p.clone(), norm: None }).collect();
    if let Some(l) = &list.tables {
        listed.extend(lists::read_table_list(l)?);
    }
    if listed.is_empty() {
        anyhow::bail!("no tables given (as arguments or with --tables)");
    }
    let mut out: Vec<Table> = Vec::with_capacity(listed.len());
    let mut files: Vec<PathBuf> = listed.iter().map(|l| fastk_file(&l.path, "ktab")).collect();
    files.extend(list.tables.clone());
    for l in listed {
        let t = open_named(&l)?;
        if out.iter().any(|u| u.name() == t.name()) {
            anyhow::bail!("Two tables are named {}: names must be unique (name them in a --tables TSV)", t.name());
        }
        warn_min_count(&t, "absent");
        out.push(t);
    }
    Ok((out, files))
}

/// A listed table, opened and named.
fn open_named(l: &lists::Listed) -> anyhow::Result<Table> {
    let t = Table::open(&l.path).map_err(|e| anyhow::anyhow!("Cannot open table {} ({e})", l.path.display()))?;
    warn_mended(&t);
    Ok(match &l.name {
        Some(n) => t.with_name(n),
        None => t,
    })
}

/// Warns that a table's files hold entries out of order (FastK bug FK-34,
/// in tables Fastmerge made from 2 or 3 tables), which are read in their
/// places, or k-mers split over entries (FK-50, in tables FastK counted
/// before April 2021), which are read as one.
pub(crate) fn warn_mended(t: &Table) {
    if t.mended() > 0 {
        mmio::log::warn!(
            "table {} has {} entries out of order (FastK bug FK-34: Fastmerge of 2 or 3 tables); read in their places, counts of split k-mers added",
            t.name(),
            t.mended()
        );
    }
    if t.split_kmers() {
        mmio::log::warn!(
            "table {} holds k-mers split over neighbouring entries (FastK bug FK-50: FastK before April 2021); each read as one, counts added",
            t.name()
        );
    }
}

/// Warns that a table made with a count cutoff lacks the k-mers below it.
fn warn_min_count(t: &Table, absent: &str) {
    if t.min_count() > 1 {
        mmio::log::warn!(
            "table {} leaves out k-mers with counts below {} (made with --table={}); they count as {absent}",
            t.name(),
            t.min_count(),
            t.min_count()
        );
    }
}

/// The output file, or stdout, started with the provenance line if it is a
/// file and the line is wanted.
fn output(path: &Option<PathBuf>, prov: &mmio::Provenance) -> anyhow::Result<Box<dyn Write>> {
    let wanted = prov.wanted(path.as_deref());
    let mut out: Box<dyn Write> = match path {
        Some(p) => Box::new(std::io::BufWriter::with_capacity(1 << 20, std::fs::File::create(p).with_context(|| format!("Cannot create {}", p.display()))?)),
        None => Box::new(std::io::BufWriter::with_capacity(1 << 20, std::io::stdout().lock())),
    };
    if wanted {
        prov.write_table(&mut out)?;
    }
    Ok(out)
}

fn threads_or_default(t: usize) -> usize {
    if t == 0 { mmkt::default_threads() } else { t }
}

/// The histogram next to a table: `reads` or `reads.ktab` gives `reads.hist`.
fn table_hist(p: &Path) -> PathBuf {
    fastk_file(p, "ktab").with_extension("hist")
}

fn comp(a: CompArgs) -> anyhow::Result<()> {
    use mmkt::comp::organelle::{OrganelleOptions, OrganelleScan, Organelles, SequenceCall, StretchCall};
    use mmkt::comp::track::{CopyOptions, TrackPiece};
    use mmkt::comp::{assembly_name, comp_files_with, open_reads, CompOptions, TrackFn, TrackInfo};
    if a.mem.is_some_and(|g| !(g > 0.0 && g.is_finite())) {
        anyhow::bail!("--mem must be a positive number of GB");
    }
    if a.windows == Some(0) {
        anyhow::bail!("--windows must be positive");
    }
    if a.depth.is_some_and(|d| !(d > 0.0 && d.is_finite())) {
        anyhow::bail!("--depth must be a positive number");
    }
    let organelle = a.organelle || !a.organelle_seqs.is_empty();
    if a.depth.is_some() && a.windows.is_none() && !organelle {
        anyhow::bail!("--depth goes with --windows or --organelle");
    }
    if !a.recount.is_empty() && a.windows.is_none() && !organelle {
        anyhow::bail!("--recount goes with --windows or --organelle");
    }
    for f in &a.recount {
        std::fs::metadata(f).map_err(|e| anyhow::anyhow!("--recount: cannot read {} ({e})", f.display()))?;
    }
    let (reads, hist) = open_reads(&a.reads).map_err(|e| anyhow::anyhow!("Cannot open the reads' table {} ({e})", a.reads.display()))?;
    warn_mended(&reads);
    warn_min_count(&reads, "not in the reads");
    let asms: Vec<(String, &PathBuf)> = a.asm.iter().map(|p| (assembly_name(p), p)).collect();
    let inputs: Vec<PathBuf> = [fastk_file(&a.reads, "ktab"), table_hist(&a.reads)].into_iter().chain(a.asm.iter().cloned()).chain(a.recount.iter().cloned()).collect();
    // the track's and the organelle scan's files start with the provenance
    // line (MerquryFK's never do)
    let header = (a.windows.is_some() || organelle)
        .then(|| {
            let r = a.prov.record(&inputs);
            r.is_on().then(|| r.table_line())
        })
        .flatten();
    a.prov.report(&inputs);
    let opts = CompOptions {
        threads: a.threads,
        memory: a.mem.map(|g| (g * (1u64 << 30) as f64) as usize).unwrap_or(0),
        temp_dir: a.tmp.clone(),
        batch: a.batch,
        copy: a.windows.map(|window| CopyOptions { window, depth: a.depth, min_score: a.min_score, ..Default::default() }),
        header,
        recount: a.recount.clone(),
    };
    let k = reads.k();
    let orgs = if organelle {
        let o = Organelles::read(k, &a.asm, &a.organelle_seqs, threads_or_default(a.threads))?;
        step!("organelle sequences: {} records, {} distinct {k}-mers", o.records().len(), o.distinct());
        if o.is_empty() {
            mmio::log::warn!("no organelle sequences (no header names one; see --organelle-seqs): organelle level by depth alone, so deep repeats such as rDNA and satellites pass too");
        }
        Some(o)
    } else {
        None
    };
    let mut scans: Vec<Option<OrganelleScan>> = a.asm.iter().map(|_| None).collect();
    let c = {
        let mut scan = |info: &TrackInfo, p: &TrackPiece| -> mmkt::Result<()> {
            let slot = &mut scans[info.assembly];
            if slot.is_none() {
                // the nuclear depth: a k-mer's read count on every haplotype
                let depth = a.depth.or(info.depth).ok_or_else(|| {
                    mmkt::Error::Invalid("Cannot find the depth of one copy in the reads' histogram (it has no peak): give it (--depth)".into())
                })? * info.haplotypes as f64;
                *slot = Some(OrganelleScan::new(k, depth, orgs.as_ref(), Some(info.assembly), OrganelleOptions::default())?);
            }
            slot.as_mut().map_or(Ok(()), |s| s.push(p))
        };
        let each: Option<TrackFn> = if organelle { Some(&mut scan) } else { None };
        comp_files_with(&reads, &hist, &asms, &a.out, &opts, each)?
    };
    for s in &c.assemblies {
        let q = s.qv(c.k).map_or("-nan".to_string(), |(_, q)| format!("{q:.1}"));
        let pct = if c.solid_kmers == 0 { 0.0 } else { 100.0 * s.found as f64 / c.solid_kmers as f64 };
        step!("{}: QV {q}, {} of {} k-mers not in the reads; {pct:.2}% of the reads' solid k-mers", s.name, s.unsupported, s.kmers);
    }
    if let Some(t) = &c.copy {
        // a primary's haplotigs hold mostly the second allele of
        // heterozygous regions, at a ratio of about 0.5
        let haplotigs = (t.haplotypes == 1 && t.assemblies.len() == 2).then(|| usize::from(t.assemblies[1].kmers < t.assemblies[0].kmers));
        for (i, s) in t.assemblies.iter().enumerate() {
            let med = s.median_ratio.map_or("NA".to_string(), |m| format!("{m:.2}"));
            let off = if s.kmers == 0 { 0. } else { 100. * s.off as f64 / s.kmers as f64 };
            step!(
                "{}: {} collapsed segments ({} bp), {} expanded ({} bp), {:.0} copies missing; median ratio {med}, {off:.1}% of positions collapsed or expanded",
                s.name,
                s.collapsed,
                s.collapsed_bases,
                s.expanded,
                s.expanded_bases,
                s.missing
            );
            if haplotigs != Some(i) && off > 25. {
                mmio::log::warn!(
                    "{}: {off:.0}% of its positions are collapsed or expanded at one copy = {:.2} reads: that depth looks wrong; give it with --depth",
                    s.name,
                    t.depth
                );
            }
        }
        let haps = if t.haplotypes == 2 { "one haplotype's" } else { "all haplotypes'" };
        let cap = match (t.at_cap, t.true_counts) {
            (0, _) => String::new(),
            (n, true) => match t.recount {
                None => format!("; true counts for the {n} read k-mers at the cap"),
                Some(m) => format!("; true counts for the {n} read k-mers at the cap, from files close to the table's reads (divided by {:.4})", m.ratio),
            },
            (n, false) => format!("; {n} read k-mers at the cap, their copies least values (see --recount)"),
        };
        step!("one copy: {:.2} reads ({haps}); read k-mers in no assembly: {} copies{cap}", t.depth, t.unassembled);
    }
    for ((name, _), scan) in asms.iter().zip(scans) {
        let Some(scan) = scan else { continue };
        let found = scan.finish();
        let path = |s: &str| {
            let mut p = a.out.clone().into_os_string();
            p.push(format!(".{name}.organelle.{s}"));
            PathBuf::from(p)
        };
        for (p, bed) in [(path("tsv"), false), (path("bed"), true)] {
            let f = std::fs::File::create(&p).map_err(|e| anyhow::anyhow!("Cannot create {} ({e})", p.display()))?;
            let mut w = std::io::BufWriter::new(f);
            if let Some(h) = &opts.header {
                writeln!(w, "{}", h.trim_end())?;
            }
            if bed { found.write_stretches(&mut w)? } else { found.write_sequences(&mut w)? }
            w.flush().map_err(|e| anyhow::anyhow!("Cannot write {} ({e})", p.display()))?;
        }
        let whole = found.sequences.iter().filter(|s| s.call == SequenceCall::OrganelleDepth).count();
        let calls = |c: StretchCall| found.stretches.iter().filter(|s| s.call == c).count();
        step!(
            "{name}: organelle level {} reads ({} times the nuclear depth, {:.2}); {whole} sequences at organelle depth; {} stretches ({} insertions, {} chimeric, {} no join, {} unclear)",
            found.level,
            OrganelleOptions::default().multiple,
            found.depth,
            found.stretches.len(),
            calls(StretchCall::Insertion),
            calls(StretchCall::Chimeric),
            calls(StretchCall::NoJoin),
            calls(StretchCall::Unclear)
        );
    }
    Ok(())
}

fn windows(a: WindowsArgs) -> anyhow::Result<()> {
    use mmkt::windows::{windows_files, WindowOptions};
    if a.window == 0 {
        anyhow::bail!("--window must be positive");
    }
    if a.max_count.is_some_and(|m| m < a.min_count) {
        anyhow::bail!("--max-count must be at least --min-count");
    }
    let (tables, files) = open_tables(&a.table, &a.list)?;
    let prov = a.prov.record(std::iter::once(&a.seqs).chain(&files));
    let opts = WindowOptions {
        window: a.window,
        step: a.step.unwrap_or(0),
        min_count: a.min_count,
        max_count: a.max_count.unwrap_or(0),
        min_len: a.min_len,
        sum: a.sum,
        batch: a.batch,
        threads: a.threads,
    };
    let mut out = output(&a.out, &prov)?;
    let st = windows_files(&[&a.seqs], &tables, &opts, &mut out)?;
    out.flush()?;
    step!("{} sequences, {} k-mer positions, {} windows", st.sequences, st.positions, st.windows);
    Ok(())
}

fn matrix(a: MatrixArgs) -> anyhow::Result<()> {
    use mmkt::list::{KmerList, ListOptions};
    use mmkt::matrix::{count_matrix_columns, Column, KmerSet, MatrixOptions};
    let (tables, mut files) = match (a.table.is_empty() && a.list.tables.is_none(), a.reads.is_empty()) {
        (true, false) => (Vec::new(), Vec::new()),
        _ => open_tables(&a.table, &a.list)?,
    };
    let reads = a.reads.iter().map(|r| read_set(r)).collect::<anyhow::Result<Vec<_>>>()?;
    for (name, _) in &reads {
        if tables.iter().any(|t| t.name() == name) || reads.iter().filter(|(n, _)| n == name).count() > 1 {
            anyhow::bail!("Two columns are named {name}: names must be unique (name a read set as NAME=FILES)");
        }
    }
    let set_file = match (&a.kmers, &a.kmer_table) {
        (Some(l), _) => l.clone(),
        (None, Some(t)) => fastk_file(t, "ktab"),
        (None, None) => unreachable!("clap requires one"),
    };
    files.insert(0, set_file);
    files.extend(reads.iter().flat_map(|(_, f)| f.iter().cloned()));
    let prov = a.prov.record(&files);
    let threads = threads_or_default(a.threads);
    let pool = pool(threads)?;
    let (list, set_table);
    let set = match (&a.kmers, &a.kmer_table) {
        (Some(l), _) => {
            // (k from the tables, else from the list)
            list = pool.install(|| KmerList::read(l, &ListOptions { k: tables.first().map(|t| t.k()), counts: false }))?;
            KmerSet::List(&list)
        }
        (None, Some(t)) => {
            set_table = Table::open(t).map_err(|e| anyhow::anyhow!("Cannot open table {} ({e})", t.display()))?;
            warn_mended(&set_table);
            KmerSet::Table(&set_table)
        }
        (None, None) => unreachable!("clap requires one"),
    };
    // each read set counted first, then a column like a table's
    let mut counted = Vec::with_capacity(reads.len());
    if !reads.is_empty() {
        let mut counter = mmkt::Counter::new(set.k())?.threads(threads).hoco(a.hoco).skip(a.skip);
        if let Some(r) = &a.reference {
            counter = counter.reference(r);
        }
        for (name, f) in &reads {
            step!("counting {} k-mers in {name}", set.len());
            counted.push(counter.count_set(set, f)?);
        }
    }
    let mut cols: Vec<Column> = tables.iter().map(Column::Table).collect();
    cols.extend(reads.iter().zip(&counted).map(|((name, _), c)| Column::Counts { name, counts: c }));
    let mut out = output(&a.out, &prov)?;
    let st = count_matrix_columns(set, &cols, &MatrixOptions { threads: a.threads }, &mut out)?;
    out.flush()?;
    let found: Vec<String> = cols.iter().zip(&st.found).map(|(c, f)| format!("{} {f}", c.name())).collect();
    step!("{} k-mers, {} tables, {} read sets; found in each: {}", st.kmers, tables.len(), reads.len(), found.join(", "));
    Ok(())
}

/// A read set of `mmkt matrix --reads`: `[NAME=]FILE[,FILE...]`, named
/// NAME or after its first file, without its directory and extensions.
fn read_set(arg: &str) -> anyhow::Result<(String, Vec<PathBuf>)> {
    let (name, files) = match arg.split_once('=') {
        Some((n, f)) if !n.is_empty() && !n.contains('/') => (Some(n.to_string()), f),
        _ => (None, arg),
    };
    let files: Vec<PathBuf> = files.split(',').filter(|f| !f.is_empty()).map(PathBuf::from).collect();
    let Some(first) = files.first() else { anyhow::bail!("--reads {arg}: no files") };
    let name = name.unwrap_or_else(|| {
        let mut n = first.file_name().map_or_else(|| first.to_string_lossy().into_owned(), |f| f.to_string_lossy().into_owned());
        for ext in [[".gz", ".bgz", ".zst", ".zstd"].as_slice(), &[".fa", ".fasta", ".fna", ".fas", ".fq", ".fastq", ".sam", ".bam", ".cram", ".gb", ".gbk", ".embl"]] {
            if let Some(e) = ext.iter().find(|e| n.len() > e.len() && n.to_ascii_lowercase().ends_with(*e)) {
                n.truncate(n.len() - e.len());
            }
        }
        n
    });
    Ok((name, files))
}

fn build(a: BuildArgs) -> anyhow::Result<()> {
    use mmkt::list::{KmerList, ListOptions};
    a.prov.report([&a.list]);
    let pool = pool(threads_or_default(a.threads))?;
    let list = pool.install(|| KmerList::read(&a.list, &ListOptions { k: a.k, counts: a.counts }))?;
    let opts = TableOptions { min_count: a.min_count, parts: a.parts, threads: a.threads };
    let stub = list.write_table(&a.out, &opts)?;
    let kept = if a.min_count > 1 { list.iter().filter(|&(_, c)| c >= a.min_count).count() } else { list.len() };
    step!("{} k-mers listed, {} distinct (k = {}), {kept} in {}", list.lines(), list.len(), list.k(), stub.display());
    Ok(())
}

fn shared(a: SharedArgs) -> anyhow::Result<()> {
    use mmkt::shared::{shared, MatrixStat, SharedOptions};
    if a.max_count.is_some_and(|m| m < a.min_count) {
        anyhow::bail!("--max-count must be at least --min-count");
    }
    let (tables, files) = open_tables(&a.table, &a.list)?;
    let prov = a.prov.record(&files);
    let opts = SharedOptions { min_count: a.min_count, max_count: a.max_count.unwrap_or(0), threads: a.threads };
    {
        let s = shared(&tables, &opts)?;
        let mut out = output(&a.out, &prov)?;
        match a.matrix {
            None => s.write_pairs(&mut out)?,
            Some(m) => s.write_matrix(
                &mut out,
                match m {
                    MatrixStatArg::Shared => MatrixStat::Shared,
                    MatrixStatArg::Jaccard => MatrixStat::Jaccard,
                    MatrixStatArg::Containment => MatrixStat::Containment,
                    MatrixStatArg::Mash => MatrixStat::Mash,
                },
            )?,
        }
        out.flush()?;
        step!("{} tables, {} distinct k-mers in all", s.len(), s.union());
        Ok(())
    }
}

/// `mmkt compat CMD ARGS...` with CMD one of compat.rs's commands: the
/// command and FastK's arguments, untouched by clap. `--help` alone (and
/// anything else) goes to clap.
fn compat_call(argv: &[String]) -> Option<(&str, &[String])> {
    if argv.get(1).map(String::as_str) != Some("compat") {
        return None;
    }
    let cmd = argv.get(2)?.as_str();
    if !compat::COMMANDS.contains(&cmd) {
        return None;
    }
    let args = &argv[3..];
    if matches!(args, [h] if h == "--help") {
        return None;
    }
    Some((cmd, args))
}

/// `mmkt count -t3` (FastK's habit) as `-t=3`: clap needs the '=' for an
/// optional value, else `-t reads.fa` would take the file as the value.
fn fastk_style_table(mut argv: Vec<String>) -> Vec<String> {
    if argv.get(1).map(String::as_str) == Some("count") {
        for a in argv.iter_mut().skip(2) {
            if a == "--" {
                break;
            }
            if let Some(n) = a.strip_prefix("-t")
                && !n.is_empty()
                && n.bytes().all(|b| b.is_ascii_digit())
            {
                *a = format!("--table={n}");
            }
        }
    }
    argv
}

fn main() -> ExitCode {
    // `mmkt table x | head`: stop quietly when the reader goes, as FastK
    // (a C program) does, rather than report a broken pipe
    // SAFETY: called before any other thread exists
    unsafe {
        libc::signal(libc::SIGPIPE, libc::SIG_DFL);
    }
    let argv: Vec<String> = std::env::args().collect();
    // FastK's command lines keep FastK's arguments and its quiet stderr: no
    // run log
    if let Some((cmd, args)) = compat_call(&argv) {
        return plain_exit(compat::run(cmd, args));
    }
    let cli = Cli::parse_from(fastk_style_table(argv));
    let Cli { cmd, log } = cli;
    if let Cmd::Compat(c) = cmd {
        return plain_exit(compat_cmd(c));
    }
    // the run log on stderr (mm-io's convention): a start line, steps,
    // progress and a summary with the time and memory taken
    let info = log_info(&cmd);
    let config = mmio::log::config!()
        .command(info.command)
        .level(log.level())
        .log_file(log.file())
        .inputs(&info.inputs)
        .data_to_stdout(info.stdout)
        .no_provenance(info.no_provenance);
    let config = match info.threads {
        Some(t) => config.threads(t),
        None => config,
    };
    let run = match mmio::log::init(config) {
        Ok(r) => r,
        Err(e) => {
            eprintln!("mmkt: error: {e}");
            return ExitCode::FAILURE;
        }
    };
    if let Err(e) = run_cmd(cmd) {
        // (the message alone, as before the run log; some of Logex's start
        // with a blank line, which the run log's error line leaves out)
        let msg = e.to_string();
        run.fail(msg.trim_start_matches('\n'));
    }
    drop(run);
    ExitCode::SUCCESS
}

/// The exit of a command run without the run log (`mmkt compat`): its
/// error on stderr as FastK words it, after "mmkt: ".
fn plain_exit(res: anyhow::Result<ExitCode>) -> ExitCode {
    match res {
        Ok(code) => code,
        Err(e) => {
            // FastK's Logex starts some messages with a blank line; keep it
            let msg = e.to_string();
            match msg.strip_prefix('\n') {
                Some(m) => eprintln!("\nmmkt: {m}"),
                None => eprintln!("mmkt: {msg}"),
            }
            ExitCode::FAILURE
        }
    }
}

/// `mmkt compat CMD` as clap parsed it (main() hands valid calls to
/// compat.rs before clap sees them).
fn compat_cmd(c: CompatCmd) -> anyhow::Result<ExitCode> {
    let (cmd, a) = match c {
        CompatCmd::Count(a) => ("count", a),
        CompatCmd::Hist(a) => ("hist", a),
        CompatCmd::Table(a) => ("table", a),
        CompatCmd::Prof(a) => ("prof", a),
        CompatCmd::Combine(a) => ("combine", a),
        CompatCmd::Merge(a) => ("merge", a),
    };
    compat::run(cmd, &a.args)
}

/// What the run log's start line says of a command.
struct LogInfo {
    command: &'static str,
    /// threads, for commands that take a number of them
    threads: Option<usize>,
    /// the main inputs (shown with their sizes; in the --log file's record)
    inputs: Vec<PathBuf>,
    /// its data goes to stdout (no progress on stderr when both are one terminal)
    stdout: bool,
    no_provenance: bool,
}

fn log_info(cmd: &Cmd) -> LogInfo {
    let t = |n: usize| Some(threads_or_default(n));
    let ktabs = |ps: &[PathBuf]| ps.iter().map(|p| fastk_file(p, "ktab")).collect::<Vec<_>>();
    let tsv = |l: &TableList| l.tables.iter().cloned().collect::<Vec<_>>();
    let info = |command, threads, inputs, stdout, no_provenance| LogInfo { command, threads, inputs, stdout, no_provenance };
    match cmd {
        Cmd::Count(a) => info("count", t(a.threads), a.inputs.clone(), false, a.prov.no_provenance),
        Cmd::Profile(a) => {
            let inputs = std::iter::once(fastk_file(&a.table, "ktab")).chain(a.inputs.iter().cloned()).collect();
            info("profile", t(a.threads), inputs, false, a.prov.no_provenance)
        }
        Cmd::Hist(a) => info("hist", None, vec![fastk_file(&a.hist, "hist")], true, false),
        Cmd::Table(a) => info("table", None, vec![fastk_file(&a.table, "ktab")], true, a.prov.no_provenance),
        Cmd::Prof(a) => info("prof", None, vec![fastk_file(&a.profiles, "prof")], true, a.prov.no_provenance),
        Cmd::Combine(a) => {
            let tables = a.args.iter().filter(|x| !x.contains('=')).map(|x| fastk_file(Path::new(x), "ktab")).collect();
            info("combine", Some(a.threads), tables, false, false)
        }
        Cmd::Merge(a) => info("merge", Some(a.threads), ktabs(&a.tables), false, false),
        Cmd::Shared(a) => info("shared", t(a.threads), [ktabs(&a.table), tsv(&a.list)].concat(), a.out.is_none(), a.prov.no_provenance),
        Cmd::Windows(a) => {
            let inputs = [vec![a.seqs.clone()], ktabs(&a.table), tsv(&a.list)].concat();
            info("windows", t(a.threads), inputs, a.out.is_none(), a.prov.no_provenance)
        }
        Cmd::Comp(a) => {
            let inputs = [vec![fastk_file(&a.reads, "ktab"), table_hist(&a.reads)], a.asm.clone()].concat();
            info("comp", t(a.threads), inputs, false, a.prov.no_provenance)
        }
        Cmd::Matrix(a) => {
            let set = a.kmers.clone().or_else(|| a.kmer_table.as_ref().map(|p| fastk_file(p, "ktab")));
            let reads = a.reads.iter().filter_map(|r| read_set(r).ok()).flat_map(|(_, f)| f);
            let inputs = set.into_iter().chain(ktabs(&a.table)).chain(tsv(&a.list)).chain(reads).collect();
            info("matrix", t(a.threads), inputs, a.out.is_none(), a.prov.no_provenance)
        }
        Cmd::Build(a) => info("build", t(a.threads), vec![a.list.clone()], false, a.prov.no_provenance),
        Cmd::Enrich(EnrichCmd::Pair { a, b, o }) => info("enrich pair", t(o.threads), ktabs(&[a.clone(), b.clone()]), o.out.is_none(), o.prov.no_provenance),
        Cmd::Enrich(EnrichCmd::Matrix { tables, pairs, o, .. }) => {
            let inputs = [tables.clone(), pairs.clone()].into_iter().chain(o.norm.clone()).collect();
            info("enrich matrix", t(o.threads), inputs, o.out.is_none(), o.prov.no_provenance)
        }
        Cmd::Compat(_) => info("compat", None, Vec::new(), true, true),
    }
}

/// Runs a command (all but `compat`, which main() runs without the run log).
fn run_cmd(cmd: Cmd) -> anyhow::Result<()> {
    match cmd {
        Cmd::Count(a) => {
            let out = compat::out_prefix(a.out.as_deref(), &a.inputs)?;
            a.prov.report(&a.inputs);
            let mem = a.mem.map(|g| (g * (1u64 << 30) as f64) as usize);
            let io = Io { reference: a.reference.as_deref(), temp: a.tmp.as_deref(), hoco: a.hoco, skip: a.skip };
            count(&a.inputs, a.k, a.table, a.profile, a.threads, Some(a.parts), mem, &out, false, io)?;
        }
        Cmd::Profile(a) => {
            let out = compat::out_prefix(a.out.as_deref(), &a.inputs)?;
            a.prov.report(std::iter::once(fastk_file(&a.table, "ktab")).chain(a.inputs.iter().cloned()));
            let io = Io { reference: a.reference.as_deref(), hoco: a.hoco, skip: a.skip, ..Default::default() };
            profile_against(&a.inputs, &a.table, None, a.threads, Some(a.parts), &out, false, io)?;
        }
        Cmd::Combine(a) => {
            let range = match (a.hist, a.hist_only) {
                (None, true) => Some((1, mmkt::MAX_COUNT as u32)),
                (r, _) => r,
            };
            compat::run_combine(&a.args, range, !a.hist_only, a.threads)?;
        }
        Cmd::Merge(a) => {
            let out = compat::out_prefix(Some(&a.out), &a.tables)?;
            let opts = mmkt::merge::MergeOptions {
                table: !a.hist_only,
                histogram: !a.table_only,
                threads: a.threads,
                parts_per_thread: a.parts,
                slice: a.slice.unwrap_or((1, 1)),
            };
            let m = compat::run_merge(&out, &a.tables, &opts)?;
            step!("{} distinct {}-mers in {}", m.kmers, m.k, out.display());
        }
        Cmd::Enrich(e) => enrich(e)?,
        Cmd::Matrix(a) => matrix(a)?,
        Cmd::Build(a) => build(a)?,
        Cmd::Windows(a) => windows(a)?,
        Cmd::Comp(a) => comp(a)?,
        Cmd::Shared(a) => shared(a)?,
        Cmd::Compat(_) => unreachable!("main() runs compat itself, without the run log"),
        Cmd::Prof(a) => {
            let prov = a.prov.record([fastk_file(&a.profiles, "prof")]);
            let p = Profiles::open(&a.profiles)?;
            let ranges = compat::parse_read_ranges(&a.reads, p.len())?;
            let style = if a.ascii { ProfStyle::Ascii } else { ProfStyle::Report };
            // Profex's 1-based inclusive ranges as 0-based read indices; none = all
            let reads: Vec<usize> = if ranges.is_empty() { (0..p.len()).collect() } else { ranges.iter().flat_map(|&(a, b)| a - 1..b).collect() };
            let mut out = std::io::stdout().lock();
            if prov.wanted(None) {
                prov.write_table(&mut out)?;
            }
            mmkt::print_profiles(&mut out, &p, reads, style, a.runs)?;
        }
        Cmd::Hist(a) => {
            let style = if a.genescope {
                HistStyle::GeneScope
            } else if a.ascii {
                HistStyle::Ascii
            } else {
                HistStyle::Report
            };
            let opts = HistOptions { range: a.range.map(|(l, h)| l..=h), instances: a.instances, style };
            let h = Histogram::open(&a.hist)?;
            if a.peaks {
                print_peaks(&mut std::io::stdout().lock(), &h)?;
            } else {
                mmkt::print_hist(&mut std::io::stdout().lock(), &h, &opts)?;
            }
        }
        Cmd::Table(a) => {
            let style = if a.check {
                TableStyle::Check
            } else if a.ascii {
                TableStyle::Ascii
            } else {
                TableStyle::Report
            };
            let prov = a.prov.record([fastk_file(&a.table, "ktab")]);
            // as the files hold it, as Tabex prints it (FK-34 entries out of
            // order included: -C finds them)
            let t = Table::open_as_stored(&a.table)?;
            // the check prints a verdict, not the table: no record
            if style != TableStyle::Check && prov.wanted(None) {
                prov.write_table(&mut std::io::stdout().lock())?;
            }
            // counts stop at 32767, so any larger cutoff keeps nothing
            compat::print_tabex(&t, a.address.as_deref(), a.min_count.min(u16::MAX as u32) as u16, style)?;
        }
    }
    Ok(())
}

/// `mmkt hist --peaks`: the depth of one copy, then each peak with its
/// multiple of it ('depth -' and no peaks when there are none).
fn print_peaks(w: &mut impl Write, h: &Histogram) -> anyhow::Result<()> {
    let Some(cd) = h.copy_depth() else {
        writeln!(w, "depth\t-")?;
        return Ok(());
    };
    writeln!(w, "depth\t{:.2}", cd.depth)?;
    for (p, m) in &cd.peaks {
        let m = m.map_or("-".to_string(), |m| m.to_string());
        writeln!(w, "peak\t{:.2}\t{:.3}\t{m}", p.at, p.height)?;
    }
    Ok(())
}

/// This process's peak resident memory (VmHWM), e.g. "1.25 GB", for -v
/// reports; "?" where /proc is not available.
fn peak_memory() -> String {
    let kb = std::fs::read_to_string("/proc/self/status").ok().and_then(|s| {
        s.lines().find_map(|l| l.strip_prefix("VmHWM:")).and_then(|v| v.trim().trim_end_matches("kB").trim().parse::<u64>().ok())
    });
    match kb {
        Some(kb) => format!("{:.2} GB", kb as f64 / 1e6),
        None => "?".into(),
    }
}

/// `mmkt enrich`: opens and names the tables, works out their normalisers
/// (`--norm`, the `--tables` TSV, else each table's sum of counts) and runs
/// the pair or matrix mode.
fn enrich(cmd: EnrichCmd) -> anyhow::Result<()> {
    use lists::Listed;
    use mmkt::enrich::{enrich_matrix, enrich_pair, EnrichOptions};
    let (o, listed, pairs, all, list) = match cmd {
        EnrichCmd::Pair { a, b, o } => {
            let t = vec![Listed { name: None, path: a, norm: None }, Listed { name: None, path: b, norm: None }];
            (o, t, None, false, None)
        }
        EnrichCmd::Matrix { tables, pairs, require_all_pairs, o } => (o, lists::read_table_list(&tables)?, Some(pairs), require_all_pairs, Some(tables)),
    };
    // the tables, then the TSVs naming them, pairing them and giving their normalisers
    let files: Vec<PathBuf> = listed.iter().map(|l| fastk_file(&l.path, "ktab")).chain(list).chain(pairs.clone()).chain(o.norm.clone()).collect();
    let prov = o.prov.record(&files);
    if o.pseudocount.is_nan() || o.pseudocount <= 0.0 {
        anyhow::bail!("--pseudocount must be positive (counts of 0 would give log2(0))");
    }
    let norm_file = match &o.norm {
        Some(p) => Some(lists::read_norms(p)?),
        None => None,
    };
    let pool = pool(threads_or_default(o.threads))?;
    let (mut tables, mut norms) = (Vec::new(), Vec::new());
    for l in &listed {
        let t = open_named(l)?;
        let path = l.path.to_string_lossy();
        let from_file = norm_file.as_ref().map(|ns| ns.iter().find(|(n, _)| n == t.name() || *n == path).map(|&(_, v)| v));
        let norm = match (l.norm, from_file) {
            (_, Some(None)) => anyhow::bail!("{} has no table {}", o.norm.as_ref().unwrap().display(), t.name()),
            (_, Some(Some(v))) | (Some(v), None) => {
                if !(v > 0.0 && v.is_finite()) {
                    anyhow::bail!("Normaliser of {} must be a positive number, not {v}", t.name());
                }
                v
            }
            (None, None) => pool.install(|| t.instances()) as f64,
        };
        warn_min_count(&t, "0");
        mmio::log::detail!("{}: N = {norm}", t.name());
        tables.push(t);
        norms.push(norm);
    }
    let opts = EnrichOptions {
        pseudocount: o.pseudocount,
        min_max: o.min_max.min(u16::MAX as u32) as u16,
        min_sum: o.min_sum,
        min_abs_log2: o.min_abs_log2,
        require_all_pairs: all,
        norms,
        threads: o.threads,
    };
    let mut out = output(&o.out, &prov)?;
    let st = match &pairs {
        None => enrich_pair(&tables[0], &tables[1], &opts, &mut out)?,
        Some(p) => {
            let names: Vec<&str> = tables.iter().map(|t| t.name()).collect();
            if let Some(d) = names.iter().enumerate().find_map(|(i, n)| names[..i].contains(n).then_some(n)) {
                anyhow::bail!("Two tables are named {d}: names must be unique");
            }
            let groups = lists::read_groups(p, &names)?;
            enrich_matrix(&tables, &groups, &opts, &mut out)?
        }
    };
    out.flush()?;
    step!("{} k-mers in the union, {} kept", st.union, st.kept);
    if st.saturated > 0 {
        mmio::log::warn!(
            "{} kept k-mers have a count at FastK's cap of {} in some table (flagged in the saturated column): their true counts may be higher, so their ratios are bounds",
            st.saturated,
            mmkt::MAX_COUNT
        );
    }
    Ok(())
}

fn pool(threads: usize) -> anyhow::Result<rayon::ThreadPool> {
    Ok(rayon::ThreadPoolBuilder::new().num_threads(threads).build()?)
}

/// How sequence files are read (beyond threads).
#[derive(Clone, Copy, Default)]
pub(crate) struct Io<'a> {
    /// CRAM's reference
    pub(crate) reference: Option<&'a std::path::Path>,
    /// Where counts are spilled
    pub(crate) temp: Option<&'a std::path::Path>,
    /// homopolymer-compress each sequence (FastK -c)
    pub(crate) hoco: bool,
    /// bases skipped at the start of each sequence (FastK -bc)
    pub(crate) skip: usize,
}

impl Io<'_> {
    fn options(&self, threads: usize) -> mmkt::ReadOptions {
        mmkt::ReadOptions { threads, reference: self.reference.map(|p| p.to_path_buf()), hoco: self.hoco, skip: self.skip }
    }
}

/// Profiles `inputs` against the table at `table` (FastK -p:TABLE): writes
/// `<out>.prof`. `k`, if given, must be the table's. `fastk_v`: FastK's -v
/// in `mmkt compat` (no run log), a report on stderr at the end.
#[allow(clippy::too_many_arguments)]
pub(crate) fn profile_against(
    inputs: &[PathBuf],
    table: &std::path::Path,
    k: Option<usize>,
    threads: usize,
    parts: Option<usize>,
    out: &std::path::Path,
    fastk_v: bool,
    io: Io,
) -> anyhow::Result<()> {
    let threads = threads_or_default(threads);
    let t0 = Instant::now();
    let t = Table::open(table)?;
    warn_mended(&t);
    if let Some(k) = k
        && k != t.k()
    {
        anyhow::bail!("-p table k-mer size ({}) != k-mer specified ({k})", t.k());
    }
    step!("profiling against {} ({} {}-mers)", table.display(), t.len(), t.k());
    // read in batches, never held whole
    let stub = t.write_profiles_files(inputs, &io.options(threads), out, &ProfileOptions { parts: parts.unwrap_or(threads), threads })?;
    if mmio::log::enabled(mmio::log::Level::Normal) {
        let n = mmkt::Profiles::open(&stub)?.len();
        step!("profiled {n} sequences: wrote {}", stub.display());
    }
    if fastk_v {
        let n = mmkt::Profiles::open(&stub)?.len();
        eprintln!(
            "mmkt: profiled {n} sequences against {} ({} {}-mers): read and profile {:.2}s, peak memory {}",
            table.display(),
            t.len(),
            t.k(),
            t0.elapsed().as_secs_f64(),
            peak_memory()
        );
    }
    Ok(())
}

/// Counts `inputs` and writes `<out>.hist`, and the table if `table` is
/// set and the profiles if `profile` is. `fastk_v`: FastK's -v in `mmkt
/// compat` (no run log), a report on stderr at the end.
#[allow(clippy::too_many_arguments)]
pub(crate) fn count(
    inputs: &[PathBuf],
    k: usize,
    table: Option<u16>,
    profile: bool,
    threads: usize,
    parts: Option<usize>,
    memory: Option<usize>,
    out: &std::path::Path,
    fastk_v: bool,
    io: Io,
) -> anyhow::Result<()> {
    let threads = threads_or_default(threads);
    let t0 = Instant::now();
    // -c and -bc apply to files the counter reads, and to `io.read`'s
    let mut counter = Counter::new(k)?.threads(threads).hoco(io.hoco).skip(io.skip);
    if let Some(r) = io.reference {
        counter = counter.reference(r);
    }
    if let Some(t) = io.temp {
        counter = counter.temp_dir(t);
    }
    if let (Some(m), Some(room)) = (memory, mmkt::memory_available())
        && m > room
    {
        mmio::log::warn!(
            "--mem {:.1} GB is more than the {:.1} GB left (the free memory, or what the job may use)",
            m as f64 / (1u64 << 30) as f64,
            room as f64 / (1u64 << 30) as f64
        );
    }
    let memory = memory.unwrap_or_else(mmkt::default_memory);
    counter = counter.memory(memory);
    let hoco = if io.hoco { "hoco-" } else { "" };
    step!("counting {k}-{hoco}mers{}", if profile { " and profiling the sequences" } else { "" });
    mmio::log::detail!("--mem {:.2} GB, --parts {}", memory as f64 / (1u64 << 30) as f64, parts.unwrap_or(threads));
    // counted as it is read, never held whole; profiles read it again
    let parts = parts.unwrap_or(threads);
    let table = table.map(|min_count| TableOptions { min_count, parts, threads });
    let h = if profile {
        // the table written as it is merged, and the input profiled
        // against it: the counts are never held while profiling
        counter.count_files_profiled_to(inputs, out, table.as_ref(), &ProfileOptions { parts, threads })?
    } else {
        // the table written as it is merged, never held
        counter.count_files_to(inputs, out, table.as_ref())?
    };
    let t3 = Instant::now();
    let mut wrote = vec![fastk_file(out, "hist")];
    wrote.extend(table.is_some().then(|| fastk_file(out, "ktab")));
    wrote.extend(profile.then(|| fastk_file(out, "prof")));
    let wrote: Vec<String> = wrote.iter().map(|p| p.display().to_string()).collect();
    use mmio::log::fmt;
    step!("{} distinct {k}-{hoco}mers, {} instances: wrote {}", fmt::count(h.distinct() as u64), fmt::count(h.instances() as u64), wrote.join(", "));
    mmio::log::detail!("{} distinct {k}-{hoco}mers, {} instances", h.distinct(), h.instances());
    if fastk_v {
        let mut e = std::io::stderr().lock();
        writeln!(e, "mmkt: {} distinct {k}-{hoco}mers, {} instances", h.distinct(), h.instances())?;
        let done = if profile { "read, count, profile and write" } else { "read, count and write" };
        writeln!(
            e,
            "mmkt: {done}, total {:.2}s on {threads} threads, peak memory {} (--mem {:.1})",
            (t3 - t0).as_secs_f64(),
            peak_memory(),
            memory as f64 / (1u64 << 30) as f64
        )?;
    }
    Ok(())
}
