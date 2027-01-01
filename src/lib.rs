//! # mmkt: my minimal k-mer toolkit
//!
//! mmkt counts the canonical k-mers of DNA sequences and works with the
//! counts: histograms, sorted tables of k-mers with their counts, per-base
//! count profiles of sequences, set operations between tables, and
//! comparisons of many tables at once. It is this library and a
//! command-line tool, `mmkt`.
//!
//! ## Based on FastK, compatible with it, faster
//!
//! mmkt is based on [FastK](https://github.com/thegenemyers/FASTK), the
//! k-mer counter, and gives the same results:
//!
//! - the same k-mers with the same counts, histograms and profiles;
//! - FastK's file layouts: histograms are `.hist` files, tables `.ktab`
//!   files and profiles `.prof` files laid out as FastK writes them, so
//!   FastK's tools (Histex, Tabex, Profex, Logex, GeneScope.FK, MerquryFK
//!   ...) read what mmkt writes and mmkt reads what FastK writes;
//! - FastK's text: [`print_hist`], [`print_table`] and [`print_profiles`]
//!   (the `mmkt hist`, `mmkt table` and `mmkt prof` commands) print byte
//!   for byte what Histex, Tabex and Profex print.
//!
//! This was checked by comparing mmkt's files and text with FastK's on
//! real genomes at several k and thread counts, and by differential
//! fuzzing against FastK.
//!
//! It is faster. Wall-clock seconds on an AMD EPYC 7713 node, k = 23:
//!
//! | Job | Threads | FastK | mmkt |
//! |---|---:|---:|---:|
//! | Count one chromosome | 1 | 6.99 | 2.08 |
//! | Count one chromosome | 16 | 2.25 | 0.53 |
//! | Profile a chromosome against a table (`FastK -p:TABLE`) | 1 | 10.97 (734 MB) | 3.19 (389 MB) |
//! | Count a 604 Mb genome | 1 | 83.6 | 35.3 |
//! | Count a 604 Mb genome | 16 | 26.7 | 5.4 |
//! | Shared k-mers of every pair of 24 tables | 4 | 94.9 (50 Logex runs) | 15.2 ([`shared`]) |
//!
//! A few behaviours differ on purpose, where FastK fails: for example FastK
//! drops the last record of a FASTA file without a final newline, crashes
//! on input with no k-mers, and asks before overwriting (then destroys) an
//! input table that is also an output; mmkt reads the record, writes empty
//! outputs, and refuses the output name. They are listed in the
//! repository's `PLAN.md` ("Deliberate differences from FastK"). Not yet
//! supported: Dazzler database input, and 1-code output (`-1`).
//!
//! ## FastK programs, mmkt commands and this library
//!
//! | FastK | `mmkt` command | Library |
//! |---|---|---|
//! | `FastK` (count) | `mmkt count` | [`Counter`], [`Counts`], [`Counts::write_hist`], [`Counts::write_table`] |
//! | `FastK -p` | `mmkt count --profile` | [`Counts::write_profiles`] |
//! | `FastK -p:TABLE` | `mmkt profile` | [`Table::write_profiles`], [`KmerCounts::profile`] |
//! | `FastK -c`, `-bc<int>` | `--hoco`, `--skip N` (`count`, `profile`) | [`Counter::hoco`], [`Counter::skip`], [`ReadOptions`] |
//! | `Histex` | `mmkt hist` | [`Histogram`], [`print_hist`] |
//! | `Tabex` | `mmkt table` | [`Table`], [`print_table`] |
//! | `Profex` | `mmkt prof` | [`Profiles`], [`print_profiles`] |
//! | `Logex` | `mmkt combine` | [`combine`](mod@combine) |
//! | `Fastmerge` | `mmkt merge` | [`merge`](mod@merge) |
//! | | `mmkt shared` | [`shared`](mod@shared) |
//! | | `mmkt windows` | [`windows`] |
//! | | `mmkt enrich pair`, `mmkt enrich matrix` | [`enrich`] |
//! | | `mmkt matrix` | [`matrix`](mod@matrix), [`Counter::count_set`] |
//! | | `mmkt build` | [`list`](mod@list) |
//! | | `mmkt hist --peaks` | [`Histogram::peaks`], [`Histogram::copy_depth`] ([`peaks`](mod@peaks)) |
//! | `MerquryFK` (QV, completeness, spectra) | `mmkt comp` | [`comp`](mod@comp) |
//!
//! `mmkt compat count|hist|table|prof|combine|merge ARGS` runs a FastK
//! command line unchanged: it takes the FastK program's own arguments
//! (`mmkt compat count -k21 -t1 -T8 reads.fq.gz` for
//! `FastK -k21 -t1 -T8 reads.fq.gz`).
//!
//! ## What counts as a k-mer
//!
//! As in FastK:
//!
//! - only `a`, `c`, `g` and `t` (either case) are bases; a k-mer that
//!   touches any other byte (`N`, IUPAC codes, spaces inside a line) is
//!   skipped;
//! - a k-mer and its reverse complement are one k-mer, kept in its
//!   *canonical* form, the lexicographically smaller of the two
//!   ([`Kmer::canonical`]);
//! - counts are clipped at [`MAX_COUNT`] (32,767); the histogram keeps the
//!   total number of instances of clipped k-mers;
//! - k is from [`MIN_K`] (5) to [`MAX_K`] (64);
//! - k-mers are printed in lower case.
//!
//! FastK's `-c` and `-bc` change the sequences before they are counted or
//! profiled: [`ReadOptions::hoco`] (and [`Counter::hoco`], [`Sequences::hoco`])
//! homopolymer-compresses each sequence, so that every run of one letter
//! counts as one letter, and [`ReadOptions::skip`] ([`Counter::skip`],
//! [`Sequences::skip`]) ignores the first bases of each sequence, such as
//! bar codes. As in FastK, the runs are of identical bytes (`AaAa` is not a
//! run, `NNNN` becomes `N`), the prefix is taken after compression, and
//! profiles are of the changed sequences.
//!
//! ## Files
//!
//! Outputs are named by a path prefix, as FastK names them: with prefix
//! `out/chr1`,
//!
//! - the histogram is `out/chr1.hist`;
//! - the table is the stub `out/chr1.ktab` (k, number of parts, count
//!   cutoff and a prefix index) and hidden parts `out/.chr1.ktab.1`,
//!   `out/.chr1.ktab.2`, ...;
//! - profiles are the stub `out/chr1.prof` and hidden parts
//!   `out/.chr1.pidx.N` and `out/.chr1.prof.N`.
//!
//! Functions that open files take the prefix with or without the
//! extension. The stub is written last, so a stub on disk means a complete
//! output. Inputs are FASTA, FASTQ or GenBank/EMBL, plain, gzip, BGZF or
//! zstd, read with [mmft](https://docs.rs/mmft), or SAM, BAM or CRAM, read
//! with [mmst](https://docs.rs/mmst) (all detected from the bytes, not the
//! name). From alignment files, secondary and supplementary records are
//! skipped and the rest taken as stored, as FastK does; a CRAM's mapped
//! reads need its reference ([`ReadOptions::reference`],
//! [`Counter::reference`]).
//!
//! ## Conventions
//!
//! - **Options.** Anything with settings takes an options struct with a
//!   [`Default`]: write `TableOptions { parts: 4, ..Default::default() }`
//!   and leave the rest. Each struct's documentation gives FastK's option
//!   for each field.
//! - **Threads.** Every options struct of a parallel operation has a
//!   `threads` field, as [`Counter::threads`] does: 0 (usually the default)
//!   means [`default_threads`], which is `$LSB_DJOB_NUMPROC` under LSF and
//!   every core otherwise. Each call runs on its own
//!   [rayon](https://docs.rs/rayon) pool of that size. The global pool is
//!   not used, so calls on different threads don't compete for it. The
//!   one exception is [`Table::instances`], a quick sum on rayon's
//!   current pool. [`KmerCounts::profile`] and lookups run in the calling
//!   thread.
//! - **Several tables.** Functions over several tables ([`combine`](mod@combine),
//!   [`merge`](mod@merge), [`shared`](mod@shared), [`windows`], [`enrich`])
//!   take `&[Table]`. A [`Table`] is cheap to clone (the file is mapped
//!   once) and carries a name for output headers: its file name without
//!   `.ktab`, or one set with [`Table::with_name`].
//! - **Numbers.** A count is a `u16` (at most [`MAX_COUNT`]); a frequency
//!   in a histogram is a `u32` (Logex can ask for histograms above 32,767);
//!   positions, indices and lengths are `usize`; totals over a data set
//!   are `u64` (or `i64` in a [`Histogram`], as FastK stores them).
//! - **Indices from 0.** Tables, profiles and reads are numbered from 0 in
//!   the library. The command line numbers reads from 1, as FastK does.
//! - **No printing.** The library writes only to the writers and files you
//!   give it. It reports problems as [`Error`]s, not on stderr, and asks
//!   with an [`Option`] where something may be missing ([`Table::entry`]).
//!
//! ```
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-conv", std::process::id()));
//! # std::fs::create_dir_all(&dir)?;
//! use mmkt::{Counter, Table, TableOptions};
//!
//! let counts = Counter::new(21)?.threads(2).count_seqs(["ACGTTGCATGCATGCAACGTAGCTAGCTAGG"])?;
//! // two part files, encoded on two threads
//! counts.write_table(dir.join("t"), &TableOptions { parts: 2, threads: 2, ..Default::default() })?;
//! let t = Table::open(dir.join("t.ktab"))?;
//! assert_eq!(t.name(), "t");
//! assert_eq!(t.clone().with_name("reads").name(), "reads");
//! assert!(t.entry(t.len()).is_none()); // past the end
//! # std::fs::remove_dir_all(&dir)?;
//! # Ok(()) }
//! ```
//!
//! ## Errors
//!
//! Every fallible function returns [`Result`], whose [`Error`] names the
//! file or value at fault:
//!
//! ```
//! use mmkt::{Counter, Error, Table};
//!
//! let e = Counter::new(65).unwrap_err();
//! assert!(matches!(e, Error::BadK { k: 65, min: 5, max: 64 }));
//! assert_eq!(e.to_string(), "k = 65 is not supported: k must be in 5..=64");
//!
//! match Table::open("no/such/table") {
//!     Err(Error::Io { path, .. }) => assert_eq!(path, std::path::Path::new("no/such/table.ktab")),
//!     _ => unreachable!(),
//! }
//! ```
//!
//! # Examples
//!
//! From simple to involved. The examples that write files put them in
//! `dir`, a scratch directory.
//!
//! ## Count k-mers in memory
//!
//! ```
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! use mmkt::Counter;
//!
//! // ACGTA = TACGT reversed and CGTAC = GTACG reversed: 2 k-mers, 3 times each
//! let counts = Counter::new(5)?.threads(2).count_seqs(["ACGTACGTAC"])?;
//! assert_eq!(counts.len(), 2);
//! assert_eq!(counts.get("tacgt".parse()?), Some(3)); // either orientation
//!
//! let h = counts.histogram();
//! assert_eq!((h.distinct(), h.instances()), (2, 6));
//!
//! let listed: Vec<String> = counts.iter().map(|(kmer, n)| format!("{kmer} {n}")).collect();
//! assert_eq!(listed, ["acgta 3", "cgtac 3"]); // canonical, sorted
//! # Ok(()) }
//! ```
//!
//! ## K-mers
//!
//! ```
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! use mmkt::Kmer;
//!
//! let x: Kmer = "GGTAC".parse()?;
//! assert_eq!(x.to_string(), "ggtac");
//! assert_eq!(x.reverse_complement().to_string(), "gtacc");
//! assert_eq!(x.canonical().to_string(), "ggtac");
//! assert!(x.is_canonical());
//! assert_eq!(x.gc(), 3);
//! // two bits a base, a=0 c=1 g=2 t=3, first base highest
//! assert_eq!(x.bits(), 0b10_10_11_00_01);
//! assert_eq!(Kmer::from_bits(0b10_10_11_00_01, 5), x);
//! assert!("ACGNA".parse::<Kmer>().is_err());
//! # Ok(()) }
//! ```
//!
//! ## Write FastK files and read them back
//!
//! ```
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-files", std::process::id()));
//! # std::fs::create_dir_all(&dir)?;
//! use mmkt::{Counter, Histogram, Table, TableOptions};
//!
//! let counts = Counter::new(5)?.threads(2).count_seqs(["ACGTACGTAC", "AAAAAA", "CCCCCG"])?;
//! counts.write_hist(dir.join("x"))?; // x.hist
//! // x.ktab, .x.ktab.1, .x.ktab.2; counts >= 2 only (FastK -t2, 2 threads)
//! counts.write_table(dir.join("x"), &TableOptions { min_count: 2, parts: 2, ..Default::default() })?;
//! for f in ["x.hist", "x.ktab", ".x.ktab.1", ".x.ktab.2"] {
//!     assert!(dir.join(f).exists());
//! }
//!
//! let h = Histogram::open(dir.join("x"))?;           // the extension may be left off
//! assert_eq!(&h, counts.histogram());
//!
//! let t = Table::open(dir.join("x.ktab"))?;
//! assert_eq!((t.k(), t.len(), t.min_count()), (5, 3, 2));
//! assert_eq!(t.get("ttttt".parse()?), Some(2));      // = aaaaa
//! assert_eq!(t.get("ccccc".parse()?), None);         // count 1: below the cutoff
//! let all: Vec<(String, u16)> = t.iter().map(|(x, n)| (x.to_string(), n)).collect();
//! assert_eq!(all, [("aaaaa".into(), 2), ("acgta".into(), 3), ("cgtac".into(), 3)]);
//! // binary search in table order
//! let i = t.lower_bound("acggg".parse()?);
//! assert_eq!(t.entry(i).map(|(x, n)| (x.to_string(), n)), Some(("acgta".into(), 3)));
//! // the k-mers starting with a prefix, and a slice of the table
//! let r = t.prefix_range("ac")?;
//! assert_eq!(r, 1..2);
//! assert_eq!(t.range(1..).map(|(x, _)| x.to_string()).collect::<Vec<_>>(), ["acgta", "cgtac"]);
//! # std::fs::remove_dir_all(&dir)?;
//! # Ok(()) }
//! ```
//!
//! ## Histograms
//!
//! Entry `f` of a [`Histogram`] is the number of distinct k-mers seen `f`
//! times, or (in instance mode) the number of their instances. The end
//! entries are open: the lowest holds everything at or below it, the
//! highest everything at or above it.
//! [`Histogram::peaks`] finds its peaks, and [`Histogram::copy_depth`] the
//! depth of one copy of a k-mer they point to, whatever the ploidy.
//!
//! ```
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! use mmkt::Counter;
//!
//! // counts: acgta 3, cgtac 3, aaaaa 2, ccccc 1, ccccg 1
//! let counts = Counter::new(5)?.threads(2).count_seqs(["ACGTACGTAC", "AAAAAA", "CCCCCG"])?;
//! let h = counts.histogram();
//! assert_eq!((h.low(), h.high()), (1, 32767));
//! assert_eq!(h.iter().filter(|&(_, n)| n > 0).collect::<Vec<_>>(), [(1, 2), (2, 1), (3, 2)]);
//! assert_eq!((h.distinct(), h.instances()), (5, 10));
//!
//! // fold everything at 2 or above into the entry for 2
//! let mut r = h.with_range(1..=2)?;
//! assert_eq!((r.get(1), r.get(2)), (2, 3));
//! r.set_unique(false); // instances: 2 at count 1, 2 + 6 at count >= 2
//! assert_eq!((r.get(1), r.get(2)), (2, 8));
//! assert_eq!((r.distinct(), r.instances()), (5, 10));
//! # Ok(()) }
//! ```
//!
//! ## FastK's text output
//!
//! [`print_hist`], [`print_table`] and [`print_profiles`] print what
//! Histex, Tabex and Profex print for the same files. They take the
//! library's ranges: an index range of the table, 0-based read numbers.
//! FastK's address syntax (`Tabex x 10-20 acgt`, `Profex x 1-3`) is
//! the command line's.
//!
//! ```
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-text", std::process::id()));
//! # std::fs::create_dir_all(&dir)?;
//! use mmkt::{print_hist, print_profiles, print_table, Counter, HistOptions, HistStyle, ProfStyle};
//! use mmkt::{ProfileOptions, Profiles, Sequences, Table, TableOptions, TableStyle};
//!
//! let seqs: Sequences = ["ACGTACGTAC"].into_iter().collect();
//! let counts = Counter::new(5)?.threads(2).count(&seqs)?;
//! counts.write_hist(dir.join("x"))?;
//! counts.write_table(dir.join("x"), &TableOptions::default())?;
//! counts.write_profiles(&seqs, dir.join("x"), &ProfileOptions::default())?;
//!
//! // Histex -A x
//! let mut out = Vec::new();
//! let opts = HistOptions { style: HistStyle::Ascii, ..Default::default() };
//! print_hist(&mut out, counts.histogram(), &opts)?;
//! assert_eq!(String::from_utf8(out)?, "3\t2\n");
//!
//! // Tabex x (the whole table: ..)
//! let mut out = Vec::new();
//! print_table(&mut out, &Table::open(dir.join("x"))?, .., 0, TableStyle::Report)?;
//! assert_eq!(
//!     String::from_utf8(out)?,
//!     "Opening 5-mer table with 2 entries\n         0: acgta =     3\n         1: cgtac =     3\n"
//! );
//!
//! // Profex -A x 1 (read 0 here, Read 1 in the text)
//! let mut out = Vec::new();
//! print_profiles(&mut out, &Profiles::open(dir.join("x"))?, [0], ProfStyle::Ascii, false)?;
//! assert_eq!(String::from_utf8(out)?, "Read\t1\n3\n3\n3\n3\n3\n3\n");
//! # std::fs::remove_dir_all(&dir)?;
//! # Ok(()) }
//! ```
//!
//! ## Profiles of sequences against a table
//!
//! A profile gives, for every k-mer position of a sequence, the count of
//! its k-mer in some counts: those of the data the sequence is from
//! (`FastK -p`, [`Counts::write_profiles`]) or those in a table
//! (`FastK -p:TABLE`, [`Table::write_profiles`]). 0 marks a k-mer that is
//! absent or touches a non-base.
//!
//! ```
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-prof", std::process::id()));
//! # std::fs::create_dir_all(&dir)?;
//! use mmkt::{Counter, KmerCounts, ProfileOptions, Profiles, Sequences, Table, TableOptions};
//!
//! // a table of reads, and an assembly profiled against it
//! let reads = Counter::new(5)?.threads(2).count_seqs(["ACGTACGTAC", "GGGTTT", "GGGTTT"])?;
//! reads.write_table(dir.join("reads"), &TableOptions::default())?;
//! let table = Table::open(dir.join("reads"))?;
//!
//! let contig = b"ACGTACGGGTTTNAC";
//! // ACGTA CGTAC GTACG TACGG ACGGG CGGGT GGGTT GGTTT GTTTN TTTNA TTNAC
//! assert_eq!(table.profile(contig), [3, 3, 3, 0, 0, 0, 2, 2, 0, 0, 0]);
//!
//! // the same for many sequences at once, written in FastK's layout
//! let asm: Sequences = [contig.as_slice(), b"GTTTA"].into_iter().collect();
//! table.write_profiles(&asm, dir.join("asm"), &ProfileOptions { threads: 2, ..Default::default() })?; // asm.prof (+ parts)
//! let p = Profiles::open(dir.join("asm"))?;
//! assert_eq!((p.len(), p.k()), (2, 5));
//! assert_eq!(p.get(0)?, table.profile(contig));
//! assert_eq!(p.get(1)?, [0]);
//! # std::fs::remove_dir_all(&dir)?;
//! # Ok(()) }
//! ```
//!
//! ## Set operations between tables
//!
//! [`combine`](mod@combine) evaluates Logex expressions over up to 10
//! tables, `A` to `J`, and writes each result as a table and/or histogram.
//!
//! ```
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-combine", std::process::id()));
//! # std::fs::create_dir_all(&dir)?;
//! use mmkt::combine::{combine, Assignment, CombineOptions, Expr};
//! use mmkt::{Counter, Table, TableOptions};
//!
//! let a = Counter::new(5)?.threads(2).count_seqs(["ACGTACGTAC", "AAAAAA"])?; // acgta 3, cgtac 3, aaaaa 2
//! let b = Counter::new(5)?.threads(2).count_seqs(["ACGTA", "CCCCC"])?;      // acgta 1, ccccc 1
//! a.write_table(dir.join("a"), &TableOptions::default())?;
//! b.write_table(dir.join("b"), &TableOptions::default())?;
//! let tables = [Table::open(dir.join("a"))?, Table::open(dir.join("b"))?];
//!
//! let jobs = [
//!     Assignment::new(dir.join("a_only"), Expr::parse("A - B", 2)?),     // in A, not in B
//!     Assignment::new(dir.join("both"), Expr::parse("A &+ B", 2)?),      // in both, counts added
//!     Assignment::new(dir.join("either"), Expr::parse("A[2-] |. B", 2)?), // A at count >= 2, or B; A's count first
//! ];
//! combine(&jobs, &tables, &CombineOptions { threads: 2, ..Default::default() })?;
//!
//! let list = |name: &str| -> Result<Vec<String>, mmkt::Error> {
//!     Ok(Table::open(dir.join(name))?.iter().map(|(x, n)| format!("{x} {n}")).collect())
//! };
//! assert_eq!(list("a_only")?, ["aaaaa 2", "cgtac 3"]);
//! assert_eq!(list("both")?, ["acgta 4"]);
//! assert_eq!(list("either")?, ["aaaaa 2", "acgta 3", "ccccc 1", "cgtac 3"]);
//! # std::fs::remove_dir_all(&dir)?;
//! # Ok(()) }
//! ```
//!
//! ## Shared k-mers, Jaccard index and Mash distance
//!
//! [`shared`](mod@shared) compares every pair of N tables in one pass over
//! them; see the module for an example with output. In short:
//!
//! ```
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-sharedshort", std::process::id()));
//! # std::fs::create_dir_all(&dir)?;
//! use mmkt::shared::{shared, SharedOptions};
//! use mmkt::{Counter, Table, TableOptions};
//!
//! for (name, seq) in [("a", "ACGTACGTAC"), ("b", "ACGTAAAAAA")] {
//!     Counter::new(5)?.threads(2).count_seqs([seq])?.write_table(dir.join(name), &TableOptions::default())?;
//! }
//! let tables = [Table::open(dir.join("a"))?, Table::open(dir.join("b"))?];
//!
//! let s = shared(&tables, &SharedOptions { threads: 2, ..Default::default() })?;
//! assert_eq!(s.names(), ["a", "b"]);
//! // a: acgta, cgtac; b: acgta, cgtaa, gtaaa, taaaa, aaaaa
//! assert_eq!((s.kmers(0), s.kmers(1), s.shared(0, 1)), (2, 5, 1));
//! assert_eq!(s.jaccard(0, 1), 1.0 / 6.0);
//! assert_eq!(s.containment(0, 1), 0.5); // half of a's k-mers are in b
//! # std::fs::remove_dir_all(&dir)?;
//! # Ok(()) }
//! ```
//!
//! ## Merge the tables of separate runs
//!
//! [`merge`](mod@merge) adds the counts of tables counted separately (say
//! one per sequencing lane), giving the table and histogram of counting
//! everything at once; the module has an example.
//!
//! ## Windows along sequences, and enrichment
//!
//! [`windows`] summarises profiles over windows (how many k-mers of each
//! window are in each of several tables) without writing them, and
//! [`enrich`] finds k-mers whose normalised counts differ between tables.
//! Both modules have examples; the recipe below uses windows.
//!
//! ## Recipe: k-mers specific to one haplotype
//!
//! Two haplotypes differ at three SNPs. The k-mers in one haplotype and
//! not the other are those covering a SNP: k of them per SNP. Find them
//! with [`combine`](mod@combine), see where they fall with a profile, and
//! summarise them over windows.
//!
//! ```
//! # fn main() -> Result<(), Box<dyn std::error::Error>> {
//! # let dir = std::env::temp_dir().join(format!("mmkt-doc-{}-haps", std::process::id()));
//! # std::fs::create_dir_all(&dir)?;
//! use mmkt::combine::{combine, Assignment, CombineOptions, Expr};
//! use mmkt::windows::{windows_seqs, WindowOptions};
//! use mmkt::{Counter, KmerCounts, Table, TableOptions};
//!
//! // a random 3 kb haplotype, and a second one with SNPs at 500, 1500, 2500
//! let mut x = 1u64;
//! let hap1: Vec<u8> = (0..3000)
//!     .map(|_| {
//!         x ^= x << 13;
//!         x ^= x >> 7;
//!         x ^= x << 17;
//!         b"ACGT"[(x >> 32) as usize % 4]
//!     })
//!     .collect();
//! let mut hap2 = hap1.clone();
//! for s in [500, 1500, 2500] {
//!     hap2[s] = if hap1[s] == b'A' { b'C' } else { b'A' };
//! }
//!
//! let k = 21;
//! for (name, hap) in [("hap1", &hap1), ("hap2", &hap2)] {
//!     Counter::new(k)?.threads(2).count_seqs([hap])?.write_table(dir.join(name), &TableOptions::default())?;
//! }
//! let haps = [Table::open(dir.join("hap1"))?, Table::open(dir.join("hap2"))?];
//! let only1 = Assignment::new(dir.join("only1"), Expr::parse("A - B", 2)?);
//! let only2 = Assignment::new(dir.join("only2"), Expr::parse("B - A", 2)?);
//! combine(&[only1, only2], &haps, &CombineOptions { threads: 2, ..Default::default() })?;
//! let own = [Table::open(dir.join("only1"))?, Table::open(dir.join("only2"))?];
//! assert_eq!((own[0].len(), own[1].len()), (3 * 21, 3 * 21));
//!
//! // hap1's own k-mers start at the 21 positions before and at each SNP
//! let p = own[0].profile(&hap1);
//! let at: Vec<usize> = (0..p.len()).filter(|&i| p[i] > 0).collect();
//! assert_eq!(at.len(), 63);
//! assert_eq!((at[0], at[20], at[21], at[62]), (480, 500, 1480, 2500));
//!
//! // per 1 kb window of hap1: k-mer positions, and how many are in each table
//! let mut out = Vec::new();
//! let opts = WindowOptions { window: 1000, ..Default::default() };
//! windows_seqs([("hap1", &hap1)], &own, &opts, &mut out)?; // columns named after the tables
//! assert_eq!(
//!     String::from_utf8(out)?,
//!     "#seq\tstart\tend\tkmers\tonly1\tonly2\n\
//!      hap1\t0\t1000\t1000\t21\t0\n\
//!      hap1\t1000\t2000\t1000\t21\t0\n\
//!      hap1\t2000\t2980\t980\t21\t0\n"
//! );
//! # std::fs::remove_dir_all(&dir)?;
//! # Ok(()) }
//! ```
//!
//! ## Real data
//!
//! Counting the reads of a genome and keeping a table of the k-mers seen
//! at least twice, as `FastK -k21 -t2 reads_1.fq.gz reads_2.fq.gz` (or
//! `mmkt count`). The inputs are the two gzipped FASTQ files of a
//! paired-end run (`reads_1.fq.gz`, `reads_2.fq.gz`), counted as one data
//! set; the outputs go to the existing directory `kmers/`:
//!
//! ```no_run
//! # fn main() -> mmkt::Result<()> {
//! use mmkt::{Counter, Histogram, TableOptions};
//!
//! let counts = Counter::new(21)?.threads(16).memory(8 << 30).count_files(&["reads_1.fq.gz", "reads_2.fq.gz"])?;
//! counts.write_hist("kmers/reads")?; // for GeneScope.FK: mmkt hist -G kmers/reads
//! // kmers/reads.ktab: counts >= 2, 16 parts written on 16 threads
//! counts.write_table("kmers/reads", &TableOptions { min_count: 2, parts: 16, threads: 16 })?;
//! let h = Histogram::open("kmers/reads")?;
//! println!("{} distinct 21-mers, {} seen once", h.distinct(), h.get(1));
//! # Ok(()) }
//! ```

pub mod comp;
mod count;
pub mod enrich;
mod error;
mod fastk;
mod hist;
mod kmer;
pub mod combine;
pub mod list;
pub mod matrix;
pub mod peaks;
pub mod merge;
pub mod over;
mod profile;
mod runlog;
// not part of the API: public for the benchmark in examples/sortbench.rs
#[doc(hidden)]
pub mod radix;
pub mod shared;
mod union;
pub mod windows;
mod scatter;
mod seqs;
mod smer;
mod table;
mod util;

pub use count::{default_memory, Counter, Counts, TableOptions, DEFAULT_MEMORY};
pub use error::{Error, Result};
pub use hist::{print_hist, HistStyle, Histogram, HistOptions, MAX_COUNT};
pub use kmer::{Kmer, MAX_K, MIN_K};
pub use profile::{decode_profile, encode_profile, print_profiles, KmerCounts, ProfStyle, ProfileOptions, Profiles};
pub use seqs::{ReadOptions, Sequences};
pub use table::{print_table, Table, TableStyle};
pub use util::{default_threads, memory_available};
