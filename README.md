# mmkt: my minimal k-mer toolkit

[![crates.io](https://img.shields.io/crates/v/mmkt.svg)](https://crates.io/crates/mmkt)
[![docs.rs](https://docs.rs/mmkt/badge.svg)](https://docs.rs/mmkt)

mmkt counts the k-mers in sequencing reads and assemblies and works with the counts. It makes histograms, tables of k-mers with their counts, and count profiles along sequences. It also runs set operations between tables and compares many tables at once. It is a command-line tool, `mmkt`, and a Rust library.

mmkt reimplements [FastK](https://github.com/thegenemyers/FASTK) and gives the same results, faster:

- **Same results.** For the same input, mmkt's histogram matches FastK's byte for byte. So does the table, when FastK writes it as one part (`-T1`). Profiles decode to FastK's. `mmkt hist`, `mmkt table` and `mmkt prof` print exactly what Histex, Tabex and Profex print.
- **Same files.** mmkt writes `.hist`, `.ktab` and `.prof` files in FastK's layout. GeneScope.FK, MerquryFK and FastK's own tools read them, and mmkt reads FastK's.
- **Faster, in bounded memory.** It is 2 to 6 times faster than FastK in the runs below. It keeps within a memory budget, `--mem`, whatever the size of the input.
- **Common inputs.** It reads FASTA, FASTQ and GenBank/EMBL, plain or compressed with gzip, BGZF or zstd, and SAM, BAM or CRAM. The format is found from the content, not the file name.
- **More than FastK.** mmkt does several things FastK can't:
  - count the shared k-mers of every pair of many tables in one pass, with Jaccard index and Mash distance;
  - count the k-mers of several tables in each window along an assembly;
  - find the k-mers enriched in one table over another;
  - build count matrices;
  - find the depth of one copy from a histogram's peaks.

## Install

The [releases page](https://github.com/ARU-life-sciences/mmkt/releases) has binaries for Linux (x86_64, aarch64) and macOS (Intel, Apple silicon). For 64-bit Linux:

```sh
curl -L https://github.com/ARU-life-sciences/mmkt/releases/latest/download/mmkt-x86_64-unknown-linux-gnu.tar.xz | tar xJ
mmkt-x86_64-unknown-linux-gnu/mmkt --version
```

Building from [crates.io](https://crates.io/crates/mmkt) needs Rust 1.91 or later and a C compiler:

```sh
cargo install mmkt
```

To build from a clone, run `cargo build --release`; the binary is `target/release/mmkt`.

## Quick start

These commands start from a sample's reads, `reads.fq.gz`, and an assembly of the same sample, `asm.fa`:

```sh
mmkt count -k 21 -t -T 8 reads.fq.gz      # the reads' k-mers: reads.hist, reads.ktab
mmkt hist reads                           # the histogram, as Histex prints it
mmkt hist -G reads > reads.histo          # input for GeneScope.FK / GenomeScope
mmkt hist --peaks reads                   # the peaks, and the depth of one copy
mmkt count -k 21 -t -T 8 asm.fa           # the assembly's k-mers: asm.hist, asm.ktab
mmkt combine 'missing=A[5-]-B' reads asm  # read k-mers seen 5+ times, not in the assembly
mmkt table -A missing | head              # kmer<TAB>count
mmkt profile -t reads -o asm_vs_reads asm.fa
mmkt prof -z asm_vs_reads 1               # read counts along assembly sequence 1, as runs
mmkt shared reads asm                     # distinct and shared k-mers, Jaccard, Mash
```

With two haplotype assemblies of a diploid, `hap1.fa` and `hap2.fa`:

```sh
mmkt count -k 21 -t hap1.fa; mmkt count -k 21 -t hap2.fa
mmkt combine 'only1=A-B' 'only2=B-A' hap1 hap2               # each haplotype's own k-mers
mmkt windows hap1.fa only1 only2 -w 100k -s 50k > hap1.tsv   # per 100 kb window of hap1
```

## Commands

| FastK | mmkt | What it does |
|---|---|---|
| `FastK` | `mmkt count` | count k-mers: `PREFIX.hist`, plus `PREFIX.ktab` (`-t`) and `PREFIX.prof` (`-p`) if asked |
| `FastK -p:TABLE` | `mmkt profile` | profiles of sequences against a table |
| `Histex` | `mmkt hist` | print a histogram; with `--peaks`, its peaks and the depth of one copy, whatever the ploidy |
| `Tabex` | `mmkt table` | print a table |
| `Profex` | `mmkt prof` | print profiles |
| `Logex` | `mmkt combine` | set operations on tables: intersections, unions, differences, count and GC filters |
| `Fastmerge` | `mmkt merge` | merge the tables of separate runs over one data set, summing counts |
| | `mmkt shared` | distinct and shared k-mers of every pair of tables, in one pass (Jaccard, Mash distance) |
| | `mmkt windows` | for each window along sequences, the k-mers found in each of several tables |
| | `mmkt enrich pair`, `enrich matrix` | k-mers enriched in one table over another (log2 ratios of normalised counts) |
| | `mmkt matrix` | the counts of a set of k-mers in each of many tables, or straight from reads (`--reads`) |
| | `mmkt build` | a table made from a list of k-mers |

`mmkt <command> --help` explains a command's inputs and outputs, gives its FastK equivalent, and has examples. The commands have their own options; for example, Histex's `-k` is `mmkt hist --instances`. To run a FastK command line as it is, put `mmkt compat <command>` in place of the FastK program:

```sh
FastK -k21 -t1 -T8 reads.fq.gz   ->  mmkt compat count -k21 -t1 -T8 reads.fq.gz
Histex -h1:1000 -A reads         ->  mmkt compat hist -h1:1000 -A reads
Logex 'both=A&.B' hap1 hap2      ->  mmkt compat combine 'both=A&.B' hap1 hap2
```

## Performance

Wall-clock seconds on an AMD EPYC 7713 node, at k = 23, with peak memory in brackets where it was measured:

| Job | Threads | FastK | mmkt |
|---|---:|---:|---:|
| Count a chromosome (47 Mb) | 1 | 6.99 | 2.08 |
| Count a chromosome (47 Mb) | 16 | 2.25 | 0.53 |
| Profile the chromosome against a table (`FastK -p:TABLE`) | 1 | 10.97 (734 MB) | 3.19 (389 MB) |
| Count a 604 Mb genome | 1 | 83.6 | 35.3 |
| Count a 604 Mb genome | 16 | 26.7 | 5.4 |
| Shared k-mers of every pair of 24 tables | 4 | 94.9 (50 Logex runs) | 15.2 (`mmkt shared`) |

These runs counted 26.8 Gb of PacBio HiFi reads with 7 threads on one Intel Xeon Gold 6242 node:

| Run | mmkt (s) | FastK (s) | mmkt peak (GiB) | FastK peak (GiB) |
|---|---:|---:|---:|---:|
| k31, table (`-t`) | 197 | 497 | 11.8 | 8.9 |
| k31, table and profiles (`-t -p`) | 290 | 701 | 6.9 | 8.9 |
| k48, `-t -p` | 312 | 767 | 6.1 | 11.3 |
| k64, `-t -p` | 353 | 717 | 8.0 | 11.3 |

mmkt used its default budget of 12 GB. The k31 table run fills the budget before it writes to disk; with `--mem 1` the same count peaked at 0.85 GiB. Every run gave FastK's histogram and table. [docs/memory.md](docs/memory.md) has the details, and [reports/perf_results.pdf](reports/perf_results.pdf) describes the work that made mmkt fast.

## Library

```toml
[dependencies]
mmkt = { version = "0.6", default-features = false }   # without the command-line tool
```

```rust
use mmkt::{Counter, Table, TableOptions};

// Small inputs: count in memory and look k-mers up.
let counts = Counter::new(21)?.count_seqs(["ACGTACGTTAGCATCGATCGATCGGATC"])?;
println!("{} distinct 21-mers", counts.len());

// Large inputs: count files within a memory budget, writing FastK's files
// kmers/reads.hist and kmers/reads.ktab as the table is merged.
let hist = Counter::new(31)?
    .threads(16)
    .memory(8 << 30)
    .count_files_to(&["reads_1.fq.gz", "reads_2.fq.gz"], "kmers/reads", Some(&TableOptions::default()))?;
println!("{} distinct 31-mers, {} seen once", hist.distinct(), hist.get(1));
let table = Table::open("kmers/reads")?;
```

The [crate documentation](https://docs.rs/mmkt) has a table mapping each command to its functions. It also has worked examples: FastK's text output, profiles, set operations, shared k-mers, and a recipe for the k-mers specific to one haplotype. Options come as structs with defaults. Every parallel call takes a thread count, where 0 means all available. `Sequences::for_each_batch` reads any input a batch of whole records at a time, for tools that work on whole reads.

## K-mers and inputs

mmkt follows FastK's rules for k-mers:
- only `a`, `c`, `g` and `t` (either case) are bases, and a k-mer that touches any other character is skipped;
- a k-mer and its reverse complement count as one k-mer, kept in the lexicographically smaller (canonical) form;
- counts stop at 32,767;
- k is 5 to 64.

`--hoco` compresses each run of one letter to a single letter before counting (FastK's `-c`). `--skip N` ignores the first N bases of every sequence (FastK's `-bc`).

From SAM, BAM and CRAM, mmkt counts what FastK counts. It skips secondary and supplementary records and takes every other record as stored, unmapped reads included. Mapped reads in a CRAM need its reference. Give it with `--reference ref.fa`; otherwise mmkt looks where samtools does, in the header's `@SQ UR:` file and in `REF_PATH`.

## Memory and temporary files

`mmkt count` never holds its input whole. It keeps within `--mem GB`, which by default is three quarters of the memory left, between 1 and 12 GB; under LSF, "memory left" means what's left of the job's `-M`. What doesn't fit goes to `--tmp DIR` (default `$TMPDIR`). Temporary files are deleted as soon as they are opened, so none is left behind, however a run ends.

mmkt counts in one of two ways, whichever is faster for the job:
- **Through super-mers, as FastK does.** It uses this with profiles from k 21, and above k 32. Its temporary files take about a byte per base of input, plus room to merge the table and, with profiles, their pieces.
- **K-mer by k-mer.** It spills sorted runs to disk and merges them at the end.

The one exception to the budget is a single super-mer bin that needs more than the budget: mmkt still counts it, on its own. [docs/memory.md](docs/memory.md) explains both ways and gives measurements.

## Run log and provenance

Data goes to stdout. The run log goes to stderr, in the same form as in the other mm* tools:

```text
mmkt 0.6.0 count · started 2026-12-14 09:12:40 UTC · 8 threads · reads.fq.gz (12.4 GB)
mmkt [0:00:00] counting 31-mers
mmkt [0:01:30] reading  37% · 4.6 of 12.4 GB · 51 MB/s · about 2m33s left
mmkt [0:04:02] counting super-mers  61% · 9.1 of 15.0 GB · 120 MB/s · about 50s left
mmkt [0:05:10] 1.21 G distinct 31-mers, 26.8 G instances: wrote reads.hist, reads.ktab
mmkt done in 5m10s · CPU 38m14s (7.4 cores) · peak memory 11.8 GB
```

On a terminal, progress lines are redrawn in place; to a file or pipe, such as an LSF log, one is written every 30 seconds. The reading line counts input bytes as stored on disk, so for gzip, BGZF, zstd, BAM and CRAM it counts the compressed bytes. That gives the share read and the time left, except when reading from stdin or a pipe. The last line gives the time, CPU and peak memory; use the peak to size a job's memory. To change how much is logged:
- `-q`, `-v` and `-vv` set the level for one run, and `MM_LOG=quiet|verbose|debug` sets it for a whole pipeline;
- `--log FILE` keeps a full log in FILE;
- `mmkt compat` stays as quiet as FastK.

When `table`, `prof`, `shared`, `windows`, `enrich` or `matrix` writes text to a file, the file starts with a provenance line, `#mm {...}`. It records mmkt's version and git commit, the command line, and each input's size and fingerprint. Text sent to a pipe or the terminal never gets the line, and `--no-provenance` or `MM_NO_PROVENANCE=1` leaves it out. To read these files in pandas, pass `comment="#"`. `mmkt hist` never writes the line, because GenomeScope stops at a `#` line.

## Differences from FastK

Where FastK has a bug, mmkt gives the correct result. For example:
- FastK drops the last record of a FASTA file that has no final newline;
- it crashes on input with no k-mers;
- its Fastmerge writes k-mers out of order when given two or three inputs.

[notes/fastk_review.md](notes/fastk_review.md) lists every case, and [PLAN.md](PLAN.md) ("Deliberate differences from FastK") says what mmkt does instead.

The results were checked against FastK's files and printed text on real chromosomes, genomes and HiFi reads. The checks covered k from 5 to 64 and several thread counts. Differential fuzzing against FastK was a second check ([bench/](bench), [notes/fuzz_report.md](notes/fuzz_report.md)).

mmkt doesn't yet support Dazzler (`.db`/`.dam`) input, or the `-1` (1-code) output of Histex, Tabex and Profex.

## Licence

mmkt is under the MIT licence ([LICENSE](LICENSE)). It reimplements FastK's file formats, profile codec, Logex expression language and command-line behaviour, so FastK's copyright notice and licence are in [LICENSE-FastK](LICENSE-FastK).
