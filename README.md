# mmkt: my minimal k-mer toolkit

mmkt counts the k-mers of sequence files and works with the counts. It makes histograms and tables of k-mers with their counts, and per-position count profiles of sequences. It also does set operations between tables, merges tables, and compares many tables at once. It is a command-line tool, `mmkt`, and a Rust library.

## Based on FastK, compatible with it, faster

mmkt is based on [FastK](https://github.com/thegenemyers/FASTK) and gives the same results:

- **Same output.** The same input gives the same histogram, table and profiles as FastK. The histogram is byte for byte the same, and so is the table when FastK writes one part (`-T1`). Profile files can differ in their bytes where FastK splits a run of zero differences in two, but they decode to the same profiles.
- **Same files.** mmkt writes FastK's file layouts: `.hist`, `.ktab` and `.prof`, with their hidden part files. FastK's tools (Histex, Tabex, Profex, Logex, GeneScope.FK, MerquryFK, ...) read mmkt's files, and mmkt reads FastK's.
- **Same text.** `mmkt hist`, `mmkt table` and `mmkt prof` print exactly what Histex, Tabex and Profex print.
- **Same command lines.** `mmkt compat` runs FastK command lines unchanged.

This was checked by comparing files and printed text with FastK's on real chromosomes and a genome, at k from 5 to 64 (above 32 on a 5 Mb chromosome slice, HiFi reads and eight chromosomes) and at several thread counts. Differential fuzzing against FastK was a second check: bench/compare*.sh, bench/fuzz and notes/fuzz_report.md.

It is faster. The table gives wall-clock seconds on an AMD EPYC 7713 node, at k = 23:

| Job | Threads | FastK | mmkt |
|---|---:|---:|---:|
| Count a chromosome (47 Mb) | 1 | 6.99 | 2.08 |
| Count a chromosome (47 Mb) | 16 | 2.25 | 0.53 |
| Profile the chromosome against a table (`FastK -p:TABLE`) | 1 | 10.97 (734 MB) | 3.19 (389 MB) |
| Count a 604 Mb genome | 1 | 83.6 | 35.3 |
| Count a 604 Mb genome | 16 | 26.7 | 5.4 |
| Shared k-mers of every pair of 24 tables | 4 | 94.9 (50 Logex runs) | 15.2 (`mmkt shared`) |

On 26.8 Gb of HiFi reads with 7 threads, counting with a table and profiles (`-t -p`) took mmkt 284-353 s from k31 to k64, and FastK 701-861 s, on one Intel Xeon node; the details are under [Memory](#memory).

Where FastK has a bug, mmkt gives the correct result. For example, FastK drops the last record of a FASTA file without a final newline, and crashes on input with no k-mers. Its Fastmerge writes k-mers out of order with two or three inputs. notes/fastk_review.md lists every case, and PLAN.md ("Deliberate differences from FastK") lists what mmkt does instead.

Not supported yet:
- Dazzler (`.db`/`.dam`) inputs;
- the `-1` (1-code) output of Histex, Tabex and Profex.

## Commands

Every command is a subcommand of `mmkt`. There are no FastK program names. This table maps FastK's programs to them:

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
| | `mmkt windows` | for each window of sequences, the k-mers found in each of several tables, without profile files |
| | `mmkt enrich pair`, `mmkt enrich matrix` | k-mers enriched in one table over another (log2 ratios of normalised counts) |
| | `mmkt matrix` | the counts of a set of k-mers (a list or a table) in each of many tables, or straight from reads (`--reads`), one row per k-mer |
| | `mmkt build` | a table made from a list of k-mers (FastK's table of the same k-mers, byte for byte) |

`mmkt <command> --help` explains each command: its inputs, outputs and their columns, its FastK equivalent, and examples with their inputs described. `mmkt --help` gives the overview and the mapping.

The mmkt commands have their own options; for example, Histex's `-k` is `mmkt hist --instances`. To run a FastK command line as it is, put `mmkt compat <command>` in place of the FastK program:

```sh
FastK -k21 -t1 -T8 reads.fq.gz   ->  mmkt compat count -k21 -t1 -T8 reads.fq.gz
Histex -h1:1000 -A reads         ->  mmkt compat hist -h1:1000 -A reads
Logex 'both=A&.B' hap1 hap2      ->  mmkt compat combine 'both=A&.B' hap1 hap2
```

`mmkt compat <command> --help` lists the FastK program's options and the mmkt option for each.

### The provenance line

Text that `mmkt table`, `prof`, `shared`, `windows`, `enrich` and `matrix` write to a file (`-o FILE`, or stdout redirected to an empty file) starts with one line, as in the other mm* tools ([mm-io](https://crates.io/crates/mm-io)):

```
#mm {"tool":"mmkt","version":"0.1.0","git":"…","cmd":["table","-A","reads"],"inputs":[{"path":"reads.ktab","size":…,"fp":"xxh3:…"}]}
```

It holds mmkt's version and git commit, the command line, and each input's size and a fingerprint of its first and last MiB (`--provenance-full`: of the whole file). Pipes and the terminal never get it, so `mmkt table -A x | sort` is unchanged. `--no-provenance` or `MM_NO_PROVENANCE=1` leaves it out. To read such a file in pandas, give `comment="#"` or `skiprows=1`.

`mmkt hist` never writes it, because GenomeScope stops at a `#` line. `mmkt compat` doesn't write it either: its output is FastK's. `count`, `profile` and `build` write FastK's binary files, which have no room for it; with `-v` they print it on stderr.

### The run log

What mmkt is doing goes to stderr, in the form all the mm* tools share (mm-io's `mmio::log`); stdout stays data:

```
mmkt 0.4.0 count · started 2026-12-14 09:12:40 UTC · 8 threads · reads.fq.gz (12.4 GB)
mmkt [0:00:00] counting 31-mers
mmkt [0:01:30] reading  37% · 4.6 of 12.4 GB · 51 MB/s · about 2m33s left
mmkt [0:04:02] counting super-mers  61% · 9.1 of 15.0 GB · 120 MB/s · about 50s left
mmkt [0:05:10] 1.21 G distinct 31-mers, 26.8 G instances: wrote reads.hist, reads.ktab
mmkt done in 5m10s · CPU 38m14s (7.4 cores) · peak memory 11.8 GB
```

Progress lines are redrawn in place on a terminal and come every 30 seconds in a file or pipe, such as an LSF log. The reading line counts the input files' bytes as they are on disk (compressed bytes for gzip, BGZF, zstd, BAM and CRAM), so it gives the share read and the time left, except from stdin or a pipe. The last line gives the time, CPU and peak memory the run took, which is the number to size a job's memory from. `-q` leaves only warnings and errors (and the last line of a run that fails), `-v` adds details such as the settings and the provenance line, and `-vv` adds debug lines. `MM_LOG=quiet`, `verbose` or `debug` sets the level for a whole pipeline or job; a flag on the command line wins. `--log FILE` also writes everything to FILE at the debug level, with clock times, starting with the provenance line. `mmkt compat` keeps FastK's quiet stderr.

## K-mers

As in FastK:
- only `a`, `c`, `g` and `t` (either case) are bases, and a k-mer that touches any other character is skipped;
- a k-mer and its reverse complement are one k-mer, written in the lexicographically smaller (canonical) form;
- counts stop at 32,767;
- k is 5 to 64.

FastK's `-c` and `-bc` are `--hoco` and `--skip N` on `mmkt count` and `mmkt profile` (and `-c`, `-bc<int>` with `mmkt compat count`). `--hoco` homopolymer-compresses every sequence before it is counted or profiled, so that each run of one letter counts as one letter. `--skip N` ignores the first N bases of every sequence, such as bar codes. As in FastK, runs are of identical characters (case-sensitive: `AaAa` is not a run, and `NNNN` becomes `N`), with both options the bases skipped are those of the compressed sequence, and profiles are of the changed sequences.

Inputs are FASTA, FASTQ or GenBank/EMBL, plain or gzip/BGZF/zstd compressed, or SAM, BAM or CRAM (read with [mmst](https://crates.io/crates/mmst)). The format is detected from the content, not the file name. From alignment files mmkt counts what FastK counts: secondary and supplementary records are skipped, and every other record is taken as stored, unmapped reads included. A CRAM's mapped reads need its reference: `--reference ref.fa`, or else, as samtools finds it, the file named by the header's `@SQ UR:` tags or the copy in `REF_PATH` named by its `M5:` tags.

## Memory

`mmkt count` never holds its input whole, and keeps within a memory budget: `--mem GB` (`-M` in `mmkt compat count`). Without it, the budget is three quarters of the memory left, at least 1 GB and at most 12 GB. "The memory left" is the free memory, or what a batch job may still use if that is less (under LSF, the job's `-M`). Temporary files go to `--tmp DIR` (`-P` in `mmkt compat count`; default `$TMPDIR`) and are deleted as soon as they are opened, so none is left behind however a count ends. There are two ways of counting, and mmkt picks the faster one for the job.

With `-p` from k 21, and without it above k 32, mmkt counts as FastK does. The input is read once and cut into super-mers, runs of consecutive k-mers that share a minimizer (the least of their 13-mers in a hashed order), and these are written to `--tmp` in 4096 bins by minimizer, so that all copies of a k-mer land in one bin. The bins are then counted a group at a time, each group as big as the budget allows once its super-mers, its counts and the threads' work are counted: equal super-mers are found and counted once, weighted by how often they occur, and with `-p` each distinct super-mer is profiled once. The table is merged from the groups a window of k-mers at a time and written as it is merged, and the profiles are put together read by read from their super-mers' pieces. This needs room in `--tmp`: about a byte a base of input for the super-mers (1.5 at k 21), as much as the table for its merge, and with `-p` the profiles' pieces. For 26.8 Gb of HiFi reads that came to 61 GB at k48 with `-t -p`, and 87 GB at k21.

Otherwise mmkt counts k-mer by k-mer, as it reads a batch at a time. The budget covers the input batches, the buffers and the counts so far. When the counts would pass their share, they are written as sorted runs to `--tmp`. At the end the runs are merged a window of k-mers at a time, and the table is written as they are merged, so a count takes about its budget however big its table. With `-p` the input is then read again, a batch at a time, and profiled against the table on disk, so the profiles take about the budget too. Without a table, or with a cutoff, a table of every k-mer is written to `--tmp` for this, as big as such a table, and deleted at the end. Only input that fits in one batch, or comes from stdin, is profiled against counts held in memory; if those cannot fit in the memory left, mmkt stops with a message giving the memory it needs, rather than being killed part of the way through. Profiles are written a batch at a time.

Counting k-mer by k-mer is faster without profiles up to k 32, where a k-mer fits a 64-bit word, and at low coverage, where few super-mers repeat. Through super-mers, profiles cost little more than the count, and at high coverage above k 32 the count is faster too. On the read set below, without profiles, k-mer by k-mer took 140 s at k21, 169 s at k31 and 379 s at k40, and through super-mers 274, 192 and 238 s; with profiles, k-mer by k-mer took 346 s at k21 and 436 s at k31, and through super-mers 286 and 248 s (December 2026). `MMKT_SMER=1` or `MMKT_SMER=0` makes mmkt count one way or the other.

These are runs of version f5dc94f on 26.8 Gb of PacBio HiFi reads (gzipped FASTA; 888 million distinct 31-mers), with 7 threads on one Intel Xeon Gold 6242 node: mmkt with its defaults (there `--mem 12`) and `--parts 7`, FastK with `-T7` (December 2026). Every run gave FastK's histogram and table, and those with `-p` profiles with FastK's counts. FastK writes some runs of equal counts as two bytes where mmkt writes one, so the profile files themselves differ.

| Run | mmkt (s) | FastK (s) | mmkt peak (GiB) | FastK peak (GiB) |
|---|---:|---:|---:|---:|
| k31, table (`-t`), counted k-mer by k-mer | 197 | 497 | 11.8 | 8.9 |
| k31, table and profiles (`-t -p`) | 290 | 701 | 6.9 | 8.9 |
| k40, `-t -p` | 284 | 861 | 6.3 | 11.2 |
| k48, `-t -p` | 312 | 767 | 6.1 | 11.3 |
| k64, `-t -p` | 353 | 717 | 8.0 | 11.3 |

Counting k-mer by k-mer fills its budget before it spills, hence its peak at k31.

The count keeps within `--mem`, the program and the reader's buffers included. Counting k-mer by k-mer on this read set, k31 at `--mem 1` peaked at 0.85 GiB and at `--mem 12` at 11.8 GiB; some 64 MB, and 8 MB a thread, of the budget are kept for memory it does not track (the program, the threads' stacks, the pages of a file being read). Through super-mers, with `-t -p` on an AMD EPYC 7713 node, k64 at `--mem 4` peaked at 3.67 GiB (350 s) and k31 at `--mem 1` at 0.90 GiB (346 s); a quarter of the budget is kept for what it does not track. A bin whose super-mers rarely repeat takes more memory than its size suggests: here one of the 4096 bins, 128 MB of super-mers seen 1.9 times each on average, took 3.1 GiB at k64, 24 bytes a byte against at most 13 for the bins before it. So the threads take the memory a bin needs in shares once its distinct super-mers are known, and wait for each other when the memory runs short; before version b94320b, k64 at `--mem 4` peaked at 4.72 GiB in 353 s on the same node, and k31 at `--mem 1` at 1.08 GiB in 361 s. A single bin that needs more than the budget is still counted, on its own.

Before mmkt counted through super-mers by default (version f5dc94f, December 2026), it profiled by looking every k-mer up again in the table: on the Xeon node above, k31 with `-t -p --mem 12` took 760 s against FastK's 723 s, and at k40, k48 and k64, 939, 1143 and 1332 s against FastK's 628, 658 and 884 s. Before version 05043f2 the program and the reader's buffers were not counted in the budget, before the table was written as it was merged a `--mem 4` count peaked at 9.4 GiB, and before the budget (version 505d02b) a count took 24 GiB. Times on these shared nodes vary from run to run, and more between nodes: the AMD node took 350 s for k64 `-t -p --mem 4`, where a Xeon Gold 6226R node had taken 307 s.

## Quick start

The inputs are a sample's sequencing reads, `reads.fq.gz` (gzipped FASTQ), and an assembly of the same sample, `asm.fa`. Everything else is made along the way.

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

The next example uses two haplotype assemblies of a diploid, `hap1.fa` and `hap2.fa`:

```sh
mmkt count -k 21 -t hap1.fa; mmkt count -k 21 -t hap2.fa
mmkt combine 'only1=A-B' 'only2=B-A' hap1 hap2               # each haplotype's own k-mers
mmkt windows hap1.fa only1 only2 -w 100k -s 50k > hap1.tsv   # per 100 kb window of hap1
```

## Library

`cargo doc --open` shows the documentation, with examples from counting in memory to the recipes above. A short example:

```rust
use mmkt::{Counter, Table, TableOptions};

let counts = Counter::new(21)?.threads(8).count_file("reads.fq.gz")?;
counts.write_hist("kmers/reads")?;                                  // kmers/reads.hist
counts.write_table("kmers/reads", &TableOptions::default())?;      // kmers/reads.ktab
let t = Table::open("kmers/reads")?;
println!("{} distinct 21-mers in {}", t.len(), t.name());
```

Options come as structs with defaults (`TableOptions { min_count: 2, ..Default::default() }`), and each parallel call has a `threads` setting where 0 means all available. Functions over several tables take `&[Table]`, and each table carries a name for output headers. The crate documentation sets out these conventions.

## Building

```sh
cargo build --release          # target/release/mmkt
cargo test --release           # unit, regression and doc tests
```

## Licence

mmkt is under the MIT licence ([LICENSE](LICENSE)). It reimplements FastK's file formats, profile codec, Logex expression language and command-line behaviour, so FastK's copyright notice and licence are in [LICENSE-FastK](LICENSE-FastK).
