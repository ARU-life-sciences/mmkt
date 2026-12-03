# mmkt: my minimal k-mer toolkit

mmkt counts the k-mers of sequence files and works with the counts. It makes histograms and tables of k-mers with their counts, and per-position count profiles of sequences. It also does set operations between tables, merges tables, and compares many tables at once. It is a command-line tool, `mmkt`, and a Rust library.

## Based on FastK, compatible with it, faster

mmkt is based on [FastK](https://github.com/thegenemyers/FASTK) and gives the same results:

- **Same output.** The same input gives the same histogram, table and profiles as FastK, byte for byte.
- **Same files.** mmkt writes FastK's file layouts: `.hist`, `.ktab` and `.prof`, with their hidden part files. FastK's tools (Histex, Tabex, Profex, Logex, GeneScope.FK, MerquryFK, ...) read mmkt's files, and mmkt reads FastK's.
- **Same text.** `mmkt hist`, `mmkt table` and `mmkt prof` print exactly what Histex, Tabex and Profex print.
- **Same command lines.** `mmkt compat` runs FastK command lines unchanged.

This was checked by comparing files and printed text with FastK's on real chromosomes and a genome, at k from 5 to 32 and at several thread counts. Differential fuzzing against FastK was a second check: bench/compare*.sh, bench/fuzz and notes/fuzz_report.md.

It is faster. The table gives wall-clock seconds on an AMD EPYC 7713 node, at k = 23:

| Job | Threads | FastK | mmkt |
|---|---:|---:|---:|
| Count a chromosome (47 Mb) | 1 | 6.99 | 2.08 |
| Count a chromosome (47 Mb) | 16 | 2.25 | 0.53 |
| Profile the chromosome against a table (`FastK -p:TABLE`) | 1 | 10.97 (734 MB) | 3.19 (389 MB) |
| Count a 604 Mb genome | 1 | 83.6 | 35.3 |
| Count a 604 Mb genome | 16 | 26.7 | 5.4 |
| Shared k-mers of every pair of 24 tables | 4 | 94.9 (50 Logex runs) | 15.2 (`mmkt shared`) |

Where FastK has a bug, mmkt gives the correct result. For example, FastK drops the last record of a FASTA file without a final newline, and crashes on input with no k-mers. Its Fastmerge writes k-mers out of order with two or three inputs. notes/fastk_review.md lists every case, and PLAN.md ("Deliberate differences from FastK") lists what mmkt does instead.

Not supported yet:
- Dazzler (`.db`/`.dam`) inputs;
- FastK's `-c` (homopolymer compression) and `-bc` (bar codes);
- the `-1` (1-code) output of Histex, Tabex and Profex;
- k above 32.

## Commands

Every command is a subcommand of `mmkt`. There are no FastK program names. This table maps FastK's programs to them:

| FastK | mmkt | What it does |
|---|---|---|
| `FastK` | `mmkt count` | count k-mers: `PREFIX.hist`, plus `PREFIX.ktab` (`-t`) and `PREFIX.prof` (`-p`) if asked |
| `FastK -p:TABLE` | `mmkt profile` | profiles of sequences against a table |
| `Histex` | `mmkt hist` | print a histogram |
| `Tabex` | `mmkt table` | print a table |
| `Profex` | `mmkt prof` | print profiles |
| `Logex` | `mmkt combine` | set operations on tables: intersections, unions, differences, count and GC filters |
| `Fastmerge` | `mmkt merge` | merge the tables of separate runs over one data set, summing counts |
| | `mmkt shared` | distinct and shared k-mers of every pair of tables, in one pass (Jaccard, Mash distance) |
| | `mmkt windows` | for each window of sequences, the k-mers found in each of several tables, without profile files |
| | `mmkt enrich pair`, `mmkt enrich matrix` | k-mers enriched in one table over another (log2 ratios of normalised counts) |

`mmkt <command> --help` explains each command: its inputs, outputs and their columns, its FastK equivalent, and examples with their inputs described. `mmkt --help` gives the overview and the mapping.

The mmkt commands have their own options; for example, Histex's `-k` is `mmkt hist --instances`. To run a FastK command line as it is, put `mmkt compat <command>` in place of the FastK program:

```sh
FastK -k21 -t1 -T8 reads.fq.gz   ->  mmkt compat count -k21 -t1 -T8 reads.fq.gz
Histex -h1:1000 -A reads         ->  mmkt compat hist -h1:1000 -A reads
Logex 'both=A&.B' hap1 hap2      ->  mmkt compat combine 'both=A&.B' hap1 hap2
```

`mmkt compat <command> --help` lists the FastK program's options and the mmkt option for each.

## K-mers

As in FastK:
- only `a`, `c`, `g` and `t` (either case) are bases, and a k-mer that touches any other character is skipped;
- a k-mer and its reverse complement are one k-mer, written in the lexicographically smaller (canonical) form;
- counts stop at 32,767;
- k is 5 to 32.

Inputs are FASTA, FASTQ or GenBank/EMBL, plain or gzip/BGZF/zstd compressed, or SAM, BAM or CRAM (read with [mmst](https://crates.io/crates/mmst)). The format is detected from the content, not the file name. From alignment files mmkt counts what FastK counts: secondary and supplementary records are skipped, and every other record is taken as stored, unmapped reads included. A CRAM's mapped reads need its reference: `--reference ref.fa`, or else, as samtools finds it, the file named by the header's `@SQ UR:` tags or the copy in `REF_PATH` named by its `M5:` tags.

## Quick start

The inputs are a sample's sequencing reads, `reads.fq.gz` (gzipped FASTQ), and an assembly of the same sample, `asm.fa`. Everything else is made along the way.

```sh
mmkt count -k 21 -t -T 8 reads.fq.gz      # the reads' k-mers: reads.hist, reads.ktab
mmkt hist reads                           # the histogram, as Histex prints it
mmkt hist -G reads > reads.histo          # input for GeneScope.FK / GenomeScope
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
