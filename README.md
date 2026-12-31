# mmkt

[![crates.io](https://img.shields.io/crates/v/mmkt.svg)](https://crates.io/crates/mmkt) [![docs.rs](https://docs.rs/mmkt/badge.svg)](https://docs.rs/mmkt)

mmkt (my minimal k-mer toolkit) is a command-line tool and Rust library that counts k-mers in reads and assemblies, and writes histograms, k-mer tables and count profiles. It reimplements [FastK](https://github.com/thegenemyers/FASTK):

- **Same results:** FastK's histogram and one-part table, byte for byte, and Histex's, Tabex's and Profex's text.
- **Same files:** `.hist`, `.ktab` and `.prof` in FastK's layout, for GeneScope.FK and MerquryFK.
- **Faster:** 2 to 6 times faster than FastK below, in bounded memory.

## Install

```sh
cargo install mmkt
# or a binary, here for 64-bit Linux:
curl -L https://github.com/ARU-life-sciences/mmkt/releases/latest/download/mmkt-x86_64-unknown-linux-gnu.tar.xz | tar xJ
```

The [releases page](https://github.com/ARU-life-sciences/mmkt/releases) has binaries for Linux (x86_64, aarch64) and macOS (Intel, Apple silicon). Building needs Rust 1.91 or later and a C compiler. From a clone, `cargo build --release` puts the binary in `target/release/mmkt`.

## Usage

Inputs are FASTA, FASTQ or GenBank/EMBL (plain, gzip, BGZF or zstd), or SAM, BAM or CRAM, told apart by their content. These commands start from a sample's reads, `reads.fq.gz`, and its assembly, `asm.fa`:

```sh
mmkt count -k 21 -t -T 8 reads.fq.gz           # the reads' k-mers: reads.hist, reads.ktab
mmkt hist -G reads > reads.histo               # input for GeneScope.FK / GenomeScope
mmkt hist --peaks reads                        # the peaks, and the depth of one copy
mmkt count -k 21 -t -T 8 asm.fa                # the assembly's k-mers: asm.hist, asm.ktab
mmkt combine 'missing=A[5-]-B' reads asm       # read k-mers seen 5+ times, not in the assembly
mmkt table -A missing | head                   # kmer<TAB>count
mmkt profile -t reads -o asm_vs_reads asm.fa   # read counts along the assembly
mmkt prof -z asm_vs_reads 1                    # ... along its sequence 1, as runs
mmkt comp reads asm.fa -o qc/asm               # QV, completeness and spectra, as MerquryFK
```

| FastK | mmkt | What it does |
|---|---|---|
| `FastK` | `mmkt count` | count k-mers: `PREFIX.hist`, plus `PREFIX.ktab` (`-t`) and `PREFIX.prof` (`-p`) if asked |
| `FastK -p:TABLE` | `mmkt profile` | profiles of sequences against a table |
| `Histex` | `mmkt hist` | print a histogram; `--peaks` for its peaks and the depth of one copy |
| `Tabex` | `mmkt table` | print a table |
| `Profex` | `mmkt prof` | print profiles |
| `Logex` | `mmkt combine` | set operations on tables: intersections, unions, differences, count and GC filters |
| `Fastmerge` | `mmkt merge` | merge the tables of separate runs over one data set, summing counts |
| `MerquryFK` | `mmkt comp` | assemblies against their reads: QV, completeness, copy-number spectra |
| | `mmkt shared` | distinct and shared k-mers of every pair of tables, in one pass (Jaccard, Mash distance) |
| | `mmkt windows` | for each window along sequences, the k-mers found in each of several tables |
| | `mmkt enrich pair`, `enrich matrix` | k-mers enriched in one table over another (log2 ratios of normalised counts) |
| | `mmkt matrix` | the counts of a set of k-mers in many tables, or straight from reads |
| | `mmkt build` | a table made from a list of k-mers |

`mmkt <command> --help` explains a command, with examples. `mmkt compat` runs a FastK command line as it is: `mmkt compat count -k21 -t1 -T8 reads.fq.gz`.

### Library

```rust
use mmkt::{Counter, Table, TableOptions};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // Count files within a memory budget, writing kmers/reads.hist and kmers/reads.ktab.
    std::fs::create_dir_all("kmers")?;
    let hist = Counter::new(31)?
        .threads(16)
        .memory(8 << 30)
        .count_files_to(&["reads_1.fq.gz", "reads_2.fq.gz"], "kmers/reads", Some(&TableOptions::default()))?;
    println!("{} distinct 31-mers, {} seen once", hist.distinct(), hist.get(1));

    // Look a k-mer up, in either orientation.
    let table = Table::open("kmers/reads")?;
    println!("{:?}", table.get("acgtacgtacgtacgtacgtacgtacgtacg".parse()?));
    Ok(())
}
```

`mmkt = { version = "0.8", default-features = false }` leaves out the command-line tool. The [crate documentation](https://docs.rs/mmkt) maps each command to its functions and has worked examples.

## Output

`count`, `profile`, `combine`, `merge` and `build` write FastK's binary files, named by a prefix: `PREFIX.hist`, `PREFIX.ktab` and `PREFIX.prof`, with hidden part files (`.PREFIX.ktab.1`, ...). K-mers are canonical (a k-mer and its reverse complement are one) and printed in lower case. Counts stop at 32,767. The other commands print text:

| Command | Output |
|---|---|
| `hist`, `table`, `prof` | Histex's, Tabex's and Profex's text (`-A`: tab-separated); profile positions count from 0, sequences from 1 |
| `shared` | TSV per pair: `a b kmers_a kmers_b shared jaccard mash`, or a square matrix (`--matrix`) |
| `windows` | TSV per window: `#seq start end kmers`, then a column per table; k-mer start positions, 0-based, half-open |
| `enrich pair` | TSV: `kmer count_A count_B E saturated`; E is the log2 ratio of normalised counts |
| `enrich matrix` | TSV: `kmer`, the log2 normalised count in each table, `saturated` |
| `matrix` | TSV: `kmer`, then its count in each table or read set |
| `comp` | MerquryFK's files, byte for byte: `PREFIX.qv`, `PREFIX.completeness.stats`, per-sequence QV, BED of k-mers not in the reads, spectra; with `--windows`, copy number per window and the collapsed and expanded segments (BED) |

Text written to a file (not by `hist`, for GenomeScope) starts with a provenance line, `#mm {...}`; `--no-provenance` leaves it out. The run log goes to stderr (`-q`, `-v`, `--log FILE`): each step with its time, then the CPU and peak memory.

## Performance

Wall-clock seconds, with peak memory in brackets where it was measured. The data are the *Malva sylvestris* hap1 assembly (GCA_965277935.2, 604 Mb), its chromosome 1 (47 Mb), and its PacBio HiFi reads (26.8 Gb, gzipped FASTA).

| Task (data) | k | Threads | FastK 1.2 | mmkt |
|---|---:|---:|---:|---:|
| count chromosome 1 | 23 | 1 | 6.99 | 2.08 |
| count chromosome 1 | 23 | 16 | 2.25 | 0.53 |
| profile chromosome 1 against a table (`-p:TABLE`) | 23 | 1 | 10.97 (734 MB) | 3.19 (389 MB) |
| count the assembly | 23 | 1 | 83.6 | 35.3 |
| count the assembly | 23 | 16 | 26.7 | 5.4 |
| shared k-mers of every pair of 24 sequences' tables | 21 | 4 | 94.9 (50 Logex runs) | 15.2 (`mmkt shared`) |
| count the HiFi reads, table (`-t`) | 31 | 7 | 497 (8.9 GiB) | 197 (11.8 GiB) |
| count the HiFi reads, table and profiles (`-t -p`) | 31 | 7 | 701 (8.9 GiB) | 290 (6.9 GiB) |
| count the HiFi reads, `-t -p` | 48 | 7 | 767 (11.3 GiB) | 312 (6.1 GiB) |
| count the HiFi reads, `-t -p` | 64 | 7 | 717 (11.3 GiB) | 353 (8.0 GiB) |

The assembly runs were on an AMD EPYC 7713 node. The HiFi runs were on an Intel Xeon Gold 6242 node, with mmkt's default budget of 12 GB; with `--mem 1` the k 31 table count peaked at 0.85 GiB. Every run gave FastK's histogram and table ([docs/memory.md](docs/memory.md); [reports/perf_results.pdf](reports/perf_results.pdf) on how mmkt was made fast). Files and text were also checked against FastK's at k 5 to 64 and several thread counts, and by differential fuzzing ([bench/](bench), [notes/fuzz_report.md](notes/fuzz_report.md)).

## Limitations

- No Dazzler (`.db`/`.dam`) input, and no `-1` (1-code) output of Histex, Tabex and Profex.
- Tables in several parts can split at other places than FastK's.
- Profiles have FastK's counts, not always its bytes.
- From CRAM, secondary and supplementary records are skipped, as in SAM and BAM; FastK keeps them.
- Where FastK has a bug, mmkt gives the correct result: a FASTA file with no final newline, an empty FASTA record, input with no k-mers, Fastmerge of two or three tables.
- A single super-mer bin that needs more than `--mem` is still counted, on its own, past the budget.
- No Windows build.

[docs/fastk.md](docs/fastk.md) lists every difference from FastK.

## More

With two haplotype assemblies of a diploid, `hap1.fa` and `hap2.fa`:

```sh
mmkt count -k 21 -t hap1.fa; mmkt count -k 21 -t hap2.fa
mmkt combine 'only1=A-B' 'only2=B-A' hap1 hap2               # each haplotype's own k-mers
mmkt windows hap1.fa only1 only2 -w 100k -s 50k > hap1.tsv   # per 100 kb window of hap1
```

- [docs/details.md](docs/details.md): k-mers and inputs, the run log and provenance.
- [docs/memory.md](docs/memory.md): the memory budget, temporary files and the two ways of counting.
- `MM_LOG=quiet|verbose|debug` sets the log level for a whole pipeline; `MM_NO_PROVENANCE=1` leaves out provenance lines.

## Citation and related tools

There is no paper: cite the repository and the version used.

- [FastK](https://github.com/thegenemyers/FASTK) (Gene Myers): the k-mer counter mmkt reimplements.
- [GeneScope.FK](https://github.com/thegenemyers/GENESCOPE.FK) and [MerquryFK](https://github.com/thegenemyers/MERQURY.FK) read mmkt's files; `mmkt comp` writes MerquryFK's. GenomeScope 2.0: Ranallo-Benavidez et al. (2020), *Nat Commun* 11:1432, [doi:10.1038/s41467-020-14998-3](https://doi.org/10.1038/s41467-020-14998-3). Merqury: Rhie et al. (2020), *Genome Biol* 21:245, [doi:10.1186/s13059-020-02134-9](https://doi.org/10.1186/s13059-020-02134-9).
- Copy-number track (`mmkt comp --windows`): Merfin's K* and missing bases, Formenti et al. (2022), *Nat Methods* 19:696, [doi:10.1038/s41592-022-01445-y](https://doi.org/10.1038/s41592-022-01445-y); segments by Ruzzo & Tompa (1999), *ISMB* 7:234.
- Mash distance (`mmkt shared`): Ondov et al. (2016), *Genome Biol* 17:132, [doi:10.1186/s13059-016-0997-x](https://doi.org/10.1186/s13059-016-0997-x).
- [mmft](https://github.com/ARU-life-sciences/mmft) reads FASTA, FASTQ and GenBank; [mmst](https://github.com/ARU-life-sciences/mmst) reads SAM, BAM and CRAM; [mm-io](https://github.com/ARU-life-sciences/mmio) writes the provenance line and the run log.

## Licence

mmkt is under the MIT licence ([LICENSE](LICENSE)). It reimplements FastK's file formats, profile codec, Logex expression language and command-line behaviour, so FastK's copyright notice and licence are in [LICENSE-FastK](LICENSE-FastK).
