# mmkt and FastK

What mmkt shares with [FastK](https://github.com/thegenemyers/FASTK), how to run FastK command lines with it, and where it differs. The [README](../README.md) has the short version.

## Same results, same files, faster

mmkt reimplements [FastK](https://github.com/thegenemyers/FASTK) and gives the same results, faster:

- **Same results.** For the same input, mmkt's histogram matches FastK's byte for byte. So does the table, when FastK writes it as one part (`-T1`). Profiles decode to FastK's. `mmkt hist`, `mmkt table` and `mmkt prof` print exactly what Histex, Tabex and Profex print.
- **Same files.** mmkt writes `.hist`, `.ktab` and `.prof` files in FastK's layout. GeneScope.FK, MerquryFK and FastK's own tools read them, and mmkt reads FastK's.
- **Faster, in bounded memory.** It is 2 to 6 times faster than FastK in the runs in the README's [Performance](../README.md#performance) section. It keeps within a memory budget, `--mem`, whatever the size of the input.
- **Common inputs.** It reads FASTA, FASTQ and GenBank/EMBL, plain or compressed with gzip, BGZF or zstd, and SAM, BAM or CRAM. The format is found from the content, not the file name.
- **More than FastK.** mmkt does several things FastK can't:
  - count the shared k-mers of every pair of many tables in one pass, with Jaccard index and Mash distance;
  - count the k-mers of several tables in each window along an assembly;
  - find the k-mers enriched in one table over another;
  - build count matrices;
  - find the depth of one copy from a histogram's peaks.

## FastK command lines

`mmkt <command> --help` explains a command's inputs and outputs, gives its FastK equivalent, and has examples. The commands have their own options; for example, Histex's `-k` is `mmkt hist --instances`. To run a FastK command line as it is, put `mmkt compat <command>` in place of the FastK program:

```sh
FastK -k21 -t1 -T8 reads.fq.gz   ->  mmkt compat count -k21 -t1 -T8 reads.fq.gz
Histex -h1:1000 -A reads         ->  mmkt compat hist -h1:1000 -A reads
Logex 'both=A&.B' hap1 hap2      ->  mmkt compat combine 'both=A&.B' hap1 hap2
```

## Differences from FastK

Where FastK has a bug, mmkt gives the correct result. For example:
- FastK drops the last record of a FASTA file that has no final newline;
- it crashes on input with no k-mers;
- 1.2 reads the line after an empty FASTA record's header as sequence, even when that line is the next header, so the two records become one (FK-48, fixed after 1.2; with `mmkt comp`, MerquryFK on 1.2 numbers the later records one lower, and its BED positions in the next record are too high by the header's length);
- its Fastmerge writes k-mers out of order when given two or three inputs;
- builds from before April 2021 wrote some k-mers into several consecutive table entries, each with part of the count (FK-50; fixed before 1.0, but such tables are still in use): mmkt reads them as one k-mer, the counts added, where FastK's tools find one part and count each part in the histogram. Such builds also counted a few low-complexity k-mers in the entry of the k-mer before them, which no reader can undo.

[notes/fastk_review.md](../notes/fastk_review.md) lists every case, and [PLAN.md](../PLAN.md) ("Deliberate differences from FastK") says what mmkt does instead.

Some differences are not FastK bugs:
- A table in several parts has FastK's k-mers and counts, but its parts can split at other places than FastK's.
- Profiles have FastK's counts, but FastK writes some runs of equal counts as two bytes where mmkt writes one, so the `.prof` files themselves differ ([memory.md](memory.md)).
- From CRAM, mmkt skips secondary and supplementary records, as FastK does in SAM and BAM; FastK keeps them in CRAM.
- `mmkt comp` writes `PREFIX.completeness.stats` afresh; MerquryFK adds its lines to an old one. It writes MerquryFK's files with `-k` (the spectra kept), but no plots.

The results were checked against FastK's files and printed text on real chromosomes, genomes and HiFi reads. The checks covered k from 5 to 64 and several thread counts. Differential fuzzing against FastK was a second check ([bench/](../bench), [notes/fuzz_report.md](../notes/fuzz_report.md)).

mmkt doesn't yet support Dazzler (`.db`/`.dam`) input, or the `-1` (1-code) output of Histex, Tabex and Profex.
