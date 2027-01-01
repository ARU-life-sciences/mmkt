# Changelog

## Unreleased

- `mmkt comp READS ASM [ASM2] -o PREFIX`: one or two assemblies against the k-mers of their reads,
  as MerquryFK does, writing MerquryFK's files byte for byte as `MerquryFK -k -T1` writes them:
  `PREFIX.qv` (per assembly, and both, the k-mer positions not in the reads, the error rate and
  QV), `PREFIX.ASM.qv` (the same per sequence), `PREFIX.ASM_only.bed` (runs of k-mers not in the
  reads), `PREFIX.completeness.stats` (solid read k-mers found, with MerquryFK's solid threshold),
  and the copy-number and assembly spectra (`.spectra-cn.cni`, `.spectra-asm.asmi`) that
  MerquryFK's CNplot and ASMplot draw. Each assembly's k-mers are counted into a temporary table
  (`--tmp`, `--mem`); the reads' table is read once, in order. Checked against MerquryFK on
  synthetic diploid data with errors, gaps, soft-masking, IUPAC bases, short, all-N and empty
  records, at k 21 and 31, with one and two assemblies (bench/validate/comp_golden.sh).
  Library: `mmkt::comp` (`comp_files`, `open_reads`, `solid_threshold`, `assembly_name`, `qv`).
- `mmkt comp --windows LEN`: the copy-number track, to find collapsed and expanded regions. At
  every k-mer position of the assemblies, the k-mer's read count r against its copies a in the
  assemblies (both haplotypes judged together), as the ratio x = r / (c a) with c the read count
  of one copy (one haplotype's depth for both haplotypes, all haplotypes' for one assembly or a
  primary with its haplotigs; `--depth`, else a peak of the reads' histogram or half of one: the
  one nearest the read k-mers' total count over the assemblies' k-mers, or the one at which the
  fewest of a 64th of the assemblies' k-mers would be collapsed or expanded, if fewer by more than
  2 points, twice the depth of one copy a candidate too); this is Merfin's K*. On four ToL species
  that depth leaves 1.7 to 8% of positions collapsed or expanded, 23% on iySymGrac1 (both
  haplotypes, where over half the windows of low ratio are sequence held once in each haplotype
  and read once). On ieEcdTorr1, whose one peak is its heterozygous one, it takes twice that peak:
  24 Mb collapsed, not 397 Mb. Per window of LEN positions, `PREFIX.ASM.windows.tsv` gives the
  median copies and ratio, the share of positions at x >= 2, the missing bases (Merfin's, adding
  up over the windows to the copies the assemblies lack), and the positions not in the reads or at
  the count cap. `PREFIX.ASM.copy.bed` gives the collapsed (x >= max(1.5, 1 + 2/sqrt(c))) and
  expanded segments as exact maximal scoring segments (Ruzzo-Tompa, streamed), scoring at least
  `--min-score`; `PREFIX.copy.stats` the totals, and the copies of read k-mers in no assembly. A
  position is expanded at x up to the cut-off's inverse only where the assemblies hold its k-mer
  twice or more (a primary assembly of a heterozygous genome holds its heterozygous k-mers once,
  at x about 0.5: ilPieNapi1, 3.2% heterozygous, was 255 of 319 Mb expanded; now 6 Mb) and its
  read count is below the cap (a capped count is a least value). Expanded segments are
  provisional: in high-copy repeats HiFi reads can fall short of the copies assembled with none
  too many. A warning says when over a quarter of an assembly's positions are collapsed or
  expanded, as at a wrong depth. MerquryFK's files are unchanged; the track's start with the
  provenance line. The merge writes two temporary tables of the assemblies' k-mers (read counts;
  copies where two or more) that the assemblies are then looked up in, `--mem` / 16 bases at a
  time. Checked against a naive model (tests/comp_track.rs). Library: `comp::track`,
  `comp::segments` (`Segmenter`, streaming maximal scoring segments), `comp_files_with` (the track
  handed over piece by piece, with its bases).
- `mmkt comp --organelle` (or `--organelle-seqs FILE`): organelle DNA in an assembly by read
  depth, with no homology search, for NUMT/NUPT checks and chimeric-contig flags (mmom). A
  position is at organelle level when its read count is at least 5 times the nuclear depth (a
  k-mer's read count on every haplotype: twice one haplotype's depth for a diploid; the low end of
  the 5-10 times the nuclear coverage Oatk advises) and, when organelle sequences are known (the
  assemblies' records whose headers name an organelle, as mmom finds them, and `--organelle-seqs`
  files), its k-mer is one of theirs. `PREFIX.ASM.organelle.tsv` gives each sequence's median
  count, copies and shares of organelle k-mers and of positions at organelle level, with a call
  (organelle, organelle_depth, deep, nuclear); `PREFIX.ASM.organelle.bed` the stretches at
  organelle level (maximal scoring segments, split at N runs and where over 1,000 positions in a
  row are below the level), each end tested by mmom's rules on its k-1 crossing k-mers:
  unsupported when a quarter or more are not in the reads (a chimeric join), no join at a gap or a
  sequence's end. On mmom's survey events in three ToL species it finds the ends mmom finds and
  makes the same calls. Library: `comp::organelle` (`OrganelleScan`, `Organelles`);
  `comp_files_with` hands its function a `TrackInfo` (the assembly, the depth of one copy and the
  complete haplotypes) with each piece.
- `mmkt comp --recount FILES`: true read counts past FastK's cap of 32,767 for `--windows` and
  `--organelle`, so rDNA, satellites and deep organelle DNA get their copies. The merge keeps the
  reads' k-mers at the cap (800 to 69,000 in six ToL read tables) and counts them again in the
  read files the table was made from, one more pass over the reads; some 2,000 solid k-mers below
  the cap are counted with them and must get the table's counts, else the files are refused as
  not the table's reads. The track then takes the true counts at capped positions (none is
  capped, and such positions can be expanded), the copies missing and the organelle medians
  use them, and `copy.stats` reports the k-mers at the cap. Without `--recount`, the true counts
  come from the reads table's side file if it has one (below), else counts stop at the cap as
  before. MerquryFK's files never change. Library: `CompOptions::recount`,
  `TrackInfo::true_counts`, `CopyTrack::{at_cap, true_counts}`, `Counter::count_set_exact`
  (`count_set` with no cap).
- Side files of true counts: `.ROOT.ktab.over` beside a table holds the k-mers it keeps at
  32,767 with their true counts (little-endian: a header with k and the table's number of
  entries, then each canonical 2-bit code and count). FastK and MerquryFK open only a table's
  parts, so they read the table as before. A table written to the same path again takes the side
  file away, and one written for a table of another size is refused. Library: `mmkt::over`
  (`Overflow`: `get`, `iter`, `write_for`), `Table::overflow`.
- Correction to 0.8.0's note on FK-34: the count of affected ToL tables came from the read sets
  their fastk.fofn lists, and most tables have no fofn. Opening all 7,094 ToL read tables finds
  1,063 with misplaced entries (6,438 in all), 701 of them with no fofn; none of those listing
  one read set or four or more. Six others, all from 2021, were refused: five are FK-50 tables,
  read since (below); the sixth, fDanRer4, is one too but has a damaged index, and is refused.
- Tables FastK counted before April 2021 are read (FastK bug FK-50, fixed in FastK 64572b9 before
  1.0): its sort split some k-mers over consecutive entries, each with part of the count. Every
  reader (streams over any range, lookups, `combine`, `merge`, `matrix`, `windows`, profiles) now
  takes equal neighbouring entries as one k-mer, the counts added (capped at 32767); a k-mer is
  read in the range holding its first entry. `Table::open` finds such tables from the first 4,096
  entries of each part, warns and says so in the run log; `Table::split_kmers` tells. `len()`
  still counts entries. Five ToL read tables, refused by 0.8.0, open now: 8 to 5,976,321 entries
  merged each; their .hist files, which count each entry, have too many k-mers of count 1 (up to
  6.7 million, ilPieNapi1). The same FastK also counted a few low-complexity k-mers in the entry
  of the k-mer before them, which no reader can undo (0.02% of k-mers in a simulation).
  FK-34's split k-mers are read the same way, and its mend now only moves the misplaced entry.
  A table whose index runs ahead of its entries (fDanRer4, an FK-50 table with 144 entries of
  zeros counted in the first prefix) is refused, saying so: open now also reads the end of each
  part's first index prefix, where that lies past the entries read at the part's start. That
  refuses one more ToL table, read by 0.8.0: ilCroElin1's PacBio table, its index 77 entries
  ahead. A part whose first 4,096 entries are not in order (256 before) is looked at closely, which
  refuses idAnoFune12's 10x table too, its index 70 entries ahead.
- FastK bug FK-48: FastK 1.2 reads the line after an empty FASTA record's header as sequence,
  even when it is the next header, so the two records become one (fixed in FastK after 1.2, in
  commit 059ec64). mmkt reads an empty record as an empty sequence, as FastK now does. So on an
  assembly with an empty record, MerquryFK run on FastK 1.2 differs from `comp`: it has no line
  for that record, numbers the later records one lower, and its BED positions in the next record
  are too high by that record's header length.
- A count that writes a table (`mmkt count -t`, `mmkt compat count -t`, `Counts::write_table`,
  `Counter::count_files_to`, `Counter::count_files_profiled_to`) also writes the true counts of
  the k-mers the table holds at the cap (32767), when there are any, in the side file
  `.PREFIX.ktab.over` beside it: each k-mer's code and count, with the table's k and number of
  entries (the layout is in the `mmkt::over` docs). The table's own files are unchanged, and
  FastK and MerquryFK, which open only the stub and its parts, read it as before.
  `Table::overflow` reads the side file, and `mmkt comp` uses it for read counts past the cap.
  The true counts are kept where counting clips them, on every path (in memory, streamed,
  spilled to disk, through super-mers), and checked against `Counter::count_set_exact` on each
  (tests/over_count.rs). A table written to the same prefix removes an older side file, and a
  cutoff above 32767 leaves none. Tables made by `merge`, `combine`, `list` and `build` have no
  side file, and their inputs' side files are not carried over. `Counts::overflow` gives the
  true counts of counts held in memory. ToL read tables have 814 to 69,351 k-mers at the cap, so
  the side file is at most about 1.7 MB.

## 0.8.0 (Loricalepis)

- Tables FastK's Fastmerge made from 2 or 3 tables are read as they should be (FastK bug FK-34).
  Fastmerge starts each part of such a table with the first k-mer of the first source table in
  the part's range, out of order and, if another source holds it too, without that one's count,
  so the k-mer is in the table twice with its count split. The index counts the entry in its
  own prefix, so the entries up to its place are one place late; where its place is in a later
  prefix, the first entry of each prefix in between holds the last of the one before.
  `Table::open` finds such entries and reads each in its place, the entries before it where they
  belong, and a split k-mer as one with its counts added (capped at 32767). Every reader sees
  this: lookups, streams, merges, `combine`, `windows`, `matrix` and profiles. The program warns
  for each such table it opens. `mmkt table` and `mmkt compat Tabex` print a table as its files
  hold it, as Tabex does (`-C` finds the first entry out of order); `Table::open_as_stored` opens
  it so in the library, and `Table::mended` says how many entries were moved. Of ToL's 7,094
  read tables, 284 were merged from 2 or 3 read sets: 282 of them have such entries, at the
  start of 1,713 of their 2,272 parts (none in the 68 merged from more). An entry's place is a
  few entries on, except in one part of xbLimBalt2, where it is 131 entries and three prefixes
  on. A table whose entries are out of order in any other way is refused.
- `mmkt matrix` (and `count_matrix`) reads the tables it counts in with `pread`, as
  `Table::lookup` does, not through the memory map, in pieces small enough to keep every
  thread busy: a set of 2,000 k-mers was looked up on one thread, a page fault at a time.


- `Table::lookup(&[Kmer])`: the counts of many k-mers in one table, in their order, 0 for those
  it lacks (asked for by mmhap, to check alleles against a species' read table). The k-mers are
  sorted and the table's entries read from its files in order with `pread`, not through the
  memory map, so resident memory grows by about the queries' own (20 bytes a k-mer, 36 above
  k 32) and 8 MB a thread, however big the table; looking k-mers up one by one with `get` makes
  it grow towards the table's size (1M k-mers: 5.4 GB). Queries that lie less than 8 MB of
  entries apart on average read the table through in sequence; sparser ones read only the parts
  they fall in. On a 28 GB k31 read table on Lustre (3 threads), out of the page cache: 10M
  k-mers 34-39 s (peak RSS 0.67 GB, the queries included), 100k 24-35 s, 10k 23-29 s, 1k 18 s;
  cached: 10M 4 s, 100k 3 s, 1k under 0.1 s. Through the memory map the 10M took 184-476 s.
- `count_matrix` gives a table's pages back once it has read them, for the tables it counts in
  and for a table used as the k-mer set.
- `examples/lookupbench.rs` times `Table::lookup`, `get` and `count_matrix` on a big table,
  out of the page cache (`EVICT=1`) or cached, with the peak RSS.

## 0.6.0 (Acanthomintha)

- The run log's "reading" line shows the share of the input read, the rate and the time left:
  it counts the input files' bytes as they are on disk (compressed bytes for gzip, BGZF, zstd,
  BAM and CRAM), against their total size, where it counted bases with no total. FASTA, FASTQ
  and SAM are counted as mmft reads them (mmft 0.9.0's `OpenOptions::progress`), BAM and CRAM by
  how far into the file mmst's reader has got. Reading stdin or a pipe shows the bytes and rate
  only. `mmkt windows`, and every command that reads sequences, has the line.
- mmst 0.3.1: BAM is read in batches of 128 KB (were 4 MB), so reading BAM takes less memory;
  `Sequences::for_each_batch` hands BAM over in batches that small or bigger. The library API
  mmkt uses is unchanged. SAM tags are parsed as htslib parses them, so SAM with a tag samtools
  rejects (such as `B:cc,1`) is now an error. On a 1.4 GB sample of a HiFi BAM, `mmkt count`
  (k 31, 3 threads) wrote the same histogram in about the same time and memory as with 0.5.0.
- mmft 0.9.0 (only additions to its API).

## 0.5.0 (Calyculogygas)

- `Sequences::for_each_batch(paths, opts, bases, f)`: reads sequence files a batch of whole
  records at a time, for work on whole reads (asked for by mmom, to place reads without holding
  them all). It reads every input `read_files_with` does, SAM, BAM and CRAM included, with
  `hoco` and `skip` applied, and `f` returns `false` to stop early. FASTA and FASTQ are read
  about `bases` at a time, and a record cut there starts the next batch whole. SAM, BAM and
  CRAM batches end where mmst's decoding does, after about 4 MiB of SAM text or BAM, or a CRAM
  container.
- Fixed: when counting stopped with an error while FASTA or FASTQ was being read in batches,
  the reader was left saying its buffer held bytes it no longer had. Debug builds aborted on
  it; release builds dropped the buffer without reading it, so no output was affected.
- mmft 0.8.0 and mmst 0.2.7, which share mm-io 0.2 with mmkt (one copy built instead of two).
  mmst's BGZF compression is now libdeflate's, built from C, so building mmkt needs a C compiler.
  A CRAM not sorted by position (in read-name order, say) is read about as fast as a sorted one:
  mmst used to load a whole reference sequence again at nearly every read. It now keeps each
  reference sequence it loads, so reading such a CRAM takes up to the reference's size in memory
  besides what `--mem` allows (as samtools does). Counts were right before and are unchanged.

## 0.4.0 (Endressia)

- A run log on stderr, as in the other mm* tools (mm-io 0.2's `mmio::log`): a start line with
  the command, threads and inputs; each step with the time since the start; progress lines for
  reading the input (bases read) and for counting super-mers (bytes, with the time left); and a
  last line with the time, CPU and peak memory taken. `-q`, `-v` and `-vv` (and `MM_LOG`) set
  how much shows, and `--log FILE` writes everything, with clock times, after the provenance
  line. The flags are global: `-v` works as before on `count`, `profile`, `build` and `enrich`,
  and now on every command. Messages that `windows`, `matrix`, `build`, `shared`, `merge` and
  `enrich` printed as `mmkt: …` are now steps (`mmkt [0:00:12] …`); warnings and errors keep
  their words (an error now follows a `mmkt failed after …` line). `mmkt compat` keeps FastK's
  quiet stderr and its `-v`. (mm-io 0.2.1: a `--log FILE` that is one of the inputs is refused
  rather than emptied.)
- `Histogram::from_counts(k, pairs)`: a histogram from `(count, kmers)` pairs, as counting makes
  it, for counts made elsewhere (asked for by mmom, which wrote a `.hist` file to read back).
- `Counter::count_set_seqs` takes its sequences in batches of about 134 Mb, each looked up
  before the next is taken, so sequences made as they are taken are never all held at once
  (mmom found a whole human assembly passed in one call peaked at 4.2 GB, against 1.5 GB fed in
  batches).
- Rust 1.91 or later (was 1.88), for mmst 0.2.4: BAM inflated faster, CRAM blocks of 0 bytes
  read (htsjdk writes them), and SAM read as htslib reads it, so SAM that samtools rejects is
  now an error.

## 0.3.0 (Colletia)

- `mmkt hist --peaks` (and `Histogram::peaks`, `Histogram::copy_depth`, module `mmkt::peaks`): a histogram's peaks past the error valley, and the depth of one copy of a k-mer: the peak that puts the others on its whole multiples (2x, 3x ... 8x), whatever the ploidy. In a heterozygous diploid it is the heterozygous peak, and the k-mers on both haplotypes are at twice it. `CopyDepth::highest_multiple` gives the multiple of the highest peak that is the genome's own rather than a duplication's. On 6,242 ToL HiFi read sets (k = 31) with a GenomeScope 2 fit of 90% or better, 95% had a peak, and the depth was within 10% of GenomeScope's k-mer coverage (or of the genome's copies, with one peak) for 92% of them; about 2% under it, a peak's top being a little under its mean.
- `Counter::count_set_seqs`: the counts of a set of k-mers in sequences held in memory (an assembly's, say), as `count_set` gives for files. Long sequences, in memory or in files, are now looked up in pieces, so a few chromosomes keep every thread busy: `mmkt matrix --reads` on a 604 Mb assembly with 1.5M k-mers and 7 threads took 11.8 s at k31 (31.7 s before) and 9.5 s at k48 (39.8 s), with the same output.
- The docs of `Table` say that the pages of a table read by lookups count in a process's resident memory (RSS) until the table is dropped, and that `count_matrix` reads a table in order and gives its pages back as it goes.

## 0.2.0 (Cleistesiopsis)

- `mmkt matrix` (and `mmkt::matrix`): the counts of a set of k-mers in each of many tables, one row per k-mer and one column per table. The set is a list of k-mers (`--kmers`) or the k-mers of a table (`--kmer-table`).
- `mmkt matrix --reads [NAME=]FILE[,FILE...]` (and `Counter::count_set`): the set's counts straight from reads, without making a table, one column per read set. The reads are read once, in memory that grows with the set, not with the reads, and the counts are those of `mmkt count -t` on the same reads looked up in `mmkt matrix` (also with `--hoco`, `--skip` and `--reference`). Tables and read sets can be mixed in one matrix (`mmkt::matrix::Column`).
- `mmkt build` (and `mmkt::list::KmerList`): a table made from a list of k-mers, one per line, each line counting once or, with `--counts`, as its second field says. The table is the one FastK writes for the same k-mers given as sequences, byte for byte.
- **Speed:** counting through super-mers (`-t -p`) is faster. Writing the temporary runs, the table and the profiles goes on while the next part is worked out; reads of a, c, g and t only are split into super-mers a shorter way; a table's parts are split before it is written, so nothing is copied at the end; big temporary files are closed in the background; and the merge of the table keeps its buffers from batch to batch (fewer page faults). On 26.8 Gb of HiFi reads with 7 threads on one AMD EPYC node, k48 took 211 s against 308 s with 0.1.0, and k31 206 s against 266 s. Every output file is the same, byte for byte.
- **Speed:** splitting reads into super-mers computes the m-mers' keys 8 at a time with AVX2 where the CPU has it (checked when run, so crates.io builds get it too), and the bins step reuses its memory from one group of bins to the next (the group's super-mers, the bins' counts and the runs' buffers) instead of taking fresh pages each time. On the same 26.8 Gb, 7 threads, --mem 12, one AMD EPYC node: k48 149 s against 164 s, k31 153 s against 157 s, with 16% and 10% less system time. The peak memory is higher but within --mem as before: 7.2 GB against 6.6 at k48, 8.2 GB against 6.4 at k31. Every output file is the same, byte for byte.
- `MMKT_TIMING` also prints user and system time and page faults by phase (`@sys`), and the time of the waits and writes.

## 0.1.0 (Pyxidanthera)

The first release.

mmkt counts k-mers and works with the counts: histograms, tables of k-mers and their counts, and per-position count profiles of sequences. It is based on [FastK](https://github.com/thegenemyers/FASTK), reads and writes FastK's files (`.hist`, `.ktab`, `.prof` and their hidden parts), and gives the same results: the same histogram bytes, the same table k-mers and counts, and profiles with the same counts.

- **Commands:** `count`, `profile`, `hist`, `table`, `prof`, `combine` and `merge` do what FastK, `FastK -p:TABLE`, Histex, Tabex, Profex, Logex and Fastmerge do. `shared` gives the distinct and shared k-mers of every pair of tables in one pass (Jaccard, Mash distance), `windows` the k-mers of sequence windows found in tables, and `enrich pair|matrix` the k-mers enriched in one table over another.
- **FastK command lines:** `mmkt compat <command>` runs them unchanged, with FastK's arguments, defaults and output.
- **K-mers:** k is 5 to 64. FastK's `-c` and `-bc` are `--hoco` and `--skip N`.
- **Inputs:** FASTA, FASTQ, GenBank/EMBL (plain, gzip, BGZF or zstd; `-` is stdin), and SAM, BAM and CRAM, read with the same rules as FastK.
- **Speed:** counting with a table and profiles (`-t -p`) goes through super-mers, as FastK does with `-p`. This is the default with `-p` from k21, and without `-p` above k32. On 26.8 Gb of HiFi reads with 7 threads on one Intel Xeon node it took 284-353 s from k31 to k64, against FastK's 701-861 s. Counting without `-p` at k31 took 197 s against 497. Counting a 47 Mb chromosome or a 604 Mb genome at k23 was 2.4-3.4x faster than FastK on one thread, and 4.2-4.9x on 16.
- **Memory:** `--mem` (FastK's `-M`) holds both ways of counting to the memory given. Temporary files go to `--tmp` and are removed as soon as they are made.
- **The provenance line:** text that `table`, `prof`, `shared`, `windows` and `enrich` write to a file starts with `#mm {json}` (mm-io 0.1): the version, git commit, command line and input fingerprints. Pipes and the terminal never get it. `hist` and `compat` never write it. Turn it off with `--no-provenance` or `MM_NO_PROVENANCE=1`.
- **Where FastK has a bug,** mmkt gives the correct result (notes/fastk_review.md). Not supported yet: Dazzler (`.db`/`.dam`) inputs, and the 1-code (`-1`) output of Histex, Tabex and Profex.
- **Library:** `mmkt` is also a Rust library (`Counter`, `Table`, `Histogram`, `Profiles` and the set operations). Use `default-features = false` to leave out the command line's dependencies.
