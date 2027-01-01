//! The long help texts of `mmkt` and its commands (kept here so the
//! argument definitions in main.rs stay readable). Lines stay under 96
//! characters so clap does not rewrap the tables.

pub const ABOUT: &str = "My minimal k-mer toolkit: k-mer counting, tables, histograms and profiles. \
Based on FastK and compatible with it (same files, same results), faster.";

pub const LONG_ABOUT: &str = "\
mmkt (my minimal k-mer toolkit) counts the k-mers of sequence files and works with the results:
histograms, tables of k-mers and their counts, per-position count profiles, set operations on
tables, merges, and comparisons between tables.

mmkt is based on FastK (https://github.com/thegenemyers/FASTK) and compatible with it:
  - the same input gives the same histogram, table and profiles as FastK (the histogram byte
    for byte, and the table too when it is one part file, FastK's -T1);
  - its files are in FastK's layouts (.hist, .ktab, .prof and their hidden part files), so
    FastK's tools (Histex, Tabex, Profex, Logex, GeneScope.FK, MerquryFK, ...) read mmkt's files
    and mmkt reads FastK's;
  - 'mmkt hist', 'mmkt table' and 'mmkt prof' print exactly what Histex, Tabex and Profex print;
  - 'mmkt compat' runs FastK command lines unchanged.
It is faster: counting a 604 Mb genome at k=23 took 35 s on 1 thread and 5.4 s on 16 threads
(FastK: 84 s and 27 s); profiling a chromosome against a table took 3.2 s (FastK: 11 s).
Not supported yet: Dazzler (.db/.dam) inputs, and the -1 (1-code) output of Histex, Tabex and
Profex.

K-mers, as in FastK: only a, c, g and t (either case) are bases, and a k-mer that touches any
other character is skipped; a k-mer and its reverse complement are one k-mer, written in the
lexicographically smaller (canonical) form; counts stop at 32767; k is 5 to 64.

Files are named by a prefix: PREFIX.hist, PREFIX.ktab, PREFIX.prof, each with hidden part files
(.PREFIX.ktab.1, ...) next to it. Commands that read them take PREFIX or the stub's name.
Threads (-T): by default $LSB_DJOB_NUMPROC inside an LSF job, else all cores.

What mmkt is doing goes to stderr, as in the other mm* tools; stdout stays data. A run prints a
start line (the command, threads and inputs), each step with the time since the start, progress
lines for long steps (redrawn on a terminal, one every 30 s in a file such as an LSF log), and
at the end the time, CPU and peak memory it took: the number to size a job's memory from. -q
leaves only warnings and errors (and the end line of a run that fails), -v adds details such as
settings and the provenance line, and -vv debug lines; MM_LOG=quiet, verbose or debug sets the
level for a pipeline or a job, a flag winning over it. --log FILE also writes everything to FILE,
with clock times, after the provenance line. 'mmkt compat' keeps FastK's quiet stderr.";

pub const AFTER_LONG: &str = "\
FastK programs and the mmkt commands that do their work:
  FastK            mmkt count      count k-mers: .hist, and .ktab (-t) and .prof (-p) if asked
  FastK -p:TABLE   mmkt profile    profiles of sequences against a table
  Histex           mmkt hist       print a histogram
  Tabex            mmkt table      print a table
  Profex           mmkt prof       print profiles
  Logex            mmkt combine    set operations on tables
  Fastmerge        mmkt merge      merge the tables of separate runs
  MerquryFK        mmkt comp       assemblies against their reads: QV, completeness, spectra
                   mmkt shared     k-mers shared by every pair of tables (Jaccard, Mash)
                   mmkt windows    k-mers of each sequence window found in tables
                   mmkt enrich     k-mers enriched in one table over another
                   mmkt matrix     counts of a set of k-mers in many tables or read sets
                   mmkt build      a table made from a list of k-mers
The mmkt commands have their own options: see 'mmkt <command> --help'. To run a FastK command
line as it is, put 'mmkt compat <command>' in place of the FastK program:
  FastK -k21 -t1 -T8 reads.fq.gz   ->  mmkt compat count -k21 -t1 -T8 reads.fq.gz
  Logex 'both=A&.B' a b            ->  mmkt compat combine 'both=A&.B' a b

A typical session. The inputs are a sample's sequencing reads, reads.fq.gz (FASTQ, gzipped),
and an assembly of the same sample, asm.fa (FASTA); everything else is made along the way:
  mmkt count -k 21 -t -T 8 reads.fq.gz      # the reads' k-mers: reads.hist, reads.ktab
  mmkt hist reads                           # the histogram report, as Histex prints it
  mmkt hist -G reads > reads.histo          # input for GeneScope.FK / GenomeScope
  mmkt count -k 21 -t -T 8 asm.fa           # the assembly's k-mers: asm.hist, asm.ktab
  mmkt combine 'missing=A[5-]-B' reads asm  # read k-mers seen 5+ times but not in the
                                            # assembly (A = reads, B = asm): missing.ktab
  mmkt table -A missing | head              # kmer<TAB>count
  mmkt shared reads asm                     # distinct and shared k-mers, Jaccard, Mash";

pub const COUNT: &str = "\
Counts the k-mers of the input files, together, and writes in FastK's layout:
  PREFIX.hist        the histogram: how many distinct k-mers were seen 1, 2, ... times
  PREFIX.ktab        with --table: every k-mer (seen at least N times) and its count, in
                     k-mer order, in the hidden part files .PREFIX.ktab.1, ...; counts stop at
                     32767, and the true counts of the k-mers there go to .PREFIX.ktab.over,
                     which FastK ignores and 'mmkt comp' uses
  PREFIX.prof        with --profile: each input sequence's profile, the count of the k-mer at
                     each of its positions, in .PREFIX.pidx.1, .PREFIX.prof.1, ...
PREFIX is --out, or else the first input's path without its extension (reads.fq.gz -> reads).

Inputs are FASTA, FASTQ or GenBank/EMBL files, plain or gzip/BGZF/zstd compressed, or SAM, BAM
or CRAM (known from the content, not the name). Several files are counted as one data set; '-'
reads stdin (not SAM, BAM or CRAM). From alignment files, as FastK: secondary and supplementary
records are skipped (FastK keeps them in CRAM), and the rest are taken as stored, unmapped reads
included. CRAM's mapped reads need the reference: --reference, or else, as samtools finds it, the
file its @SQ UR tags name or its copy in REF_PATH (by the @SQ M5 tags).

As FastK: the same input gives the same .hist and .ktab files as 'FastK -k -t' (byte for byte
with one part; with more, the parts can split at other places), and the same profiles as its -p. The input is never held whole.
With -p from k 21, and without it above k 32, it is read once and written to --tmp (FastK's -P)
as super-mers, as FastK does, and counted a group of minimizer bins at a time; each distinct
super-mer is profiled once. Otherwise it is counted as it is read, counts that would pass --mem
are spilled to --tmp and merged back at the end, and with -p the input is read again and
profiled against the table on disk (a temporary one of every k-mer in --tmp if there is no table
or it has a cutoff). Either way --mem (FastK's -M) bounds the memory counting takes, the
program's own (32 MB) and the reader's buffers included, and the table is written as it is
merged. Print the results with 'mmkt hist', 'mmkt table' and 'mmkt prof'. --hoco (FastK -c) homopolymer-
compresses each sequence first, and --skip N (FastK -bc) ignores its first N bases (of the
compressed sequence with --hoco); profiles are then of the changed sequences.

FastK command line: mmkt compat count [-k<int(40)>] [-t[<int(1)>]] [-p[:<table>]] [-c]
                                      [-bc<int>] [-v] [-N<path>] [-M<int>] [-T<int(4)>]
                                      <source> ...";

pub const COUNT_AFTER: &str = "\
Inputs in these examples:
  reads.fq.gz          a sample's sequencing reads (FASTQ, gzipped)
  R1.fq.gz, R2.fq.gz   the two files of a paired-end run, counted together as one data set
  reads.fa             sequences in FASTA (reads, or contigs)
  lane*.fq.gz          one sample's reads spread over several files, piped in on stdin
  kmers/               an existing directory for the outputs

Examples:
  mmkt count -k 21 reads.fq.gz                     # reads.hist only (for GenomeScope)
  mmkt count -k 31 -t -T 16 -o kmers/s1 R1.fq.gz R2.fq.gz
                                                   # kmers/s1.hist and kmers/s1.ktab
  mmkt count -k 21 -t=3 reads.fq.gz                # table of the k-mers seen 3+ times
  mmkt count -k 21 -t -p reads.fa                  # also each sequence's profile: reads.prof
  zcat lane*.fq.gz | mmkt count -k 21 -t -o all -  # from stdin: all.hist, all.ktab
  mmkt count -k 21 -t --hoco -o hoco reads.fq.gz   # homopolymer-compressed k-mers (FastK -c)
  mmkt count -k 21 -t --skip 16 R1.fq.gz           # without 16-base bar codes (FastK -bc16)";

pub const PROFILE: &str = "\
For every sequence of the inputs and every k-mer position in it, the count in TABLE of the
k-mer starting there: 0 where the k-mer touches a non-acgt base or is not in the table (a table
made with a cutoff, 'count -t=N', has no k-mers seen fewer than N times). Written in FastK's
layout, as PREFIX.prof with the hidden part files .PREFIX.pidx.1, .PREFIX.prof.1, ...
PREFIX is --out, or else the first input's path without its extension. k is the table's.

As 'FastK -p:TABLE': the same profiles, which FastK's Profex reads. Print them with 'mmkt prof'.
To sum the counts over windows of the sequences without writing profiles, use 'mmkt windows'.
For a table counted with --hoco or --skip, give them here too (FastK -c, -bc): the profiles are
then of the sequences changed the same way.

FastK command line: mmkt compat count -p:<table> [-c] [-bc<int>] [-N<path>] [-T<int(4)>]
                                      <source> ...";

pub const PROFILE_AFTER: &str = "\
Inputs in these examples:
  reads     the table of a sample's read k-mers, made by 'mmkt count -k 21 -t reads.fq.gz'
            (reads.ktab)
  asm.fa    an assembly of the same sample (FASTA)
  hap1.fa   one haplotype's assembly of a diploid (FASTA)
  hap2      the table of the other haplotype's k-mers, made by 'mmkt count -k 21 -t hap2.fa'

Examples:
  mmkt profile -t reads -o asm_vs_reads asm.fa  # read counts along every assembly sequence
  mmkt prof -z asm_vs_reads 1                   # sequence 1, as runs of equal counts
  mmkt profile -t hap2 -o h1_in_h2 hap1.fa      # where hap1's k-mers are found in hap2";

pub const HIST: &str = "\
Prints a histogram (PREFIX.hist, made by count, combine --hist, merge or FastK) exactly as
FastK's Histex does.

  default        a header, then 'Freq: Count Cum. %' rows from high to low frequency over the
                 range (default 1:100); the end rows hold everything beyond them ('>=', '<=')
  --ascii        'freq<TAB>count' lines, the end rows summed in the same way, zeros left out
  --genescope    the form GeneScope.FK reads; the range becomes [1, max(HIGH, 1000)]
  --instances    count k-mer instances (count x k-mers) instead of distinct k-mers
  --peaks        the peaks, past the error valley, and the depth of one copy: the peak that
                 puts the others on its whole multiples (2x, 3x ... 8x), whatever the ploidy.
                 In a heterozygous diploid it is the heterozygous peak and the k-mers on both
                 haplotypes are at 2x; with one peak it is that peak. 'depth -' when no peak
                 stands out of the error tail. (Not a FastK option.)

FastK command line: mmkt compat hist [-AGk] [-h[<int(1)>:]<int(100)>] <source>[.hist]";

pub const HIST_AFTER: &str = "\
Inputs in these examples:
  reads     the histogram reads.hist, made by 'mmkt count -k 21 reads.fq.gz' from a sample's
            reads

Examples:
  mmkt hist reads                      # report of counts 1-100
  mmkt hist -A -r 1:10000 reads        # freq<TAB>count for counts 1-10000
  mmkt hist -G reads > reads.histo     # for GeneScope.FK
  mmkt hist -i -r 5:50 reads           # k-mer instances, counts 5-50
  mmkt hist --peaks reads              # the peaks and the depth of one copy

Output of 'mmkt hist -A -r 2:4' on a histogram with 9 k-mers seen once, 2 seen twice, 2 seen
3 times, 5 seen 4 times and 1 seen 8 times (counts below 2 are added to 2, above 4 to 4):
  2	11
  3	2
  4	6

Output of 'mmkt hist --peaks' on the 31-mers of a diploid apple's HiFi reads, about 12 deep per
haplotype (lines 'depth D', then 'peak AT HEIGHT MULTIPLE'; a peak on no multiple has '-'):
  depth	12.29
  peak	12.60	1.000	1
  peak	24.38	0.766	2";

pub const TABLE: &str = "\
Prints a k-mer table (PREFIX.ktab, made by count --table, combine, merge or FastK) exactly as
FastK's Tabex does.

  default        a header, then 'index: kmer = count' lines (indices from 0)
  --ascii        'kmer<TAB>count' lines only
  --check        check that the k-mers are in order: prints 'Table is OK' or the faults
  --min-count N  only k-mers with count N or more

ADDRESS picks part of the table: an index (5), a k-mer prefix (acg: every k-mer starting with
it), or a range FROM-TO of either (3-10, acg-act, 0-acc), both ends included.

FastK command line: mmkt compat table [-AC] [-t<int>] <source>[.ktab] [<address>[-<address>]]";

pub const TABLE_AFTER: &str = "\
Inputs in these examples:
  reads     the table reads.ktab, made by 'mmkt count -k 21 -t reads.fq.gz' from a sample's
            reads

Examples:
  mmkt table reads | head              # header and the first k-mers
  mmkt table -A -t 1000 reads          # k-mers seen 1000+ times (repeats), kmer<TAB>count
  mmkt table -A reads acgt             # every k-mer starting acgt
  mmkt table reads 100-199             # entries 100 to 199
  mmkt table --check reads             # Table is OK";

pub const PROF: &str = "\
Prints profiles (PREFIX.prof, made by count --profile, profile or FastK) exactly as FastK's
Profex does. A profile gives, for each k-mer position of a sequence (from 0), the count of the
k-mer starting there.

READS picks sequences, numbered from 1 in input order: 5, 5-10 or 5-# (to the last); several
may be given; default all.

  default        per sequence 'Read N:', then 'position: count' lines
  --ascii        per sequence 'Read<TAB>N', then one count per line
  --runs         runs of equal non-zero counts, 'FIRST - LAST (count)'; with --ascii
                 'FIRST<TAB>LAST<TAB>count'; positions with count 0 are left out

FastK command line: mmkt compat prof [-Az] <source>[.prof] <read>[-(<read>|#)] ...";

pub const PROF_AFTER: &str = "\
Inputs in these examples:
  reads          profiles reads.prof, made by 'mmkt count -k 21 -t -p reads.fa': each read's
                 k-mer counts in all the reads
  asm_vs_reads   profiles asm_vs_reads.prof, made by 'mmkt profile -t reads -o asm_vs_reads
                 asm.fa': the read counts along each sequence of an assembly

Examples:
  mmkt prof reads 1                    # the first read, every position
  mmkt prof -z asm_vs_reads 1-#        # every assembly sequence as runs
  mmkt prof -A -z asm_vs_reads 3       # sequence 3 as FIRST<TAB>LAST<TAB>count runs";

pub const COMBINE: &str = "\
Evaluates expressions over up to 10 k-mer tables of one k and writes each result as a table,
NAME.ktab (with --hist also NAME.hist), as FastK's Logex. The tables are read in k-mer order and
merged, never loaded whole, and all assignments are made in one pass.

Arguments: one or more assignments NAME=EXPR, then the tables. In expressions the tables are
the letters A, B, C, ... J (either case), in the order given; every table must be used. NAME
may include a directory (which must exist); an output that is one of the inputs is refused.

Operators, binding tightest first:
  A & B     in both               A ^ B     in exactly one (keeps that count)
  A - B     in A, not in B        A | B     in either
  ( )       grouping
After & and | a modulator says how the counts of a k-mer on both sides combine (required):
  +  sum         -  left minus right (a result of 0 drops the k-mer)
  <  smaller     >  larger          *  average, rounded down       .  the left count
  e.g. 'A&.B' keeps A's counts of the k-mers in both; 'A|+B' sums the counts of both tables.
Filters on any operand:
  A[5-10,20-]   counts in the ranges (here 5 to 10, or 20 and up; [-3] is up to 3)
  A{40-60}      k-mers with 40 to 60% GC
  #X            every k-mer of X with count 1 ('#(A&B)': a bare & or | is allowed inside #)

FastK command line: mmkt compat combine [-T<int(4)>] [-[hH][<int(1)>:]<int(32767)>]
                                        <name=expr> ... <source>[.ktab] ...";

pub const COMBINE_AFTER: &str = "\
Inputs in these examples (all tables of one k, made by 'mmkt count -k 21 -t ...'):
  hap1, hap2           the k-mers of the two haplotype assemblies of a diploid (hap1.fa, hap2.fa)
  lane1, lane2, lane3  the k-mers of one sample's reads from three sequencing lanes
  reads, asm           the k-mers of a sample's reads and of its assembly
The letters follow the order of the tables: in 'both=A&.B' hap1 hap2, A is hap1 and B is hap2.

Examples:
  mmkt combine 'both=A&.B' hap1 hap2               # k-mers in both, with hap1's counts
  mmkt combine 'only1=A-B' 'only2=B-A' hap1 hap2   # each haplotype's own k-mers, one pass
  mmkt combine 'all=A|+B|+C' lane1 lane2 lane3     # union, counts summed
  mmkt combine 'missing=A[5-]-B' reads asm         # solid read k-mers not in the assembly
  mmkt combine --hist-only 'x=A&.B' reads asm      # x.hist only: read counts of asm k-mers
  mmkt combine --hist=1:1000 'gc=A{60-}' reads     # GC-rich k-mers, table and histogram";

pub const MERGE: &str = "\
Merges the k-mer tables of separate runs over parts of one data set (e.g. one 'mmkt count' per
lane) into the table and histogram that counting all the data at once gives: each k-mer's counts
are summed, and clipped at 32767. As FastK's Fastmerge; the inputs are read in k-mer order,
never loaded whole.

Writes OUT.ktab (with THREADS x PARTS hidden part files) and OUT.hist. The histogram uses each
input's .hist for the instances of k-mers clipped at 32767; without them that number is low
(a warning says so). The tables must have one k, and should be made without a count cutoff:
k-mers left out of an input are missing from the sums.

FastK command line: mmkt compat merge [-ht] [-T<int(4)>] [-#<int(1)>] [-S<N>of<D>]
                                      <target> <source>[.hist|.ktab] ...";

pub const MERGE_AFTER: &str = "\
Inputs in these examples:
  lane1.fq.gz, lane2.fq.gz   one sample's reads from two sequencing lanes, counted separately
                             into the tables lane1 and lane2 by the first two commands

Examples:
  mmkt count -k 21 -t -o lane1 lane1.fq.gz
  mmkt count -k 21 -t -o lane2 lane2.fq.gz
  mmkt merge -o all lane1 lane2        # all.ktab, all.hist: as counting both lanes at once
  mmkt merge -o all --hist-only lane*.ktab";

pub const SHARED: &str = "\
Counts the distinct k-mers of each table and the k-mers shared by every pair of tables, in one
pass over all of them (merged in k-mer order, never loaded whole). For N tables this does the
work of N(N-1)/2 runs of 'Logex A&.B' and 'Histex'.

Output (TSV, to --out or stdout), a header and one line per pair:
  a  b  kmers_a  kmers_b  shared  jaccard  mash
  jaccard  shared / (kmers_a + kmers_b - shared)
  mash     -ln(2J / (1 + J)) / k, the Mash distance of the Jaccard index J (1 if none shared)
With --matrix, a square matrix of one value, the table names heading the rows and columns:
  shared       k-mers in both (on the diagonal: the table's k-mers)
  jaccard      as above (diagonal 1)
  containment  share of the row table's k-mers found in the column table
  mash         as above (diagonal 0)
The number of distinct k-mers in all the tables goes to stderr.

A k-mer counts for a table only if its count there is in [--min-count, --max-count], e.g.
--min-count 2 to leave out k-mers seen once (mostly errors, in reads) or --max-count 1 for
single-copy k-mers. Tables are named after their files (without .ktab) or in --tables.";

pub const SHARED_AFTER: &str = "\
Inputs in these examples (all tables of one k, made by 'mmkt count -k 21 -t ...'):
  hap1, hap2, asm      the k-mers of two haplotype assemblies and of a collapsed assembly
  samples.tsv          a list of tables, one per line: NAME<TAB>PATH (e.g. 'pop1<TAB>kmers/pop1')
  reads_a, reads_b     the k-mers of the reads of two samples

Examples:
  mmkt shared hap1 hap2 asm                       # three pairs
  mmkt shared --tables samples.tsv --matrix mash -o mash.tsv
  mmkt shared --min-count 3 reads_a reads_b        # leave out low-count (error) k-mers

Output of 'mmkt shared a b', for two small tables a and b (k = 7):
  a	b	kmers_a	kmers_b	shared	jaccard	mash
  a	b	19	28	14	0.424242	0.073992";

pub const WINDOWS: &str = "\
For each window of each sequence of SEQS: how many k-mer positions have a k-mer found in each
TABLE. All tables are done in one pass over the sequences, without profile files: per table,
this is 'FastK -p:TABLE', 'Profex -z' and summing the runs over windows.

Output (TSV, to --out or stdout), a header and one line per window:
  #seq  start  end  kmers  TABLE ...
  #seq        the sequence's ID
  start, end  the window, over k-mer start positions, from 0, end not included: it holds the
              k-mers starting at start ... end-1, which cover the bases start ... end+k-2
  kmers       the positions in the window whose k-mer has only a, c, g, t
  TABLE       the positions whose k-mer's count in that table is in [--min-count,
              --max-count]; with --sum, the sum of those counts
Columns are named after the tables' files (without .ktab), or as in --tables.

A sequence of length L has L-k+1 k-mer positions. Windows start at 0, STEP, 2 STEP, ... while
the start is below that, so the last ones are cut short by the sequence's end (--min-len drops
them). Sequences shorter than k have no windows. Long sequences are profiled --batch bases at a
time, so memory stays bounded whatever their length.";

pub const WINDOWS_AFTER: &str = "\
Inputs in these examples:
  chr1.fa      one chromosome of the hap1 assembly (FASTA)
  asm.fa       a whole assembly (FASTA)
  hap1, hap2   the tables of the k-mers of the two haplotype assemblies of a diploid, made by
               'mmkt count -k 21 -t hap1.fa' and 'mmkt count -k 21 -t hap2.fa'
  tables.tsv   a list of tables, one per line: NAME<TAB>PATH (NAME heads the column)

Examples:
  mmkt windows chr1.fa hap1 hap2 -w 100k -s 50k > chr1_windows.tsv
  mmkt windows asm.fa hap1 hap2 -w 1M --max-count 1    # single-copy k-mers only
  mmkt windows asm.fa --tables tables.tsv -w 10k --min-len 10k

Output of 'mmkt windows a.fa a b -w 10 -s 5', where a.fa holds two short sequences (r1 and r2),
a is the table of a.fa and b the table of another sequence (k = 7), first lines:
  #seq	start	end	kmers	a	b
  r1	0	10	10	10	10
  r1	5	15	10	10	10
  r1	10	20	10	10	8";

pub const COMP: &str = "\
Compares one or two assemblies with the k-mers of their sample's reads, as MerquryFK does, and
writes MerquryFK's files, byte for byte as 'MerquryFK -k -T1' writes them (its plots aside).
READS is the table of every read k-mer, with its histogram (FastK -t1, or 'mmkt count -t');
each assembly's k-mers are counted on the way, at the reads' k, into a table in --tmp.

An assembly k-mer the reads lack is an error in the assembly (or sequence the reads missed). If
U of the assembly's T k-mer positions (k-mers of a, c, g, t only) are not in the reads, its error
rate per base is e = 1 - (1 - U/T)^(1/k), and its QV is -10 log10(e). A read k-mer is solid if
its count is at least MerquryFK's threshold: the first count at which the reads' histogram stops
falling (shown with -v). Completeness is the share of solid read k-mers found in the assembly.

Output files, ASM being each assembly's name: its file name without .gz, .fa, .fasta, ...
  PREFIX.qv                  per assembly: name, No Support (U), Total (T), Error % and QV;
                             with two assemblies, a 'both' row of the sums
  PREFIX.ASM.qv              the same per sequence, in input order, without names (the error
                             as a fraction); a sequence shorter than k, or an empty record,
                             has 0 0 -nan -nan
  PREFIX.ASM_only.bed        runs of k-mers not in the reads: the sequence's number (from 0),
                             start, end
  PREFIX.completeness.stats  per assembly, and for both together: solid read k-mers found,
                             all solid read k-mers, % covered
  PREFIX.ASM.spectra-cn.cni  the copy-number spectrum, 7 FastK histograms: read counts of the
                             k-mers in the reads only, then in the assembly 1, 2, 3, 4, 5+
                             times; assembly counts of the k-mers not in the reads
  PREFIX.spectra-cn.cni      with two assemblies: the same for both together
  PREFIX.spectra-asm.asmi    the assembly spectrum (k-mers in one, the other, both or neither)
MerquryFK's CNplot and ASMplot draw the .cni and .asmi files. mmkt writes .completeness.stats
afresh (MerquryFK adds to an old one). An empty record is a sequence, as in FastK after 1.2:
FastK 1.2 merges it with the next record, so MerquryFK on 1.2 numbers the later records one
lower, and its BED positions in the next record are too high by the header's length.

With --windows LEN, comp also makes the copy-number track. With c the read count of one copy
(one haplotype's depth for two assemblies the smaller of which has at least half the other's
k-mers, all haplotypes' for one assembly or a primary with its haplotigs; --depth, or by default
a peak of READS.hist or half of one: the one nearest the read k-mers' total count over the
assemblies' k-mers, or the one at which fewest of a 64th of the assemblies' k-mers would be
collapsed or expanded if fewer by more than 2 points, twice the depth of one copy a candidate
too), a k-mer seen r times in the reads is in about r/c copies; with a copies in the assemblies
(both judged together), its ratio x = r/(c a)
is about 1 where the assemblies hold it as often as the genome, 2 or more where they hold fewer
copies (collapsed: rDNA, satellites, duplications assembled once) and about 0.5 where they hold
more (expanded: a haplotype assembled twice). A position is collapsed if x >= t = max(1.5,
1 + 2/sqrt(c)), and expanded if x <= 1/t, a >= 2 and r is below the count cap: a k-mer held
once is never expanded (one assembly of a heterozygous genome holds its heterozygous k-mers
once, at x about 0.5), nor a capped count (a least value). Segments are the stretches where
collapsed (or expanded) positions outnumber the rest by at least --min-score (maximal scoring
segments). Expanded segments are provisional: in high-copy repeats the reads can fall short of
the copies assembled with none too many. A warning says when over a quarter of the positions
are collapsed or expanded, as at a wrong depth.
  PREFIX.ASM.windows.tsv     one line per window of LEN k-mer positions (as 'mmkt windows'):
                             seq, start, end, kmers (positions with a k-mer), unsupported
                             (not in the reads), capped (read count at the cap of 32767, so
                             copies too low; 0 with true counts), copies (median r/c), ratio
                             (median x), ge2
                             (share of positions with x >= 2), missing (bases: per position
                             (round(r/c) - a)/a where positive, Merfin's K*)
  PREFIX.ASM.copy.bed        collapsed and expanded segments, 0-based, in bases: seq, start,
                             end, type, score, strand (.), kmers, copies (mean r/c), assembled
                             (mean a), missing
  PREFIX.copy.stats          per assembly: depth, cut-off, positions, median ratio, segments
                             and their bases, missing bases; then the copies of the read
                             k-mers in no assembly
These files start with the provenance line ('#mm ...'); MerquryFK's never do.

FastK's counts stop at 32767, a least value for the deepest k-mers (rDNA, satellites, organelle
DNA). With --recount FILES, the read files the reads' table was made from, comp counts the
reads' k-mers at the cap again in them, one more pass over the reads for a few thousand k-mers,
and the track and the organelle scan use their true counts: no position is then capped, and
the missing copies count them. Some 2,000 solid k-mers below the cap are counted with them and
must get the table's counts. Files close to them are taken too, such as reads trimmed since
the table was made: the files' counts within 1% of the table's at the median, and at least 75%
of the k-mers checked within 1%. The true counts are then divided by that median (never below
the cap), and the log and copy.stats say so. Other files are refused. Without --recount, the
true counts come from the table's side file (.ROOT.ktab.over) if it has one.

With --organelle (or --organelle-seqs), comp also finds organelle DNA by read depth, with no
homology search, for NUMT/NUPT checks and chimeric-contig flags. A position is at organelle
level if its read count is at least 5 times the nuclear depth (c times the haplotypes: a k-mer's
read count on every haplotype; Oatk advises 5-10 times the nuclear coverage) and, when organelle
sequences are known (the assemblies' records whose headers name an organelle, as INSDC and ToL
headers do, and --organelle-seqs files), its k-mer is one of theirs; without them depth alone
decides, and deep repeats (rDNA, satellites) pass too. Stretches are maximal scoring segments
(+1 a position at organelle level, -0.25 any other) that cross no N run and no more than 1000
positions in a row below the level, of 100 bases or more, outside the organelles' own records.
Each end is judged by the k-1 k-mers that cross it: no_join if fewer than half are k-mers (a
sequence end or an N run), unsupported if a quarter or more of those are not in the reads (a
join no molecule has), deep if their median count is at organelle level, else supported.
  PREFIX.ASM.organelle.tsv   per sequence: seq, length, kmers, median_count, copies (the median
                             over the nuclear depth), organelle_kmers and organelle_level (shares
                             of kmers), call (organelle: an organelle record; organelle_depth: its
                             median at organelle level, an organelle copy among the nuclear
                             sequences; deep: as deep, not of organelle k-mers; nuclear; no_kmers)
  PREFIX.ASM.organelle.bed   stretches, 0-based, in bases: seq, start, end, call (chimeric: an
                             end unsupported; insertion: both ends supported, or one with the
                             other no_join; no_join; unclear), kmers, level (share of positions
                             at organelle level), mean_count, copies, then per end (left,
                             right) its call, median count and missing/crossing k-mers
Both start with the provenance line. Without true counts (--recount) counts stop at 32767, so
plastid copies may be lower bounds.

The reads' table is read once, in order, never held in memory. Memory is that of counting an
assembly (--mem), or --batch bases and 8 bytes per assembly k-mer not in the reads. With
--windows or --organelle, two more temporary tables (--tmp, some 7 bytes per distinct k-mer of
the assemblies) are read through once for every --mem / 16 bases of assembly looked up (some 13
bytes each); --organelle also reads the assemblies once more, for their organelle records.";

pub const COMP_AFTER: &str = "\
Inputs in these examples:
  reads        reads.ktab and reads.hist, the k-mers of a sample's reads, from
               'mmkt count -k 31 -t -T 8 reads.fq.gz' (or 'FastK -k31 -t1 -T8 reads.fq.gz')
  hap1.fa.gz   the two haplotype assemblies of that sample
  hap2.fa.gz

Examples:
  mmkt comp reads hap1.fa.gz -o qv/hap1                # qv/hap1.qv, qv/hap1.hap1.qv, ...
  mmkt comp reads hap1.fa.gz hap2.fa.gz -o qv/both -T 8 --tmp /tmp
  MerquryFK -k -T1 reads hap1.fa.gz hap2.fa.gz qv/both  # the same files, and the plots
  mmkt comp reads hap1.fa.gz hap2.fa.gz -o cn/both --windows 10k   # and the copy-number track
  awk '$4 == \"collapsed\" && $8 / $9 >= 4' cn/both.hap1.copy.bed  # collapsed 4-fold or more
  mmkt comp reads hap1.fa.gz hap2.fa.gz -o org/both --organelle-seqs mito.fa   # organelle DNA
  awk '$4 == \"chimeric\"' org/both.hap1.organelle.bed     # organelle DNA joined in by the assembly

Output of 'mmkt comp reads asm1.fa -o out', where asm1.fa is a simulated assembly with errors:
out.qv and out.completeness.stats
  Assembly	No Support	Total	Error %	QV
  asm1	6506	690060	0.0306	35.1

  Assembly	Region	Found	Total	% Covered
  asm1	reads	633994	710341	89.25";

pub const ENRICH: &str = "\
For every k-mer in the union of the tables (count 0 where absent), the log2 ratio of its
normalised counts:
    E = log2((a + α) / N_A) - log2((b + α) / N_B)
a, b: its counts in tables A and B; α: --pseudocount; N_A, N_B: normalisers, by default each
table's sum of counts (its k-mer instances), or from --norm (e.g. sequence lengths). Kept: the
k-mers with |E| >= --min-abs-log2 (default 1, two-fold) that pass --min-max and --min-sum.

Made to find the k-mers that tell apart the subgenomes of an allopolyploid: count each
chromosome, then compare homeologous chromosomes. K-mers absent from one side are kept (they
are the strongest markers): the floor --min-max applies to the larger count, not to each.
Counts stop at 32767; k-mers at that count are flagged in the saturated column and counted on
stderr, as their ratios are bounds, not values.

  pair     two tables: kmer, count_A, count_B, E, saturated (., A, B or AB)
  matrix   many tables and groups of homeologs: kmer, log2((count + α) / N) per table,
           saturated (the tables at the cap, or .)";

pub const ENRICH_AFTER: &str = "\
Inputs in these examples:
  chr12, chr19     tables of single chromosomes of an allopolyploid assembly, made by e.g.
                   'mmkt count -k 21 -t chr12.fa'
  chroms.tsv       the chromosome tables, NAME<TAB>PATH per line (e.g. 'chr12<TAB>kmers/chr12')
  homeologs.tsv    groups of homeologous chromosomes, one group per line: NAME<TAB>NAME...
                   (e.g. 'chr12<TAB>chr19')

Examples:
  mmkt enrich pair chr12 chr19 --min-max 100 > chr12_vs_chr19.tsv
  mmkt enrich matrix --tables chroms.tsv --pairs homeologs.tsv --min-max 100 -o markers.tsv";

pub const ENRICH_PAIR: &str = "\
Writes, for each kept k-mer of the union of tables A and B, in k-mer order:
  kmer  count_A  count_B  E  saturated
E = log2((count_A + α) / N_A) - log2((count_B + α) / N_B); saturated is '.', or the tables
(A, B, AB) where the count is at the cap of 32767. See 'mmkt enrich --help'.";

pub const ENRICH_MATRIX: &str = "\
Compares many tables at once, in one pass: --tables lists them and --pairs gives groups of
homeologous chromosomes (two or more table names per line; every pair in a group is compared).
A k-mer is kept if its largest count over all tables is at least --min-max, and it is enriched
(|E| >= --min-abs-log2, and count_A + count_B >= --min-sum) in at least one compared pair, or
in every pair with --require-all-pairs. For each kept k-mer it writes:
  kmer  log2((count + α) / N) for each table  saturated
so that E for any pair is the difference of two columns. saturated is '.' or the names of the
tables where the count is at the cap, comma-separated. See 'mmkt enrich --help'.

--tables:  one table per line: PATH, NAME<TAB>PATH, or NAME<TAB>PATH<TAB>NORMALISER
--pairs:   one group per line: two or more table NAMEs, tab-separated";

pub const MATRIX: &str = "\
The count of every k-mer of a set in each TABLE, and in each read set given with --reads: one row
per k-mer and one column per table or read set, in one pass. Per table, this is what 'Tabex TABLE
KMER ...' prints for each k-mer of the set.

The set is a list of k-mers (--kmers FILE: one per line, as for 'mmkt build'; their counts there
are not used) or the k-mers of a table (--kmer-table TABLE, whatever their counts). A k-mer and its
reverse complement are one k-mer; every k-mer of the set gets a row, in table order, with 0 in
the tables that lack it.

--reads counts the set in sequence files without making a table: each read set is read once,
on all threads, in memory about the set's (some 30 bytes a k-mer) whatever the reads' size. Its
counts are those of 'mmkt count -k K' on the same files (with the same --hoco, --skip and
--reference) looked up here: canonical k-mers, any byte but a/c/g/t breaking them, counts
stopping at 32767. Only the set's k-mers are counted, so a table is still faster for many sets.

Output (TSV, to --out or stdout), a header and one line per k-mer:
  kmer  TABLE ... READS ...
  kmer   the k-mer, canonical, in lower case (as 'mmkt table' prints it)
  TABLE  its count in that table, 0 if absent (counts stop at 32767)
  READS  its count in that read set
Columns are named after the tables' files (without .ktab), or as in --tables, and the read sets
as given (NAME=FILES) or after their first file. On stderr: the number of k-mers and how many of
them each column holds.";

pub const MATRIX_AFTER: &str = "\
Inputs in these examples (all tables of one k, made by 'mmkt count -k 21 -t ...'):
  chr1a, chr1b, chr2a  the k-mers of single chromosomes (one FASTA each)
  copies.tsv           a list of tables, one per line: NAME<TAB>PATH
  candidates           a table of candidate k-mers, e.g. from 'mmkt combine'
  markers.txt          k-mers, one per line (a header line 'kmer...' is skipped)
  hifi.fq.gz           reads; r1.fq.gz and r2.fq.gz, the pairs of an Illumina run

Examples:
  mmkt matrix --kmer-table candidates chr1a chr1b chr2a -o counts.tsv
  mmkt matrix --kmers markers.txt --tables copies.tsv -o counts.tsv
  mmkt matrix --kmers markers.txt --reads hifi.fq.gz --reads ill=r1.fq.gz,r2.fq.gz -o counts.tsv
  mmkt combine 'high=A[20-]|B[20-]' chr1a chr1b    # k-mers seen 20+ times in either
  mmkt matrix --kmer-table high chr1a chr1b chr2a  # ... counted in all three

Output of 'mmkt matrix --kmers set.txt a b', for set.txt holding CCCCC, TTTTT and GGGGG:
  kmer	a	b
  aaaaa	6	0
  ccccc	0	2";

pub const BUILD: &str = "\
Write PREFIX.ktab, a k-mer table (FastK's layout) of the k-mers in LIST, to use like any table:
with 'mmkt windows' to paint windows of sequences by marker k-mers, with 'mmkt profile', 'mmkt
combine', 'mmkt matrix', or FastK's own tools.

LIST is text with one k-mer per line, optionally followed by other fields (tab- or
space-separated) that are ignored: 'mmkt table -A' output, the first column of 'mmkt enrich', or
markers from any other tool. Blank lines and lines starting with '#' are skipped, and so is a
first line whose first field is 'kmer' (a header). All k-mers have one length, k (5 to 64), and
only a, c, g and t (either case).

A k-mer and its reverse complement are one k-mer, as in any table. Each line counts as one
occurrence of its k-mer, as if it were a sequence of k bases counted by 'mmkt count'; with
--counts, as many occurrences as its second field says (a count of 0 leaves the line out).
Repeats add up, and counts stop at 32767.";

pub const BUILD_AFTER: &str = "\
Inputs in these examples:
  markers_A.txt  marker k-mers of one subgenome, one per line
  enriched.tsv   output of 'mmkt enrich pair' (k-mer in the first column)
  asm.fa         an assembly (FASTA)

Examples:
  mmkt build markers_A.txt -o markers_A              # markers_A.ktab, every count 1
  mmkt windows asm.fa markers_A markers_B -w 100k    # marker positions per 100 kb window
  cut -f1,2 enriched.tsv | mmkt build --counts - -o enrichedA   # counts from count_A
  mmkt table -A markers_A | head                     # kmer<TAB>count";

pub const COMPAT: &str = "\
Runs a FastK command line with mmkt: the arguments, defaults, output files, printed output and
messages are those of the FastK program (messages start 'mmkt:' rather than the program's
name). Scripts written for FastK work with 'mmkt compat <command>' in place of the program.

  FastK      ->  mmkt compat count     [-k<int(40)>] [-t[<int(1)>]] [-p[:<table>[.ktab]]] [-c]
                                       [-bc<int>] [-v] [-N<path>] [-P<dir>] [-M<int(12)>]
                                       [-T<int(4)>] <source> ...
  Histex     ->  mmkt compat hist      [-AGk] [-h[<int(1)>:]<int(100)>] <source>[.hist]
  Tabex      ->  mmkt compat table     [-AC] [-t<int>] <source>[.ktab] [<addr>[-<addr>]]
  Profex     ->  mmkt compat prof      [-Az] <source>[.prof] <read>[-(<read>|#)] ...
  Logex      ->  mmkt compat combine   [-T<int(4)>] [-[hH][<int(1)>:]<int(32767)>]
                                       <name=expr> ... <source>[.ktab] ...
  Fastmerge  ->  mmkt compat merge     [-ht] [-T<int(4)>] [-#<int(1)>] [-P<dir>] [-S<N>of<D>]
                                       <target> <source>[.hist|.ktab] ...

As FastK, 'compat count' writes one table and profile part per thread (-T), k defaults to 40,
and -P is where temporary files go (super-mers, or counts past -M and the table -p needs). Not supported:
the -1 output, and Dazzler inputs. SAM, BAM and CRAM are read;
a CRAM's reference is found as FastK (htslib) finds it: by its @SQ UR tags, or in REF_PATH.

Where FastK has a bug, mmkt gives the correct result instead (e.g. FastK's Fastmerge with two or
three inputs, inputs without a final newline, Tabex -A printing 'Nothing found' to stdout);
notes/fastk_review.md in the source lists them.";

pub const COMPAT_AFTER: &str = "\
Inputs in these examples:
  reads.fq.gz          a sample's sequencing reads (FASTQ, gzipped); the first command writes
                       its histogram and table, kmers/reads.hist and kmers/reads.ktab
  kmers/hap1, /hap2    tables of the k-mers of the two haplotype assemblies of a diploid

Examples:
  mmkt compat count -k21 -t1 -T8 -Nkmers/reads reads.fq.gz
  mmkt compat hist -h1:1000 -A kmers/reads
  mmkt compat combine -T8 'both=A&.B' kmers/hap1 kmers/hap2";

pub const COMPAT_COUNT: &str = "\
Runs a FastK command line:
  mmkt compat count [-k<int(40)>] [-t[<int(1)>]] [-p[:<table>[.ktab]]] [-c] [-bc<int>] [-v]
                    [-N<path>] [-P<dir>] [-M<int(12)>] [-T<int(4)>] <source> ...
Run it without arguments for FastK's usage message.

FastK option      mmkt count option
  -k<int>           -k <K>            (FastK's default 40 is above mmkt's limit of 32)
  -t[<int>]         -t[=N]            (table of k-mers seen at least N times)
  -p                -p                (profiles of the input against its own counts)
  -p:<table>        'mmkt profile -t <table>' (k taken from the table)
  -N<path>          -o <PREFIX>
  -M<int>           --mem <GB>        (without it, 12 or 3/4 of the free memory if less)
  -T<int>           -T <N> --parts <N> (FastK writes one part file per thread)
  -v                -v
  -P<dir>           --tmp <DIR>       (temporary files: super-mers, or counts past -M)
  -c                --hoco            (homopolymer compression; also on 'mmkt profile')
  -bc<int>          --skip <N>        (first N bases ignored; also on 'mmkt profile')";

pub const COMPAT_HIST: &str = "\
Runs a Histex command line:
  mmkt compat hist [-AGk] [-h[<int(1)>:]<int(100)>] <source>[.hist]
Run it without arguments for Histex's usage message.

Histex option     mmkt hist option
  -h[<low>:]<high>  -r [LOW:]HIGH
  -A                -A, --ascii
  -G                -G, --genescope
  -k                -i, --instances
  -1                (not supported)";

pub const COMPAT_TABLE: &str = "\
Runs a Tabex command line:
  mmkt compat table [-AC] [-t<int>] <source>[.ktab] [<address>[-<address>]]
Run it without arguments for Tabex's usage message.

Tabex option      mmkt table option
  -A                -A, --ascii
  -C                -C, --check
  -t<int>           -t, --min-count <N>
  <address>         [ADDRESS] (the same forms)
  -1                (not supported)";

pub const COMPAT_PROF: &str = "\
Runs a Profex command line:
  mmkt compat prof [-Az] <source>[.prof] <read>[-(<read>|#)] ...
Run it without arguments for Profex's usage message.

Profex option     mmkt prof option
  -A                -A, --ascii
  -z                -z, --runs
  <read> ...        [READS]... (the same forms)
  -1                (not supported)";

pub const COMPAT_COMBINE: &str = "\
Runs a Logex command line:
  mmkt compat combine [-T<int(4)>] [-[hH][<int(1)>:]<int(32767)>] <name=expr> ... <source> ...
Run it without arguments for Logex's usage message. The expressions are as in Logex; see
'mmkt combine --help'.

Logex option      mmkt combine option
  -T<int>           -T <N>
  -h[<range>]       --hist[=RANGE]
  -H[<range>]       --hist-only [--hist=RANGE]";

pub const COMPAT_MERGE: &str = "\
Runs a Fastmerge command line:
  mmkt compat merge [-ht] [-T<int(4)>] [-#<int(1)>] [-P<dir>] [-S<N>of<D>]
                    <target> <source>[.hist|.ktab] ...
Run it without arguments for Fastmerge's usage message.

Fastmerge option  mmkt merge option
  <target>          -o <OUT>
  -h -t             (the default: table and histogram)
  -h                --hist-only
  -t                --table-only
  -T<int>           -T <N>
  -#<int>           --parts <N>
  -S<N>of<D>        --slice N/D
  -P<dir>           (accepted, unused)";
