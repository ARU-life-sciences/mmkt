//! Every count that writes a table writes the true counts of the table's
//! k-mers at the cap (32,767) beside it, in `.ROOT.ktab.over`: counted in
//! memory, streamed, spilled to disk and through super-mers, at k up to 32
//! and above, in one part and several, with a cutoff and with profiles.
//! The counts must be those `Counter::count_set_exact` finds in the reads;
//! a table with no k-mer at the cap has no side file, and a table written
//! again takes the old one away.

use mmkt::list::KmerList;
use mmkt::matrix::KmerSet;
use mmkt::{Counter, Kmer, ProfileOptions, Table, TableOptions, MAX_COUNT};
use std::path::{Path, PathBuf};
use std::process::Command;

fn dir(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join("over").join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn next(s: &mut u64) -> u64 {
    *s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    *s >> 33
}

/// Reads of a random 150 kb genome at about 8x (500 to 2,500 bases, a few
/// errors).
fn genome_reads(s: &mut u64) -> Vec<Vec<u8>> {
    let genome: Vec<u8> = (0..150_000).map(|_| b"ACGT"[next(s) as usize % 4]).collect();
    let (mut v, mut total) = (Vec::new(), 0);
    while total < 8 * genome.len() {
        let len = 500 + next(s) as usize % 2000;
        let at = next(s) as usize % (genome.len() - len);
        let mut r = genome[at..at + len].to_vec();
        for b in r.iter_mut() {
            if next(s).is_multiple_of(500) {
                *b = b"ACGT"[next(s) as usize % 4];
            }
        }
        total += len;
        v.push(r);
    }
    v
}

/// Repeats past the cap, each in many records so that batches, fills and
/// spills each see part of them: poly-A (40 records of 1,100 bases), an AC
/// repeat (30 of 2,400), a 12-base unit (114 of 3,600), and poly-C at
/// exactly the cap (one record of 32,767 + k - 1 bases).
fn repeats(k: usize) -> Vec<Vec<u8>> {
    let mut v: Vec<Vec<u8>> = (0..40).map(|_| vec![b'A'; 1100]).collect();
    v.extend((0..30).map(|_| b"AC".repeat(1200)));
    v.extend((0..114).map(|_| b"AACGTCGGATCC".repeat(300)));
    v.push(vec![b'C'; MAX_COUNT as usize + k - 1]);
    v
}

fn write_fasta(path: &Path, seqs: &[Vec<u8>]) {
    let mut fa = Vec::new();
    for (i, s) in seqs.iter().enumerate() {
        fa.extend_from_slice(format!(">r{i}\n").as_bytes());
        fa.extend_from_slice(s);
        fa.push(b'\n');
    }
    std::fs::write(path, fa).unwrap();
}

/// Checks the side file of the table at `prefix` against the true counts
/// of its k-mers at the cap in `input`; returns how many there are (none:
/// no side file).
fn check(prefix: &Path, input: &Path, tag: &str) -> usize {
    let t = Table::open(prefix).unwrap();
    let k = t.k();
    let capped: Vec<Kmer> = t.iter().filter(|&(_, c)| c == MAX_COUNT).map(|(x, _)| x).collect();
    let over = t.overflow().unwrap_or_else(|e| panic!("{tag}: {e}"));
    if capped.is_empty() {
        assert!(over.is_none(), "{tag}: a side file, but no k-mer at the cap");
        return 0;
    }
    let over = over.unwrap_or_else(|| panic!("{tag}: no side file for {} k-mers at the cap", capped.len()));
    let list = KmerList::from_kmers(k, capped.iter().map(|&x| (x, 1))).unwrap();
    let exact = Counter::new(k).unwrap().threads(2).count_set_exact(KmerSet::List(&list), &[input]).unwrap();
    let mut want: Vec<(u128, u64)> = list.iter().zip(&exact).map(|((x, _), &n)| (x.bits(), n as u64)).collect();
    want.sort_unstable();
    let got: Vec<(u128, u64)> = over.iter().map(|(x, n)| (x.bits(), n)).collect();
    assert_eq!(got, want, "{tag}: true counts");
    assert!(want.iter().any(|&(_, n)| n > MAX_COUNT as u64), "{tag}: none past the cap");
    assert!(want.iter().all(|&(_, n)| n >= MAX_COUNT as u64), "{tag}: one under the cap");
    capped.len()
}

/// The side file beside the table at `prefix`.
fn side(prefix: &Path) -> PathBuf {
    let name = prefix.file_name().unwrap().to_string_lossy();
    prefix.with_file_name(format!(".{name}.ktab.over"))
}

#[test]
fn counts_write_the_true_counts_past_the_cap() {
    let d = dir("modes");
    let s = &mut 7u64;
    let reads = genome_reads(s);
    for k in [21usize, 40] {
        let mut seqs = reads.clone();
        seqs.extend(repeats(k));
        let input = d.join(format!("r{k}.fa"));
        write_fasta(&input, &seqs);
        // in memory, and from the file: held (the input is one batch),
        // streamed or through super-mers, spilled with 1 MiB
        let held = Counter::new(k).unwrap().threads(2).count_seqs(&seqs).unwrap();
        assert!(held.overflow().len() >= 15, "k {k}: {} k-mers past the cap", held.overflow().len());
        for (min_count, parts) in [(1u16, 1usize), (2, 3), (40_000, 2)] {
            let opts = TableOptions { min_count, parts, threads: 2 };
            let tag = format!("k {k} -t{min_count} parts {parts}");
            let want = if min_count > MAX_COUNT { 0 } else { held.overflow().len() };
            let p = d.join(format!("seqs{k}"));
            held.write_table(&p, &opts).unwrap();
            assert_eq!(check(&p, &input, &format!("{tag} in memory")), want);
            for (what, memory) in [("file", 1usize << 30), ("spilled", 1 << 20)] {
                let p = d.join(format!("{what}{k}"));
                let h = Counter::new(k).unwrap().threads(2).memory(memory).temp_dir(&d).count_files_to(&[&input], &p, Some(&opts)).unwrap();
                assert_eq!(&h, held.histogram(), "{tag} {what}");
                assert_eq!(check(&p, &input, &format!("{tag} {what}")), want);
            }
            // with profiles: through super-mers from k 21; at k 17, on
            // disk and profiled against the table (or, with a cutoff, a
            // temporary one of every k-mer, the table cut from it)
            let pks: &[usize] = if k == 21 { &[21, 17] } else { &[k] };
            for &pk in pks {
                let p = d.join(format!("prof{k}-{pk}"));
                let input = if pk == k { input.clone() } else { d.join("r17.fa") };
                if pk != k && !input.exists() {
                    let mut seqs = reads.clone();
                    seqs.extend(repeats(17));
                    write_fasta(&input, &seqs);
                }
                let c = Counter::new(pk).unwrap().threads(2).memory(1 << 20).temp_dir(&d);
                c.count_files_profiled_to(&[&input], &p, Some(&opts), &ProfileOptions { parts: 2, threads: 2 }).unwrap();
                let n = check(&p, &input, &format!("{tag} profiled at k {pk}"));
                assert_eq!(n > 0, min_count <= MAX_COUNT, "{tag} profiled at k {pk}");
            }
        }
        // a table written again to the same prefix: its own side file, or
        // none
        let p = d.join(format!("again{k}"));
        held.write_table(&p, &TableOptions::default()).unwrap();
        assert!(side(&p).exists(), "k {k}");
        let few = Counter::new(k).unwrap().threads(2).count_seqs(&reads).unwrap();
        assert!(few.overflow().is_empty());
        few.write_table(&p, &TableOptions::default()).unwrap();
        assert!(!side(&p).exists(), "k {k}: the old side file is left");
        assert_eq!(check(&p, &input, &format!("k {k} again")), 0);
        let half = Counter::new(k).unwrap().threads(2).count_seqs(fewer(&reads, k)).unwrap();
        half.write_table(&p, &TableOptions::default()).unwrap();
        let o = Table::open(&p).unwrap().overflow().unwrap().unwrap();
        assert_eq!((&o, o.len()), (half.overflow(), 3), "k {k}: fewer reads");
        assert_ne!(&o, held.overflow(), "k {k}: fewer reads");
    }
    // no temporary tables or side files are left in the temporary directory
    let left: Vec<String> = std::fs::read_dir(&d).unwrap().map(|e| e.unwrap().file_name().to_string_lossy().into_owned()).filter(|n| n.contains("mmkt-prof")).collect();
    assert!(left.is_empty(), "{left:?}");
    std::fs::remove_dir_all(&d).unwrap();
}

/// Half the reads, 35 of the poly-A records and the AC repeat: 3 k-mers
/// past the cap, the poly-A one fewer times.
fn fewer(reads: &[Vec<u8>], k: usize) -> Vec<Vec<u8>> {
    reads.iter().step_by(2).cloned().chain(repeats(k).into_iter().skip(5).take(65)).collect()
}

fn mmkt(d: &Path, args: &[&str]) {
    let o = Command::new(env!("CARGO_BIN_EXE_mmkt")).current_dir(d).args(args).env("MM_LOG", "quiet").output().unwrap();
    assert!(o.status.success(), "mmkt {args:?}: {}", String::from_utf8_lossy(&o.stderr));
}

#[test]
fn mmkt_count_writes_the_side_file() {
    let d = dir("cli");
    let s = &mut 11u64;
    let reads = genome_reads(s);
    let mut seqs = reads.clone();
    seqs.extend(repeats(21));
    write_fasta(&d.join("r.fa"), &seqs);
    write_fasta(&d.join("few.fa"), &reads);
    write_fasta(&d.join("half.fa"), &fewer(&reads, 21));
    mmkt(&d, &["count", "-k", "21", "-t", "-T", "2", "-o", "x", "r.fa"]);
    assert!(check(&d.join("x"), &d.join("r.fa"), "count") >= 15);
    // FastK's command line too
    mmkt(&d, &["compat", "count", "-k21", "-t", "-T2", "-Ny", "r.fa"]);
    assert!(check(&d.join("y"), &d.join("r.fa"), "compat count") >= 15);
    // the same prefix again, from fewer reads: no k-mer at the cap, no side
    // file; from half the reads, their own
    mmkt(&d, &["count", "-k", "21", "-t", "-T", "2", "-o", "x", "few.fa"]);
    assert!(!side(&d.join("x")).exists(), "the old side file is left");
    assert_eq!(check(&d.join("x"), &d.join("few.fa"), "count again"), 0);
    mmkt(&d, &["count", "-k", "21", "-t", "-T", "2", "-o", "x", "half.fa"]);
    assert_eq!(check(&d.join("x"), &d.join("half.fa"), "count half"), 3);
    std::fs::remove_dir_all(&d).unwrap();
}
