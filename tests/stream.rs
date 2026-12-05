//! Counting files as they are read, in batches smaller than the input
//! (`Counter::count_files` with little memory), gives the same histogram
//! and table, byte for byte, as counting the whole set in memory.

use mmkt::{Counter, KmerCounts, Sequences, TableOptions};
use std::path::{Path, PathBuf};

fn dir(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join("stream").join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn next(s: &mut u64) -> u64 {
    *s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    *s >> 33
}

/// A genome of `n` bases with repeats (copies of earlier stretches), as
/// FASTA: a few long records wrapped at 60, and short ones.
fn genome(s: &mut u64, n: usize) -> Vec<u8> {
    let mut g: Vec<u8> = Vec::with_capacity(n);
    while g.len() < n {
        if g.len() > 10_000 && next(s) % 4 == 0 {
            let at = next(s) as usize % (g.len() - 5000);
            let len = 100 + next(s) as usize % 4000;
            let copy = g[at..at + len.min(g.len() - at)].to_vec();
            g.extend(copy);
        } else {
            g.extend((0..2000).map(|_| match next(s) % 200 {
                0 => b'N',
                1..=9 => b'a',
                r => b"ACGT"[r as usize % 4],
            }));
        }
    }
    let mut t = Vec::new();
    let mut at = 0;
    let mut i = 0;
    while at < g.len() {
        let len = if i % 3 == 0 { 300_000 + next(s) as usize % 500_000 } else { 1 + next(s) as usize % 5000 };
        let e = (at + len).min(g.len());
        t.extend_from_slice(format!(">c{i}\n").as_bytes());
        for line in g[at..e].chunks(60) {
            t.extend_from_slice(line);
            t.push(b'\n');
        }
        at = e;
        i += 1;
    }
    t
}

/// Reads of `genome`'s bases at about `cover` fold, as FASTQ.
fn reads(s: &mut u64, genome: &[u8], cover: usize) -> Vec<u8> {
    let bases: Vec<u8> = genome.split(|&b| b == b'\n').filter(|l| !l.starts_with(b">")).flatten().copied().collect();
    let mut t = Vec::new();
    let mut total = 0;
    let mut i = 0;
    while total < bases.len() * cover {
        let len = 500 + next(s) as usize % 3000;
        let at = next(s) as usize % (bases.len() - len);
        let mut r = bases[at..at + len].to_vec();
        for b in r.iter_mut() {
            if next(s) % 300 == 0 {
                *b = b"ACGT"[next(s) as usize % 4]; // an error
            }
        }
        t.extend_from_slice(format!("@r{i}\n").as_bytes());
        t.extend_from_slice(&r);
        t.extend_from_slice(b"\n+\n");
        t.extend(std::iter::repeat_n(b'I', len));
        t.push(b'\n');
        total += len;
        i += 1;
    }
    t
}

/// The .hist, stub and part files of a table, as bytes.
fn outputs(counts: &mmkt::Counts, prefix: &Path) -> Vec<(String, Vec<u8>)> {
    counts.write_hist(prefix).unwrap();
    counts.write_table(prefix, &TableOptions { min_count: 1, parts: 3, threads: 2 }).unwrap();
    let mut files: Vec<PathBuf> = std::fs::read_dir(prefix.parent().unwrap())
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|p| p.file_name().unwrap().to_string_lossy().contains(prefix.file_name().unwrap().to_str().unwrap()))
        .collect();
    files.sort();
    files.into_iter().map(|p| (p.file_name().unwrap().to_string_lossy().replace(prefix.file_name().unwrap().to_str().unwrap(), "X"), std::fs::read(&p).unwrap())).collect()
}

#[test]
fn streamed_counts_equal_in_memory_counts() {
    let d = dir("files");
    let s = &mut 41u64;
    let g = genome(s, 3_000_000);
    std::fs::write(d.join("g.fa"), &g).unwrap();
    std::fs::write(d.join("r.fq"), reads(s, &g[..400_000], 6)).unwrap();
    std::fs::write(d.join("small.fa"), b">a\nACGTACGTACGTTTGACCAGGT\n>b\nTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT\n").unwrap();
    let sets: [(&str, Vec<PathBuf>); 3] = [
        ("genome", vec![d.join("g.fa")]),
        ("reads", vec![d.join("r.fq")]),
        ("three files", vec![d.join("small.fa"), d.join("r.fq"), d.join("g.fa")]),
    ];
    for (what, paths) in &sets {
        for k in [17usize, 31, 36, 64] {
            for threads in [1usize, 3] {
                let tag = format!("{what}, k {k}, {threads} threads");
                let seqs = Sequences::read_files(paths, threads).unwrap();
                let whole = Counter::new(k).unwrap().threads(threads).memory(1 << 30).count_owned(seqs).unwrap();
                let want = outputs(&whole, &d.join(format!("w{k}_{threads}")));
                // 1 MB: batches of 128K-256K bases, so the input is cut many times
                let streamed = Counter::new(k).unwrap().threads(threads).memory(1 << 20).count_files(paths).unwrap();
                let got = outputs(&streamed, &d.join(format!("s{k}_{threads}")));
                assert_eq!(got.len(), want.len(), "{tag}: files");
                for ((gn, gb), (wn, wb)) in got.iter().zip(&want) {
                    assert_eq!(gn, wn, "{tag}");
                    assert!(gb == wb, "{tag}: {gn} differs");
                }
                for x in whole.iter().step_by(97).take(2000) {
                    assert_eq!(streamed.count_bits(x.0.bits()), x.1, "{tag}: lookup");
                }
            }
        }
    }
    std::fs::remove_dir_all(&d).unwrap();
}

/// `text` (FASTA or FASTQ) with every base of its sequence lines repeated
/// 1 to 6 times, in either case now and then: homopolymer runs, which cross
/// line ends and batch cuts. FASTQ quality lines are stretched to match.
fn with_runs(s: &mut u64, text: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(text.len() * 3);
    let mut lens = Vec::new(); // a FASTQ read's stretched length, for its quality line
    for (i, line) in text.split(|&b| b == b'\n').enumerate() {
        let fastq = text.first() == Some(&b'@');
        if line.is_empty() && i > 0 {
            continue;
        }
        let kind = if fastq { i % 4 } else if line.starts_with(b">") { 0 } else { 1 };
        match kind {
            1 => {
                let at = out.len();
                for &b in line {
                    let n = 1 + next(s) as usize % 6;
                    for _ in 0..n {
                        out.push(if next(s).is_multiple_of(50) { b.to_ascii_lowercase() } else { b });
                    }
                }
                lens.push(out.len() - at);
            }
            3 => out.extend(std::iter::repeat_n(b'I', lens.pop().unwrap())),
            _ => out.extend_from_slice(line),
        }
        out.push(b'\n');
    }
    out
}

#[test]
fn streamed_hoco_and_skip_equal_in_memory() {
    // -c and -bc change each sequence before the reader cuts it into
    // batches: counting in small batches gives the counts of the whole set
    // changed, byte for byte
    let d = dir("hoco");
    let s = &mut 43u64;
    let plain = genome(s, 1_000_000);
    std::fs::write(d.join("g.fa"), with_runs(s, &plain)).unwrap();
    let small = genome(s, 200_000);
    let plain = reads(s, &small, 4);
    std::fs::write(d.join("r.fq"), with_runs(s, &plain)).unwrap();
    let paths = [d.join("g.fa"), d.join("r.fq")];
    for (hoco, skip, k) in [(true, 0, 21), (false, 16, 21), (true, 7, 21), (true, 7, 40)] {
        for threads in [1usize, 3] {
            let tag = format!("hoco {hoco}, skip {skip}, k {k}, {threads} threads");
            // the reference: read plain, then changed in memory
            let mut seqs = Sequences::read_files(&paths, threads).unwrap();
            if hoco {
                seqs.hoco();
            }
            seqs.skip(skip);
            let opts = mmkt::ReadOptions { threads, hoco, skip, ..Default::default() };
            let read = Sequences::read_files_with(&paths, &opts).unwrap();
            assert!(read.iter().eq(seqs.iter()), "{tag}: sequences read");
            let whole = Counter::new(k).unwrap().threads(threads).memory(1 << 30).count_owned(seqs).unwrap();
            let want = outputs(&whole, &d.join(format!("w{threads}")));
            let streamed = Counter::new(k).unwrap().threads(threads).hoco(hoco).skip(skip).memory(1 << 20).count_files(&paths).unwrap();
            let got = outputs(&streamed, &d.join(format!("s{threads}")));
            assert_eq!(got.len(), want.len(), "{tag}: files");
            for ((gn, gb), (wn, wb)) in got.iter().zip(&want) {
                assert_eq!(gn, wn, "{tag}");
                assert!(gb == wb, "{tag}: {gn} differs");
            }
        }
    }
    std::fs::remove_dir_all(&d).unwrap();
}

/// Every file in `dir`, by name, as bytes.
fn all_files(dir: &Path) -> Vec<(String, Vec<u8>)> {
    let mut files: Vec<(String, Vec<u8>)> =
        std::fs::read_dir(dir).unwrap().map(|e| e.unwrap().path()).map(|p| (p.file_name().unwrap().to_string_lossy().into_owned(), std::fs::read(&p).unwrap())).collect();
    files.sort();
    files
}

#[test]
fn profiled_against_the_table_equal_profiled_in_memory() {
    // count -p with the counts written as a table as they are merged and
    // the input profiled against it (a temporary table of every k-mer if
    // none is asked for, or with a cutoff) gives the files of counting and
    // profiling in memory, byte for byte, and leaves no temporary files
    let d = dir("profiled");
    let s = &mut 47u64;
    let g = genome(s, 300_000);
    std::fs::write(d.join("r.fq"), reads(s, &g, 8)).unwrap();
    std::fs::write(d.join("small.fa"), b">a\nACGTACGTACGTTTGACCAGGT\n>b\nTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTTT\n").unwrap();
    let paths = [d.join("small.fa"), d.join("r.fq")];
    let opts = mmkt::ProfileOptions { parts: 3, threads: 3 };
    let tmp = d.join("tmp");
    std::fs::create_dir_all(&tmp).unwrap();
    for k in [17usize, 31, 40] {
        for table in [None, Some((1u16, 2usize)), Some((3, 3))] {
            let tag = format!("k {k}, table {table:?}");
            let t = table.map(|(min_count, parts)| TableOptions { min_count, parts, threads: 3 });
            let (a, b) = (d.join("mem"), d.join("disk"));
            for x in [&a, &b] {
                let _ = std::fs::remove_dir_all(x);
                std::fs::create_dir_all(x).unwrap();
            }
            let counts = Counter::new(k).unwrap().threads(3).memory(1 << 30).count_files_profiled(&paths, a.join("o"), &opts).unwrap();
            counts.write_hist(a.join("o")).unwrap();
            if let Some(t) = &t {
                counts.write_table(a.join("o"), t).unwrap();
            }
            // 1 MB: batches of 128K-256K bases, so the counts end on disk
            let h = Counter::new(k).unwrap().threads(3).memory(1 << 20).temp_dir(&tmp).count_files_profiled_to(&paths, b.join("o"), t.as_ref(), &opts).unwrap();
            assert_eq!(&h, counts.histogram(), "{tag}");
            let (want, got) = (all_files(&a), all_files(&b));
            assert_eq!(got.iter().map(|f| &f.0).collect::<Vec<_>>(), want.iter().map(|f| &f.0).collect::<Vec<_>>(), "{tag}: files");
            for ((name, gb), (_, wb)) in got.iter().zip(&want) {
                assert!(gb == wb, "{tag}: {name} differs");
            }
            assert_eq!(std::fs::read_dir(&tmp).unwrap().count(), 0, "{tag}: temporary files left");
        }
    }
    std::fs::remove_dir_all(&d).unwrap();
}
