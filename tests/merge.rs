//! Merging tables (Fastmerge): a merge of the tables of separate runs must
//! equal the table and histogram of one run over all their data.

use mmkt::merge::{merge, MergeOptions};
use mmkt::{Counter, Counts, Histogram, Table, TableOptions};
use std::path::{Path, PathBuf};

fn dir(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join("merge").join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn dna(n: usize, seed: &mut u64) -> String {
    (0..n)
        .map(|_| {
            *seed ^= *seed << 13;
            *seed ^= *seed >> 7;
            *seed ^= *seed << 17;
            b"ACGT"[(*seed >> 32) as usize & 3] as char
        })
        .collect()
}

/// Four overlapping read sets. Shared sequences give shared k-mers; runs of
/// one base give k-mers whose merged count is exactly 32767 (30000 + 2767)
/// and one already clipped in a source (40000 + 100).
fn sets(k: usize) -> Vec<Vec<String>> {
    let mut seed = 0x9e37_79b9_7f4a_7c15u64 ^ k as u64;
    let shared: Vec<String> = (0..40).map(|_| dna(300, &mut seed)).collect();
    let run = |b: char, n: usize| b.to_string().repeat(n + k - 1);
    let mut out = Vec::new();
    for s in 0..4 {
        let mut v: Vec<String> = (0..60).map(|_| dna(200 + s * 37, &mut seed)).collect();
        v.extend(shared.iter().skip(s * 7).take(25).cloned());
        match s {
            0 => v.push(run('A', 30000)),
            1 => v.push(run('A', 2767)),
            2 => v.push(run('C', 40000)),
            _ => v.push(run('C', 100)),
        }
        out.push(v);
    }
    out
}

fn count(k: usize, seqs: &[String]) -> Counts {
    Counter::new(k).unwrap().threads(2).count_seqs(seqs.iter().map(|s| s.as_bytes())).unwrap()
}

/// Writes each set's table (`parts` parts, all counts) and histogram.
fn sources(d: &Path, k: usize, parts: usize) -> (Vec<PathBuf>, Counts) {
    let s = sets(k);
    let mut names = Vec::new();
    for (i, v) in s.iter().enumerate() {
        let c = count(k, v);
        let p = d.join(format!("s{i}"));
        c.write_table(&p, &TableOptions { parts, ..Default::default() }).unwrap();
        c.write_hist(&p).unwrap();
        names.push(p);
    }
    let all: Vec<String> = s.into_iter().flatten().collect();
    (names, count(k, &all))
}

fn open(paths: &[PathBuf]) -> Vec<Table> {
    paths.iter().map(|p| Table::open(p).unwrap()).collect()
}

fn check_table(t: &Table, all: &Counts) {
    assert_eq!(t.len(), all.len());
    assert!(t.iter().map(|(x, c)| (x.bits(), c)).eq(all.iter().map(|(x, c)| (x.bits(), c))), "merged table differs");
    for (x, c) in all.iter().step_by(7) {
        assert_eq!(t.get(x), Some(c));
    }
}

#[test]
fn merge_equals_counting_together() {
    for k in [12, 21, 32, 33, 40, 64] {
        let d = dir(&format!("k{k}"));
        let (src, all) = sources(&d, k, 3);
        let src = open(&src);
        for (threads, parts) in [(1, 1), (3, 1), (2, 3), (4, 2)] {
            let opts = MergeOptions { threads, parts_per_thread: parts, ..Default::default() };
            let out = d.join(format!("m{threads}_{parts}"));
            let m = merge(&out, &src, &opts).unwrap();
            assert!(m.overflow_exact);
            assert_eq!(m.kmers, all.len() as u64);
            assert_eq!(m.histogram.as_ref(), Some(all.histogram()), "k{k} T{threads} #{parts}");
            assert_eq!(&Histogram::open(&out).unwrap(), all.histogram());
            check_table(&Table::open(&out).unwrap(), &all);
            // two sources only, in both orders (Fastmerge mishandles 2-3)
            let two = [src[1].clone(), src[0].clone()];
            merge(d.join("two"), &two, &opts).unwrap();
            let a = count(k, &sets(k)[..2].iter().flatten().cloned().collect::<Vec<_>>());
            check_table(&Table::open(d.join("two")).unwrap(), &a);
        }
    }
}

#[test]
fn slices_cover_everything() {
    let d = dir("slices");
    let (src, all) = sources(&d, 21, 1);
    let src = open(&src);
    let mut got = Vec::new();
    let mut hist = vec![0i64; 32768];
    for n in 1..=3 {
        let opts = MergeOptions { threads: 2, slice: (n, 3), ..Default::default() };
        let m = merge(d.join(format!("s{n}of3")), &src, &opts).unwrap();
        got.extend(Table::open(d.join(format!("s{n}of3"))).unwrap().iter().map(|(x, c)| (x.bits(), c)));
        for (f, v) in m.histogram.unwrap().iter() {
            hist[f as usize] += v;
        }
    }
    assert!(got.into_iter().eq(all.iter().map(|(x, c)| (x.bits(), c))));
    assert!(all.histogram().iter().all(|(f, v)| hist[f as usize] == v));
}

/// FK-33: Fastmerge starts each table at the largest table's first index
/// prefix and drops k-mers below it that only smaller tables hold.
#[test]
fn kmers_below_the_largest_tables_first_prefix_are_kept() {
    let d = dir("fk33");
    let mut seed = 3u64;
    let a: Vec<String> = (0..200).map(|_| format!("CC{}", dna(10, &mut seed).replace(['G', 'T'], "A"))).collect();
    let b = vec!["A".repeat(16)];
    for (n, v) in [("a", &a), ("b", &b)] {
        count(12, v).write_table(d.join(n), &TableOptions::default()).unwrap();
    }
    let opts = MergeOptions { histogram: false, ..Default::default() };
    merge(d.join("m"), &open(&[d.join("a"), d.join("b")]), &opts).unwrap();
    let t = Table::open(d.join("m")).unwrap();
    assert_eq!(t.get("aaaaaaaaaaaa".parse().unwrap()), Some(5));
    assert_eq!(t.len(), Table::open(d.join("a")).unwrap().len() + 1);
}

#[test]
fn histograms_all_or_none() {
    let d = dir("hists");
    let (paths, all) = sources(&d, 21, 1);
    let src = open(&paths);
    std::fs::remove_file(paths[2].with_extension("hist")).unwrap();
    assert!(merge(d.join("m"), &src, &MergeOptions::default()).is_err());
    for s in &paths {
        let _ = std::fs::remove_file(s.with_extension("hist"));
    }
    let m = merge(d.join("m"), &src, &MergeOptions::default()).unwrap();
    assert!(!m.overflow_exact);
    // without the sources' clipped instances, only the 40000 is missing
    let mut want = all.histogram().clone();
    want.set_unique(false);
    let mut got = m.histogram.unwrap();
    got.set_unique(false);
    assert_eq!(want.get(32767) - got.get(32767), 40000);
    // the table alone needs no histograms
    let t = MergeOptions { histogram: false, ..Default::default() };
    merge(d.join("t"), &src, &t).unwrap();
    check_table(&Table::open(d.join("t")).unwrap(), &all);
}

#[test]
fn bad_merges_are_refused() {
    let d = dir("bad");
    count(21, &[dna(500, &mut 1u64)]).write_table(d.join("a"), &TableOptions::default()).unwrap();
    count(15, &[dna(500, &mut 2u64)]).write_table(d.join("b"), &TableOptions::default()).unwrap();
    let t = MergeOptions { histogram: false, ..Default::default() };
    assert!(merge(d.join("m"), &open(&[d.join("a"), d.join("b")]), &t).is_err()); // k differs
    assert!(merge(d.join("m"), &[], &t).is_err());
    assert!(Table::open(d.join("nope")).is_err());
    for o in [
        MergeOptions { table: false, histogram: false, ..Default::default() },
        MergeOptions { slice: (0, 2), ..t.clone() },
        MergeOptions { slice: (3, 2), ..t.clone() },
    ] {
        assert!(merge(d.join("m"), &open(&[d.join("a")]), &o).is_err());
    }
}
