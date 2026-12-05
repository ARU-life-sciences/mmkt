//! `windows` and `shared` against naive references: per-sequence profiles
//! (`KmerCounts::profile`) binned by hand, and k-mer sets in a HashMap.

use mmkt::shared::{shared, MatrixStat, SharedOptions};
use mmkt::windows::{windows_seqs, WindowOptions};
use mmkt::{Counter, KmerCounts, Table, TableOptions};
use std::collections::HashMap;
use std::path::{Path, PathBuf};

fn dir(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join("windows_shared").join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn rng(seed: &mut u64) -> u64 {
    *seed ^= *seed << 13;
    *seed ^= *seed >> 7;
    *seed ^= *seed << 17;
    *seed >> 16
}

/// Random bases, some lower case, with N runs and the odd IUPAC code.
fn dna(n: usize, seed: &mut u64) -> Vec<u8> {
    let mut v = Vec::with_capacity(n);
    while v.len() < n {
        let r = rng(seed);
        match r % 1000 {
            0 => v.extend(std::iter::repeat_n(b'N', (r >> 10) as usize % 40 + 1)),
            1 => v.push(b'R'),
            _ => v.push(if r & (1 << 20) != 0 { b"acgt" } else { b"ACGT" }[(r >> 12) as usize & 3]),
        }
    }
    v.truncate(n);
    v
}

/// A table of `seqs` at k (all counts).
fn table(d: &Path, name: &str, k: usize, seqs: &[Vec<u8>]) -> Table {
    let c = Counter::new(k).unwrap().threads(2).count_seqs(seqs.iter().map(|s| s.as_slice())).unwrap();
    let p = d.join(name);
    c.write_table(&p, &TableOptions { parts: 2, threads: 2, ..Default::default() }).unwrap();
    Table::open(&p).unwrap()
}

fn naive_windows(recs: &[(String, Vec<u8>)], tabs: &[&Table], o: &WindowOptions) -> String {
    let k = tabs[0].k();
    let mut s = String::from("#seq\tstart\tend\tkmers");
    for i in 0..tabs.len() {
        s += &format!("\tt{i}");
    }
    s.push('\n');
    let step = if o.step == 0 { o.window } else { o.step };
    let hi = if o.max_count == 0 { u16::MAX } else { o.max_count };
    for (name, seq) in recs {
        let npos = (seq.len() + 1).saturating_sub(k);
        let valid: Vec<bool> = (0..npos).map(|p| seq[p..p + k].iter().all(|b| b"ACGTacgt".contains(b))).collect();
        let profs: Vec<Vec<u16>> = tabs.iter().map(|t| t.profile(seq)).collect();
        let mut st = 0;
        while st < npos {
            let e = (st + o.window).min(npos);
            if e - st >= o.min_len.max(1) {
                s += &format!("{name}\t{st}\t{e}\t{}", valid[st..e].iter().filter(|&&v| v).count());
                for p in &profs {
                    let v: u64 = p[st..e]
                        .iter()
                        .filter(|&&c| c >= o.min_count.max(1) && c <= hi)
                        .map(|&c| if o.sum { c as u64 } else { 1 })
                        .sum();
                    s += &format!("\t{v}");
                }
                s.push('\n');
            }
            st += step;
        }
    }
    s
}

#[test]
fn windows_match_naive_profiles() {
    let d = dir("windows");
    let mut seed = 0x517c_c1b7_2722_0a95_u64;
    for k in [7, 13, 21, 32, 36, 40, 64] {
        // sequences sharing pieces so counts vary: a long one (profiled in
        // pieces at the smallest batch), short ones, one shorter than k
        let common = dna(5000, &mut seed);
        let mut recs: Vec<(String, Vec<u8>)> = Vec::new();
        let mut long = dna(150_000, &mut seed);
        long[40_000..45_000].copy_from_slice(&common);
        long[90_000..95_000].copy_from_slice(&common);
        recs.push(("long".into(), long));
        for i in 0..6 {
            let mut s = dna(3000 + i * 1777, &mut seed);
            s.extend_from_slice(&common[..2000]);
            recs.push((format!("s{i}"), s));
        }
        recs.insert(3, ("tiny".into(), b"ACGT".to_vec()));
        recs.push(("empty".into(), Vec::new()));
        let own: Vec<Vec<u8>> = recs.iter().map(|r| r.1.clone()).collect();
        let mut other: Vec<Vec<u8>> = (0..20).map(|_| dna(4000, &mut seed)).collect();
        other.push(common.clone());
        other.push(common.clone());
        other.push(recs[2].1[..2500].to_vec());
        let t0 = table(&d, &format!("own{k}"), k, &own);
        let t1 = table(&d, &format!("other{k}"), k, &other);
        let tabs = [&t0, &t1];
        let named = [t0.clone().with_name("t0"), t1.clone().with_name("t1")];
        for o in [
            WindowOptions { window: 1000, ..Default::default() },
            WindowOptions { window: 10_000, step: 2500, batch: 1 << 16, ..Default::default() },
            WindowOptions { window: 777, step: 1000, max_count: 2, batch: 1 << 16, ..Default::default() },
            WindowOptions { window: 5000, step: 5000, min_count: 2, sum: true, min_len: 3000, batch: 1 << 16, ..Default::default() },
            WindowOptions { window: 1, step: 1, max_count: 1, ..Default::default() },
            WindowOptions { window: 1 << 30, ..Default::default() },
        ] {
            let mut got = Vec::new();
            let st = windows_seqs(recs.iter().map(|(n, s)| (n.clone(), s)), &named, &o, &mut got).unwrap();
            let want = naive_windows(&recs, &tabs, &o);
            assert_eq!(String::from_utf8(got).unwrap(), want, "k{k} {o:?}");
            assert_eq!(st.sequences, recs.len() as u64);
            assert_eq!(st.windows as usize, want.lines().count() - 1);
        }
    }
}

#[test]
fn windows_refuse_bad_input() {
    let d = dir("windows_bad");
    let a = table(&d, "a", 13, &[b"ACGTACGTACGTACGTAAAC".to_vec()]);
    let b = table(&d, "b", 15, &[b"ACGTACGTACGTACGTAAAC".to_vec()]);
    let recs = [("x", b"ACGTACGTACGTACGTACGT".as_slice())];
    let o = WindowOptions::default();
    assert!(windows_seqs(recs, &[a.clone(), b], &o, &mut Vec::new()).is_err());
    assert!(windows_seqs(recs, &[], &o, &mut Vec::new()).is_err());
    assert!(windows_seqs(recs, &[a], &WindowOptions { window: 0, ..o }, &mut Vec::new()).is_err());
}

fn naive_sets(sets: &[Vec<Vec<u8>>], k: usize, lo: u16, hi: u16) -> Vec<HashMap<u128, u16>> {
    sets.iter()
        .map(|s| {
            let c = Counter::new(k).unwrap().count_seqs(s.iter().map(|x| x.as_slice())).unwrap();
            c.iter().filter(|&(_, n)| n >= lo && n <= hi).map(|(x, n)| (x.bits(), n)).collect()
        })
        .collect()
}

#[test]
fn shared_matches_naive_sets() {
    let d = dir("shared");
    let mut seed = 77u64;
    for (k, n) in [(9, 2), (15, 3), (21, 4), (25, 7), (31, 20), (40, 3), (64, 5)] {
        // everyone shares `core` (k-mers in all n tables: the pattern map
        // when n > 16), neighbours share a piece, one table is empty
        let core = dna(3000, &mut seed);
        let pieces: Vec<Vec<u8>> = (0..n).map(|_| dna(2000, &mut seed)).collect();
        let mut sets: Vec<Vec<Vec<u8>>> = (0..n)
            .map(|i| {
                let mut v = vec![core.clone(), dna(5000 + 300 * i, &mut seed), pieces[i].clone(), pieces[(i + 1) % n].clone()];
                if i % 3 == 0 {
                    v.push(core.clone()); // counts of 2+ for the cap
                }
                v
            })
            .collect();
        if n > 3 {
            sets[n - 1] = vec![b"ACG".to_vec()]; // no k-mers
        }
        let tabs: Vec<Table> = sets.iter().enumerate().map(|(i, s)| table(&d, &format!("k{k}_{i}"), k, s)).collect();
        let named: Vec<Table> = tabs.iter().enumerate().map(|(i, t)| t.clone().with_name(format!("t{i}"))).collect();
        for (lo, hi) in [(1u16, 0u16), (2, 0), (1, 1), (2, 3)] {
            let opts = SharedOptions { min_count: lo, max_count: hi, threads: 3 };
            let s = shared(&named, &opts).unwrap();
            let want = naive_sets(&sets, k, lo.max(1), if hi == 0 { u16::MAX } else { hi });
            let mut union: Vec<u128> = want.iter().flat_map(|m| m.keys().copied()).collect();
            union.sort_unstable();
            union.dedup();
            assert_eq!(s.union(), union.len() as u64, "k{k} n{n} {lo}-{hi}");
            for i in 0..n {
                assert_eq!(s.kmers(i), want[i].len() as u64);
                for j in 0..n {
                    let both = want[i].keys().filter(|x| want[j].contains_key(x)).count() as u64;
                    assert_eq!(s.shared(i, j), both, "k{k} n{n} {lo}-{hi} pair {i},{j}");
                }
            }
        }
        // the outputs
        let s = shared(&named, &SharedOptions::default()).unwrap();
        let mut pairs = Vec::new();
        s.write_pairs(&mut pairs).unwrap();
        let pairs = String::from_utf8(pairs).unwrap();
        assert_eq!(pairs.lines().count(), 1 + n * (n - 1) / 2);
        let f: Vec<&str> = pairs.lines().nth(1).unwrap().split('\t').collect();
        assert_eq!(f[..5], ["t0", "t1", &s.kmers(0).to_string(), &s.kmers(1).to_string(), &s.shared(0, 1).to_string()]);
        let j = s.shared(0, 1) as f64 / (s.kmers(0) + s.kmers(1) - s.shared(0, 1)) as f64;
        assert_eq!(f[5], format!("{j:.6}"));
        assert_eq!(f[6], format!("{:.6}", -(2.0 * j / (1.0 + j)).ln() / k as f64));
        for stat in [MatrixStat::Shared, MatrixStat::Jaccard, MatrixStat::Containment, MatrixStat::Mash] {
            let mut m = Vec::new();
            s.write_matrix(&mut m, stat).unwrap();
            let m = String::from_utf8(m).unwrap();
            assert_eq!(m.lines().count(), n + 1);
            assert!(m.lines().all(|l| l.split('\t').count() == n + 1));
        }
        assert_eq!(s.jaccard(0, 0), 1.0);
        if n > 3 {
            assert_eq!(s.mash_distance(0, n - 1), 1.0); // nothing shared with the empty table
        }
    }
}

#[test]
fn shared_refuses_mixed_k() {
    let d = dir("shared_bad");
    let a = table(&d, "a", 13, &[b"ACGTACGTACGTACGTAAAC".to_vec()]);
    let b = table(&d, "b", 15, &[b"ACGTACGTACGTACGTAAAC".to_vec()]);
    assert!(shared(&[a, b], &SharedOptions::default()).is_err());
    assert!(shared(&[], &SharedOptions::default()).is_err());
}
