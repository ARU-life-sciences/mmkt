//! K-mers of 33 to 64 bases, whose codes take more than 64 bits: counts,
//! tables and printed text against a model built from the k-mers' strings,
//! and the command lines, including FastK's default k of 40 on
//! `mmkt compat count`.

use mmkt::{print_table, Counter, Histogram, Kmer, Table, TableOptions, TableStyle};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

fn dir(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join("long_k").join(name);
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
            match *seed % 400 {
                0 => 'N',
                r => b"ACGT"[(r >> 2) as usize & 3] as char,
            }
        })
        .collect()
}

/// Sequences whose k-mers are seen 1 to 4 times: random pieces, some
/// copied (and some reverse-complemented) into later ones.
fn seqs(k: usize, seed: &mut u64) -> Vec<String> {
    let mut v: Vec<String> = (0..40).map(|i| dna(k - 1 + i * 37, seed)).collect();
    let copies: Vec<String> = v.iter().step_by(3).map(|s| s.chars().rev().map(comp).collect()).collect();
    v.extend(copies);
    v.extend(v[..10].to_vec());
    v.push("A".repeat(k + 3));
    v
}

fn comp(c: char) -> char {
    match c {
        'A' => 'T',
        'C' => 'G',
        'G' => 'C',
        'T' => 'A',
        x => x,
    }
}

/// Every canonical k-mer of `seqs` (lower case, the smaller of it and its
/// reverse complement) and its count.
fn naive(seqs: &[String], k: usize) -> BTreeMap<String, u16> {
    let mut m = BTreeMap::new();
    for s in seqs {
        for w in s.as_bytes().windows(k) {
            if w.iter().all(|b| b"ACGT".contains(b)) {
                let f = String::from_utf8(w.to_ascii_lowercase()).unwrap();
                let r: String = f.chars().rev().map(|c| comp(c.to_ascii_uppercase()).to_ascii_lowercase()).collect();
                *m.entry(f.min(r)).or_insert(0) += 1;
            }
        }
    }
    m
}

/// `n` with commas between thousands, as Tabex prints it.
fn comma(n: usize) -> String {
    let s = n.to_string();
    let mut out = String::new();
    for (i, c) in s.chars().enumerate() {
        if i > 0 && (s.len() - i) % 3 == 0 {
            out.push(',');
        }
        out.push(c);
    }
    out
}

fn text(t: &Table, range: std::ops::Range<usize>, min_count: u16, style: TableStyle) -> String {
    let mut out = Vec::new();
    print_table(&mut out, t, range, min_count, style).unwrap();
    String::from_utf8(out).unwrap()
}

#[test]
fn tables_and_text_of_long_kmers() {
    let d = dir("text");
    let mut seed = 0x2545_f491_4f6c_dd1d_u64;
    for k in [32usize, 33, 38, 39, 40, 48, 63, 64] {
        let s = seqs(k, &mut seed);
        let want = naive(&s, k);
        let counts = Counter::new(k).unwrap().threads(3).count_seqs(s.iter().map(|x| x.as_bytes())).unwrap();
        let listed: Vec<(String, u16)> = counts.iter().map(|(x, c)| (x.to_string(), c)).collect();
        assert!(listed.iter().cloned().eq(want.clone()), "k {k}: counts");
        assert_eq!(counts.histogram().distinct() as usize, want.len());
        let p = d.join(format!("k{k}"));
        counts.write_table(&p, &TableOptions { min_count: 1, parts: 2, threads: 3 }).unwrap();
        let t = Table::open(&p).unwrap();
        assert_eq!((t.k(), t.len()), (k, want.len()));
        // Tabex -A: every k-mer and its count
        let all: String = want.iter().map(|(x, c)| format!("{x}\t{c}\n")).collect();
        assert_eq!(text(&t, 0..t.len(), 1, TableStyle::Ascii), all, "k {k}: -A");
        // Tabex -t2 x 3-40: the report lines of entries 3 to 40 seen twice
        let mut report = format!("Opening {k}-mer table with {} entries\n", comma(want.len()));
        for (i, (x, c)) in want.iter().enumerate().take(41).skip(3) {
            if *c >= 2 {
                report += &format!(" {i:9}: {x} = {c:5}\n");
            }
        }
        assert_eq!(text(&t, 3..41, 2, TableStyle::Report), report, "k {k}: report");
        assert_eq!(text(&t, 0..t.len(), 1, TableStyle::Check), "\nTable is OK\n");
        // addresses by prefix: none (the whole table), one base, two, and a
        // whole k-mer
        let some = want.keys().nth(want.len() / 2).unwrap().clone();
        for prefix in ["", &some[..1], &some[..2], &some[..]] {
            let r = t.prefix_range(prefix).unwrap();
            let n = want.keys().filter(|x| x.starts_with(prefix)).count();
            let first = want.keys().position(|x| x.starts_with(prefix)).unwrap();
            assert_eq!(r, first..first + n, "k {k}: prefix {prefix}");
        }
        // lookups, of k-mers in either orientation and of absent ones
        for (x, &c) in want.iter().step_by(5) {
            let km: Kmer = x.parse().unwrap();
            assert_eq!(km.to_string(), *x);
            assert_eq!((t.get(km), counts.get(km)), (Some(c), Some(c)), "k {k}: {x}");
            let rc: String = x.chars().rev().map(|b| comp(b.to_ascii_uppercase())).collect();
            let rk: Kmer = rc.parse().unwrap();
            assert_eq!(rk.canonical(), km);
            assert_eq!(t.get(rk), Some(c), "k {k}: {rc}");
            let mut other = x.clone().into_bytes();
            other[k - 1] = if other[k - 1] == b'a' { b'c' } else { b'a' };
            let other = String::from_utf8(other).unwrap();
            let ok: Kmer = other.parse().unwrap();
            let canon = ok.canonical().to_string();
            assert_eq!(t.get(ok), want.get(&canon).copied(), "k {k}: {other}");
        }
        assert!(t.iter().map(|(x, c)| (x.to_string(), c)).eq(want.clone()), "k {k}: table iter");
    }
    std::fs::remove_dir_all(&d).unwrap();
}

fn mmkt(d: &Path, args: &[&str]) -> (bool, String, String) {
    let o = Command::new(env!("CARGO_BIN_EXE_mmkt")).args(args).current_dir(d).stdin(Stdio::null()).output().unwrap();
    (o.status.success(), String::from_utf8_lossy(&o.stdout).into(), String::from_utf8_lossy(&o.stderr).into())
}

#[test]
fn command_lines_at_long_k() {
    let d = dir("cli");
    let mut seed = 99u64;
    let s = seqs(40, &mut seed);
    let fa: String = s.iter().enumerate().map(|(i, x)| format!(">r{i}\n{x}\n")).collect();
    std::fs::write(d.join("x.fa"), fa).unwrap();
    let want = naive(&s, 40);
    let all: String = want.iter().map(|(x, c)| format!("{x}\t{c}\n")).collect();
    // FastK's default k (40), and mmkt's own command at -k 40
    assert!(mmkt(&d, &["compat", "count", "-t", "-T1", "-Nfk", "x.fa"]).0);
    assert!(mmkt(&d, &["count", "-k", "40", "-t", "-T", "1", "-o", "nat", "x.fa"]).0);
    for name in ["fk", "nat"] {
        let t = Table::open(d.join(name)).unwrap();
        assert_eq!(t.k(), 40, "{name}");
        let (ok, out, err) = mmkt(&d, &["table", "-A", name]);
        assert!(ok && out == all, "{name}: {err}");
        let (ok, out, _) = mmkt(&d, &["compat", "table", "-A", name]);
        assert!(ok && out == all, "{name}: Tabex -A");
    }
    for f in ["fk.hist", "fk.ktab", ".fk.ktab.1"] {
        let g = f.replace("fk", "nat");
        assert!(std::fs::read(d.join(f)).unwrap() == std::fs::read(d.join(&g)).unwrap(), "{f} and {g} differ");
    }
    assert_eq!(Histogram::open(d.join("fk")).unwrap().distinct() as usize, want.len());
    // a whole k-mer and a prefix as addresses
    let x = want.keys().nth(7).unwrap();
    let (ok, out, _) = mmkt(&d, &["table", "-A", "fk", x]);
    assert!(ok && out == format!("{x}\t{}\n", want[x]), "{out}");
    let p = &x[..3];
    let (ok, out, _) = mmkt(&d, &["table", "-A", "fk", p]);
    let by_prefix: String = want.iter().filter(|(y, _)| y.starts_with(p)).map(|(y, c)| format!("{y}\t{c}\n")).collect();
    assert!(ok && out == by_prefix, "{out}");
    // the limits
    assert!(mmkt(&d, &["count", "-k", "64", "-o", "k64", "x.fa"]).0);
    assert_eq!(Histogram::open(d.join("k64")).unwrap().distinct() as usize, naive(&s, 64).len());
    let (ok, _, err) = mmkt(&d, &["count", "-k", "65", "x.fa"]);
    assert!(!ok && err.contains("k must be 5 to 64 (65)"), "{err}");
    std::fs::remove_dir_all(&d).unwrap();
}
