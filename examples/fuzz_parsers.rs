//! Parser robustness fuzzing for mmkt's readers: corrupted and truncated
//! `.hist`, `.ktab` stubs and parts, `.prof`/`.pidx`, garbage sequence
//! files, and random Logex expressions. Nothing may panic, hang or crash;
//! errors are fine.
//!
//! Build with the `fuzz` profile (release speed, panics unwind so they can
//! be caught and counted, overflow checks and debug assertions on):
//!
//! ```text
//! cargo build --profile fuzz --example fuzz_parsers
//! target/fuzz/examples/fuzz_parsers --seed 1 --iters 200000 --dir WORK [--repro DIR] [--only hist,ktab,prof,seq,logex,api]
//! ```
//!
//! WORK is a scratch directory (node-local /tmp in LSF jobs); each case's
//! files are written there and overwritten by the next. The first few
//! cases of each distinct panic site are copied to `--repro` (default
//! `repro/parsers`) with a `case.txt` describing them, and a line per
//! failure goes to `<repro>/parsers_s<seed>.log`. A watchdog reports a case
//! that runs for more than `--hang-secs` (default 30) and exits 3.
//! Exit status: 0 clean, 1 if anything panicked.

use std::collections::HashMap;
use std::fmt::Write as _;
use std::io::{self, Write};
use std::panic::{self, AssertUnwindSafe};
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

use mmkt::combine::{combine, Assignment, Expr, CombineOptions};
use mmkt::{print_hist, print_profiles, print_table, Counter, HistStyle, HistOptions, Histogram, Kmer, KmerCounts, ProfStyle, ProfileOptions, Profiles, Sequences, Table, TableOptions, TableStyle};

// ------------------------------------------------------------------ rng

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: u64) -> u64 {
        if n == 0 { 0 } else { self.next() % n }
    }
    fn range(&mut self, a: u64, b: u64) -> u64 {
        a + self.below(b - a + 1)
    }
    fn chance(&mut self, p: f64) -> bool {
        (self.next() >> 11) as f64 / (1u64 << 53) as f64 <= p
    }
    fn pick<'a, T>(&mut self, xs: &'a [T]) -> &'a T {
        &xs[self.below(xs.len() as u64) as usize]
    }
}

const INTERESTING: [i64; 22] = [
    0, 1, -1, 2, 3, 4, 5, 7, 8, 16, 31, 32, 33, 64, 255, 256, 32767, 32768, 65535, 1 << 24, i32::MAX as i64, i32::MIN as i64,
];

fn random_dna(r: &mut Rng, n: usize) -> Vec<u8> {
    (0..n).map(|_| *r.pick(b"acgtACGTacgtNn")).collect()
}

// ------------------------------------------------------------------ base files

/// A named set of files (name relative to the case dir, bytes).
#[derive(Clone)]
struct FileSet {
    files: Vec<(String, Vec<u8>)>,
}

struct Bases {
    hists: Vec<FileSet>,
    tables: Vec<FileSet>,
    profs: Vec<FileSet>,
    seqs: Vec<FileSet>,
    /// k of each table set (for logex over two tables of one k)
    table_k: Vec<usize>,
}

fn read_set(dir: &Path, names: &[String]) -> FileSet {
    FileSet { files: names.iter().map(|n| (n.clone(), std::fs::read(dir.join(n)).unwrap())).collect() }
}

fn make_bases(dir: &Path, r: &mut Rng) -> Bases {
    let mut b = Bases { hists: vec![], tables: vec![], profs: vec![], seqs: vec![], table_k: vec![] };
    let gdir = dir.join("gdir");
    let _ = std::fs::remove_dir_all(&gdir);
    std::fs::create_dir_all(&gdir).unwrap();
    for (j, &k) in [5usize, 9, 12, 16, 21, 31, 32, 33, 39, 40, 64].iter().enumerate() {
        let mut seqs = Sequences::new();
        let shared = random_dna(r, 400);
        for _ in 0..r.range(3, 40) {
            let n = r.range(0, 300) as usize;
            let mut s = random_dna(r, n);
            if r.chance(0.5) {
                s.extend_from_slice(&shared[..r.range(0, 400) as usize]);
            }
            seqs.push(&s);
        }
        let counts = Counter::new(k).unwrap().threads(2).count(&seqs).unwrap();
        let p = gdir.join(format!("b{j}"));
        counts.write_hist(&p).unwrap();
        let hn = format!("b{j}.hist");
        b.hists.push(read_set(&gdir, std::slice::from_ref(&hn)));
        // a narrower histogram too (Logex-style ranges)
        let h = Histogram::open(gdir.join(&hn)).unwrap();
        if let Ok(h2) = h.with_range(r.range(1, 5) as u32..=r.range(6, 200) as u32) {
            h2.write(gdir.join(format!("n{j}.hist"))).unwrap();
            b.hists.push(read_set(&gdir, &[format!("n{j}.hist")]));
        }
        for parts in [1usize, 3] {
            let t = gdir.join(format!("t{j}_{parts}"));
            counts.write_table(&t, &TableOptions { min_count: 1 + (parts == 3) as u16, parts, threads: 2 }).unwrap();
            let mut names = vec![format!("t{j}_{parts}.ktab")];
            names.extend((1..=parts).map(|p| format!(".t{j}_{parts}.ktab.{p}")));
            b.tables.push(read_set(&gdir, &names));
            b.table_k.push(k);
            let pr = gdir.join(format!("p{j}_{parts}"));
            counts.write_profiles(&seqs, &pr, &ProfileOptions { parts, threads: 2 }).unwrap();
            let mut names = vec![format!("p{j}_{parts}.prof")];
            let nparts = i32::from_le_bytes(std::fs::read(gdir.join(&names[0])).unwrap()[4..8].try_into().unwrap()) as usize;
            for p in 1..=nparts {
                names.push(format!(".p{j}_{parts}.pidx.{p}"));
                names.push(format!(".p{j}_{parts}.prof.{p}"));
            }
            b.profs.push(read_set(&gdir, &names));
        }
        // sequence files: FASTA and FASTQ, plain and gz
        let mut fa = Vec::new();
        let mut fq = Vec::new();
        for (i, s) in seqs.iter().enumerate() {
            writeln!(fa, ">r{i} desc").unwrap();
            for c in s.chunks(60) {
                fa.extend_from_slice(c);
                fa.push(b'\n');
            }
            writeln!(fq, "@r{i}").unwrap();
            fq.extend_from_slice(s);
            fq.extend_from_slice(b"\n+\n");
            fq.extend(std::iter::repeat_n(b'I', s.len()));
            fq.push(b'\n');
        }
        let gz = gzip(&fa);
        b.seqs.push(FileSet { files: vec![("s.fa".into(), fa)] });
        b.seqs.push(FileSet { files: vec![("s.fq".into(), fq)] });
        b.seqs.push(FileSet { files: vec![("s.fa.gz".into(), gz)] });
    }
    let _ = std::fs::remove_dir_all(&gdir);
    b
}

/// gzip via the system gzip (no compression crate in the dependency tree).
fn gzip(data: &[u8]) -> Vec<u8> {
    let mut c = std::process::Command::new("gzip")
        .arg("-c")
        .stdin(std::process::Stdio::piped())
        .stdout(std::process::Stdio::piped())
        .spawn()
        .expect("gzip");
    let mut stdin = c.stdin.take().unwrap();
    let d = data.to_vec();
    let t = std::thread::spawn(move || stdin.write_all(&d));
    let out = c.wait_with_output().unwrap();
    t.join().unwrap().unwrap();
    out.stdout
}

// ------------------------------------------------------------------ mutation

fn mutate_bytes(r: &mut Rng, d: &mut Vec<u8>, log: &mut String) {
    match r.below(9) {
        0 => {
            let n = r.range(1, 8);
            for _ in 0..n {
                if d.is_empty() {
                    break;
                }
                let i = r.below(d.len() as u64) as usize;
                let bit = r.below(8);
                d[i] ^= 1 << bit;
                let _ = write!(log, " flip@{i}.{bit}");
            }
        }
        1 | 2 => {
            // an aligned header-ish field (first 64 bytes, or anywhere)
            if d.len() < 4 {
                return;
            }
            let w = if r.chance(0.5) { 4 } else { 8 };
            let lim = if r.chance(0.7) { d.len().min(64) } else { d.len() };
            if lim < w {
                return;
            }
            let i = (r.below((lim - w + 1) as u64) as usize) & !3;
            let mut v = *r.pick(&INTERESTING);
            if r.chance(0.3) {
                let old = if w == 4 { i32::from_le_bytes(d[i..i + 4].try_into().unwrap()) as i64 } else { i64::from_le_bytes(d[i..i + 8].try_into().unwrap()) };
                v = old.wrapping_add(*r.pick(&[-1i64, 1, -2, 2, 1 << 32, -(1 << 32), 1 << 61]));
            }
            if w == 4 {
                d[i..i + 4].copy_from_slice(&(v as i32).to_le_bytes());
            } else {
                d[i..i + 8].copy_from_slice(&v.to_le_bytes());
            }
            let _ = write!(log, " set{w}@{i}={v}");
        }
        3 => {
            let n = if r.chance(0.3) { r.below(17) } else { r.below(d.len() as u64 + 1) } as usize;
            d.truncate(n.min(d.len()));
            let _ = write!(log, " truncate={n}");
        }
        4 => {
            let n = *r.pick(&[1usize, 2, 7, 8, 100, 4096]);
            let zero = r.chance(0.5);
            for _ in 0..n {
                d.push(if zero { 0 } else { r.next() as u8 });
            }
            let _ = write!(log, " extend+{n}{}", if zero { "z" } else { "r" });
        }
        5 => {
            if d.is_empty() {
                return;
            }
            let a = r.below(d.len() as u64) as usize;
            let b = (a + r.range(1, 64) as usize).min(d.len());
            let v = *r.pick(&[0u8, 0xff, 0x7f, 0x80, b'\n', b'>', b'@', b'+', b'N', b' ']);
            for x in &mut d[a..b] {
                *x = v;
            }
            let _ = write!(log, " fill@{a}..{b}={v}");
        }
        6 => {
            if d.len() < 2 {
                return;
            }
            let a = r.below(d.len() as u64) as usize;
            let b = (a + r.range(1, 256) as usize).min(d.len());
            let chunk = d[a..b].to_vec();
            let at = r.below(d.len() as u64) as usize;
            d.splice(at..at, chunk);
            let _ = write!(log, " dup{a}..{b}@{at}");
        }
        7 => {
            if d.len() < 2 {
                return;
            }
            let a = r.below(d.len() as u64) as usize;
            let b = (a + r.range(1, 256) as usize).min(d.len());
            d.drain(a..b);
            let _ = write!(log, " cut{a}..{b}");
        }
        _ => {
            let n = r.range(0, 64) as usize;
            let at = r.below(d.len() as u64 + 1) as usize;
            let junk: Vec<u8> = (0..n).map(|_| r.next() as u8).collect();
            d.splice(at..at, junk);
            let _ = write!(log, " insert{n}@{at}");
        }
    }
}

fn mutate_set(r: &mut Rng, set: &mut FileSet, log: &mut String) {
    let rounds = r.range(1, 3);
    for _ in 0..rounds {
        let n = set.files.len();
        let i = r.below(n as u64) as usize;
        match r.below(20) {
            0 if n > 1 => {
                let _ = write!(log, " rm:{}", set.files[i].0);
                set.files.remove(i);
            }
            1 if n > 1 => {
                let j = r.below(n as u64) as usize;
                let _ = write!(log, " swap:{}<->{}", set.files[i].0, set.files[j].0);
                let tmp = set.files[i].1.clone();
                set.files[i].1 = set.files[j].1.clone();
                set.files[j].1 = tmp;
            }
            _ => {
                let _ = write!(log, " {}:", set.files[i].0);
                mutate_bytes(r, &mut set.files[i].1, log);
            }
        }
    }
}

fn write_set(dir: &Path, set: &FileSet) {
    for e in std::fs::read_dir(dir).unwrap().flatten() {
        let _ = std::fs::remove_file(e.path());
    }
    for (n, d) in &set.files {
        std::fs::write(dir.join(n), d).unwrap();
    }
}

// ------------------------------------------------------------------ exercising

fn sink() -> io::Sink {
    io::sink()
}

fn random_range(r: &mut Rng) -> (u32, u32) {
    let v = |r: &mut Rng| {
        let x = r.range(0, 300) as u32;
        *r.pick(&[0u32, 1, 2, 3, 10, 99, 100, 101, 32766, 32767, 32768, 40000, u32::MAX, x])
    };
    (v(r), v(r))
}

fn exercise_hist(r: &mut Rng, path: &Path) {
    let Ok(mut h) = Histogram::open(path) else { return };
    let _ = (h.k(), h.distinct(), h.instances(), h.low(), h.high(), h.iter().count());
    for _ in 0..3 {
        let opts = HistOptions {
            range: if r.chance(0.3) { None } else { Some(random_range(r)).map(|(a, b)| a..=b) },
            instances: r.chance(0.5),
            style: *r.pick(&[HistStyle::Report, HistStyle::Ascii, HistStyle::GeneScope]),
        };
        let _ = print_hist(&mut sink(), &h, &opts);
        let (a, b) = random_range(r);
        if let Ok(h2) = h.with_range(a..=b) {
            let _ = print_hist(&mut sink(), &h2, &opts);
        }
        h.set_unique(r.chance(0.5));
    }
}

/// A Tabex-like address word: an index, a DNA prefix or junk (for
/// `Table::prefix_range`).
fn random_address(r: &mut Rng, k: usize, len: u64) -> String {
    let one = |r: &mut Rng| -> String {
        match r.below(6) {
            0 => r.below(len.max(1) + 2).to_string(),
            1 => format!("{}", *r.pick(&INTERESTING)),
            2 => {
                let n = r.range(0, k as u64 + 2) as usize;
                String::from_utf8(random_dna(r, n).into_iter().filter(|c| *c != b'N' && *c != b'n').collect()).unwrap()
            }
            3 => r.pick(&["", "-", "x", " 5", "+3", "--1", "99999999999999999999", "\u{e9}", "t\0"]).to_string(),
            4 => "t".repeat(r.range(1, k as u64) as usize),
            _ => (len.saturating_sub(r.below(3))).to_string(),
        }
    };
    if r.chance(0.5) { one(r) } else { format!("{}-{}", one(r), one(r)) }
}

fn exercise_table(r: &mut Rng, prefix: &Path, dir: &Path) {
    let Ok(t) = Table::open(prefix) else { return };
    let (k, n) = (t.k(), t.len() as u64);
    let _ = (t.min_count(), t.is_empty(), t.name());
    // walk: all (small) or a bounded random range
    let _ = t.iter().take(5000).count();
    if n > 0 {
        let a = r.below(n) as usize;
        let _ = t.range(a..a + r.range(0, 2000) as usize).count();
        for _ in 0..20 {
            let _ = t.entry(r.below(n + 2) as usize);
        }
    }
    let mask = if k >= 64 { u128::MAX } else { (1u128 << (2 * k)) - 1 };
    for _ in 0..50 {
        let x = (((r.next() as u128) << 64) | r.next() as u128) & mask;
        let _ = t.count_bits(x);
        let _ = t.lower_bound(Kmer::from_bits(x, k));
        let _ = t.get(Kmer::from_bits(x, k));
    }
    for _ in 0..4 {
        let range = match r.below(3) {
            0 => 0..t.len(),
            1 => r.below(n + 3) as usize..r.below(n + 3) as usize,
            _ => t.prefix_range(&random_address(r, k, n)).unwrap_or(0..0),
        };
        let style = *r.pick(&[TableStyle::Report, TableStyle::Ascii, TableStyle::Check]);
        let cut = *r.pick(&[0u16, 1, 2, 3, 100, 32767, 40000]);
        let _ = print_table(&mut sink(), &t, range, cut, style);
    }
    // profiles and Logex against the (possibly corrupted) table
    if r.chance(0.3) {
        let mut s = Sequences::new();
        for _ in 0..r.range(1, 5) {
            let n = r.range(0, 200) as usize;
            s.push(&random_dna(r, n));
        }
        let _ = t.write_profiles(&s, dir.join("rp"), &ProfileOptions { parts: r.range(1, 3) as usize, threads: 2 });
    }
    if r.chance(0.3) {
        let tables = [t];
        let exprs = ["o=A", "o=A[2-]", "o=#A", "o=A{50-}", "o=#A[2-]", "o=A[1-3]"];
        let a = Assignment::parse(*r.pick(&exprs), 1).unwrap();
        let opts = CombineOptions { histogram: if r.chance(0.5) { Some(1..=100) } else { None }, table: r.chance(0.5), threads: r.range(1, 5) as usize };
        let a = Assignment { name: dir.join("lx"), expr: a.expr };
        let _ = combine(&[a], &tables, &opts);
    }
}

fn exercise_prof(r: &mut Rng, prefix: &Path) {
    let Ok(p) = Profiles::open(prefix) else { return };
    let n = p.len();
    let _ = p.k();
    for _ in 0..10.min(n) {
        let _ = p.get(r.below(n as u64) as usize);
    }
    if n > 0 {
        for _ in 0..3 {
            let a = r.range(1, n as u64) as usize;
            let b = r.range(a as u64, n as u64) as usize;
            let reads = if r.chance(0.3) { 0..n } else { a - 1..b };
            let style = *r.pick(&[ProfStyle::Report, ProfStyle::Ascii]);
            let _ = print_profiles(&mut sink(), &p, reads, style, r.chance(0.5));
        }
    }
}

fn garbage_seq(r: &mut Rng, bases: &Bases, log: &mut String) -> (String, Vec<u8>) {
    match r.below(8) {
        0 => {
            let n = r.range(0, 5000) as usize;
            let _ = write!(log, " random-bytes{n}");
            ("g.fa".into(), (0..n).map(|_| r.next() as u8).collect())
        }
        1 => {
            // a very long line
            let n = *r.pick(&[100_000usize, 1_000_000, 5_000_000]);
            let mut d = b">x\n".to_vec();
            d.extend((0..n).map(|i| b"acgt"[(i * 7 + i / 3) % 4]));
            if r.chance(0.5) {
                d.push(b'\n');
            }
            let _ = write!(log, " long-line{n}");
            ("g.fa".into(), d)
        }
        2 => {
            let n = r.range(1, 3000) as usize;
            let _ = write!(log, " nuls{n}");
            let mut d = b">x\n".to_vec();
            d.extend((0..n).map(|_| if r.chance(0.5) { 0 } else { *r.pick(b"acgt\n") }));
            ("g.fa".into(), d)
        }
        3 => {
            // truncated gzip of a valid file
            let fs = bases.seqs.iter().filter(|s| s.files[0].0.ends_with(".gz")).collect::<Vec<_>>();
            let mut d = r.pick(&fs).files[0].1.clone();
            let n = r.below(d.len() as u64) as usize;
            d.truncate(n);
            let _ = write!(log, " gz-truncated{n}");
            ("g.fa.gz".into(), d)
        }
        4 => {
            let lines = [&b">"[..], b"@", b"+", b"", b">a", b"@a", b"acgt", b"IIII", b"+a", b"\r", b"NNNN", b">\x00", b"a c\tg"];
            let mut d = Vec::new();
            for _ in 0..r.range(0, 40) {
                d.extend_from_slice(*r.pick(&lines));
                if r.chance(0.9) {
                    d.push(b'\n');
                }
            }
            let _ = write!(log, " line-soup");
            ("g.fa".into(), d)
        }
        _ => {
            let mut s = r.pick(&bases.seqs).clone();
            let _ = write!(log, " mutated {}:", s.files[0].0);
            mutate_bytes(r, &mut s.files[0].1, log);
            s.files.remove(0)
        }
    }
}

fn exercise_seq(r: &mut Rng, path: &Path, dir: &Path) {
    let k = *r.pick(&[5usize, 12, 31, 32]);
    let threads = r.range(1, 4) as usize;
    if let Ok(c) = Counter::new(k).unwrap().threads(threads).count_file(path) {
        let _ = c.histogram().distinct();
        if r.chance(0.3) {
            let _ = c.write_table(dir.join("o"), &TableOptions { parts: r.range(1, 3) as usize, threads, ..Default::default() });
        }
    }
    if r.chance(0.3) {
        let mut s = Sequences::new();
        let _ = s.read_file(path, threads);
    }
}

fn random_expr_string(r: &mut Rng) -> String {
    const TOK: [&str; 40] = [
        "A", "B", "C", "D", "J", "K", "a", "&", "|", "^", "-", "*", "+", "<", ">", ".", "(", ")", "[", "]", "{", "}", "#", "1", "2", "10", "32767",
        "40000", "-", ":", ",", " ", "\t", "=", "o", "99999999999", "0", "100", "\u{e9}", "\0",
    ];
    let mut s = String::new();
    if r.chance(0.7) {
        // grammar-ish
        let n = r.range(1, 30);
        for _ in 0..n {
            s.push_str(*r.pick(&TOK));
        }
    } else {
        let n = r.range(0, 40);
        for _ in 0..n {
            s.push(char::from_u32(r.below(0x80) as u32).unwrap_or('?'));
        }
    }
    s
}

fn exercise_logex_parse(r: &mut Rng, s: &str) {
    let nt = r.range(1, 10) as usize;
    if let Ok(e) = Expr::parse(s, nt) {
        let _ = e.tables_used();
        for _ in 0..8 {
            let counts: Vec<u16> = (0..nt).map(|_| *r.pick(&[0u16, 1, 2, 3, 100, 32766, 32767, u16::MAX])).collect();
            let _ = e.eval(&counts, r.below(101) as u32);
        }
    }
    let _ = Assignment::parse(s, nt);
    let _ = Assignment::parse(&format!("o={s}"), nt);
}

/// Public API calls with out-of-range arguments: should be errors, not
/// panics (reported separately, as API misuse rather than file corruption).
fn exercise_api(r: &mut Rng, bases: &Bases, dir: &Path) {
    match r.below(4) {
        0 => {
            let k = r.range(0, 70) as usize;
            let _ = Counter::new(k).map(|c| c.threads(r.range(0, 3) as usize).count_seqs([b"acgtacgtacgtacgtacgtacgtacgtacgtacgtacgtacgt".as_slice()]));
        }
        1 => {
            let s = r.pick(&bases.hists);
            write_set(dir, s);
            if let Ok(h) = Histogram::open(dir.join(&s.files[0].0)) {
                let _ = h.get(r.below(70000) as u32);
            }
        }
        2 => {
            let s = r.pick(&bases.profs).clone();
            write_set(dir, &s);
            let pre = dir.join(s.files[0].0.trim_end_matches(".prof"));
            if let Ok(p) = Profiles::open(&pre) {
                let n = p.len();
                let a = r.range(0, n as u64 + 2) as usize;
                let b = r.range(0, n as u64 + 2) as usize;
                let _ = print_profiles(&mut sink(), &p, a..b, ProfStyle::Ascii, false);
            }
        }
        _ => {
            let s = r.pick(&bases.tables).clone();
            write_set(dir, &s);
            let pre = dir.join(s.files[0].0.trim_end_matches(".ktab"));
            if let Ok(t) = Table::open(&pre) {
                let n = t.len() as u64;
                let _ = t.range(r.range(0, n + 5) as usize..r.range(0, n + 5) as usize).count();
            }
        }
    }
}

// ------------------------------------------------------------------ driver

struct Args {
    seed: u64,
    iters: u64,
    dir: PathBuf,
    repro: PathBuf,
    only: Vec<String>,
    hang: u64,
}

fn args() -> Args {
    let mut a = Args { seed: 1, iters: 10000, dir: PathBuf::from("work/parsers"), repro: PathBuf::from("repro/parsers"), only: vec![], hang: 30 };
    let v: Vec<String> = std::env::args().skip(1).collect();
    let mut i = 0;
    while i < v.len() {
        let val = v.get(i + 1).cloned().unwrap_or_default();
        match v[i].as_str() {
            "--seed" => a.seed = val.parse().unwrap(),
            "--iters" => a.iters = val.parse().unwrap(),
            "--dir" => a.dir = val.into(),
            "--repro" => a.repro = val.into(),
            "--only" => a.only = val.split(',').map(String::from).collect(),
            "--hang-secs" => a.hang = val.parse().unwrap(),
            "-h" | "--help" => {
                println!("fuzz_parsers --seed N --iters N --dir WORK [--repro DIR] [--only hist,ktab,prof,seq,logex,api] [--hang-secs 30]");
                std::process::exit(0);
            }
            x => panic!("unknown argument {x}"),
        }
        i += 2;
    }
    a
}

fn main() {
    let a = args();
    let case_dir = a.dir.join(format!("case_s{}", a.seed));
    std::fs::create_dir_all(&case_dir).unwrap();
    std::fs::create_dir_all(&a.repro).unwrap();
    let mut r = Rng(a.seed.wrapping_mul(0x2545_F491_4F6C_DD1D));
    let bases = make_bases(&a.dir, &mut r);
    let kinds: Vec<&str> = ["hist", "ktab", "prof", "seq", "logex", "api"].into_iter().filter(|k| a.only.is_empty() || a.only.iter().any(|o| o == k)).collect();
    let weights: Vec<u64> = kinds.iter().map(|k| match *k { "logex" => 40, "seq" => 8, "api" => 4, _ => 16 }).collect();
    let wsum: u64 = weights.iter().sum();

    // panic capture: message and location of the last panic on any thread
    let last_panic: Arc<Mutex<Option<(String, String)>>> = Arc::new(Mutex::new(None));
    {
        let lp = last_panic.clone();
        panic::set_hook(Box::new(move |info| {
            let loc = info.location().map(|l| format!("{}:{}", l.file(), l.line())).unwrap_or_default();
            let msg = if let Some(s) = info.payload().downcast_ref::<&str>() {
                s.to_string()
            } else if let Some(s) = info.payload().downcast_ref::<String>() {
                s.clone()
            } else {
                "?".into()
            };
            *lp.lock().unwrap() = Some((loc, msg));
        }));
    }

    // watchdog
    let progress = Arc::new(AtomicU64::new(0));
    let current = Arc::new(Mutex::new(String::new()));
    {
        let (progress, current, repro, case_dir, hang, seed) = (progress.clone(), current.clone(), a.repro.clone(), case_dir.clone(), a.hang, a.seed);
        std::thread::spawn(move || {
            let mut last = (0u64, Instant::now());
            loop {
                std::thread::sleep(Duration::from_secs(1));
                let p = progress.load(Ordering::Relaxed);
                if p != last.0 {
                    last = (p, Instant::now());
                } else if last.1.elapsed() > Duration::from_secs(hang) {
                    let c = current.lock().map(|c| c.clone()).unwrap_or_default();
                    let dest = repro.join(format!("hang_s{seed}_i{p}"));
                    let _ = std::fs::create_dir_all(&dest);
                    if let Ok(rd) = std::fs::read_dir(&case_dir) {
                        for e in rd.flatten() {
                            let _ = std::fs::copy(e.path(), dest.join(e.file_name()));
                        }
                    }
                    let _ = std::fs::write(dest.join("case.txt"), format!("HANG > {hang}s\n{c}\n"));
                    eprintln!("HANG seed={seed} iter={p}: {c}");
                    std::process::exit(3);
                }
            }
        });
    }

    let mut per_kind: HashMap<&str, u64> = HashMap::new();
    let mut sites: HashMap<String, u64> = HashMap::new();
    let mut failures = 0u64;
    let log_path = a.repro.join(format!("parsers_s{}.log", a.seed));
    let t0 = Instant::now();
    for it in 0..a.iters {
        let mut x = r.below(wsum);
        let mut kind = kinds[0];
        for (k, w) in kinds.iter().zip(&weights) {
            if x < *w {
                kind = k;
                break;
            }
            x -= w;
        }
        *per_kind.entry(kind).or_default() += 1;
        let mut log = format!("seed={} iter={it} kind={kind}:", a.seed);
        // each case gets its own rng so a case can be replayed from (seed, iter)
        let mut cr = Rng(r.next());
        let run_case = |cr: &mut Rng, log: &mut String, current: &Mutex<String>| {
            match kind {
                "hist" => {
                    let mut s = cr.pick(&bases.hists).clone();
                    mutate_set(cr, &mut s, log);
                    write_set(&case_dir, &s);
                    *current.lock().unwrap() = log.clone();
                    exercise_hist(cr, &case_dir.join(&s.files[0].0));
                }
                "ktab" => {
                    let i = cr.below(bases.tables.len() as u64) as usize;
                    let mut s = bases.tables[i].clone();
                    let stub = s.files[0].0.clone();
                    mutate_set(cr, &mut s, log);
                    write_set(&case_dir, &s);
                    *current.lock().unwrap() = log.clone();
                    exercise_table(cr, &case_dir.join(stub.trim_end_matches(".ktab")), &case_dir);
                }
                "prof" => {
                    let mut s = cr.pick(&bases.profs).clone();
                    let stub = s.files[0].0.clone();
                    mutate_set(cr, &mut s, log);
                    write_set(&case_dir, &s);
                    *current.lock().unwrap() = log.clone();
                    exercise_prof(cr, &case_dir.join(stub.trim_end_matches(".prof")));
                }
                "seq" => {
                    let (name, d) = garbage_seq(cr, &bases, log);
                    write_set(&case_dir, &FileSet { files: vec![(name.clone(), d)] });
                    *current.lock().unwrap() = log.clone();
                    exercise_seq(cr, &case_dir.join(name), &case_dir);
                }
                "logex" => {
                    let s = random_expr_string(cr);
                    let _ = write!(log, " expr={s:?}");
                    *current.lock().unwrap() = log.clone();
                    exercise_logex_parse(cr, &s);
                }
                _ => {
                    *current.lock().unwrap() = log.clone();
                    exercise_api(cr, &bases, &case_dir);
                }
            }
        };
        let res = panic::catch_unwind(AssertUnwindSafe(|| run_case(&mut cr, &mut log, &current)));
        progress.store(it + 1, Ordering::Relaxed);
        if res.is_err() {
            failures += 1;
            let (loc, msg) = last_panic.lock().unwrap().take().unwrap_or_default();
            let site = format!("{kind} {loc}");
            let n = sites.entry(site.clone()).or_default();
            *n += 1;
            let line = format!("PANIC {site}: {msg} | {log}\n");
            eprint!("{line}");
            let _ = std::fs::OpenOptions::new().create(true).append(true).open(&log_path).and_then(|mut f| f.write_all(line.as_bytes()));
            if *n <= 3 {
                let dest = a.repro.join(format!("{kind}_s{}_i{it}", a.seed));
                let _ = std::fs::create_dir_all(&dest);
                if let Ok(rd) = std::fs::read_dir(&case_dir) {
                    for e in rd.flatten() {
                        if e.metadata().map(|m| m.len() < 20_000_000).unwrap_or(false) {
                            let _ = std::fs::copy(e.path(), dest.join(e.file_name()));
                        }
                    }
                }
                let _ = std::fs::write(dest.join("case.txt"), line);
            }
        }
    }
    let _ = std::fs::remove_dir_all(&case_dir);
    let mut kinds_s: Vec<_> = per_kind.into_iter().collect();
    kinds_s.sort();
    let mut sites_s: Vec<_> = sites.into_iter().collect();
    sites_s.sort();
    println!(
        "parsers seed={} iters={} secs={:.0} per-kind={:?} panics={} sites={:?}",
        a.seed,
        a.iters,
        t0.elapsed().as_secs_f64(),
        kinds_s,
        failures,
        sites_s
    );
    std::process::exit(if failures > 0 { 1 } else { 0 });
}
