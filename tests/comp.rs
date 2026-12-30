//! `mmkt comp` against a naive model of MerquryFK, written from its
//! source: per-sequence and overall QV counts, the BED runs, completeness
//! and the spectra files, at k <= 32 and k > 32, on 1 and 4 threads, in one
//! batch and in many small ones (sequences cut into pieces whose runs must
//! be joined). Byte-for-byte agreement with MerquryFK itself is checked by
//! bench/validate/comp_golden.sh.

use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};

use mmkt::comp::{comp_files, open_reads, CompOptions};
use mmkt::{Counter, TableOptions};

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
    fn seq(&mut self, n: usize) -> Vec<u8> {
        (0..n).map(|_| b"ACGT"[self.below(4)]).collect()
    }
    /// `n` substitutions in `s`.
    fn mutate(&mut self, s: &mut [u8], n: usize) {
        for _ in 0..n {
            let i = self.below(s.len());
            let b = s[i].to_ascii_uppercase();
            let alt: Vec<u8> = b"ACGT".iter().copied().filter(|&c| c != b).collect();
            s[i] = alt[self.below(3)];
        }
    }
}

fn code(b: u8) -> Option<u128> {
    match b {
        b'a' | b'A' => Some(0),
        b'c' | b'C' => Some(1),
        b'g' | b'G' => Some(2),
        b't' | b'T' => Some(3),
        _ => None,
    }
}

/// The canonical k-mer at each position (None where it has a base other
/// than a/c/g/t).
fn kmers(s: &[u8], k: usize) -> Vec<Option<u128>> {
    if s.len() < k {
        return Vec::new();
    }
    (0..=s.len() - k)
        .map(|i| {
            let (mut f, mut r) = (0u128, 0u128);
            for (j, &b) in s[i..i + k].iter().enumerate() {
                let c = code(b)?;
                f = f << 2 | c;
                r |= (3 - c) << (2 * j);
            }
            Some(f.min(r))
        })
        .collect()
}

fn counts<S: AsRef<[u8]>>(seqs: &[S], k: usize) -> HashMap<u128, u32> {
    let mut m = HashMap::new();
    for s in seqs {
        for x in kmers(s.as_ref(), k).into_iter().flatten() {
            *m.entry(x).or_insert(0) += 1;
        }
    }
    // tables stop at 32767
    m.values_mut().for_each(|c| *c = (*c).min(32767));
    m
}

/// A Logex histogram over 1..=1000, in FastK's layout.
struct Spectrum {
    h: Vec<i64>,
    ilow: i64,
    ihigh: i64,
}

impl Spectrum {
    fn new() -> Spectrum {
        Spectrum { h: vec![0; 1001], ilow: 0, ihigh: 0 }
    }
    fn add(&mut self, c: u32) {
        if c >= 1000 {
            self.h[1000] += 1;
            self.ihigh += c as i64;
        } else if c <= 1 {
            self.h[1] += 1;
            self.ilow += c as i64;
        } else {
            self.h[c as usize] += 1;
        }
    }
    fn bytes(&self, k: usize) -> Vec<u8> {
        let mut v = Vec::new();
        for x in [k as i32, 1, 1000] {
            v.extend_from_slice(&x.to_le_bytes());
        }
        for x in [self.ilow, self.ihigh].iter().chain(&self.h[1..]) {
            v.extend_from_slice(&x.to_le_bytes());
        }
        v
    }
}

fn qv_cols(miss: u64, tots: u64, k: usize, scale: f64) -> String {
    if tots == 0 {
        return "-nan\t-nan".into();
    }
    let e = 1. - (1. - miss as f64 / tots as f64).powf(1. / k as f64);
    let q = -10. * e.log10();
    let q = if q.is_infinite() { "inf".to_string() } else { format!("{q:.1}") };
    format!("{:.4}\t{q}", scale * e)
}

/// MerquryFK's files for these assemblies, as the model makes them:
/// (file suffix, contents).
fn model(reads: &HashMap<u128, u32>, asms: &[(&str, Vec<Vec<u8>>)], k: usize) -> Vec<(String, Vec<u8>)> {
    let mut files = Vec::new();
    // the solid threshold
    let mut h = vec![0u64; 32768];
    for &c in reads.values() {
        h[c as usize] += 1;
    }
    let mut s = 2;
    while h[s] < h[s - 1] {
        if s >= 32767 {
            break;
        }
        s += 1;
    }
    let total: u64 = h[s..].iter().sum();
    let solid = s as u32;
    let r = |x: &u128| reads.get(x).copied().unwrap_or(0);

    let mut qv = String::from("Assembly\tNo Support\tTotal\tError %\tQV\n");
    let mut comp = String::from("Assembly\tRegion\tFound\tTotal\t% Covered\n");
    let (mut all_miss, mut all_tots) = (0, 0);
    let mut acounts = Vec::new();
    for (name, recs) in asms {
        let ac = counts(recs, k);
        let (mut miss, mut tots) = (0u64, 0u64);
        let mut lines = String::from("Assembly Only\tTotal\tError %\tQV\n");
        let mut bed = String::new();
        for (ord, rec) in recs.iter().enumerate() {
            let (mut m, mut t) = (0u64, 0u64);
            let mut run: Option<(usize, usize)> = None;
            for (i, x) in kmers(rec, k).iter().enumerate() {
                let Some(x) = x else { continue };
                t += 1;
                if r(x) == 0 {
                    m += 1;
                    run = match run {
                        Some((a, e)) if i <= e => Some((a, i + k)),
                        prev => {
                            if let Some((a, e)) = prev {
                                bed += &format!("{ord}\t{a}\t{e}\n");
                            }
                            Some((i, i + k))
                        }
                    };
                }
            }
            if let Some((a, e)) = run {
                bed += &format!("{ord}\t{a}\t{e}\n");
            }
            lines += &format!("{m}\t{t}\t{}\n", qv_cols(m, t, k, 1.));
            miss += m;
            tots += t;
        }
        qv += &format!("{name}\t{miss}\t{tots}\t{}\n", qv_cols(miss, tots, k, 100.));
        all_miss += miss;
        all_tots += tots;
        let found = ac.keys().filter(|x| r(x) >= solid).count();
        comp += &format!("{name}\treads\t{found}\t{total}\t{:.2}\n", found as f64 / (0.01 * total as f64));
        files.push((format!(".{name}.qv"), lines.into_bytes()));
        files.push((format!(".{name}_only.bed"), bed.into_bytes()));
        acounts.push(ac);
    }
    let union: HashSet<u128> = reads.keys().chain(acounts.iter().flat_map(|a| a.keys())).copied().collect();
    let a = |i: usize, x: &u128| acounts[i].get(x).copied().unwrap_or(0);
    // the copy-number spectra: per assembly, then (with two) for both
    let cn_of = |cnt: &dyn Fn(&u128) -> u32| {
        let mut sp: Vec<Spectrum> = (0..7).map(|_| Spectrum::new()).collect();
        for x in &union {
            let (rc, ac) = (r(x), cnt(x));
            if ac == 0 {
                if rc > 0 {
                    sp[0].add(rc);
                }
            } else if rc == 0 {
                sp[6].add(ac);
            } else {
                sp[ac.min(5) as usize].add(rc);
            }
        }
        sp
    };
    let cat = |sp: &[Spectrum]| sp.iter().flat_map(|s| s.bytes(k)).collect::<Vec<u8>>();
    let mut asmi = Vec::new();
    let labels = |v: &mut Vec<u8>, n: i32, a: &str, b: &str| {
        v.extend_from_slice(&n.to_le_bytes());
        for l in [a, b] {
            v.extend_from_slice(&(l.len() as i32).to_le_bytes());
            v.extend_from_slice(l.as_bytes());
        }
    };
    for (i, (name, _)) in asms.iter().enumerate() {
        let sp = cn_of(&|x| a(i, x));
        files.push((format!(".{name}.spectra-cn.cni"), cat(&sp)));
        if asms.len() == 1 {
            let mut shared = Spectrum::new();
            for x in &union {
                if a(0, x) > 0 && r(x) > 0 {
                    shared.add(r(x));
                }
            }
            labels(&mut asmi, 2, name, name);
            asmi.extend(cat(&[sp.into_iter().next().unwrap(), shared]));
            asmi.extend(cn_of(&|x| a(0, x))[6].bytes(k));
        }
    }
    if asms.len() == 2 {
        qv += &format!("both\t{all_miss}\t{all_tots}\t{}\n", qv_cols(all_miss, all_tots, k, 100.));
        let both = |x: &u128| (a(0, x) + a(1, x)).min(32767);
        files.push((".spectra-cn.cni".into(), cat(&cn_of(&both))));
        let found = union.iter().filter(|x| both(x) > 0 && r(x) >= solid).count();
        comp += &format!("{}+{}\treads\t{found}\t{total}\t{:.2}\n", asms[0].0, asms[1].0, found as f64 / (0.01 * total as f64));
        let mut sp: Vec<Spectrum> = (0..7).map(|_| Spectrum::new()).collect();
        for x in &union {
            let (rc, a1, a2) = (r(x), a(0, x), a(1, x));
            if rc > 0 {
                sp[(a1 > 0) as usize + 2 * (a2 > 0) as usize].add(rc);
            } else if a1 > 0 && a2 > 0 {
                sp[4].add(a1 + a2);
            } else if a1 > 0 {
                sp[5].add(a1);
            } else if a2 > 0 {
                sp[6].add(a2);
            }
        }
        labels(&mut asmi, 4, asms[0].0, asms[1].0);
        asmi.extend(cat(&sp));
    }
    files.push((".qv".into(), qv.into_bytes()));
    files.push((".completeness.stats".into(), comp.into_bytes()));
    files.push((".spectra-asm.asmi".into(), asmi));
    files
}

fn fasta(path: &Path, recs: &[(&str, &[u8])]) {
    let mut s = Vec::new();
    for (name, seq) in recs {
        s.extend_from_slice(format!(">{name} a description\n").as_bytes());
        for line in seq.chunks(60) {
            s.extend_from_slice(line);
            s.push(b'\n');
        }
    }
    std::fs::write(path, s).unwrap();
}

fn dir(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("mmkt-test-comp-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(d.join("tmp")).unwrap();
    d
}

fn check(k: usize) {
    let d = dir(&format!("k{k}"));
    let mut rng = Rng(0x9e37_79b9_7f4a_7c15 ^ k as u64);
    let genome = rng.seq(30_000);
    let sat = rng.seq(60);
    // reads: the genome 3 times, fragments with errors (k-mers seen once),
    // a contaminant, and a satellite seen over 1000 times
    let mut reads: Vec<Vec<u8>> = vec![genome.clone(); 3];
    for _ in 0..60 {
        let a = rng.below(29_000);
        let mut f = genome[a..a + 500].to_vec();
        rng.mutate(&mut f, 3);
        reads.push(f);
    }
    reads.push(rng.seq(3000));
    reads.extend(std::iter::repeat_n(sat.clone(), 1100));
    let c = Counter::new(k).unwrap().threads(2).count_seqs(&reads).unwrap();
    c.write_table(d.join("reads"), &TableOptions::default()).unwrap();
    c.write_hist(d.join("reads")).unwrap();

    // assembly 1: errors, an N gap, soft-masking, an IUPAC base, an empty
    // record, one shorter than k, a duplicated region, a satellite 6 times,
    // an assembly-only run over 1000 copies across piece boundaries, and a
    // sequence the reads lack
    let mut ctg1 = genome[..12_000].to_vec();
    rng.mutate(&mut ctg1, 5);
    ctg1[3000..3500].make_ascii_lowercase();
    ctg1[6000..6050].fill(b'N');
    ctg1[0] = if ctg1[0] == b'A' { b'C' } else { b'A' };
    let mut ctg2 = genome[12_000..16_000].to_vec();
    ctg2.extend(std::iter::repeat_n(b'A', 1100));
    for _ in 0..6 {
        ctg2.extend_from_slice(&sat);
    }
    ctg2.extend_from_slice(&genome[16_000..]);
    let last = ctg2.len() - 1;
    ctg2[last] = if ctg2[last] == b'G' { b'T' } else { b'G' };
    let mut iupac = genome[100..400].to_vec();
    iupac[150] = b'R';
    let alien = rng.seq(2000);
    let asm1: Vec<(&str, Vec<u8>)> = vec![
        ("ctg1", ctg1),
        ("short", genome[..15].to_vec()),
        ("empty", Vec::new()),
        ("ctg2", ctg2),
        ("dup", genome[5000..9000].to_vec()),
        ("iupac", iupac),
        ("alien", alien),
    ];
    // assembly 2: other errors
    let mut h2 = genome.clone();
    rng.mutate(&mut h2, 12);
    let asm2: Vec<(&str, Vec<u8>)> = vec![("h2a", h2[..20_000].to_vec()), ("h2b", h2[20_000..].to_vec())];
    fn refs<'a>(a: &'a [(&'a str, Vec<u8>)]) -> Vec<(&'a str, &'a [u8])> {
        a.iter().map(|(n, s)| (*n, s.as_slice())).collect()
    }
    fasta(&d.join("asm1.fa"), &refs(&asm1));
    fasta(&d.join("hap2.fa"), &refs(&asm2));

    let rc = counts(&reads, k);
    let seqs = |a: &[(&str, Vec<u8>)]| a.iter().map(|(_, s)| s.clone()).collect::<Vec<_>>();
    let (table, hist) = open_reads(d.join("reads.ktab")).unwrap();
    assert_eq!(table.name(), "reads");
    for two in [false, true] {
        let mut asms = vec![("asm1", d.join("asm1.fa"))];
        let mut want = vec![("asm1", seqs(&asm1))];
        if two {
            asms.push(("hap2", d.join("hap2.fa")));
            want.push(("hap2", seqs(&asm2)));
        }
        let expected = model(&rc, &want, k);
        for (threads, batch) in [(1, 1 << 26), (4, 1 << 26), (4, 5000), (1, 1)] {
            let out = d.join(format!("out{}_{threads}_{batch}", two as u8));
            let opts = CompOptions { threads, batch, temp_dir: Some(d.join("tmp")), ..Default::default() };
            let c = comp_files(&table, &hist, &asms, &out, &opts).unwrap();
            for (suffix, bytes) in &expected {
                let mut p = out.clone().into_os_string();
                p.push(suffix);
                let got = std::fs::read(&p).unwrap_or_else(|e| panic!("{}: {e}", Path::new(&p).display()));
                assert!(got == *bytes, "k={k} two={two} threads={threads} batch={batch}: {suffix} differs\n got: {}\nwant: {}", String::from_utf8_lossy(&got[..got.len().min(600)]), String::from_utf8_lossy(&bytes[..bytes.len().min(600)]));
            }
            assert_eq!(c.assemblies[0].sequences, 7, "the empty record is a sequence");
            assert_eq!(std::fs::read_dir(d.join("tmp")).unwrap().count(), 0, "temporary tables removed");
        }
    }
    std::fs::remove_dir_all(&d).unwrap();
}

#[test]
fn comp_matches_the_model_k21() {
    check(21);
}

#[test]
fn comp_matches_the_model_k40() {
    check(40);
}

#[test]
fn comp_refuses_bad_input() {
    let d = dir("bad");
    let c = Counter::new(21).unwrap().count_seqs([b"ACGTTGCAAGGCTTAGCCATGCAGTAC"]).unwrap();
    c.write_table(d.join("r"), &TableOptions::default()).unwrap();
    c.write_hist(d.join("r")).unwrap();
    fasta(&d.join("a.fa"), &[("x", b"ACGTTGCAAGGCTTAGCCATGCAG".as_slice())]);
    let (t, h) = open_reads(d.join("r")).unwrap();
    let opts = CompOptions { threads: 1, temp_dir: Some(d.join("tmp")), ..Default::default() };
    let (a, missing) = (d.join("a.fa"), d.join("missing.fa"));
    let err = |asms: &[(&str, &Path)]| comp_files(&t, &h, asms, d.join("o"), &opts).unwrap_err().to_string();
    assert!(err(&[]).contains("one or two"));
    assert!(err(&[("a", a.as_path()), ("a", a.as_path())]).contains("same name"));
    assert!(err(&[("a", Path::new("-"))]).contains("stdin"));
    assert!(err(&[("a", missing.as_path())]).contains("missing.fa"));
    // nothing written, and a reads table without its histogram is refused
    assert!(!d.join("o.qv").exists());
    std::fs::remove_file(d.join("r.hist")).unwrap();
    assert!(open_reads(d.join("r")).is_err());
    std::fs::remove_dir_all(&d).unwrap();
}
