//! Tables built from k-mer lists (`mmkt build`) and count matrices (`mmkt
//! matrix`): a built table is byte for byte the table of counting the same
//! k-mers as sequences, and a matrix agrees with looking each k-mer up in
//! each table, for lists and tables as the set, sparse and dense sets, and
//! k on both sides of 32.

use mmkt::list::{KmerList, ListOptions};
use mmkt::matrix::{count_matrix, count_matrix_each, KmerSet, MatrixOptions};
use mmkt::{Counter, Kmer, Table, TableOptions};
use std::collections::HashMap;
use std::path::{Path, PathBuf};

fn dir(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join("list_matrix").join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn dna(&mut self, n: usize) -> String {
        (0..n).map(|_| b"ACGT"[(self.next() >> 32) as usize & 3] as char).collect()
    }
}

/// The bytes of a table's stub and part files.
fn table_bytes(prefix: &Path, parts: usize) -> Vec<Vec<u8>> {
    let d = prefix.parent().unwrap();
    let root = prefix.file_name().unwrap().to_str().unwrap();
    let mut v = vec![std::fs::read(d.join(format!("{root}.ktab"))).unwrap()];
    for p in 1..=parts {
        v.push(std::fs::read(d.join(format!(".{root}.ktab.{p}"))).unwrap());
    }
    v
}

#[test]
fn built_table_is_the_counted_table() {
    for (k, seed) in [(5, 1u64), (21, 2), (31, 3), (32, 4), (33, 5), (48, 6), (64, 7)] {
        let d = dir(&format!("build{k}"));
        let mut r = Rng(seed);
        // k-mers with repeats, some as reverse complements, mixed case
        let base: Vec<String> = (0..3000).map(|_| r.dna(k)).collect();
        let mut kmers = Vec::new();
        for i in 0..6000 {
            let x = &base[(r.next() % base.len() as u64) as usize];
            kmers.push(match i % 3 {
                0 => x.clone(),
                1 => Kmer::from_bytes(x.as_bytes()).unwrap().reverse_complement().to_string(),
                _ => x.to_lowercase(),
            });
        }
        for (min_count, parts) in [(1u16, 1usize), (2, 3)] {
            let opts = TableOptions { min_count, parts, threads: 2 };
            let counted = d.join(format!("counted{min_count}"));
            Counter::new(k).unwrap().threads(2).count_seqs(kmers.iter().map(|s| s.as_bytes())).unwrap().write_table(&counted, &opts).unwrap();
            let text: String = kmers.iter().map(|s| format!("{s}\tx\n")).collect();
            let list = KmerList::parse(text.as_bytes(), "list", &ListOptions::default()).unwrap();
            assert_eq!(list.lines(), kmers.len() as u64);
            let built = d.join(format!("built{min_count}"));
            list.write_table(&built, &opts).unwrap();
            assert_eq!(table_bytes(&built, parts), table_bytes(&counted, parts), "k = {k}, min_count {min_count}");
        }
        // with --counts: a count column is the same as repeating the line
        let mut tally: HashMap<&str, u64> = HashMap::new();
        for s in &kmers {
            *tally.entry(s.as_str()).or_default() += 1;
        }
        let text: String = tally.iter().map(|(s, c)| format!("{s} {c}\n")).collect();
        let with = KmerList::parse(text.as_bytes(), "list", &ListOptions { counts: true, ..Default::default() }).unwrap();
        let text: String = kmers.iter().map(|s| format!("{s}\n")).collect();
        let plain = KmerList::parse(text.as_bytes(), "list", &ListOptions::default()).unwrap();
        assert!(with.iter().eq(plain.iter()), "k = {k}");
    }
}

#[test]
fn matrix_matches_lookups() {
    for (k, seed) in [(17, 11u64), (32, 12), (40, 13)] {
        let d = dir(&format!("matrix{k}"));
        let mut r = Rng(seed);
        // tables of different sizes over shared and private sequence
        let shared = r.dna(20_000);
        let mut tables = Vec::new();
        for (i, len) in [5_000usize, 200_000, 50, 0].into_iter().enumerate() {
            let mut seqs = vec![shared[..(i + 1) * 4000].to_string(), r.dna(len)];
            if len == 0 {
                seqs.clear();
            }
            let p = d.join(format!("t{i}"));
            Counter::new(k).unwrap().threads(2).count_seqs(seqs.iter().map(|s| s.as_bytes())).unwrap().write_table(&p, &TableOptions { parts: 2, ..Default::default() }).unwrap();
            tables.push(Table::open(&p).unwrap());
        }
        // sets: a few k-mers (sparse: searched), many (dense: decoded),
        // and the k-mers of a table
        let big = &tables[1];
        let few: Vec<Kmer> = (0..300).map(|i| if i % 2 == 0 { big.entry((r.next() % big.len() as u64) as usize).unwrap().0 } else { Kmer::from_bytes(r.dna(k).as_bytes()).unwrap() }).collect();
        let many: Vec<Kmer> = big.iter().map(|(x, _)| x).step_by(3).chain((0..70_000).map(|_| Kmer::from_bytes(r.dna(k).as_bytes()).unwrap())).collect();
        let lists = [few, many].map(|v| KmerList::from_kmers(k, v.into_iter().map(|x| (x, 1))).unwrap());
        let sets = [KmerSet::List(&lists[0]), KmerSet::List(&lists[1]), KmerSet::Table(&tables[0])];
        for (si, set) in sets.into_iter().enumerate() {
            let expect: Vec<(Kmer, Vec<u16>)> = match set {
                KmerSet::List(l) => l.iter().map(|(x, _)| x).collect::<Vec<_>>(),
                KmerSet::Table(t) => t.iter().map(|(x, _)| x).collect(),
            }
            .into_iter()
            .map(|x| (x, tables.iter().map(|t| t.get(x).unwrap_or(0)).collect()))
            .collect();
            let mut got = Vec::new();
            let st = count_matrix_each(set, &tables, &MatrixOptions { threads: 3 }, |x, c| got.push((x, c.to_vec()))).unwrap();
            assert_eq!(got, expect, "k = {k}, set {si}");
            assert_eq!(st.kmers, expect.len() as u64);
            for (j, f) in st.found.iter().enumerate() {
                assert_eq!(*f, expect.iter().filter(|(_, c)| c[j] > 0).count() as u64);
            }
            let mut text = Vec::new();
            count_matrix(set, &tables, &MatrixOptions { threads: 2 }, &mut text).unwrap();
            let mut want = String::from("kmer\tt0\tt1\tt2\tt3\n");
            for (x, c) in &expect {
                want.push_str(&x.to_string());
                for v in c {
                    want.push_str(&format!("\t{v}"));
                }
                want.push('\n');
            }
            assert!(String::from_utf8(text).unwrap() == want, "k = {k}, set {si}: text differs");
        }
        // k must match
        let other = KmerList::from_kmers(k + 1, [(Kmer::from_bytes(r.dna(k + 1).as_bytes()).unwrap(), 1)]).unwrap();
        assert!(count_matrix(KmerSet::List(&other), &tables, &MatrixOptions::default(), &mut Vec::new()).is_err());
    }
}

/// `Table::lookup` gives what `Table::get` gives each k-mer, in the
/// queries' order: k-mers of the table in either orientation, repeated,
/// absent ones, few (searched) and many (decoded), k on both sides of 32,
/// and an empty table; a k-mer of another length is an error.
#[test]
fn lookup_matches_get() {
    for (k, seed) in [(17, 21u64), (32, 22), (40, 23)] {
        let d = dir(&format!("lookup{k}"));
        let mut r = Rng(seed);
        let seqs = [r.dna(200_000), r.dna(3_000).repeat(4)];
        Counter::new(k).unwrap().threads(2).count_seqs(seqs.iter().map(|s| s.as_bytes())).unwrap().write_table(d.join("t"), &TableOptions { parts: 3, ..Default::default() }).unwrap();
        let t = Table::open(d.join("t")).unwrap();
        Counter::new(k).unwrap().count_seqs(Vec::<String>::new().iter().map(|s| s.as_bytes())).unwrap().write_table(d.join("e"), &TableOptions::default()).unwrap();
        let e = Table::open(d.join("e")).unwrap();
        let pick = |r: &mut Rng| -> Kmer {
            match r.next() % 4 {
                0 => Kmer::from_bytes(r.dna(k).as_bytes()).unwrap(),
                1 => t.entry((r.next() % t.len() as u64) as usize).unwrap().0.reverse_complement(),
                _ => t.entry((r.next() % t.len() as u64) as usize).unwrap().0,
            }
        };
        let few: Vec<Kmer> = (0..300).map(|_| pick(&mut r)).collect();
        let mut many: Vec<Kmer> = t.iter().map(|(x, _)| x).chain(few.iter().copied()).collect();
        many.extend((0..50_000).map(|_| pick(&mut r)));
        for i in (1..many.len()).rev() {
            many.swap(i, (r.next() % (i as u64 + 1)) as usize);
        }
        for q in [&few, &many] {
            let want: Vec<u16> = q.iter().map(|&x| t.get(x).unwrap_or(0)).collect();
            let got = t.lookup(q).unwrap();
            let bad = got.iter().zip(&want).filter(|(a, b)| a != b).count();
            assert!(got.len() == want.len() && bad == 0, "k = {k}, {} k-mers: {bad} differ", q.len());
            assert!(want.iter().any(|&c| c > 0) && want.contains(&0), "k = {k}: the queries should hold present and absent k-mers");
            assert!(e.lookup(q).unwrap().iter().all(|&c| c == 0));
        }
        assert!(t.lookup(&[]).unwrap().is_empty());
        let other = Kmer::from_bytes(r.dna(k + 1).as_bytes()).unwrap();
        assert!(t.lookup(&[few[0], other]).is_err());
    }
}

/// Reads with Ns, other letters, lower case, records shorter than k, a
/// run of 40,000 As (past the 32,767 cap) and repeats, in a FASTA and a
/// FASTQ file read as one set.
fn reads(d: &Path) -> Vec<PathBuf> {
    let mut rng = Rng(0x5eed_1234_9876);
    let (mut fa, mut fq) = (String::new(), String::new());
    for i in 0..400 {
        let n = 1 + (rng.next() % 500) as usize;
        let mut s: Vec<u8> = rng.dna(n).into_bytes();
        for b in s.iter_mut() {
            match rng.next() % 60 {
                0 => *b = b'N',
                1 => *b = b'R',
                2 => *b = b.to_ascii_lowercase(),
                _ => {}
            }
        }
        if i % 7 == 0 {
            s = s.repeat(1 + i % 5);
        }
        if i == 100 {
            s = vec![b'A'; 40_000];
        }
        let s = String::from_utf8(s).unwrap();
        if i % 2 == 0 {
            fa.push_str(&format!(">r{i}\n{s}\n"));
        } else {
            fq.push_str(&format!("@r{i}\n{s}\n+\n{}\n", "I".repeat(s.len())));
        }
    }
    let files = vec![d.join("r.fa"), d.join("r.fq")];
    std::fs::write(&files[0], fa).unwrap();
    std::fs::write(&files[1], fq).unwrap();
    files
}

/// A set of k-mers from the reads' files (their a/c/g/t stretches), some
/// twice or reverse complemented, and as many random ones, mostly absent.
fn set_of(files: &[PathBuf], k: usize, rng: &mut Rng) -> KmerList {
    let mut xs = Vec::new();
    for f in files {
        let text = std::fs::read_to_string(f).unwrap();
        for line in text.lines().filter(|l| !l.starts_with(['>', '@', '+']) && l.len() >= k) {
            for _ in 0..3 {
                let at = (rng.next() as usize) % (line.len() - k + 1);
                if let Ok(x) = Kmer::from_bytes(&line.as_bytes()[at..at + k]) {
                    xs.push(if rng.next().is_multiple_of(3) { x.reverse_complement() } else { x });
                }
            }
        }
    }
    let n = xs.len();
    for _ in 0..n {
        xs.push(Kmer::from_bytes(rng.dna(k).as_bytes()).unwrap());
    }
    xs.push(Kmer::from_bytes("A".repeat(k).as_bytes()).unwrap());
    KmerList::from_kmers(k, xs.into_iter().map(|x| (x, 1))).unwrap()
}

/// The set's counts from the reads straight (`Counter::count_set`) are
/// those of counting the reads to a table and looking the set up in it,
/// for lists and tables as the set, k on both sides of 32, and with
/// --hoco and --skip; the all-A k-mer stops at the cap.
#[test]
fn reads_counted_as_count_then_matrix() {
    let d = dir("reads");
    let files = reads(&d);
    let mut rng = Rng(77);
    for (k, hoco, skip) in [(5, false, 0), (17, false, 0), (21, true, 3), (31, false, 0), (32, false, 5), (33, false, 0), (48, true, 0), (64, false, 0)] {
        let counter = Counter::new(k).unwrap().threads(3).hoco(hoco).skip(skip);
        let prefix = d.join(format!("t{k}"));
        counter.count_files_to(&files, &prefix, Some(&TableOptions::default())).unwrap();
        let table = Table::open(&prefix).unwrap();
        let list = set_of(&files, k, &mut rng);
        for set in [KmerSet::List(&list), KmerSet::Table(&table)] {
            let got = counter.count_set(set, &files).unwrap();
            let mut want = Vec::new();
            count_matrix_each(set, std::slice::from_ref(&table), &MatrixOptions::default(), |_, c| want.push(c[0])).unwrap();
            assert_eq!(got.len(), want.len(), "k {k}");
            for (i, (g, w)) in got.iter().zip(&want).enumerate() {
                assert_eq!(g, w, "k {k} hoco {hoco} skip {skip}, k-mer {i} of the set");
            }
            // some found, and of a list some not (at k 5 every k-mer is in the
            // reads; with --hoco few of a list from the reads as they are)
            match set {
                KmerSet::Table(_) => assert!(got.iter().all(|&c| c > 0), "k {k}"),
                KmerSet::List(_) if !hoco && k >= 17 => assert!(got.iter().any(|&c| c > 0) && got.contains(&0), "k {k}"),
                KmerSet::List(_) => {}
            }
        }
        if !hoco {
            let a = list.iter().position(|(x, _)| x.to_string() == "a".repeat(k)).unwrap();
            assert_eq!(counter.count_set(KmerSet::List(&list), &files).unwrap()[a], mmkt::MAX_COUNT, "k {k}");
        }
        // a different k is refused
        let other = if k < 64 { k + 1 } else { k - 1 };
        assert!(Counter::new(other).unwrap().count_set(KmerSet::List(&list), &files).is_err());
    }
}

/// `mmkt matrix --reads` gives the column of the table counted from the
/// same reads, named as given or after the first file.
#[test]
fn matrix_reads_cli() {
    let d = dir("reads_cli");
    let files = reads(&d);
    let k = 21;
    Counter::new(k).unwrap().threads(2).count_files_to(&files, d.join("t"), Some(&TableOptions::default())).unwrap();
    let list = set_of(&files, k, &mut Rng(5));
    let text: String = list.iter().map(|(x, _)| format!("{x}\n")).collect();
    std::fs::write(d.join("set.txt"), text).unwrap();
    let both = format!("{},{}", files[0].display(), files[1].display());
    let o = std::process::Command::new(env!("CARGO_BIN_EXE_mmkt"))
        .args(["matrix", "-T", "2", "--no-provenance", "--kmers"])
        .arg(d.join("set.txt"))
        .arg(d.join("t"))
        .args(["--reads", &format!("both={both}"), "--reads"])
        .arg(&files[0])
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    let out = String::from_utf8(o.stdout).unwrap();
    let mut lines = out.lines();
    assert_eq!(lines.next(), Some("kmer\tt\tboth\tr"));
    let mut n = 0;
    for l in lines {
        let f: Vec<&str> = l.split('\t').collect();
        assert_eq!(f[1], f[2], "{l}");
        n += 1;
    }
    assert_eq!(n, list.len());
    // two columns of one name are refused
    let o = std::process::Command::new(env!("CARGO_BIN_EXE_mmkt"))
        .args(["matrix", "--no-provenance", "--kmers"])
        .arg(d.join("set.txt"))
        .args(["--reads", "t=x.fa"])
        .arg(d.join("t"))
        .output()
        .unwrap();
    assert!(!o.status.success());
}
