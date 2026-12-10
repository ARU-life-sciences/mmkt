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
