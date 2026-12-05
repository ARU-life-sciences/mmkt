//! K-mer enrichment (`mmkt enrich`): hand-computed cases, and a
//! naive HashMap implementation as the reference on random sequences.

use mmkt::enrich::{enrich_matrix, enrich_pair, EnrichOptions, EnrichStats};
use mmkt::{Counter, Kmer, Table, TableOptions};
use std::collections::{BTreeSet, HashMap};
use std::path::{Path, PathBuf};

fn dir(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join("enrich").join(name);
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

/// Writes the table (all counts) of `seqs` as `d/name`.
fn table(d: &Path, name: &str, k: usize, seqs: &[String]) -> PathBuf {
    let p = d.join(name);
    let c = Counter::new(k).unwrap().threads(2).count_seqs(seqs.iter().map(|s| s.as_bytes())).unwrap();
    c.write_table(&p, &TableOptions { parts: 2, ..Default::default() }).unwrap();
    p
}

/// A table with its normaliser: the sum of its counts unless given.
struct Src {
    t: Table,
    norm: f64,
}

fn src(path: impl AsRef<Path>) -> Src {
    let t = Table::open(path).unwrap();
    let norm = t.instances() as f64;
    Src { t, norm }
}

fn src_norm(path: impl AsRef<Path>, norm: f64) -> Src {
    Src { t: Table::open(path).unwrap(), norm }
}

/// The reference: canonical k-mer counts by brute force (clipped at 32767).
fn naive(k: usize, seqs: &[String]) -> HashMap<String, u32> {
    let mut m = HashMap::new();
    for s in seqs {
        let s = s.to_ascii_lowercase();
        for w in s.as_bytes().windows(k) {
            if w.iter().all(|b| b"acgt".contains(b)) {
                let f = String::from_utf8(w.to_vec()).unwrap();
                let r: String = f.chars().rev().map(|c| match c { 'a' => 't', 'c' => 'g', 'g' => 'c', _ => 'a' }).collect();
                *m.entry(f.min(r)).or_insert(0u32) += 1;
            }
        }
    }
    m.values_mut().for_each(|c| *c = (*c).min(32767));
    m
}

fn run_pair(a: &Src, b: &Src, o: &EnrichOptions) -> (Vec<String>, EnrichStats) {
    let mut out = Vec::new();
    let o = EnrichOptions { norms: vec![a.norm, b.norm], threads: 2, ..o.clone() };
    let st = enrich_pair(&a.t, &b.t, &o, &mut out).unwrap();
    let text = String::from_utf8(out).unwrap();
    let mut lines = text.lines();
    assert_eq!(lines.next(), Some("kmer\tcount_A\tcount_B\tE\tsaturated"));
    (lines.map(String::from).collect(), st)
}

fn sat(c: &[u32]) -> bool {
    c.contains(&32767)
}

/// A, B: AAAAA twice / once, CCCCC absent / once; N = 2 each.
#[test]
fn hand_computed() {
    let d = dir("hand");
    let a = table(&d, "a", 5, &["AAAAAA".into()]);
    let b = table(&d, "b", 5, &["AAAAA".into(), "CCCCC".into()]);
    let (a, b) = (src(&a), src(&b));
    assert_eq!((a.norm, b.norm), (2.0, 2.0));
    let all = EnrichOptions { min_abs_log2: 0.0, ..Default::default() };
    let (l, st) = run_pair(&a, &b, &all);
    // no norms given = the sums of the counts
    let mut out = Vec::new();
    enrich_pair(&a.t, &b.t, &all, &mut out).unwrap();
    assert_eq!(String::from_utf8(out).unwrap().lines().skip(1).collect::<Vec<_>>(), l);
    // log2(3/2) - log2(2/2); log2(1/2) - log2(2/2)
    assert_eq!(l, ["aaaaa\t2\t1\t0.584963\t.", "ccccc\t0\t1\t-1.000000\t."]);
    assert_eq!(st, EnrichStats { union: 2, kept: 2, saturated: 0 });
    // default |E| >= 1 keeps the one-sided k-mer only
    assert_eq!(run_pair(&a, &b, &EnrichOptions::default()).0, ["ccccc\t0\t1\t-1.000000\t."]);
    // the floor is on the larger count, not on each side
    let floor = EnrichOptions { min_max: 2, min_abs_log2: 0.0, ..Default::default() };
    assert_eq!(run_pair(&a, &b, &floor).0, ["aaaaa\t2\t1\t0.584963\t."]);
    let sum = EnrichOptions { min_sum: 3, min_abs_log2: 0.0, ..Default::default() };
    assert_eq!(run_pair(&a, &b, &sum).0, ["aaaaa\t2\t1\t0.584963\t."]);
    // pseudocount 0.5 and given normalisers: log2(2.5/4) - log2(1.5/1)
    let a4 = src_norm(d.join("a"), 4.0);
    let b1 = src_norm(d.join("b"), 1.0);
    let half = EnrichOptions { pseudocount: 0.5, min_abs_log2: 0.0, ..Default::default() };
    let l = run_pair(&a4, &b1, &half).0;
    assert_eq!(l[0], format!("aaaaa\t2\t1\t{:.6}\t.", (2.5f64 / 4.0).log2() - 1.5f64.log2()));
    // a 0 is the table's sum; negative or the wrong number of norms are refused
    let zero = EnrichOptions { norms: vec![0.0, 2.0], min_abs_log2: 0.0, ..Default::default() };
    let mut out = Vec::new();
    enrich_pair(&a.t, &b.t, &zero, &mut out).unwrap();
    assert_eq!(String::from_utf8(out).unwrap().lines().skip(1).collect::<Vec<_>>(), run_pair(&a, &b, &all).0);
    for norms in [vec![-1.0, 2.0], vec![2.0], vec![f64::NAN, 1.0]] {
        assert!(enrich_pair(&a.t, &b.t, &EnrichOptions { norms, ..Default::default() }, &mut Vec::new()).is_err());
    }
}

/// Pairwise output = the naive reference, for several filter settings; and
/// E(A, B) = -E(B, A) exactly.
#[test]
fn pair_matches_naive_reference() {
    for k in [7, 13, 21, 32, 40, 64] {
        let d = dir(&format!("pair{k}"));
        let mut seed = 77 + k as u64;
        let shared: Vec<String> = (0..20).map(|_| dna(400, &mut seed)).collect();
        let mut sa: Vec<String> = (0..30).map(|_| dna(300, &mut seed)).collect();
        let mut sb: Vec<String> = (0..25).map(|_| dna(350, &mut seed)).collect();
        // repeats: shared, in different copy numbers
        for i in 0..6 {
            sa.extend(std::iter::repeat_n(shared[i].clone(), 1 + i));
            sb.extend(std::iter::repeat_n(shared[i].clone(), 7 - i));
        }
        sa.push("A".repeat(33000 + k));
        let (ta, tb) = (table(&d, "a", k, &sa), table(&d, "b", k, &sb));
        let (na, nb) = (naive(k, &sa), naive(k, &sb));
        let (a, b) = (src(&ta), src(&tb));
        assert_eq!(a.norm, na.values().map(|&c| c as f64).sum::<f64>());
        let union: BTreeSet<&String> = na.keys().chain(nb.keys()).collect();
        for o in [
            EnrichOptions::default(),
            EnrichOptions { min_abs_log2: 0.0, ..Default::default() },
            EnrichOptions { min_max: 3, min_abs_log2: 0.5, pseudocount: 0.25, ..Default::default() },
            EnrichOptions { min_sum: 4, ..Default::default() },
        ] {
            let mut want = Vec::new();
            for x in &union {
                let (ca, cb) = (na.get(*x).copied().unwrap_or(0), nb.get(*x).copied().unwrap_or(0));
                let e = ((ca as f64 + o.pseudocount) / a.norm).log2() - ((cb as f64 + o.pseudocount) / b.norm).log2();
                if ca.max(cb) >= o.min_max as u32 && ca + cb >= o.min_sum && e.abs() >= o.min_abs_log2 {
                    let s = match (ca == 32767, cb == 32767) {
                        (false, false) => ".",
                        (true, false) => "A",
                        (false, true) => "B",
                        (true, true) => "AB",
                    };
                    want.push(format!("{x}\t{ca}\t{cb}\t{e:.6}\t{s}"));
                }
            }
            let (got, st) = run_pair(&a, &b, &o);
            assert_eq!(st.union, union.len() as u64);
            assert_eq!(got, want, "k{k} {o:?}");
            assert_eq!(st.saturated, 1, "the poly-A k-mer is at the cap");
            // antisymmetry: swapping A and B negates E exactly
            let (rev, _) = run_pair(&b, &a, &o);
            assert_eq!(got.len(), rev.len());
            for (g, r) in got.iter().zip(&rev) {
                let (g, r): (Vec<&str>, Vec<&str>) = (g.split('\t').collect(), r.split('\t').collect());
                assert_eq!((g[0], g[1], g[2]), (r[0], r[2], r[1]));
                let (eg, er): (f64, f64) = (g[3].parse().unwrap(), r[3].parse().unwrap());
                assert_eq!(eg, -er);
            }
        }
    }
}

/// Matrix output = the naive reference, with a trio, `require_all_pairs`,
/// one-sided k-mers kept by the floor on the largest count, and normalisers.
#[test]
fn matrix_matches_naive_reference() {
    let k = 15;
    let d = dir("matrix");
    let mut seed = 99u64;
    let te: Vec<String> = (0..8).map(|_| dna(200, &mut seed)).collect();
    let mut sets = Vec::new();
    for t in 0..5 {
        let mut v: Vec<String> = (0..20).map(|_| dna(300, &mut seed)).collect();
        for (i, s) in te.iter().enumerate() {
            // a "TE" in (i + t) % 4 * 3 copies: absent from some tables
            v.extend(std::iter::repeat_n(s.clone(), (i + t) % 4 * 3));
        }
        sets.push(v);
    }
    let names: Vec<String> = (0..5).map(|t| format!("chr{t}")).collect();
    let norms = [1000.0, 2000.0, 1500.0, 3000.0, 500.0];
    let tables: Vec<Table> = (0..5).map(|t| Table::open(table(&d, &format!("t{t}"), k, &sets[t])).unwrap().with_name(&names[t])).collect();
    let nv: Vec<HashMap<String, u32>> = sets.iter().map(|s| naive(k, s)).collect();
    let union: BTreeSet<&String> = nv.iter().flat_map(|m| m.keys()).collect();
    let groups = vec![vec![0, 1], vec![2, 3, 4]];
    let pairs = [(0, 1), (2, 3), (2, 4), (3, 4)];
    for (o, check_one_sided) in [
        (EnrichOptions { min_max: 6, ..Default::default() }, true),
        (EnrichOptions { min_max: 3, require_all_pairs: true, pseudocount: 2.0, ..Default::default() }, false),
        (EnrichOptions { min_sum: 9, min_abs_log2: 0.7, ..Default::default() }, false),
    ] {
        let lg = |t: usize, c: u32| ((c as f64 + o.pseudocount) / norms[t]).log2();
        let mut want = vec![format!("kmer\t{}\tsaturated", names.join("\t"))];
        let mut one_sided = 0;
        for x in &union {
            let c: Vec<u32> = nv.iter().map(|m| m.get(*x).copied().unwrap_or(0)).collect();
            let pass = |&(i, j): &(usize, usize)| c[i] + c[j] >= o.min_sum && (lg(i, c[i]) - lg(j, c[j])).abs() >= o.min_abs_log2;
            let enriched = if o.require_all_pairs { pairs.iter().all(pass) } else { pairs.iter().any(pass) };
            if *c.iter().max().unwrap() >= o.min_max as u32 && enriched {
                let vals: Vec<String> = (0..5).map(|t| format!("{:.6}", lg(t, c[t]))).collect();
                let s: Vec<&str> = (0..5).filter(|&t| c[t] == 32767).map(|t| names[t].as_str()).collect();
                want.push(format!("{x}\t{}\t{}", vals.join("\t"), if sat(&c) { s.join(",") } else { ".".into() }));
                one_sided += c.contains(&0) as usize;
            }
        }
        let mut out = Vec::new();
        let st = enrich_matrix(&tables, &groups, &EnrichOptions { norms: norms.to_vec(), threads: 3, ..o.clone() }, &mut out).unwrap();
        let got: Vec<String> = String::from_utf8(out).unwrap().lines().map(String::from).collect();
        assert_eq!(got, want, "{o:?}");
        assert_eq!(st.kept as usize, want.len() - 1);
        if check_one_sided {
            assert!(one_sided > 0, "k-mers absent from a table survive the floor");
        }
    }
}

#[test]
fn bad_inputs_are_refused() {
    let d = dir("bad");
    let a = Table::open(table(&d, "a", 13, &[dna(500, &mut 1u64)])).unwrap();
    let b = Table::open(table(&d, "b", 15, &[dna(500, &mut 2u64)])).unwrap();
    let err = enrich_pair(&a, &b, &EnrichOptions::default(), &mut Vec::new()).unwrap_err().to_string();
    assert!(err.contains("differ in k"), "{err}");
    let c = Table::open(table(&d, "c", 13, &[dna(500, &mut 3u64)])).unwrap();
    assert!(enrich_matrix(&[a, c], &[vec![0]], &EnrichOptions::default(), &mut Vec::new()).is_err());

    // a hand-made k=5 table holding the non-canonical ttttt
    let mut stub = Vec::new();
    for v in [5i32, 1, 1, 1] {
        stub.extend(v.to_le_bytes());
    }
    for p in 0..256 {
        stub.extend((if p == 255 { 1i64 } else { 0 }).to_le_bytes());
    }
    std::fs::write(d.join("t.ktab"), stub).unwrap();
    let mut part = 5i32.to_le_bytes().to_vec();
    part.extend(1i64.to_le_bytes());
    part.extend([0xc0, 3, 0]); // 0x3ff << 6 = 0xffc0: suffix byte, count 3
    std::fs::write(d.join(".t.ktab.1"), part).unwrap();
    let t = Table::open(d.join("t")).unwrap();
    assert_eq!(t.iter().next().map(|(x, c)| (x.to_string(), c)), Some(("ttttt".into(), 3)));
    let u = Table::open(table(&d, "u", 5, &["ACGTAC".into()])).unwrap();
    let err = enrich_pair(&u, &t, &EnrichOptions::default(), &mut Vec::new()).unwrap_err().to_string();
    assert!(err.contains("not canonical"), "{err}");
    let _: Kmer = "acgta".parse().unwrap();
}
