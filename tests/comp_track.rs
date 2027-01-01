//! `mmkt comp --windows`, the copy-number track, against a naive model of
//! its definition (src/comp/track.rs): per position the reads' count `r`
//! and the copies `a` summed over the assemblies, from hash maps of the
//! k-mers; windows; maximal scoring segments by their recursive definition;
//! the merge's totals. A diploid with a repeat collapsed in both
//! haplotypes, a haplotype region assembled twice, heterozygous sites, an
//! N gap, a satellite past the count cap, an empty record and one shorter
//! than k; judged as two assemblies and as one, on 1 and 3 threads, in one
//! batch and in pieces; with the counts stopping at the cap and with the
//! true counts of the k-mers at it (`--recount`, and the side file the
//! count writes beside the table). Also: the phase-1 files are the same with and without the track,
//! and `comp_files_with` hands over the same values.

use std::collections::HashMap;
use std::path::{Path, PathBuf};

use mmkt::comp::track::{collapse_cutoff, CopyOptions, NO_KMER};
use mmkt::comp::{comp_files, comp_files_with, open_reads, CompOptions};
use mmkt::list::KmerList;
use mmkt::matrix::KmerSet;
use mmkt::over::Overflow;
use mmkt::{Counter, Table, TableOptions};

const K: usize = 21;
const CAP: u32 = 32767;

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
    fn mutate(&mut self, s: &mut [u8], n: usize) {
        for _ in 0..n {
            let i = self.below(s.len());
            let b = s[i].to_ascii_uppercase();
            let alt: Vec<u8> = b"ACGT".iter().copied().filter(|&c| c != b).collect();
            s[i] = alt[self.below(3)];
        }
    }
}

fn code(b: u8) -> Option<u64> {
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
fn kmers(s: &[u8]) -> Vec<Option<u64>> {
    if s.len() < K {
        return Vec::new();
    }
    (0..=s.len() - K)
        .map(|i| {
            let (mut f, mut r) = (0u64, 0u64);
            for (j, &b) in s[i..i + K].iter().enumerate() {
                let c = code(b)?;
                f = f << 2 | c;
                r |= (3 - c) << (2 * j);
            }
            Some(f.min(r))
        })
        .collect()
}

fn counts<S: AsRef<[u8]>>(seqs: &[S]) -> HashMap<u64, u32> {
    counts_to(seqs, CAP)
}

/// The counts, stopping at `cap`.
fn counts_to<S: AsRef<[u8]>>(seqs: &[S], cap: u32) -> HashMap<u64, u32> {
    let mut m = HashMap::new();
    for s in seqs {
        for x in kmers(s.as_ref()).into_iter().flatten() {
            *m.entry(x).or_insert(0) += 1;
        }
    }
    m.values_mut().for_each(|c| *c = (*c).min(cap));
    m
}

/// `seqs` as a FASTA file of records r0, r1, ...
fn reads_fasta(path: &Path, seqs: &[Vec<u8>]) {
    let recs: Vec<(String, Vec<u8>)> = seqs.iter().enumerate().map(|(i, s)| (format!("r{i}"), s.clone())).collect();
    let recs: Vec<(&str, Vec<u8>)> = recs.iter().map(|(n, s)| (n.as_str(), s.clone())).collect();
    fasta(path, &recs);
}

fn fasta(path: &Path, recs: &[(&str, Vec<u8>)]) {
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
    let d = std::env::temp_dir().join(format!("mmkt-test-track-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(d.join("tmp")).unwrap();
    d
}

type Asm = Vec<(&'static str, Vec<u8>)>;

/// The sample: reads (both haplotypes 8 times, error fragments, a
/// satellite read 33,000 times) and the two haplotype assemblies.
fn sample() -> (Vec<Vec<u8>>, Asm, Asm) {
    let mut rng = Rng(0x2545_f491_4f6c_dd1d);
    let (a, rep, b, c, e) = (rng.seq(50_000), rng.seq(1_500), rng.seq(6_000), rng.seq(6_000), rng.seq(10_000));
    let (x1, x2) = (rng.seq(2_000), rng.seq(2_500));
    let mut a2 = a.clone();
    rng.mutate(&mut a2, 40);
    let sat = rng.seq(25);
    // the haplotypes: the repeat 3 times in each, a region on each alone
    let hap1 = [&a, &rep, &b, &rep, &c, &rep, &e, &x1].map(|s| s.as_slice()).concat();
    let hap2 = [&a2, &rep, &b, &rep, &c, &rep, &e, &x2].map(|s| s.as_slice()).concat();
    let mut reads: Vec<Vec<u8>> = Vec::new();
    for _ in 0..8 {
        reads.push(hap1.clone());
        reads.push(hap2.clone());
    }
    for _ in 0..30 {
        let at = rng.below(hap1.len() - 300);
        let mut f = hap1[at..at + 300].to_vec();
        rng.mutate(&mut f, 2);
        reads.push(f);
    }
    reads.extend(std::iter::repeat_n(sat.clone(), 33_000));
    // hap1: the repeat once, an N gap and soft-masking in a, the satellite,
    // a record shorter than k, an empty one
    let mut ctg1 = [&a, &rep, &b, &c, &e, &x1].map(|s| s.as_slice()).concat();
    ctg1[20_000..20_050].fill(b'N');
    ctg1[30_000..31_000].make_ascii_lowercase();
    let asm1: Asm = vec![("h1ctg1", ctg1), ("short", a[..15].to_vec()), ("empty", Vec::new()), ("sat", sat)];
    // hap2: the repeat once, its own region assembled twice
    let ctg2 = [&a2, &rep, &b, &c, &e, &x2, &x2].map(|s| s.as_slice()).concat();
    let asm2: Asm = vec![("h2ctg1", ctg2)];
    (reads, asm1, asm2)
}

/// The model's values at one position: `None` without a k-mer, else
/// (r, a).
type Pos = Option<(u32, u32)>;

/// The model's values at a position with a k-mer: copies, ratio, missing
/// bases, r and a.
type Val = (f32, f32, f64, u32, u32);

/// The pieces handed over, by assembly and sequence: its name, its length,
/// and the values at its positions.
type Got = HashMap<(usize, usize), (String, usize, Vec<u32>, Vec<u32>)>;

fn positions(seq: &[u8], reads: &HashMap<u64, u32>, asms: &[HashMap<u64, u32>]) -> Vec<Pos> {
    kmers(seq)
        .into_iter()
        .map(|x| x.map(|x| (reads.get(&x).copied().unwrap_or(0), asms.iter().map(|m| m.get(&x).copied().unwrap_or(0)).sum::<u32>().max(1))))
        .collect()
}

/// The maximal scoring segments of `x[from..to]` by their recursive
/// definition (the best stretch, the shortest of the best, then the
/// leftmost; then those left and right of it), as (start, end, score).
fn segments(x: &[i64]) -> Vec<(usize, usize, i64)> {
    let mut out = Vec::new();
    let mut todo = vec![(0, x.len())];
    while let Some((from, to)) = todo.pop() {
        let mut best: Option<(i64, usize, usize)> = None;
        let (mut p, mut minp, mut mini) = (0i64, 0i64, from);
        for (b, &v) in x.iter().enumerate().take(to).skip(from) {
            p += v;
            let s = p - minp;
            if s > 0 {
                let better = match best {
                    None => true,
                    Some((v, ba, bb)) => s > v || (s == v && b + 1 - mini < bb - ba),
                };
                if better {
                    best = Some((s, mini, b + 1));
                }
            }
            // the latest least prefix: the shortest best stretch ending here
            if p <= minp {
                (minp, mini) = (p, b + 1);
            }
        }
        if let Some((s, a, b)) = best {
            out.push((a, b, s));
            todo.push((from, a));
            todo.push((b, to));
        }
    }
    out.sort();
    out
}

fn f2(x: Option<f32>, p: usize) -> String {
    x.map_or("NA".to_string(), |x| format!("{x:.p$}"))
}

fn upper_median(v: &mut [f32]) -> Option<f32> {
    v.sort_by(|a, b| a.total_cmp(b));
    v.get(v.len() / 2).copied()
}

struct Model {
    windows: String,
    bed: String,
    kmers: u64,
    unsupported: u64,
    capped: u64,
    missing: f64,
    collapsed: (u64, u64),
    expanded: (u64, u64),
    ratios: Vec<f32>,
}

/// One assembly's windows and segments, as the track defines them.
/// The model of the track; `exact` if `reads` holds true counts (none
/// stops at the cap).
#[allow(clippy::too_many_arguments)]
fn model(asm: &Asm, reads: &HashMap<u64, u32>, tabs: &[HashMap<u64, u32>], depth: f64, window: usize, min_score: f64, header: &str, exact: bool) -> Model {
    let t = collapse_cutoff(depth) as f32;
    let mut m = Model {
        windows: format!("{header}\n#seq\tstart\tend\tkmers\tunsupported\tcapped\tcopies\tratio\tge2\tmissing\n"),
        bed: format!("{header}\n#seq\tstart\tend\ttype\tscore\tstrand\tkmers\tcopies\tassembled\tmissing\n"),
        kmers: 0,
        unsupported: 0,
        capped: 0,
        missing: 0.,
        collapsed: (0, 0),
        expanded: (0, 0),
        ratios: Vec::new(),
    };
    for (name, seq) in asm {
        let pos = positions(seq, reads, tabs);
        // per position: copies, ratio, missing
        let vals: Vec<Option<Val>> = pos
            .iter()
            .map(|p| {
                p.map(|(r, a)| {
                    let copies = (r as f64 / depth) as f32;
                    let want = (r as f64 / depth).round() as u32;
                    (copies, copies / a as f32, want.saturating_sub(a) as f64 / a as f64, r, a)
                })
            })
            .collect();
        for (w, chunk) in vals.chunks(window).enumerate() {
            let (mut n, mut un, mut cap, mut twice, mut miss) = (0u64, 0u64, 0u64, 0u64, 0f64);
            let (mut cs, mut rs) = (Vec::new(), Vec::new());
            for &(copies, ratio, mi, r, _) in chunk.iter().flatten() {
                n += 1;
                un += (r == 0) as u64;
                cap += (!exact && r >= CAP) as u64;
                twice += (ratio >= 2.) as u64;
                miss += mi;
                cs.push(copies);
                rs.push(ratio);
            }
            m.ratios.extend_from_slice(&rs);
            let ge2 = (n > 0).then(|| twice as f32 / n as f32);
            let (start, end) = (w * window, w * window + chunk.len());
            m.windows += &format!(
                "{name}\t{start}\t{end}\t{n}\t{un}\t{cap}\t{}\t{}\t{}\t{miss:.1}\n",
                f2(upper_median(&mut cs), 2),
                f2(upper_median(&mut rs), 3),
                f2(ge2, 4)
            );
            m.kmers += n;
            m.unsupported += un;
            m.capped += cap;
            m.missing += miss;
        }
        let mut rows: Vec<(usize, usize, String)> = Vec::new();
        for kind in ["collapsed", "expanded"] {
            let score: Vec<i64> = vals
                .iter()
                .map(|v| match v {
                    Some((_, ratio, _, r, a)) if *r > 0 && (if kind == "collapsed" { *ratio >= t } else { *ratio <= 1. / t && (exact || *r < CAP) && *a >= 2 }) => 1,
                    _ => -1,
                })
                .collect();
            for (s, e, sc) in segments(&score) {
                if (sc as f64) < min_score {
                    continue;
                }
                let inside: Vec<_> = vals[s..e].iter().flatten().collect();
                let n = inside.len() as f64;
                let copies: f64 = inside.iter().map(|v| v.0 as f64).sum();
                let a: f64 = inside.iter().map(|v| v.4 as f64).sum();
                let miss: f64 = inside.iter().map(|v| v.2).sum();
                let end = e + K - 1;
                let tally = if kind == "collapsed" { &mut m.collapsed } else { &mut m.expanded };
                tally.0 += 1;
                tally.1 += (end - s) as u64;
                rows.push((s, e, format!("{name}\t{s}\t{end}\t{kind}\t{sc}\t.\t{n}\t{:.2}\t{:.2}\t{miss:.1}\n", copies / n, a / n)));
            }
        }
        rows.sort_by_key(|r| (r.0, r.1));
        for (_, _, row) in rows {
            m.bed += &row;
        }
    }
    m
}

/// Median ratio as the summary gives it: bins 0.01 wide, the last for 20
/// and up.
fn binned_median(ratios: &[f32]) -> Option<f64> {
    let mut bins = vec![0u64; 2001];
    for &r in ratios {
        bins[((r * 100.) as usize).min(2000)] += 1;
    }
    let n = ratios.len() as u64;
    let mut seen = 0;
    for (b, &c) in bins.iter().enumerate() {
        seen += c;
        if seen > n / 2 {
            return Some(b as f64 / 100.);
        }
    }
    None
}

/// With `truth`, the true counts of the reads' k-mers at the cap, counted
/// again in the reads (`recount`).
fn run(name: &str, two: bool, truth: bool) {
    let d = dir(name);
    let (reads, asm1, asm2) = sample();
    let c = Counter::new(K).unwrap().threads(2).count_seqs(&reads).unwrap();
    c.write_table(d.join("reads"), &TableOptions::default()).unwrap();
    c.write_hist(d.join("reads")).unwrap();
    // the count writes the true counts past the cap beside the table, which
    // comp takes; without them, the capped counts (--recount comes first)
    if !truth {
        std::fs::remove_file(d.join(".reads.ktab.over")).unwrap();
    }
    fasta(&d.join("hap1.fa"), &asm1);
    fasta(&d.join("hap2.fa"), &asm2);
    let recount = if truth {
        reads_fasta(&d.join("reads.fa"), &reads);
        vec![d.join("reads.fa")]
    } else {
        Vec::new()
    };
    let (table, hist) = open_reads(d.join("reads")).unwrap();
    let at_cap = counts(&reads).values().filter(|&&r| r == CAP).count() as u64;
    assert!(at_cap > 0);
    let rmap = if truth { counts_to(&reads, u32::MAX) } else { counts(&reads) };
    let asms: Vec<&Asm> = if two { vec![&asm1, &asm2] } else { vec![&asm1] };
    let tabs: Vec<HashMap<u64, u32>> = asms.iter().map(|a| counts(&a.iter().map(|r| r.1.clone()).collect::<Vec<_>>())).collect();
    let names = ["hap1", "hap2"];
    let files: Vec<(&str, PathBuf)> = (0..asms.len()).map(|i| (names[i], d.join(format!("{}.fa", names[i])))).collect();
    // one copy of one haplotype is 8 reads; one assembly of a diploid is
    // judged at the depth of both together
    let depth = if two { 8. } else { 16. };
    let header = "#mm {\"test\":true}";

    // the merge's totals
    let (mut missing_in, mut unassembled) = (0u64, 0u64);
    let mut all: Vec<u64> = rmap.keys().copied().collect();
    for t in &tabs {
        all.extend(t.keys().copied());
    }
    all.sort_unstable();
    all.dedup();
    for x in &all {
        let r = rmap.get(x).copied().unwrap_or(0);
        let a: u32 = tabs.iter().map(|t| t.get(x).copied().unwrap_or(0)).sum();
        let want = (r as f64 / depth).round() as u32;
        if a == 0 {
            unassembled += want as u64;
        } else {
            missing_in += want.saturating_sub(a) as u64;
        }
    }

    let plain = CompOptions { threads: 2, temp_dir: Some(d.join("tmp")), ..Default::default() };
    comp_files(&table, &hist, &files, d.join("plain"), &plain).unwrap();
    for (threads, batch, window, min_score) in [(1, 1 << 26, 1000, 100.), (3, 1 << 16, 4096, 50.)] {
        let models: Vec<Model> = asms.iter().map(|a| model(a, &rmap, &tabs, depth, window, min_score, header, truth)).collect();
        let opts = CompOptions {
            threads,
            batch,
            temp_dir: Some(d.join("tmp")),
            copy: Some(CopyOptions { window, depth: Some(depth), min_score, batch }),
            header: Some(header.to_string()),
            recount: recount.clone(),
            ..Default::default()
        };
        let tag = format!("T{threads}w{window}");
        let out = d.join(&tag);
        // the pieces handed over: per assembly and sequence, in order
        let mut got: Got = HashMap::new();
        let comp = comp_files_with(
            &table,
            &hist,
            &files,
            &out,
            &opts,
            Some(&mut |info, p| {
                let i = info.assembly;
                assert_eq!((info.depth, info.true_counts), (Some(depth), truth), "{tag}: the depth handed over");
                let e = got.entry((i, p.seq)).or_insert_with(|| (p.name.to_string(), p.seq_len, Vec::new(), Vec::new()));
                assert_eq!(p.offset, e.2.len(), "{tag}: pieces of {} out of order", p.name);
                let want: &[u8] = if p.reads.is_empty() { &[] } else { &asms[i][p.seq].1[p.offset..p.offset + p.reads.len() + K - 1] };
                assert_eq!(p.bases, want, "{tag}: bases of {} at {}", p.name, p.offset);
                e.2.extend_from_slice(p.reads);
                e.3.extend_from_slice(p.asm);
                Ok(())
            }),
        )
        .unwrap();
        for (i, asm) in asms.iter().enumerate() {
            for (s, (name, seq)) in asm.iter().enumerate() {
                let (gname, glen, gr, ga) = got.get(&(i, s)).unwrap_or_else(|| panic!("{tag}: no piece of {name}"));
                assert_eq!((gname.as_str(), *glen), (*name, seq.len()));
                let want = positions(seq, &rmap, &tabs);
                let gpos: Vec<Pos> = gr.iter().zip(ga).map(|(&r, &a)| (r != NO_KMER).then_some((r, a))).collect();
                assert_eq!(gpos, want, "{tag}: values of {name}");
                assert!(gr.iter().zip(ga).all(|(&r, &a)| (r == NO_KMER) == (a == NO_KMER)));
            }
        }
        // the phase-1 files are MerquryFK's whatever the track
        let mut p1 = vec![".qv".to_string(), ".completeness.stats".into(), ".spectra-asm.asmi".into()];
        for (n, _) in &files {
            p1.extend([format!(".{n}.qv"), format!(".{n}_only.bed"), format!(".{n}.spectra-cn.cni")]);
        }
        if two {
            p1.push(".spectra-cn.cni".into());
        }
        for s in &p1 {
            let read = |p: &Path| std::fs::read(format!("{}{s}", p.display())).unwrap_or_else(|e| panic!("{}{s}: {e}", p.display()));
            assert!(read(&d.join("plain")) == read(&out), "{tag}: {s} differs with the track");
        }
        // windows, segments, totals
        let t = comp.copy.expect("a track");
        assert_eq!((t.depth, t.cutoff, t.assembled_missing, t.unassembled), (depth, collapse_cutoff(depth), missing_in, unassembled), "{tag}");
        assert_eq!((t.at_cap, t.true_counts), (at_cap, truth), "{tag}");
        let mut sum_missing = 0.;
        for (i, (n, _)) in files.iter().enumerate() {
            let m = &models[i];
            let w = std::fs::read_to_string(format!("{}.{n}.windows.tsv", out.display())).unwrap();
            assert!(w == m.windows, "{tag} {n}: windows differ\n{}", first_diff(&w, &m.windows));
            let b = std::fs::read_to_string(format!("{}.{n}.copy.bed", out.display())).unwrap();
            assert!(b == m.bed, "{tag} {n}: segments differ\ngot:\n{b}\nwant:\n{}", m.bed);
            let s = &t.assemblies[i];
            assert_eq!(
                (s.name.as_str(), s.kmers, s.unsupported, s.capped, s.collapsed, s.collapsed_bases, s.expanded, s.expanded_bases),
                (*n, m.kmers, m.unsupported, m.capped, m.collapsed.0, m.collapsed.1, m.expanded.0, m.expanded.1),
                "{tag}"
            );
            assert!((s.missing - m.missing).abs() < 1e-6 * m.missing.max(1.), "{tag}: {} {}", s.missing, m.missing);
            assert_eq!(s.median_ratio, binned_median(&m.ratios), "{tag}");
            sum_missing += s.missing;
        }
        // the windows of all assemblies add up to the merge's total
        assert!((sum_missing - missing_in as f64).abs() < 1e-6 * sum_missing.max(1.), "{tag}: {sum_missing} {missing_in}");
        let stats = std::fs::read_to_string(format!("{}.copy.stats", out.display())).unwrap();
        assert!(stats.starts_with(&format!("{header}\nAssembly\tDepth\t")), "{stats}");
        assert!(stats.ends_with(&format!("(not assembled)\t{depth:.2}\t{:.2}\t-\t-\t-\t-\t-\t-\t-\t-\t{unassembled}\n", collapse_cutoff(depth))), "{stats}");
    }

    // what the sample must show, beyond agreeing with the model
    let t = comp_files(
        &table,
        &hist,
        &files,
        d.join("final"),
        &CompOptions { threads: 2, temp_dir: Some(d.join("tmp")), copy: Some(CopyOptions { window: 1000, min_score: 500., ..Default::default() }), ..Default::default() },
    )
    .unwrap()
    .copy
    .unwrap();
    // the depth from the histogram: of one haplotype for both, of both for one
    assert_eq!(t.haplotypes, if two { 2 } else { 1 });
    assert!((t.depth / depth - 1.).abs() < 0.1, "depth {} for {depth}", t.depth);
    let bed = |n: &str| std::fs::read_to_string(d.join(format!("final.{n}.copy.bed"))).unwrap();
    let rows = |n: &str| -> Vec<(usize, usize, String)> {
        bed(n)
            .lines()
            .skip(1)
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                (f[1].parse().unwrap(), f[2].parse().unwrap(), f[3].to_string())
            })
            .collect()
    };
    // the repeat (50,000..51,500 in both) is collapsed 3-fold
    let rep = |n: &str| rows(n).into_iter().any(|(s, e, k)| k == "collapsed" && s <= 50_010 && e >= 51_490);
    assert!(rep("hap1"), "{}", bed("hap1"));
    assert!(t.assemblies[0].median_ratio.is_some_and(|m| (0.95..=1.05).contains(&m)), "{:?}", t.assemblies[0]);
    if two {
        assert!(rep("hap2"), "{}", bed("hap2"));
        // hap2's own region, assembled twice: 73,500..78,500
        assert!(rows("hap2").iter().any(|(s, e, k)| k == "expanded" && *s <= 73_510 && *e >= 78_490), "{}", bed("hap2"));
        assert!(!rows("hap1").iter().any(|r| r.2 == "expanded"), "{}", bed("hap1"));
    } else {
        // alone, hap1's own region is at half the depth of both haplotypes,
        // but held once, so not expanded (as heterozygous k-mers in one
        // assembly of a diploid)
        assert!(!rows("hap1").iter().any(|r| r.2 == "expanded"), "{}", bed("hap1"));
        // (the collapsed repeat's positions are off; few others)
        let s = &t.assemblies[0];
        assert!(s.off >= 1_000 && s.off * 10 < s.kmers, "{s:?}");
    }
    let _ = std::fs::remove_dir_all(&d);
}

fn first_diff(a: &str, b: &str) -> String {
    for (i, (x, y)) in a.lines().zip(b.lines()).enumerate() {
        if x != y {
            return format!("line {}: got\n{x}\nwant\n{y}", i + 1);
        }
    }
    format!("{} lines, want {}", a.lines().count(), b.lines().count())
}

#[test]
fn track_matches_the_model_two_haplotypes() {
    run("two", true, false);
}

#[test]
fn track_matches_the_model_one_assembly() {
    run("one", false, false);
}

#[test]
fn track_matches_the_model_with_true_counts() {
    run("truth", true, true);
}

#[test]
fn capped_counts_are_never_expanded() {
    // a 50 bp unit 2,000 times, read 30 times: each of its k-mers is
    // counted 60,000 times, kept as 32,767, so r / (c a) is 0.55 though
    // the assembly holds the array as the genome does
    let d = dir("capped");
    let mut rng = Rng(5);
    let (unit, left, right) = (rng.seq(50), rng.seq(2000), rng.seq(2000));
    let genome = [left, unit.repeat(2000), right].concat();
    let c = Counter::new(K).unwrap().count_seqs(vec![&genome; 30]).unwrap();
    c.write_table(d.join("reads"), &TableOptions::default()).unwrap();
    c.write_hist(d.join("reads")).unwrap();
    // the capped counts: not the true ones of the count's side file
    std::fs::remove_file(d.join(".reads.ktab.over")).unwrap();
    fasta(&d.join("asm.fa"), &[("ctg", genome.clone())]);
    let (table, hist) = open_reads(d.join("reads")).unwrap();
    let copy = CopyOptions { window: 10_000, depth: Some(30.), min_score: 1000., ..Default::default() };
    let opts = CompOptions { threads: 1, temp_dir: Some(d.join("tmp")), copy: Some(copy), ..Default::default() };
    let t = comp_files(&table, &hist, &[("asm", d.join("asm.fa"))], d.join("o"), &opts).unwrap().copy.unwrap();
    let s = &t.assemblies[0];
    assert!(s.capped > 90_000, "{s:?}");
    assert_eq!((s.expanded, s.collapsed), (0, 0), "{s:?}");
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn true_counts_from_recount_and_side_file() {
    // the 50 bp unit 2,000 times, read 30 times: its k-mers' true counts
    // are about 60,000, where the table keeps 32,767
    let d = dir("side");
    let mut rng = Rng(5);
    let (unit, left, right) = (rng.seq(50), rng.seq(2000), rng.seq(2000));
    let genome = [left, unit.repeat(2000), right].concat();
    let reads = vec![genome.clone(); 30];
    let c = Counter::new(K).unwrap().count_seqs(&reads).unwrap();
    c.write_table(d.join("reads"), &TableOptions::default()).unwrap();
    c.write_hist(d.join("reads")).unwrap();
    // the count's side file, set aside for now
    let counted = Table::open(d.join("reads")).unwrap().overflow().unwrap().unwrap();
    std::fs::remove_file(d.join(".reads.ktab.over")).unwrap();
    reads_fasta(&d.join("reads.fa"), &reads);
    reads_fasta(&d.join("fewer.fa"), &reads[1..]);
    fasta(&d.join("asm.fa"), &[("ctg", genome.clone())]);
    let (table, hist) = open_reads(d.join("reads")).unwrap();
    let asm = [("asm", d.join("asm.fa"))];
    let copy = CopyOptions { window: 10_000, depth: Some(30.), min_score: 1000., ..Default::default() };
    let opts = |recount: Vec<PathBuf>| CompOptions { threads: 2, temp_dir: Some(d.join("tmp")), copy: Some(copy.clone()), recount, ..Default::default() };
    let read = |p: &str| std::fs::read_to_string(d.join(p)).unwrap();

    // counts at the cap: the array's copies are least values
    let t = comp_files(&table, &hist, &asm, d.join("capped"), &opts(Vec::new())).unwrap().copy.unwrap();
    assert!(t.at_cap == 50 && !t.true_counts && t.assemblies[0].capped > 90_000, "{t:?}");

    // counted again in the reads: every position at one copy, none capped
    let t = comp_files(&table, &hist, &asm, d.join("recount"), &opts(vec![d.join("reads.fa")])).unwrap().copy.unwrap();
    let s = &t.assemblies[0];
    assert!(t.at_cap == 50 && t.true_counts && s.capped == 0 && t.recount.is_none(), "{t:?}");
    assert_eq!((s.collapsed, s.expanded, s.median_ratio), (0, 0, Some(1.)), "{s:?}");
    assert!(s.missing < 100., "{s:?}");
    // the array's windows: 1,999 or 2,000 copies a k-mer, none capped
    let w = read("recount.asm.windows.tsv");
    let row: Vec<&str> = w.lines().find(|l| l.starts_with("ctg\t10000\t20000\t")).unwrap().split('\t').collect();
    let copies: f64 = row[6].parse().unwrap();
    assert!(row[5] == "0" && (1999.0..=2000.0).contains(&copies), "{w}");
    // the phase-1 files are MerquryFK's whatever the counts
    assert_eq!(read("recount.qv"), read("capped.qv"));

    // the wrong reads: refused, naming a k-mer
    let e = comp_files(&table, &hist, &asm, d.join("wrong"), &opts(vec![d.join("fewer.fa")])).unwrap_err().to_string();
    assert!(e.contains("not the reads the table was made from"), "{e}");

    // reads close to the table's (one read more, over the left flank's
    // start): taken, the true counts divided by the median ratio, here 1
    let mut more = reads.clone();
    more.push(genome[..400].to_vec());
    reads_fasta(&d.join("close.fa"), &more);
    let t = comp_files(&table, &hist, &asm, d.join("close"), &opts(vec![d.join("close.fa")])).unwrap().copy.unwrap();
    let m = t.recount.expect("close files");
    assert!(t.true_counts && m.ratio == 1. && m.differ > 0 && (0.75..1.).contains(&m.within), "{m:?}");
    assert_eq!(read("close.asm.windows.tsv"), read("recount.asm.windows.tsv"));
    let stats = read("close.copy.stats");
    assert!(stats.starts_with("# true counts past the cap from --recount files close"), "{stats}");
    assert_eq!(stats.lines().skip(1).collect::<Vec<_>>(), read("recount.copy.stats").lines().collect::<Vec<_>>());

    // the same true counts from the table's side file, with no recount
    let set = KmerList::from_kmers(K, table.iter().filter(|e| e.1 == CAP as u16).map(|(x, _)| (x, 1))).unwrap();
    assert_eq!(set.len(), 50);
    let truth = Counter::new(K).unwrap().threads(2).count_set_exact(KmerSet::List(&set), &[d.join("reads.fa")]).unwrap();
    assert!(truth.iter().all(|&n| (59_000..61_000).contains(&n)), "{truth:?}");
    let over = Overflow::new(K, set.iter().zip(&truth).map(|((x, _), &n)| (x, n as u64))).unwrap();
    assert_eq!(over, counted);
    over.write_for(&table).unwrap();
    let side = d.join(".reads.ktab.over");
    assert!(side.exists());
    let t = comp_files(&table, &hist, &asm, d.join("side"), &opts(Vec::new())).unwrap().copy.unwrap();
    assert!(t.true_counts, "{t:?}");
    for f in ["asm.windows.tsv", "asm.copy.bed", "copy.stats"] {
        assert_eq!(read(&format!("side.{f}")), read(&format!("recount.{f}")), "{f}");
    }
    // a side file that misses one is refused
    Overflow::new(K, over.iter().skip(1)).unwrap().write_for(&table).unwrap();
    let e = comp_files(&table, &hist, &asm, d.join("lack"), &opts(Vec::new())).unwrap_err().to_string();
    assert!(e.contains("lacks 1 of its 50"), "{e}");
    // and goes with the table: writing the table again replaces it
    c.write_table(d.join("reads"), &TableOptions::default()).unwrap();
    assert_eq!(Table::open(d.join("reads")).unwrap().overflow().unwrap(), Some(over));

    // the command line: --recount with the track, its files checked
    let cli = |args: &[&str]| std::process::Command::new(env!("CARGO_BIN_EXE_mmkt")).args(args).current_dir(&d).env("MM_LOG", "quiet").output().unwrap();
    let o = cli(&["comp", "reads", "asm.fa", "-o", "cli", "--windows", "10k", "--depth", "30", "-T", "2", "--tmp", "tmp", "--recount", "reads.fa"]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    assert_eq!(read("cli.asm.windows.tsv").lines().skip(1).collect::<Vec<_>>(), read("recount.asm.windows.tsv").lines().collect::<Vec<_>>());
    assert!(!cli(&["comp", "reads", "asm.fa", "-o", "cli2", "--recount", "reads.fa"]).status.success());
    assert!(!cli(&["comp", "reads", "asm.fa", "-o", "cli2", "--windows", "10k", "--recount", "nosuch.fa"]).status.success());
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn track_refuses_bad_options() {
    let d = dir("bad");
    let c = Counter::new(K).unwrap().count_seqs([b"ACGTTGCAAGGCTTAGCCATGCAGTACGGT"]).unwrap();
    c.write_table(d.join("r"), &TableOptions::default()).unwrap();
    c.write_hist(d.join("r")).unwrap();
    fasta(&d.join("a.fa"), &[("x", b"ACGTTGCAAGGCTTAGCCATGCAGTACGGT".to_vec())]);
    let (table, hist) = open_reads(d.join("r")).unwrap();
    let asm = [("a", d.join("a.fa"))];
    for (copy, what) in [
        (CopyOptions { window: 0, depth: Some(10.), min_score: 1., ..Default::default() }, "window"),
        (CopyOptions { window: 10, depth: Some(-1.), min_score: 1., ..Default::default() }, "depth"),
        (CopyOptions { window: 10, depth: Some(f64::NAN), min_score: 1., ..Default::default() }, "depth"),
        // a histogram without a peak
        (CopyOptions { window: 10, depth: None, min_score: 1., ..Default::default() }, "depth"),
    ] {
        let opts = CompOptions { threads: 1, temp_dir: Some(d.join("tmp")), copy: Some(copy), ..Default::default() };
        let e = comp_files(&table, &hist, &asm, d.join("o"), &opts).unwrap_err().to_string();
        assert!(e.contains(what), "{e}");
    }
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn cli_writes_the_track_with_provenance() {
    let d = dir("cli");
    let g = Rng(7).seq(5000);
    let c = Counter::new(K).unwrap().count_seqs(vec![&g; 10]).unwrap();
    c.write_table(d.join("reads"), &TableOptions::default()).unwrap();
    c.write_hist(d.join("reads")).unwrap();
    fasta(&d.join("asm.fa"), &[("ctg", g.clone())]);
    let run = |args: &[&str]| {
        std::process::Command::new(env!("CARGO_BIN_EXE_mmkt")).args(args).current_dir(&d).env("MM_LOG", "quiet").env_remove("MM_NO_PROVENANCE").output().unwrap()
    };
    let o = run(&["comp", "reads", "asm.fa", "-o", "out", "--windows", "1k", "--depth", "10", "-T", "1", "--tmp", "tmp"]);
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    for f in ["out.asm.windows.tsv", "out.asm.copy.bed", "out.copy.stats"] {
        let s = std::fs::read_to_string(d.join(f)).unwrap();
        assert!(s.starts_with("#mm {"), "{f}: {s}");
    }
    // MerquryFK's files never have it
    assert!(std::fs::read_to_string(d.join("out.qv")).unwrap().starts_with("Assembly\t"));
    // 4,980 positions in windows of 1,000, each at one copy
    let w = std::fs::read_to_string(d.join("out.asm.windows.tsv")).unwrap();
    assert_eq!(w.lines().count(), 2 + 5, "{w}");
    assert!(w.ends_with("ctg\t4000\t4980\t980\t0\t0\t1.00\t1.000\t0.0000\t0.0\n"), "{w}");
    // --depth needs --windows or --organelle; --min-score needs --windows
    assert!(!run(&["comp", "reads", "asm.fa", "-o", "out2", "--depth", "10"]).status.success());
    assert!(!run(&["comp", "reads", "asm.fa", "-o", "out2", "--organelle", "--min-score", "10"]).status.success());
    let _ = std::fs::remove_dir_all(&d);
}

#[test]
fn cli_finds_an_organelle_insertion() {
    let d = dir("cli_organelle");
    let mut rng = Rng(11);
    let (left, mito, right) = (rng.seq(3000), rng.seq(4000), rng.seq(3000));
    // a nuclear sequence holding 1,000 bases of the mitochondrion
    let nuclear = [&left[..], &mito[1000..2000], &right[..]].concat();
    // 10 reads of the nucleus to 200 of the mitochondrion
    let mut reads = vec![&nuclear; 10];
    reads.extend(vec![&mito; 200]);
    let c = Counter::new(K).unwrap().count_seqs(reads).unwrap();
    c.write_table(d.join("reads"), &TableOptions::default()).unwrap();
    c.write_hist(d.join("reads")).unwrap();
    fasta(&d.join("asm.fa"), &[("ctg", nuclear.clone())]);
    fasta(&d.join("mito.fa"), &[("chrM", mito.clone())]);
    let o = std::process::Command::new(env!("CARGO_BIN_EXE_mmkt"))
        .args(["comp", "reads", "asm.fa", "-o", "out", "--organelle-seqs", "mito.fa", "--depth", "10", "-T", "1", "--tmp", "tmp"])
        .current_dir(&d)
        .env("MM_LOG", "quiet")
        .env_remove("MM_NO_PROVENANCE")
        .output()
        .unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    // no copy-number track without --windows
    assert!(!d.join("out.asm.windows.tsv").exists());
    let tsv = std::fs::read_to_string(d.join("out.asm.organelle.tsv")).unwrap();
    let bed = std::fs::read_to_string(d.join("out.asm.organelle.bed")).unwrap();
    assert!(tsv.starts_with("#mm {") && bed.starts_with("#mm {"), "{tsv}{bed}");
    let row: Vec<&str> = tsv.lines().nth(2).unwrap().split('\t').collect();
    assert_eq!((row[0], row[1], row[7]), ("ctg", "7000", "nuclear"), "{tsv}");
    let stretches: Vec<Vec<&str>> = bed.lines().filter(|l| !l.starts_with('#')).map(|l| l.split('\t').collect()).collect();
    assert_eq!(stretches.len(), 1, "{bed}");
    let s = &stretches[0];
    let (start, end): (usize, usize) = (s[1].parse().unwrap(), s[2].parse().unwrap());
    assert!(s[0] == "ctg" && start.abs_diff(3000) <= 1 && end.abs_diff(4000) <= 1, "{bed}");
    // the reads of the nucleus cross both ends
    assert_eq!((s[3], s[8], s[11]), ("insertion", "supported", "supported"), "{bed}");
    let _ = std::fs::remove_dir_all(&d);
}
