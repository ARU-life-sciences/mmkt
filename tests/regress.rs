//! Regression tests for inputs and command lines FastK mishandles (see
//! notes/fastk_review.md, FK-nn / M-n). The inputs are generated here, under
//! cargo's per-target temp dir, so no data files are kept in the repo.

use mmkt::{Counter, Counts, Histogram, ProfileOptions, Profiles, Sequences, Table, TableOptions};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

/// Table-writing options with `n` part files.
fn parts(n: usize) -> TableOptions {
    TableOptions { parts: n, ..Default::default() }
}

const K: usize = 21;

fn dir(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join("regress").join(name);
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

fn assert_same(a: &Counts, b: &Counts) {
    assert_eq!(a.histogram(), b.histogram());
    assert!(a.iter().eq(b.iter()), "k-mer counts differ");
}

/// A gzip member with stored (uncompressed) deflate blocks.
fn gzip(data: &[u8]) -> Vec<u8> {
    let mut crc = !0u32;
    for &b in data {
        crc ^= b as u32;
        for _ in 0..8 {
            crc = if crc & 1 == 1 { (crc >> 1) ^ 0xedb8_8320 } else { crc >> 1 };
        }
    }
    let mut out = vec![0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 0xff];
    let chunks: Vec<&[u8]> = if data.is_empty() { vec![&[]] } else { data.chunks(65535).collect() };
    for (i, c) in chunks.iter().enumerate() {
        out.push((i + 1 == chunks.len()) as u8);
        out.extend((c.len() as u16).to_le_bytes());
        out.extend((!(c.len() as u16)).to_le_bytes());
        out.extend(*c);
    }
    out.extend((!crc).to_le_bytes());
    out.extend((data.len() as u32).to_le_bytes());
    out
}

/// FK-04: a FASTA without a final newline keeps its last record, and is not
/// fused with the next file's first record.
#[test]
fn fasta_without_final_newline() {
    let d = dir("nonl");
    let s = &mut 1u64;
    let (a, b, c) = (dna(180, s), dna(180, s), dna(180, s));
    std::fs::write(d.join("nonl.fa"), format!(">a\n{a}")).unwrap();
    std::fs::write(d.join("second.fa"), format!(">b\n{b}\n>c\n{c}\n")).unwrap();
    let files = [d.join("nonl.fa"), d.join("second.fa")];
    let seqs = Sequences::read_files(&files, 2).unwrap();
    assert_eq!(seqs.len(), 3);
    let counter = Counter::new(K).unwrap().threads(2);
    assert_same(&counter.count(&seqs).unwrap(), &counter.count_seqs([&a, &b, &c]).unwrap());
}

/// FK-10: CRLF line ends are not bases.
#[test]
fn crlf_line_ends() {
    let d = dir("crlf");
    let s = &mut 2u64;
    let (a, b) = (dna(250, s), dna(110, s));
    std::fs::write(d.join("crlf.fa"), format!(">a\r\n{}\r\n{}\r\n>b\r\n{b}\r\n", &a[..100], &a[100..])).unwrap();
    let seqs = Sequences::read_files(&[d.join("crlf.fa")], 1).unwrap();
    let counter = Counter::new(K).unwrap().threads(1);
    let counts = counter.count(&seqs).unwrap();
    assert_same(&counts, &counter.count_seqs([&a, &b]).unwrap());
    counts.write_profiles(&seqs, d.join("p"), &ProfileOptions { parts: 1, ..Default::default() }).unwrap();
    let p = Profiles::open(d.join("p")).unwrap();
    assert_eq!(p.get(0).unwrap().len(), a.len() - K + 1);
    assert_eq!(p.get(1).unwrap().len(), b.len() - K + 1);
}

/// FK-03: FASTQ with `+name` separators and quality lines starting with '@'
/// gives the same counts at any thread count.
#[test]
fn fastq_plus_name_and_at_quality() {
    let d = dir("plusname");
    let s = &mut 3u64;
    let reads: Vec<String> = (0..2000).map(|_| dna(150, s)).collect();
    let mut fq = String::new();
    for (i, r) in reads.iter().enumerate() {
        fq += &format!("@SRR1.{i} {i} length=150\n{r}\n+SRR1.{i} {i} length=150\n@{}\n", "I".repeat(149));
    }
    std::fs::write(d.join("r.fq"), &fq).unwrap();
    let want = Counter::new(K).unwrap().threads(1).count_seqs(&reads).unwrap();
    for t in [1, 2, 4] {
        assert_same(&Counter::new(K).unwrap().threads(t).count_files(&[d.join("r.fq")]).unwrap(), &want);
    }
}

/// FK-01, FK-05: several gzipped inputs (between T and 2T of them) plus a
/// file of another type count correctly, and the inputs are left alone.
#[test]
fn many_gz_and_mixed_inputs() {
    let d = dir("gz");
    let s = &mut 4u64;
    let mut files = Vec::new();
    let mut all = Vec::new();
    for i in 0..6 {
        let reads: Vec<String> = (0..50).map(|_| dna(120, s)).collect();
        let fq: String = reads.iter().enumerate().map(|(j, r)| format!("@r{i}.{j}\n{r}\n+\n{}\n", "I".repeat(120))).collect();
        let p = d.join(format!("r{i}.fq.gz"));
        std::fs::write(&p, gzip(fq.as_bytes())).unwrap();
        files.push(p);
        all.extend(reads);
    }
    let last = dna(300, s);
    std::fs::write(d.join("x.fa"), format!(">x\n{last}\n")).unwrap();
    files.push(d.join("x.fa"));
    all.push(last);
    let before: Vec<Vec<u8>> = files.iter().map(|f| std::fs::read(f).unwrap()).collect();
    let got = Counter::new(K).unwrap().threads(4).count_files(&files).unwrap();
    assert_same(&got, &Counter::new(K).unwrap().threads(1).count_seqs(&all).unwrap());
    let after: Vec<Vec<u8>> = files.iter().map(|f| std::fs::read(f).unwrap()).collect();
    assert!(before == after, "inputs changed");
}

/// FK-06, FK-16: inputs with no k-mer (all N, reads shorter than k, empty)
/// give valid empty outputs, and `Tabex -A` prints nothing for them. As in
/// FastK, a profile has a (zero) value per k-mer position, so the all-N
/// read's has 480 zeros and the short reads' are empty.
#[test]
fn inputs_without_kmers() {
    let d = dir("nokmers");
    std::fs::write(d.join("onlyN.fa"), format!(">n\n{}\n", "N".repeat(500))).unwrap();
    std::fs::write(d.join("short.fa"), ">s1\nACGTACGT\n>s2\nACGTACGTACGTACGTACGT\n").unwrap();
    std::fs::write(d.join("empty.fa"), "").unwrap();
    for (name, lens) in [("onlyN", vec![500 - K + 1]), ("short", vec![0, 0]), ("empty", vec![])] {
        let records = lens.len();
        let seqs = Sequences::read_files(&[d.join(format!("{name}.fa"))], 2).unwrap();
        assert_eq!(seqs.len(), records, "{name}");
        let c = Counter::new(K).unwrap().threads(2).count(&seqs).unwrap();
        assert_eq!(c.histogram().distinct(), 0, "{name}");
        let prefix = d.join(name);
        c.write_hist(&prefix).unwrap();
        c.write_table(&prefix, &parts(2)).unwrap();
        c.write_profiles(&seqs, &prefix, &ProfileOptions { parts: 2, ..Default::default() }).unwrap();
        assert_eq!(Histogram::open(&prefix).unwrap().distinct(), 0);
        let t = Table::open(&prefix).unwrap();
        assert_eq!(t.len(), 0);
        let mut out = Vec::new();
        mmkt::print_table(&mut out, &t, .., 1, mmkt::TableStyle::Ascii).unwrap();
        assert!(out.is_empty(), "{name}: Tabex -A printed {:?}", String::from_utf8_lossy(&out));
        let p = Profiles::open(&prefix).unwrap();
        assert_eq!(p.len(), records);
        for (i, &n) in lens.iter().enumerate() {
            let v = p.get(i).unwrap();
            assert!(v.len() == n && v.iter().all(|&x| x == 0), "{name} read {i}");
        }
    }
}

/// FK-18: a file that is not a histogram is refused, not misread.
#[test]
fn histogram_length_is_checked() {
    let d = dir("badhist");
    let c = Counter::new(K).unwrap().count_seqs([dna(500, &mut 5u64)]).unwrap();
    c.write_table(d.join("t"), &parts(1)).unwrap();
    std::fs::copy(d.join("t.ktab"), d.join("bogus.hist")).unwrap();
    assert!(Histogram::open(d.join("bogus")).is_err());
    std::fs::write(d.join("trunc.hist"), b"hello").unwrap();
    assert!(Histogram::open(d.join("trunc")).is_err());
    c.write_hist(d.join("good")).unwrap();
    let mut b = std::fs::read(d.join("good.hist")).unwrap();
    b.extend([0u8; 8]);
    std::fs::write(d.join("long.hist"), b).unwrap();
    assert!(Histogram::open(d.join("long")).is_err());
}

/// A rewrite with fewer parts leaves no stale parts behind.
#[test]
fn rewrite_removes_stale_parts() {
    let d = dir("rewrite");
    let c = Counter::new(K).unwrap().count_seqs([dna(5000, &mut 6u64)]).unwrap();
    c.write_table(d.join("t"), &parts(4)).unwrap();
    assert!(d.join(".t.ktab.4").exists());
    c.write_table(d.join("t"), &parts(2)).unwrap();
    assert!(!d.join(".t.ktab.3").exists() && !d.join(".t.ktab.4").exists());
    assert_eq!(Table::open(d.join("t")).unwrap().len(), c.len());
}

/// Runs the FastK program `prog`'s command line (FastK, Tabex, ...) as
/// `mmkt compat CMD ...` in `d`.
fn run(d: &Path, prog: &str, args: &[&str], stdin: Option<&[u8]>) -> (bool, String, String) {
    let sub = match prog {
        "FastK" => "count",
        "Histex" => "hist",
        "Tabex" => "table",
        "Profex" => "prof",
        "Logex" => "combine",
        "Fastmerge" => "merge",
        _ => panic!("no compat command for {prog}"),
    };
    let mut all = vec!["compat", sub];
    all.extend_from_slice(args);
    mmkt(d, &all, stdin)
}

/// Runs `mmkt ARGS` in `d`.
fn mmkt(d: &Path, args: &[&str], stdin: Option<&[u8]>) -> (bool, String, String) {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_mmkt"));
    cmd.args(args).current_dir(d).stdout(Stdio::piped()).stderr(Stdio::piped());
    cmd.stdin(if stdin.is_some() { Stdio::piped() } else { Stdio::null() });
    let mut child = cmd.spawn().unwrap();
    if let Some(input) = stdin {
        use std::io::Write;
        // the program may exit before reading its input (an argument error)
        let _ = child.stdin.take().unwrap().write_all(input);
    }
    let o = child.wait_with_output().unwrap();
    (o.status.success(), String::from_utf8_lossy(&o.stdout).into(), String::from_utf8_lossy(&o.stderr).into())
}

/// M-1, M-5, FK-07, FK-08, FK-09, FK-22: command-line behaviour.
#[test]
fn command_lines() {
    let d = dir("cli");
    let seq = dna(400, &mut 7u64);
    std::fs::write(d.join("x.fa"), format!(">x\n{seq}\n")).unwrap();
    let ls = || -> Vec<String> {
        let mut v: Vec<String> = std::fs::read_dir(&d).unwrap().map(|e| e.unwrap().file_name().to_string_lossy().into()).collect();
        v.sort();
        v
    };

    // stdin needs -N (else ./-.hist)
    let (ok, _, err) = run(&d, "FastK", &["-k21", "-t1", "-"], Some(format!(">x\n{seq}\n").as_bytes()));
    assert!(!ok && err.contains("-N"), "{err}");
    assert!(!ls().iter().any(|f| f.contains('-')));
    let (ok, _, err) = run(&d, "FastK", &["-k21", "-t1", "-Nsin", "-"], Some(format!(">x\n{seq}\n").as_bytes()));
    assert!(ok, "{err}");

    // -N with an output extension, or no file name, is refused
    assert!(!run(&d, "FastK", &["-k21", "-t1", "-Nfoo.ktab", "x.fa"], None).0);
    assert!(!run(&d, "FastK", &["-k21", "-t1", "-Nod/", "x.fa"], None).0);

    // -p:TABLE takes k from the table; a wrong -k is still an error
    assert!(run(&d, "FastK", &["-p:sin", "-Npk", "x.fa"], None).0);
    assert!(d.join("pk.prof").exists());
    assert!(!run(&d, "FastK", &["-k23", "-p:sin", "-Npk23", "x.fa"], None).0);

    // a failed run keeps the previous outputs
    let (ok, _, _) = run(&d, "FastK", &["-k21", "-t1", "-Nsin", "missing.fa"], None);
    assert!(!ok && d.join("sin.ktab").exists() && d.join("sin.hist").exists());

    // Logex: overwrites without asking (stdin closed), and a missing output
    // directory is an error, not a crash
    assert!(run(&d, "Logex", &["lx=A|+B", "sin", "sin"], None).0);
    let (ok, _, err) = run(&d, "Logex", &["lx=A|+B", "sin", "sin"], None);
    assert!(ok, "{err}");
    let (ok, _, err) = run(&d, "Logex", &["nodir/lx=A|+B", "sin", "sin"], None);
    assert!(!ok && err.contains("nodir"), "{err}");

    // native: --out drops an output extension; one part by default
    let mmkt = env!("CARGO_BIN_EXE_mmkt");
    let o = Command::new(mmkt).args(["count", "-k", "21", "-t", "-T", "4", "-o", "nat.ktab", "x.fa"]).current_dir(&d).output().unwrap();
    assert!(o.status.success());
    assert!(d.join("nat.ktab").exists() && d.join(".nat.ktab.1").exists() && !d.join(".nat.ktab.2").exists());
    assert!(!d.join("nat.ktab.hist").exists() && d.join("nat.hist").exists());
}

/// Fuzz S1: bytes inside FASTA sequence lines that are not bases (space,
/// tab, control, non-ASCII) break k-mers, as in FastK, rather than being
/// skipped (which joined the bases either side); CRLF ends are still
/// stripped and a FASTQ line keeps such bytes too.
#[test]
fn non_base_bytes_inside_lines() {
    let d = dir("nonbase");
    let (a, b) = (dna(300, &mut 11u64), dna(300, &mut 12u64));
    let count = |name: &str, text: &[u8]| -> Counts {
        let p = d.join(name);
        std::fs::write(&p, text).unwrap();
        Counter::new(K).unwrap().count_files(&[&p]).unwrap()
    };
    let with_n = count("n.fa", format!(">x\n{a}N{b}\n").as_bytes());
    for sep in [&b" "[..], b"\t", b"\x0b", b"\x00", b"\x01", b"\xc3\xa9"] {
        let mut t = format!(">x\n{a}").into_bytes();
        t.extend_from_slice(sep);
        t.extend_from_slice(format!("{b}\n").as_bytes());
        let c = count("s.fa", &t);
        assert_same(&c, &with_n);
    }
    // a whitespace-only line inside a record is a non-base too
    assert_same(&count("w.fa", format!(">x\n{a}\n \n{b}\n").as_bytes()), &with_n);
    // CRLF line ends join the lines (FK-10), a space at a line end does not
    let joined = count("j.fa", format!(">x\n{a}{b}\n").as_bytes());
    assert_same(&count("crlf.fa", format!(">x\r\n{a}\r\n{b}\r\n").as_bytes()), &joined);
    assert_same(&count("sp.fa", format!(">x\n{a} \n{b}\n").as_bytes()), &with_n);
    let q = "I".repeat(601);
    assert_same(&count("q.fq", format!("@x\n{a} {b}\n+\n{q}\n").as_bytes()), &with_n);
}

/// Fuzz X1: a Logex or merge output named like one of the inputs is
/// refused (it was truncated while memory-mapped: SIGBUS, input lost).
#[test]
fn outputs_that_are_inputs_are_refused() {
    use mmkt::combine::{combine, Assignment, CombineOptions};
    use mmkt::merge::{merge, MergeOptions};
    let d = dir("outin");
    for (n, s) in [("x", 1u64), ("y", 2)] {
        Counter::new(K).unwrap().count_seqs([dna(500, &mut s.clone()).as_bytes()]).unwrap().write_table(d.join(n), &parts(2)).unwrap();
    }
    let before = std::fs::read(d.join(".x.ktab.1")).unwrap();
    let tables = [Table::open(d.join("x")).unwrap(), Table::open(d.join("y")).unwrap()];
    let a = Assignment::parse(&format!("{}=A|+B", d.join("x").display()), 2).unwrap();
    let opts = CombineOptions { histogram: None, table: true, threads: 2 };
    let e = combine(&[a], &tables, &opts).unwrap_err().to_string();
    assert!(e.contains("one of the input tables"), "{e}");
    // through another path to the same file
    let a = Assignment::parse(&format!("{}/./x.ktab=A|+B", d.display()), 2).unwrap();
    assert!(combine(&[a], &tables, &opts).is_err());
    let m = MergeOptions { histogram: false, ..Default::default() };
    assert!(merge(d.join("y"), &tables, &m).is_err());
    assert_eq!(std::fs::read(d.join(".x.ktab.1")).unwrap(), before);
    assert_eq!(Table::open(d.join("x")).unwrap().len(), tables[0].len());
    // a histogram-only run may reuse the name
    let a = Assignment::parse(&format!("{}=A|+B", d.join("x").display()), 2).unwrap();
    combine(&[a], &tables, &CombineOptions { histogram: Some(1..=100), table: false, threads: 2 }).unwrap();
}

/// Fuzz K1, T1, A1, H2: a decreasing .ktab index is refused; Tabex ranges
/// ending before they start list nothing; print_profiles refuses reads out of
/// range; a huge Logex histogram range costs one histogram (and reads back).
#[test]
fn corrupt_tables_and_odd_ranges() {
    use mmkt::combine::{combine, Assignment, CombineOptions};
    let d = dir("odd");
    let c = Counter::new(5).unwrap().count_seqs([b"acgtacgatcgatcgatgctagctagcatcgatcgactagcatcgatcg".as_slice()]).unwrap();
    c.write_table(d.join("t"), &parts(2)).unwrap();
    c.write_profiles(&Sequences::from_iter([b"acgtacgatcgatcga".as_slice()]), d.join("p"), &ProfileOptions { parts: 1, ..Default::default() }).unwrap();
    let t = Table::open(d.join("t")).unwrap();
    let (ok, s, _) = run(&d, "Tabex", &["t", "5-3"], None);
    assert!(ok && s.contains("Opening 5-mer table") && !s.contains("Nothing") && s.lines().count() <= 2, "{s}");
    let (ok, s, _) = run(&d, "Tabex", &["-A", "t", "3--2"], None);
    assert!(ok && s.is_empty(), "{s}");
    let (ok, s, e) = run(&d, "Tabex", &["-A", "t", "gg-gg"], None);
    assert!(ok && s.is_empty() && e.contains("Nothing found"), "{s} {e}");
    let p = Profiles::open(d.join("p")).unwrap();
    assert_eq!(p.len(), 1);
    assert!(mmkt::print_profiles(&mut Vec::new(), &p, [1], mmkt::ProfStyle::Ascii, false).is_err());
    assert!(mmkt::print_profiles(&mut Vec::new(), &p, 0..2, mmkt::ProfStyle::Ascii, false).is_err());
    assert!(p.get(1).is_err() && p.encoded(1).is_none() && t.entry(t.len()).is_none());
    // Logex -h1:2000000 at 4 threads, two assignments
    let a = Assignment::parse(&format!("{}=A", d.join("h1").display()), 1).unwrap();
    let b = Assignment::parse(&format!("{}=A|+A", d.join("h2").display()), 1).unwrap();
    let h = combine(&[a, b], std::slice::from_ref(&t), &CombineOptions { histogram: Some(1..=2_000_000), table: false, threads: 4 }).unwrap();
    assert_eq!(h[0].as_ref().unwrap().distinct(), t.len() as i64);
    assert_eq!(std::fs::metadata(d.join("h1.hist")).unwrap().len(), 28 + 8 * 2_000_000);
    let back = Histogram::open(d.join("h1")).unwrap();
    assert_eq!((back.high(), back.name()), (2_000_000, "h1"));
    assert_eq!(&back, h[0].as_ref().unwrap());
    // a stub whose index decreases
    let stub = d.join("t.ktab");
    let mut s = std::fs::read(&stub).unwrap();
    let at = 16 + 8 * 40;
    s[at..at + 8].copy_from_slice(&(1u64 << 33).to_le_bytes());
    std::fs::write(&stub, s).unwrap();
    let e = Table::open(d.join("t")).err().unwrap().to_string();
    assert!(e.contains("monotone"), "{e}");
}

/// Logex bins an expression's count where it falls even past 32767 (a sum
/// of two counts can reach 65534); only the table entry is clipped. mmkt
/// had put such counts in bin 32768 (found by the Logex fuzzer, -H2:40000).
#[test]
fn logex_sums_past_32767_are_binned() {
    use mmkt::combine::{combine, Assignment, CombineOptions};
    let d = dir("logex_sums");
    let poly = vec![b'a'; 20_004];
    let c = Counter::new(5).unwrap().count_seqs([poly.as_slice(), b"acgtacgtagctagctag".as_slice()]).unwrap();
    c.write_table(d.join("t"), &parts(2)).unwrap();
    let t = Table::open(d.join("t")).unwrap();
    for threads in [1, 3] {
        let a = Assignment::parse(&format!("{}=A|+A", d.join("s").display()), 1).unwrap();
        let h = combine(&[a], std::slice::from_ref(&t), &CombineOptions { histogram: Some(2..=50_000), table: true, threads }).unwrap();
        let h = h[0].as_ref().unwrap();
        assert_eq!((h.get(40_000), h.get(32_768), h.get(50_000)), (1, 0, 0), "threads {threads}");
        let s = Table::open(d.join("s")).unwrap();
        assert_eq!(s.get("aaaaa".parse().unwrap()), Some(32767));
        // with the top at 32767 the sum is in the open top bin, as before
        let a = Assignment::parse(&format!("{}=A|+A", d.join("s").display()), 1).unwrap();
        let h = combine(&[a], std::slice::from_ref(&t), &CombineOptions { histogram: Some(2..=32_767), table: false, threads }).unwrap();
        assert_eq!(h[0].as_ref().unwrap().get(32_767), 1);
    }
}

/// Fuzz E1-E4, T2: FastK's messages and option handling in `mmkt compat`.
#[test]
fn shim_messages() {
    let d = dir("shim");
    std::fs::write(d.join("a.fa"), ">a\nacgtacgatcgatcgatgctagctagcatcgatcgactagcatcgatcgatcg\n").unwrap();
    assert!(run(&d, "FastK", &["-k5", "-t1", "-p", "-Nt", "a.fa"], None).0);
    let err = |prog: &str, args: &[&str]| -> String {
        let (ok, _, e) = run(&d, prog, args, None);
        assert!(!ok, "{prog} {args:?} succeeded");
        e
    };
    assert_eq!(err("FastK", &["-kx", "a.fa"]), "mmkt: -k 'x' argument is not an integer\n");
    assert_eq!(err("Tabex", &["-tt", "t"]), "mmkt: -t 't' argument is not an integer\n");
    assert_eq!(err("FastK", &["-T0", "a.fa"]), "mmkt: Number of threads must be positive (0)\n");
    assert!(err("FastK", &["-T100000", "a.fa"]).contains("at most 4096"));
    assert_eq!(err("Histex", &["-h40000", "t"]), "mmkt: Histogram count 40000 is out of range\n");
    assert_eq!(err("Histex", &["-h-3", "t"]), "mmkt: Histogram count -3 is out of range\n");
    assert_eq!(err("Logex", &["-hx", "o=A", "t"]), "\nmmkt: Syntax of -h option invalid -h[<int(1)>:]<int>\n");
    assert_eq!(err("Logex", &["-h3:4294967298", "o=A", "t"]), "\nmmkt: Histogram range is invalid\n");
    assert!(err("Logex", &["-H", "m=A[1-] [2-]", "t"]).contains("Do not recognize this operator"));
    // Tabex -C checks a range; Profex prints good reads before a bad one
    let (ok, out, _) = run(&d, "Tabex", &["-C", "t", "3-10"], None);
    assert!(ok && out.contains("Table is OK"), "{out}");
    let (ok, out, e) = run(&d, "Profex", &["-A", "t", "1", "0"], None);
    assert!(!ok && out.starts_with("Read\t1\n") && e.contains("Id 0 is out of range"), "{out} {e}");
}

/// The native command lines: optional values need '=' so they never take
/// the next argument (`count -t reads.fa`, `combine --hist 'x=A-B' a b`),
/// FastK's `-t3` still works, a missing input is named with the OS's
/// message, and `mmkt compat` takes FastK's `-h` as Histex does.
#[test]
fn native_command_lines() {
    let d = dir("native");
    let seq = dna(400, &mut 11u64);
    std::fs::write(d.join("x.fa"), format!(">x\n{seq}\n>y\n{seq}{seq}\n")).unwrap();
    assert!(mmkt(&d, &["count", "-k", "21", "-t", "x.fa", "-T", "2"], None).0);
    let all = Table::open(d.join("x")).unwrap();
    assert!(!all.is_empty() && all.min_count() == 1);
    for t in ["-t3", "-t=3", "--table=3"] {
        assert!(mmkt(&d, &["count", "-k", "21", t, "-o", "x3", "x.fa"], None).0, "{t}");
        let t3 = Table::open(d.join("x3")).unwrap();
        assert_eq!(t3.len(), all.iter().filter(|&(_, c)| c >= 3).count(), "{t}");
    }
    let (ok, _, err) = mmkt(&d, &["count", "-k", "21", "--table", "3", "x.fa"], None);
    assert!(!ok && err.contains("3: No such file or directory"), "{err}");
    assert!(mmkt(&d, &["combine", "--hist", "both=A&.B", "x", "x3"], None).0);
    assert!(d.join("both.ktab").exists() && d.join("both.hist").exists());
    assert!(mmkt(&d, &["combine", "--hist=2:9", "--hist-only", "h=A-B", "x", "x3"], None).0);
    assert!(d.join("h.hist").exists() && !d.join("h.ktab").exists());
    assert_eq!(Histogram::open(d.join("h.hist")).unwrap().high(), 9);
    // windows checks its input before writing anything
    let (ok, out, err) = mmkt(&d, &["windows", "nofile.fa", "x", "-w", "10"], None);
    assert!(!ok && out.is_empty() && err.contains("nofile.fa: No such file"), "{out} {err}");
    // FastK names are gone; compat takes FastK's syntax
    assert!(!mmkt(&d, &["logex", "a=A", "x"], None).0);
    let (ok, fk, _) = mmkt(&d, &["compat", "hist", "-h1:5", "-A", "x"], None);
    assert!(ok && fk == "1\t20\n3\t380\n", "{fk}");
    let (ok, out, _) = mmkt(&d, &["hist", "-A", "-r", "5", "x"], None);
    assert!(ok && out == fk, "{out}");
    let (_, out, _) = mmkt(&d, &["compat", "hist", "--help"], None);
    assert!(out.contains("Histex option"), "{out}");
}

/// A table stub that is short, the wrong length for its index, or whose
/// index decreases or passes the total is refused (the index is read and
/// checked in parallel pieces).
#[test]
fn corrupt_stubs_are_refused() {
    let d = dir("stubs");
    // 300k distinct 21-mers: a 2-byte index of 65,536 entries
    let c = Counter::new(K).unwrap().count_seqs([dna(300_000, &mut 9u64)]).unwrap();
    let prefix = d.join("t");
    c.write_table(&prefix, &parts(2)).unwrap();
    let stub = d.join("t.ktab");
    let good = std::fs::read(&stub).unwrap();
    assert_eq!(good.len(), 16 + 8 * 65536);
    assert_eq!(Table::open(&prefix).unwrap().len() as u64, c.len() as u64);
    let refused = |bytes: &[u8], why: &str| {
        std::fs::write(&stub, bytes).unwrap();
        let e = Table::open(&prefix).err().unwrap_or_else(|| panic!("{why}: opened"));
        assert!(e.to_string().contains(why), "{why}: {e}");
    };
    refused(&good[..10], "too short");
    refused(&good[..good.len() - 8], "does not match its index size");
    let entry = |i: usize| 16 + 8 * i;
    for at in [1usize, 40_000, 65_534] {
        let mut bad = good.clone();
        let v = u64::from_le_bytes(bad[entry(at - 1)..entry(at)].try_into().unwrap());
        assert!(v > 0, "entry {}", at - 1);
        bad[entry(at)..entry(at + 1)].copy_from_slice(&(v - 1).to_le_bytes());
        refused(&bad, "not monotone");
    }
    let mut bad = good.clone();
    let last = bad.len() - 8;
    let total = u64::from_le_bytes(bad[last..].try_into().unwrap());
    bad[entry(30_000)..entry(30_001)].copy_from_slice(&(total + 1).to_le_bytes());
    refused(&bad, "not monotone");
    std::fs::write(&stub, &good).unwrap();
    assert!(Table::open(&prefix).is_ok());
    std::fs::remove_dir_all(&d).unwrap();
}
