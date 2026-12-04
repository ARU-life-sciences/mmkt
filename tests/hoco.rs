//! FastK's `-c` (homopolymer compression) and `-bc` (a prefix of each
//! sequence ignored): reads, counts, tables and profiles of a small input
//! worked out by hand, from FASTA, FASTQ, gzip and stdin, through the
//! library and the command line. (The same cases were checked against
//! FastK itself with bench/compare_hoco.sh.)

use mmkt::{Counter, Counts, KmerCounts, ProfileOptions, Profiles, ReadOptions, Sequences, Table, TableOptions};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

fn dir(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join("hoco").join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// Runs of upper case broken by lower case, a run of N, runs across a line
/// break, and a record shorter than k.
const RECORDS: [&str; 3] = ["AAAACCCGGTTTAaAaCCNNNNGGTACGTTTTTT", "acgtacgtaaccggtt", "ACG"];

/// The records as FASTA (b wrapped inside its run of c), FASTQ and BGZF
/// FASTA, in `d`.
fn inputs(d: &Path) -> Vec<PathBuf> {
    let fa = format!(">a\n{}\n>b\n{}\n{}\n>c\n{}\n", RECORDS[0], &RECORDS[1][..11], &RECORDS[1][11..], RECORDS[2]);
    let fq: String = ["a", "b", "c"].iter().zip(RECORDS).map(|(n, s)| format!("@{n}\n{s}\n+\n{}\n", "I".repeat(s.len()))).collect();
    std::fs::write(d.join("x.fa"), &fa).unwrap();
    std::fs::write(d.join("x.fq"), &fq).unwrap();
    let mut gz = Vec::new();
    mmst::bgzf::compress(fa.as_bytes(), 6, &mut gz);
    gz.extend(mmst::bgzf::EOF);
    std::fs::write(d.join("x.fa.gz"), gz).unwrap();
    vec![d.join("x.fa"), d.join("x.fq"), d.join("x.fa.gz")]
}

fn listed(c: &Counts) -> Vec<String> {
    c.iter().map(|(x, n)| format!("{x} {n}")).collect()
}

fn read(path: &Path, threads: usize, hoco: bool, skip: usize) -> Sequences {
    Sequences::read_files_with(&[path], &ReadOptions { threads, hoco, skip, ..Default::default() }).unwrap()
}

fn profiles(counts: &Counts, seqs: &Sequences, prefix: &Path) -> Vec<Vec<u16>> {
    counts.write_profiles(seqs, prefix, &ProfileOptions { parts: 2, threads: 2 }).unwrap();
    let p = Profiles::open(prefix).unwrap();
    (0..p.len()).map(|i| p.get(i).unwrap()).collect()
}

#[test]
fn compressed_and_skipped_by_hand() {
    let d = dir("hand");
    for path in inputs(&d) {
        for threads in [1, 3] {
            let tag = format!("{}, {threads} threads", path.display());
            // -c: AaAa stays (case-sensitive), NNNN -> N; b's runs join
            // across its line break
            let s = read(&path, threads, true, 0);
            assert_eq!(s.iter().collect::<Vec<_>>(), [b"ACGTAaAaCNGTACGT".as_slice(), b"acgtacgtacgt", b"ACG"], "{tag}");
            let c = Counter::new(5).unwrap().threads(threads).hoco(true).count_file(&path).unwrap();
            // a: acgta cgtaa gtaaa taaaa aaaac, 5 with N, gtacg tacgt;
            // b: acgta cgtac gtacg tacgt acgta cgtac gtacg tacgt
            assert_eq!(listed(&c), ["aaaac 1", "acgta 6", "cgtaa 1", "cgtac 5", "gtaaa 1", "taaaa 1"], "{tag}");
            assert_eq!(listed(&c), listed(&Counter::new(5).unwrap().count(&s).unwrap()), "{tag}");
            let want: [&[u16]; 3] = [&[6, 1, 1, 1, 1, 0, 0, 0, 0, 0, 5, 6], &[6, 5, 5, 6, 6, 5, 5, 6], &[]];
            assert_eq!(profiles(&c, &s, &d.join("c")), want, "{tag}");

            // -c -bc3: the prefix is of the compressed sequence
            let s = read(&path, threads, true, 3);
            assert_eq!(s.iter().collect::<Vec<_>>(), [b"TAaAaCNGTACGT".as_slice(), b"tacgtacgt", b""], "{tag}");
            let c = Counter::new(5).unwrap().threads(threads).hoco(true).skip(3).count_file(&path).unwrap();
            assert_eq!(listed(&c), ["aaaac 1", "acgta 4", "cgtac 3", "taaaa 1"], "{tag}");
            let want: [&[u16]; 3] = [&[1, 1, 0, 0, 0, 0, 0, 3, 4], &[4, 4, 3, 3, 4], &[]];
            assert_eq!(profiles(&c, &s, &d.join("cb")), want, "{tag}");

            // -bc3 alone
            let s = read(&path, threads, false, 3);
            assert_eq!(s.get(1), b"tacgtaaccggtt", "{tag}");
            let c = Counter::new(5).unwrap().threads(threads).skip(3).count_file(&path).unwrap();
            // b: tacgt acgta cgtaa gtaac taacc aaccg accgg ccggt cggtt (aaccg
            // and cggtt are one k-mer, as are accgg and ccggt); a adds one
            // tacgt, cggtt and ccggt
            assert_eq!(profiles(&c, &s, &d.join("b"))[1], [3, 3, 1, 1, 1, 3, 3, 3, 3], "{tag}");
            // a prefix longer than every sequence leaves them all, empty
            let s = read(&path, threads, true, 100);
            assert_eq!((s.len(), s.total_bases()), (3, 0), "{tag}");
            assert!(Counter::new(5).unwrap().threads(threads).skip(100).count_file(&path).unwrap().is_empty(), "{tag}");
        }
    }
    std::fs::remove_dir_all(&d).unwrap();
}

#[test]
fn in_memory_sequences_as_read() {
    // Sequences::hoco and ::skip give what reading with ReadOptions gives
    let d = dir("memory");
    let path = &inputs(&d)[0];
    let mut s: Sequences = RECORDS.into_iter().collect();
    s.hoco();
    s.skip(3);
    let r = read(path, 2, true, 3);
    assert_eq!(s.iter().collect::<Vec<_>>(), r.iter().collect::<Vec<_>>());
    // and the counter's settings are for files: sequences given are counted as they are
    let raw: Sequences = RECORDS.into_iter().collect();
    let c = Counter::new(5).unwrap().threads(2).hoco(true).skip(3);
    assert_eq!(listed(&c.count(&raw).unwrap()), listed(&Counter::new(5).unwrap().count(&raw).unwrap()));
    std::fs::remove_dir_all(&d).unwrap();
}

#[test]
fn relative_profiles_of_compressed_sequences() {
    let d = dir("relative");
    let path = &inputs(&d)[0];
    let c = Counter::new(5).unwrap().threads(2).hoco(true).count_file(path).unwrap();
    c.write_table(d.join("t"), &TableOptions::default()).unwrap();
    let t = Table::open(d.join("t")).unwrap();
    let s = read(path, 2, true, 0);
    t.write_profiles(&s, d.join("p"), &ProfileOptions { parts: 1, threads: 2 }).unwrap();
    let p = Profiles::open(d.join("p")).unwrap();
    // against the data's own table, the self profiles
    assert_eq!(p.get(0).unwrap(), [6, 1, 1, 1, 1, 0, 0, 0, 0, 0, 5, 6]);
    assert_eq!(p.get(0).unwrap(), t.profile(s.get(0)));
    std::fs::remove_dir_all(&d).unwrap();
}

fn mmkt(d: &Path, args: &[&str], stdin: Option<&Path>) -> (bool, String) {
    let mut cmd = Command::new(env!("CARGO_BIN_EXE_mmkt"));
    cmd.args(args).current_dir(d).stdout(Stdio::null()).stderr(Stdio::piped());
    cmd.stdin(match stdin {
        Some(p) => Stdio::from(std::fs::File::open(p).unwrap()),
        None => Stdio::null(),
    });
    let o = cmd.output().unwrap();
    (o.status.success(), String::from_utf8_lossy(&o.stderr).into())
}

/// The output files of prefix `p` in `d` (hist, stubs, parts), as bytes.
fn files(d: &Path, p: &str) -> Vec<(String, Vec<u8>)> {
    let mut v: Vec<(String, Vec<u8>)> = std::fs::read_dir(d)
        .unwrap()
        .map(|e| e.unwrap().path())
        .filter(|f| {
            let n = f.file_name().unwrap().to_string_lossy().into_owned();
            n.starts_with(&format!("{p}.")) || n.starts_with(&format!(".{p}."))
        })
        .map(|f| (f.file_name().unwrap().to_string_lossy().replacen(p, "X", 1), std::fs::read(&f).unwrap()))
        .collect();
    v.sort();
    v
}

#[test]
fn command_lines() {
    let d = dir("cli");
    inputs(&d);
    let ok = |args: &[&str], stdin: Option<&Path>| {
        let (ok, err) = mmkt(&d, args, stdin);
        assert!(ok, "{args:?}: {err}");
    };
    // FastK's -c -bc2 and the native options give the same files
    ok(&["compat", "count", "-k5", "-c", "-bc2", "-t1", "-p", "-T2", "-Nf", "x.fa"], None);
    ok(&["count", "-k5", "--hoco", "--skip", "2", "-t", "-p", "-T2", "--parts", "2", "-o", "n", "x.fa"], None);
    let f = files(&d, "f");
    // hist, table stub and 2 parts, profile stub and 2 + 2 parts
    assert_eq!(f.len(), 9, "{:?}", f.iter().map(|x| &x.0).collect::<Vec<_>>());
    assert_eq!(f, files(&d, "n"));
    // flags combined as FastK takes them (-cp), and stdin, FASTA and FASTQ
    ok(&["compat", "count", "-k5", "-bc2", "-t1", "-cp", "-T2", "-Ng", "x.fa.gz"], None);
    assert_eq!(files(&d, "g"), f);
    for (input, out) in [("x.fa", "s"), ("x.fq", "q")] {
        ok(&["count", "-k5", "--hoco", "--skip=2", "-t", "-p", "-T2", "--parts", "2", "-o", out, "-"], Some(&d.join(input)));
        assert_eq!(files(&d, out), f, "{input} from stdin");
    }
    // -p:TABLE and 'mmkt profile' profile the compressed sequences
    ok(&["compat", "count", "-k5", "-c", "-bc2", "-p:f", "-T2", "-Nr", "x.fq"], None);
    ok(&["profile", "--hoco", "--skip", "2", "-t", "f.ktab", "-T2", "--parts", "2", "-o", "nr", "x.fa"], None);
    let r = files(&d, "r");
    assert_eq!(r, files(&d, "nr"));
    for (x, y) in f.iter().filter(|x| x.0.contains("prof") || x.0.contains("pidx")).zip(&r) {
        assert_eq!(x, y, "self and relative profiles against the same counts");
    }
    // FastK's -bc parsing and messages
    for (arg, msg) in [
        ("-bc", "-c '' argument is not an integer"),
        ("-bcx", "-c 'x' argument is not an integer"),
        ("-bc-1", "Bar code prefiex must be non-negative (-1)"),
        ("-b", "--b is not a legal optional argument"),
        ("-bx3", "--bx3 is not a legal optional argument"),
        ("-cbc3", "-b is an illegal option"),
    ] {
        let (ok, err) = mmkt(&d, &["compat", "count", "-k5", arg, "-Ne", "x.fa"], None);
        assert!(!ok && err.contains(msg), "{arg}: {err}");
    }
    ok(&["compat", "count", "-k5", "-bc+0", "-t1", "-T2", "-Nz", "x.fa"], None);
    ok(&["compat", "count", "-k5", "-t1", "-T2", "-Nz0", "x.fa"], None);
    assert_eq!(files(&d, "z"), files(&d, "z0"), "-bc+0 is no prefix");
    std::fs::remove_dir_all(&d).unwrap();
}
