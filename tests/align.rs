//! SAM, BAM and CRAM input: which records are kept and what their bases
//! read as, checked against the same reads written as FASTA. The files are
//! written here (CRAM with mmst's writer, from the SAM), under cargo's
//! per-target temp dir, so no data files are kept in the repo.

use mmkt::{Counter, Counts, ReadOptions, Sequences};
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

const K: usize = 21;
const REF_LEN: usize = 20_000;

fn dir(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join("align").join(name);
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn rng(seed: &mut u64) -> u64 {
    *seed ^= *seed << 13;
    *seed ^= *seed >> 7;
    *seed ^= *seed << 17;
    *seed >> 32
}

fn dna(n: usize, seed: &mut u64) -> Vec<u8> {
    (0..n).map(|_| b"ACGT"[rng(seed) as usize & 3]).collect()
}

/// An alignment record: `pos` 1-based, 0 for unmapped; empty `seq` is `*`.
#[derive(Clone)]
struct Rec {
    name: String,
    flag: u16,
    pos: usize,
    seq: Vec<u8>,
}

/// The reference, and reads of every kind: mapped on either strand (with
/// substitutions), unmapped (with N and R), secondary and supplementary
/// (to be skipped), QC-failed and duplicate (kept), and one without SEQ.
fn reads() -> (Vec<u8>, Vec<Rec>) {
    let mut seed = 0x9e37_79b9_7f4a_7c15;
    let reference = dna(REF_LEN, &mut seed);
    let mut recs = Vec::new();
    for i in 0..600 {
        let len = 150 + rng(&mut seed) as usize % 1000;
        let mut flag = 0u16;
        let (pos, seq) = if i % 3 == 2 {
            flag |= 4;
            let mut s = dna(len, &mut seed);
            s[len / 2] = b'N';
            s[len / 3] = b'R';
            (0, s)
        } else {
            let p = rng(&mut seed) as usize % (REF_LEN - len);
            let mut s = reference[p..p + len].to_vec();
            for _ in 0..3 {
                let j = rng(&mut seed) as usize % len;
                s[j] = b"ACGT"[(b"ACGT".iter().position(|&c| c == s[j]).unwrap() + 1) % 4];
            }
            if i % 3 == 1 {
                flag |= 16;
            }
            if i % 10 == 0 {
                flag |= 0x100;
            }
            if i % 13 == 0 {
                flag |= 0x800;
            }
            (p + 1, s)
        };
        if i % 7 == 0 {
            flag |= 0x200 | 0x400;
        }
        recs.push(Rec { name: format!("r{i}"), flag, pos, seq });
    }
    recs.push(Rec { name: "noseq".into(), flag: 4, pos: 0, seq: Vec::new() });
    (reference, recs)
}

fn sam(recs: &[Rec], ur: Option<&Path>) -> String {
    let mut s = format!("@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chrA\tLN:{REF_LEN}");
    if let Some(p) = ur {
        s += &format!("\tUR:file://{}", p.display());
    }
    s += "\n";
    for r in recs {
        let (rname, cigar, mapq) = match r.pos {
            0 => ("*", "*".to_string(), 0),
            _ => ("chrA", format!("{}M", r.seq.len()), 60),
        };
        let seq = if r.seq.is_empty() { "*".into() } else { String::from_utf8_lossy(&r.seq).into_owned() };
        s += &format!("{}\t{}\t{rname}\t{}\t{mapq}\t{cigar}\t*\t0\t0\t{seq}\t*\n", r.name, r.flag, r.pos);
    }
    s
}

/// BAM: the records as BGZF, with no qualities.
fn bam(recs: &[Rec]) -> Vec<u8> {
    let header = sam(&[], None);
    let mut raw = b"BAM\x01".to_vec();
    raw.extend((header.len() as i32).to_le_bytes());
    raw.extend(header.as_bytes());
    raw.extend(1i32.to_le_bytes());
    raw.extend(5i32.to_le_bytes());
    raw.extend(b"chrA\0");
    raw.extend((REF_LEN as i32).to_le_bytes());
    let code = |c: u8| b"=ACMGRSVTWYHKDBN".iter().position(|&x| x == c).unwrap() as u8;
    for r in recs {
        let mapped = r.pos > 0;
        let name = format!("{}\0", r.name);
        let mut b = Vec::new();
        b.extend((if mapped { 0i32 } else { -1 }).to_le_bytes());
        b.extend((r.pos as i32 - 1).to_le_bytes());
        b.push(name.len() as u8);
        b.push(if mapped { 60 } else { 0 });
        b.extend(4680u16.to_le_bytes());
        b.extend((mapped as u16).to_le_bytes());
        b.extend(r.flag.to_le_bytes());
        b.extend((r.seq.len() as i32).to_le_bytes());
        b.extend((-1i32).to_le_bytes());
        b.extend((-1i32).to_le_bytes());
        b.extend(0i32.to_le_bytes());
        b.extend(name.as_bytes());
        if mapped {
            b.extend(((r.seq.len() as u32) << 4).to_le_bytes());
        }
        for p in r.seq.chunks(2) {
            b.push(code(p[0]) << 4 | p.get(1).map_or(0, |&c| code(c)));
        }
        b.extend(std::iter::repeat_n(0xffu8, r.seq.len()));
        raw.extend((b.len() as i32).to_le_bytes());
        raw.extend(b);
    }
    let mut out = Vec::new();
    mmst::bgzf::compress(&raw, 6, &mut out);
    out.extend(mmst::bgzf::EOF);
    out
}

/// The records FastK counts: neither secondary nor supplementary, with
/// bases; as SAM through FastK's table (N and R read as A).
fn kept(recs: &[Rec], as_sam: bool) -> Sequences {
    let mut s = Sequences::new();
    for r in recs.iter().filter(|r| r.flag & 0x900 == 0 && !r.seq.is_empty()) {
        let seq: Vec<u8> = r.seq.iter().map(|&c| if as_sam && !b"ACGT".contains(&c) { b'A' } else { c }).collect();
        s.push(&seq);
    }
    s
}

fn upper(s: &Sequences) -> Vec<Vec<u8>> {
    s.iter().map(|q| q.to_ascii_uppercase()).collect()
}

fn assert_same(a: &Counts, b: &Counts, what: &str) {
    assert_eq!(a.histogram(), b.histogram(), "{what}");
    assert!(a.iter().eq(b.iter()), "{what}: k-mer counts differ");
}

struct Files {
    d: PathBuf,
    expect: Sequences,
    expect_sam: Sequences,
}

/// Writes ref.fa, the SAM (plain and BGZF), the BAM, and CRAM 3.0 and 3.1
/// (with and without a UR tag naming ref.fa, and of the unmapped reads
/// alone).
fn files(name: &str) -> Files {
    let d = dir(name);
    let (reference, recs) = reads();
    let fa = d.join("ref.fa");
    std::fs::write(&fa, format!(">chrA\n{}\n", String::from_utf8_lossy(&reference))).unwrap();
    std::fs::write(d.join("in.sam"), sam(&recs, None)).unwrap();
    std::fs::write(d.join("ur.sam"), sam(&recs, Some(&fa))).unwrap();
    let unmapped: Vec<Rec> = recs.iter().filter(|r| r.pos == 0).cloned().collect();
    std::fs::write(d.join("unmapped.sam"), sam(&unmapped, None)).unwrap();
    let mut gz = Vec::new();
    mmst::bgzf::compress(sam(&recs, None).as_bytes(), 6, &mut gz);
    gz.extend(mmst::bgzf::EOF);
    std::fs::write(d.join("in.sam.gz"), gz).unwrap();
    std::fs::write(d.join("in.bam"), bam(&recs)).unwrap();
    let mut mem = mmst::reference::InMemory::default();
    mem.insert("chrA", reference);
    for minor in [0, 1] {
        let o = mmst::write::Options { minor, ..Default::default() };
        for (from, to) in [("in.sam", format!("in3{minor}.cram")), ("ur.sam", format!("ur3{minor}.cram"))] {
            mmst::write::convert(d.join(from), d.join(to), Some(&mem), &o).unwrap();
        }
        mmst::write::convert(d.join("unmapped.sam"), d.join(format!("unmapped3{minor}.cram")), None, &o).unwrap();
    }
    Files { d, expect: kept(&recs, false), expect_sam: kept(&recs, true) }
}

fn read(path: &Path, threads: usize, reference: Option<&Path>) -> mmkt::Result<Sequences> {
    Sequences::read_files_with(&[path], &ReadOptions { threads, reference: reference.map(Path::to_path_buf), ..Default::default() })
}

#[test]
fn records_kept_and_their_bases() {
    let f = files("kept");
    let fa = f.d.join("ref.fa");
    for threads in [1, 4] {
        for (name, expect) in [("in.sam", &f.expect_sam), ("in.sam.gz", &f.expect_sam), ("in.bam", &f.expect)] {
            let got = read(&f.d.join(name), threads, None).unwrap();
            assert_eq!(upper(&got), upper(expect), "{name} on {threads} threads");
        }
        for name in ["in30.cram", "in31.cram"] {
            let got = read(&f.d.join(name), threads, Some(&fa)).unwrap();
            assert_eq!(upper(&got), upper(&f.expect), "{name} on {threads} threads");
        }
        // the reference named by the header's UR tag
        for name in ["ur30.cram", "ur31.cram"] {
            let got = read(&f.d.join(name), threads, None).unwrap();
            assert_eq!(upper(&got), upper(&f.expect), "{name} on {threads} threads");
        }
    }
    // unmapped reads need no reference
    let unmapped = Sequences::read_files(&[f.d.join("unmapped.sam")], 2).unwrap();
    assert!(!unmapped.is_empty());
    for name in ["unmapped30.cram", "unmapped31.cram"] {
        let got = read(&f.d.join(name), 2, None).unwrap();
        let want: Vec<Vec<u8>> = f.expect.iter().filter(|s| s.contains(&b'N')).map(|s| s.to_vec()).collect();
        assert_eq!(upper(&got), want, "{name}");
    }
}

#[test]
fn whole_reads_in_batches() {
    // Sequences::for_each_batch on SAM, BAM and CRAM: batches of whole
    // reads, together the reads read whole, for any batch size; and
    // stopping early. A batch ends where mmst's decoding does (about 4 MiB
    // of SAM, 128 KB of BAM, a CRAM container), so the files here are one
    // batch or a few, but for big.sam: its reads 30 times over, about 3 SAM
    // chunks
    let f = files("batches");
    let fa = f.d.join("ref.fa");
    let (_, recs) = reads();
    let text = sam(&recs, None);
    let body: String = text.lines().filter(|l| !l.starts_with('@')).map(|l| format!("{l}\n")).collect();
    let mut big: String = text.lines().filter(|l| l.starts_with('@')).map(|l| format!("{l}\n")).collect();
    for _ in 0..30 {
        big.push_str(&body);
    }
    std::fs::write(f.d.join("big.sam"), &big).unwrap();
    for threads in [1, 4] {
        for (name, reference) in
            [("big.sam", None), ("in.sam", None), ("in.sam.gz", None), ("in.bam", None), ("in30.cram", Some(&fa)), ("ur31.cram", None)]
        {
            let opts = ReadOptions { threads, reference: reference.cloned(), ..Default::default() };
            let path = f.d.join(name);
            let whole = Sequences::read_files_with(std::slice::from_ref(&path), &opts).unwrap();
            for bases in [1usize, 5_000, 1 << 30] {
                let (mut got, mut batches) = (Vec::new(), 0);
                Sequences::for_each_batch(std::slice::from_ref(&path), &opts, bases, |b| {
                    batches += 1;
                    got.extend(b.iter().map(|r| r.to_vec()));
                    Ok::<_, mmkt::Error>(true)
                })
                .unwrap();
                let tag = format!("{name}, {threads} threads, batches of {bases}");
                assert!(got.iter().map(|r| r.as_slice()).eq(whole.iter()), "{tag}");
                let want = if name == "big.sam" && bases < 1 << 30 { 2.. } else { 1.. };
                assert!(want.contains(&batches), "{tag}: {batches} batches");
            }
            // stopped after the first batch, or (big.sam) the second
            let stop = if name == "big.sam" { 2 } else { 1 };
            let mut n = 0;
            Sequences::for_each_batch(std::slice::from_ref(&path), &opts, 1, |_| {
                n += 1;
                Ok::<_, mmkt::Error>(n < stop)
            })
            .unwrap();
            assert_eq!(n, stop, "{name}: stopped");
        }
    }
}

#[test]
fn counted_as_the_same_reads_in_fasta() {
    let f = files("count");
    let c = || Counter::new(K).unwrap().threads(3);
    let want = c().count(&f.expect).unwrap();
    let want_sam = c().count(&f.expect_sam).unwrap();
    // a small buffer: counted in several batches as the file is read
    for small in [false, true] {
        let c = || if small { c().memory(1 << 20) } else { c() };
        assert_same(&c().count_files(&[f.d.join("in.sam")]).unwrap(), &want_sam, "in.sam");
        assert_same(&c().count_files(&[f.d.join("in.bam")]).unwrap(), &want, "in.bam");
        let cram = c().reference(f.d.join("ref.fa")).count_files(&[f.d.join("in31.cram")]).unwrap();
        assert_same(&cram, &want, "in31.cram");
        // several files at once, of different formats
        let both = c().count_files(&[f.d.join("in.bam"), f.d.join("ur30.cram")]).unwrap();
        let mut twice = Sequences::new();
        for s in f.expect.iter().chain(f.expect.iter()) {
            twice.push(s);
        }
        assert_same(&both, &c().count(&twice).unwrap(), "in.bam + ur30.cram");
    }
}

#[test]
fn hoco_and_skip_as_in_fasta() {
    // FastK's -c and -bc on alignment records: each record's bases (after
    // SAM's base table) compressed, then the prefix dropped
    let f = files("hoco");
    let fa = f.d.join("ref.fa");
    let changed = |s: &Sequences, hoco: bool, skip: usize| {
        let mut s = s.clone();
        if hoco {
            s.hoco();
        }
        s.skip(skip);
        s
    };
    for (hoco, skip) in [(true, 0), (false, 40), (true, 9)] {
        let opts = |threads| ReadOptions { threads, reference: Some(fa.clone()), hoco, skip };
        for threads in [1, 4] {
            for (name, expect) in [("in.sam", &f.expect_sam), ("in.bam", &f.expect), ("in31.cram", &f.expect)] {
                let got = Sequences::read_files_with(&[f.d.join(name)], &opts(threads)).unwrap();
                let tag = format!("{name}, hoco {hoco}, skip {skip}, {threads} threads");
                assert_eq!(upper(&got), upper(&changed(expect, hoco, skip)), "{tag}");
            }
        }
        // counted as read, in batches too
        for small in [false, true] {
            let c = || {
                let c = Counter::new(K).unwrap().threads(3).hoco(hoco).skip(skip).reference(&fa);
                if small { c.memory(1 << 20) } else { c }
            };
            let want = Counter::new(K).unwrap().threads(3).count(&changed(&f.expect, hoco, skip)).unwrap();
            assert_same(&c().count_files(&[f.d.join("in.bam")]).unwrap(), &want, "in.bam");
            assert_same(&c().count_files(&[f.d.join("in30.cram")]).unwrap(), &want, "in30.cram");
            let want_sam = Counter::new(K).unwrap().threads(3).count(&changed(&f.expect_sam, hoco, skip)).unwrap();
            assert_same(&c().count_files(&[f.d.join("in.sam.gz")]).unwrap(), &want_sam, "in.sam.gz");
        }
    }
}

#[test]
fn reference_errors() {
    let f = files("refs");
    let e = read(&f.d.join("in31.cram"), 2, None).unwrap_err().to_string();
    assert!(e.contains("--reference"), "{e}");
    let wrong = f.d.join("wrong.fa");
    std::fs::write(&wrong, ">chrB\nACGT\n").unwrap();
    let e = read(&f.d.join("in31.cram"), 2, Some(&wrong)).unwrap_err().to_string();
    assert!(e.contains("chrA") && e.contains("wrong.fa"), "{e}");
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

/// FastK command lines can't name a reference: CRAM references are found
/// as htslib finds them, by the header's M5 tags in REF_PATH.
#[test]
fn reference_from_ref_path() {
    use md5::Digest;
    let f = files("refpath");
    let d = &f.d;
    let (reference, recs) = reads();
    let m5 = format!("{:x}", md5::Md5::digest(&reference));
    let text = sam(&recs, None).replacen(&format!("LN:{REF_LEN}"), &format!("LN:{REF_LEN}\tM5:{m5}"), 1);
    std::fs::write(d.join("m5.sam"), text).unwrap();
    let mut mem = mmst::reference::InMemory::default();
    mem.insert("chrA", reference.clone());
    mmst::write::convert(d.join("m5.sam"), d.join("m5.cram"), Some(&mem), &Default::default()).unwrap();
    // as in htslib's cache: bare sequence, named by its MD5
    std::fs::create_dir_all(d.join("cache").join(&m5[..2])).unwrap();
    std::fs::write(d.join("cache").join(&m5[..2]).join(&m5[2..]), &reference).unwrap();
    let count = |ref_path: &str, out: &str| {
        let o = Command::new(env!("CARGO_BIN_EXE_mmkt"))
            .args(["compat", "count", "-k21", "-t1", "-T2", &format!("-N{out}"), "m5.cram"])
            .current_dir(d)
            .env("REF_PATH", ref_path)
            .stdin(Stdio::null())
            .output()
            .unwrap();
        (o.status.success(), String::from_utf8_lossy(&o.stderr).into_owned())
    };
    let (ok, err) = count(&format!("http://example.org/%s:{}/elsewhere:{}/cache/%2s/%s", d.display(), d.display()), "a");
    assert!(ok, "{err}");
    let mut fa = String::new();
    for (i, s) in f.expect.iter().enumerate() {
        fa += &format!(">{i}\n{}\n", String::from_utf8_lossy(s));
    }
    std::fs::write(d.join("expect.fa"), fa).unwrap();
    assert!(mmkt(d, &["compat", "count", "-k21", "-t1", "-T2", "-Nfa", "expect.fa"], None).0);
    assert_eq!(std::fs::read(d.join("a.hist")).unwrap(), std::fs::read(d.join("fa.hist")).unwrap());
    let (ok, err) = count(&format!("{}/elsewhere", d.display()), "b");
    assert!(!ok && err.contains("REF_PATH"), "{err}");
}

#[test]
fn command_line() {
    let f = files("cli");
    let d = &f.d;
    let mut fa = String::new();
    for (i, s) in f.expect.iter().enumerate() {
        fa += &format!(">{i}\n{}\n", String::from_utf8_lossy(s));
    }
    std::fs::write(d.join("expect.fa"), fa).unwrap();
    assert!(mmkt(d, &["count", "-k21", "-t", "-T2", "-o", "fa", "expect.fa"], None).0);
    let hist = std::fs::read(d.join("fa.hist")).unwrap();
    let (ok, err) = mmkt(d, &["count", "-k21", "-t", "-T2", "--reference", "ref.fa", "-o", "cram", "in31.cram"], None);
    assert!(ok, "{err}");
    assert_eq!(std::fs::read(d.join("cram.hist")).unwrap(), hist);
    // FastK's command line, and its default prefix (the name without .bam)
    let (ok, err) = mmkt(d, &["compat", "count", "-k21", "-t1", "-T2", "in.bam"], None);
    assert!(ok, "{err}");
    assert_eq!(std::fs::read(d.join("in.hist")).unwrap(), hist);
    let (ok, err) = mmkt(d, &["count", "-k21", "-o", "x", "in31.cram"], None);
    assert!(!ok && err.contains("--reference"), "{err}");
    let (ok, err) = mmkt(d, &["count", "-k21", "-o", "x", "-"], Some(&d.join("in.bam")));
    assert!(!ok && err.contains("not stdin"), "{err}");
}
