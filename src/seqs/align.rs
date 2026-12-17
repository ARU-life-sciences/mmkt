//! SAM, BAM and CRAM input, read with [mmst](https://docs.rs/mmst) and
//! taken as FastK takes it.
//!
//! - Records flagged secondary or supplementary (`0x900`) are skipped, as
//!   are records without bases (SEQ `*`: FastK skips one in BAM with a
//!   warning, and stops at one in SAM, FK-44). Unmapped, QC-failed and
//!   duplicate records are kept, and SEQ is taken as stored (reverse-strand
//!   reads are not reverse-complemented). FastK applies the same rule to BAM
//!   and SAM; its CRAM reader keeps every record (FK-45c), so on a CRAM with
//!   secondary or supplementary records the counts differ from FastK's (and
//!   agree with the same records' BAM). FastK reads only CRAM 3.0 files of
//!   9 or more containers (FK-45), mostly unaligned reads, which have none.
//! - BAM and CRAM bases are IUPAC letters, so `N` and the other ambiguity
//!   codes break k-mers, as in FASTA.
//! - SAM bases go through FastK's table, which makes every byte below 0x80
//!   a base: `B`/`C`/`S`/`Y` (either case) and `1` read as `c`, `G`/`K` and
//!   `2` as `g`, `T` and `3` as `t`, and everything else, `N` and `=`
//!   included, as `a` (so the same reads can count differently as SAM and as
//!   BAM, as in FastK); bytes from 0x80 break k-mers.
//! - CRAM's mapped reads are decoded against the reference given
//!   (`reference`); or else the file named by the header's `@SQ UR:` tags;
//!   or else, as samtools (and FastK, through htslib) finds them, the copies
//!   named by the `@SQ M5:` tags in `REF_PATH`'s local directories.

use std::collections::HashMap;
use std::io::Read;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

use anyhow::Context as _;
use mmst::Source;

use super::{Batcher, Sequences, Xform};
use crate::runlog::Progress;

/// An alignment format, told by the file's first bytes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Kind {
    Sam,
    Bam,
    Cram,
}

/// The alignment format of `path`, or `None` for anything else (FASTA,
/// FASTQ, GenBank, EMBL). BAM is BGZF holding `BAM\1`; SAM is text (plain
/// or compressed) whose first line is a header line (`@HD`, `@SQ`, `@RG`,
/// `@PG` or `@CO` and a tab) or, headerless, an alignment line of at least
/// 11 tab-separated fields; CRAM starts `CRAM`.
pub(crate) fn sniff(path: &Path) -> anyhow::Result<Option<Kind>> {
    let mut f = std::fs::File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    let mut head = [0u8; 4];
    let n = read_up_to(&mut f, &mut head)?;
    if head[..n] == *b"CRAM" {
        return Ok(Some(Kind::Cram));
    }
    drop(f);
    // the first bytes of the (decompressed) stream
    let (mut src, _) = mmft::io::input::open(path, 1)?;
    let mut buf = vec![0u8; 64 << 10];
    let n = read_up_to(&mut src, &mut buf)?;
    Ok(kind_of_text(&buf[..n]))
}

/// [`sniff`] on the first bytes of a decompressed stream.
fn kind_of_text(b: &[u8]) -> Option<Kind> {
    if b.starts_with(b"BAM\x01") {
        return Some(Kind::Bam);
    }
    if b.len() >= 4 && b[0] == b'@' && b[3] == b'\t' && matches!(&b[1..3], b"HD" | b"SQ" | b"RG" | b"PG" | b"CO") {
        return Some(Kind::Sam);
    }
    if matches!(b.first(), Some(b'>' | b'@' | b';')) || b.is_empty() {
        return None;
    }
    // headerless: a whole first line with 11 or more fields, FLAG a number
    let line = &b[..b.iter().position(|&c| c == b'\n')?];
    let fields: Vec<&[u8]> = line.split(|&c| c == b'\t').collect();
    (fields.len() >= 11 && !fields[1].is_empty() && fields[1].iter().all(u8::is_ascii_digit)).then_some(Kind::Sam)
}

/// Reads into `buf` until it is full or the stream ends; the bytes read.
fn read_up_to(r: &mut impl Read, buf: &mut [u8]) -> std::io::Result<usize> {
    let mut n = 0;
    while n < buf.len() {
        match r.read(&mut buf[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(n)
}

/// FastK's SAM base table (`IUPAC_2_DNA` in its io.c): every byte below
/// 0x80 becomes a base; 0x80 and up become 0, a non-base.
static SAM_BASE: [u8; 256] = {
    let row4 = *b"aaccaaagaaagaaaa"; // @ A B C D E F G H I J K L M N O
    let row5 = *b"aaactaaaacaaaaaa"; // P Q R S T U V W X Y Z [ \ ] ^ _
    let mut t = [0u8; 256];
    let mut i = 0;
    while i < 128 {
        t[i] = b'a';
        i += 1;
    }
    t[b'1' as usize] = b'c';
    t[b'2' as usize] = b'g';
    t[b'3' as usize] = b't';
    let mut j = 0;
    while j < 16 {
        t[64 + j] = row4[j];
        t[80 + j] = row5[j];
        t[96 + j] = row4[j];
        t[112 + j] = row5[j];
        j += 1;
    }
    t
};

/// One container's (or chunk's) records, as kept: their bases one after
/// another, and where each ends.
struct Part {
    bases: Vec<u8>,
    ends: Vec<usize>,
}

impl Part {
    /// The records kept of `recs`, each changed by `xf` (after SAM's base
    /// table, as FastK compresses the bases it has decoded).
    fn of(recs: &[mmst::Record], sam: bool, xf: Xform) -> Part {
        let kept = || recs.iter().filter(|r| r.flag & 0x900 == 0 && !r.seq.is_empty());
        let mut p = Part { bases: Vec::with_capacity(kept().map(|r| r.seq.len()).sum()), ends: Vec::new() };
        for r in kept() {
            let at = p.bases.len();
            if sam {
                p.bases.extend(r.seq.iter().map(|&b| SAM_BASE[b as usize]));
            } else {
                p.bases.extend_from_slice(&r.seq);
            }
            // FastK compresses an alignment record whole (homo_compress)
            xf.record(&mut p.bases, at, false);
            p.ends.push(p.bases.len());
        }
        p
    }

    fn append_to(&self, s: &mut Sequences) {
        let at = s.bases.len();
        s.bases.extend_from_slice(&self.bases);
        s.ends.extend(self.ends.iter().map(|e| at + e));
    }
}

/// The reference named by a CRAM header's `@SQ UR:` tags: the first that is
/// a readable local file (`file://` or `file:` prefixes dropped).
fn header_reference(text: &str) -> Option<PathBuf> {
    text.lines()
        .filter(|l| l.starts_with("@SQ"))
        .flat_map(|l| l.split('\t'))
        .filter_map(|f| f.strip_prefix("UR:"))
        .map(|u| PathBuf::from(u.strip_prefix("file://").or_else(|| u.strip_prefix("file:")).unwrap_or(u)))
        .find(|p| p.is_file())
}

/// Reference sequences found by their MD5 (the header's `@SQ M5:` tags) in
/// the local entries of htslib's `REF_PATH`, as samtools finds them: files
/// of bare sequence, as in htslib's cache. Each is read once and kept.
struct RefPath {
    templates: Vec<String>,
    md5: HashMap<String, String>,
    loaded: Mutex<HashMap<String, Arc<Vec<u8>>>>,
}

impl RefPath {
    /// From `REF_PATH` and the header's M5 tags; `None` without either.
    fn new(header: &str) -> Option<RefPath> {
        let templates = ref_path_dirs(&std::env::var("REF_PATH").ok()?);
        let md5: HashMap<String, String> = header
            .lines()
            .filter(|l| l.starts_with("@SQ"))
            .filter_map(|l| {
                let tag = |t: &str| l.split('\t').find_map(|f| f.strip_prefix(t));
                Some((tag("SN:")?.to_string(), tag("M5:")?.to_ascii_lowercase()))
            })
            .collect();
        (!templates.is_empty() && !md5.is_empty()).then(|| RefPath { templates, md5, loaded: Mutex::default() })
    }
}

impl mmst::Reference for RefPath {
    fn fetch(&self, name: &str, start: u64, end: u64, out: &mut Vec<u8>) -> mmst::Result<()> {
        let s = self.sequence(name, 0)?;
        let end = (end as usize).min(s.len());
        if (start as usize) < end {
            out.extend_from_slice(&s[start as usize..end]);
        }
        Ok(())
    }

    fn sequence(&self, name: &str, _len: u64) -> mmst::Result<Arc<Vec<u8>>> {
        // held while a sequence loads, so that threads wanting it wait for
        // the one copy
        let mut loaded = self.loaded.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(s) = loaded.get(name) {
            return Ok(s.clone());
        }
        let Some(m5) = self.md5.get(name) else {
            return Err(mmst::Error::Reference(format!("{name} has no M5 tag to look it up by in REF_PATH")));
        };
        for t in &self.templates {
            if let Ok(mut b) = std::fs::read(expand_ref_path(t, m5)) {
                b.retain(|c| !c.is_ascii_whitespace());
                b.make_ascii_uppercase();
                let s = Arc::new(b);
                loaded.insert(name.to_string(), s.clone());
                return Ok(s);
            }
        }
        Err(mmst::Error::Reference(format!("{name} (M5 {m5}) is in none of REF_PATH's directories")))
    }
}

/// The local entries of a `REF_PATH` value, as htslib splits it: at colons,
/// but `::` is a colon and `http://` (`https`, `ftp`) is kept whole; URLs
/// (`URL=...`, `http://...`) are left out.
fn ref_path_dirs(v: &str) -> Vec<String> {
    let b = v.as_bytes();
    let (mut out, mut cur) = (Vec::new(), Vec::new());
    let mut i = 0;
    while i < b.len() {
        if b[i] == b':' {
            if b.get(i + 1) == Some(&b':') {
                cur.push(b':');
                i += 2;
                continue;
            }
            if b[i + 1..].starts_with(b"//") && [&b"http"[..], b"https", b"ftp"].iter().any(|p| cur.ends_with(p)) {
                cur.push(b':');
                i += 1;
                continue;
            }
            out.push(std::mem::take(&mut cur));
        } else {
            cur.push(b[i]);
        }
        i += 1;
    }
    out.push(cur);
    out.into_iter()
        .map(|e| String::from_utf8_lossy(&e).into_owned())
        .filter(|e| !e.is_empty() && !e.starts_with("URL=") && !e.contains("://"))
        .collect()
}

/// A `REF_PATH` entry for MD5 `m5`: `%s` is the rest of the MD5, `%2s` its
/// next two characters; an entry without one is a directory holding files
/// named by the MD5.
fn expand_ref_path(t: &str, m5: &str) -> PathBuf {
    let (b, mut rest) = (t.as_bytes(), m5);
    let (mut out, mut any) = (Vec::new(), false);
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'%' {
            let digits = b[i + 1..].iter().take_while(|c| c.is_ascii_digit()).count();
            if b.get(i + 1 + digits) == Some(&b's') {
                let n = t[i + 1..i + 1 + digits].parse().unwrap_or(rest.len()).min(rest.len());
                out.extend_from_slice(&rest.as_bytes()[..n]);
                rest = &rest[n..];
                (i, any) = (i + 2 + digits, true);
                continue;
            }
        }
        out.push(b[i]);
        i += 1;
    }
    if !any {
        out.push(b'/');
        out.extend_from_slice(m5.as_bytes());
    }
    PathBuf::from(String::from_utf8_lossy(&out).into_owned())
}

/// Appends the records of an alignment file to `seqs` on `threads`
/// threads, each changed by `xf`. With `batch`, the file is decoded on a
/// thread of its own while the batches already read are handed over (at
/// record ends), so reading and counting overlap: at most two batches are
/// held, one handed over and one being filled.
pub(super) fn read(
    seqs: &mut Sequences,
    path: &Path,
    kind: Kind,
    threads: usize,
    reference: Option<&Path>,
    xf: Xform,
    batch: Option<&mut Batcher>,
    progress: &Progress,
) -> anyhow::Result<()> {
    // mmst decodes (and inflates BAM) on the pool it is opened in
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads.max(1)).build()?;
    let mut r = pool.install(|| open(path, kind, progress))?;
    let header = r.header().clone();
    let ref_path = match reference {
        Some(p) => Some(p.to_path_buf()),
        None if kind == Kind::Cram => header_reference(&header.text),
        None => None,
    };
    let fasta = match &ref_path {
        Some(p) => Some(mmst::Fasta::open(p).with_context(|| format!("cannot read the reference {}", p.display()))?),
        None => None,
    };
    let by_md5 = match (&fasta, kind) {
        (None, Kind::Cram) => RefPath::new(&header.text),
        _ => None,
    };
    let reference = match (&fasta, &by_md5) {
        (Some(f), _) => Some(f as &dyn mmst::Reference),
        (None, Some(r)) => Some(r as &dyn mmst::Reference),
        (None, None) => None,
    };
    let ctx = mmst::Context { header: Some(&header), reference, ..Default::default() };
    let sam = kind == Kind::Sam;
    let fail = |e| reference_error(e, ref_path.as_deref(), by_md5.is_some());
    let Some(b) = batch else {
        return walk(&mut r, &ctx, sam, xf, &pool, seqs, |_| true).map_err(fail);
    };
    let (mut target, then) = (b.target, b.then);
    let (full_tx, full_rx) = std::sync::mpsc::sync_channel::<Sequences>(0);
    let (empty_tx, empty_rx) = std::sync::mpsc::channel::<Sequences>();
    let mut cur = std::mem::take(seqs);
    let (r, ctx, pool) = (&mut r, &ctx, &pool);
    let (res, handed) = std::thread::scope(|sc| {
        let reader = sc.spawn(move || {
            let res = walk(r, ctx, sam, xf, pool, &mut cur, move |cur| {
                if cur.bases.len() < target {
                    return true;
                }
                // sent once the previous batch is counted, whose set then
                // comes back to be filled again
                if full_tx.send(std::mem::take(cur)).is_err() {
                    return false;
                }
                target = then;
                if let Ok(back) = empty_rx.try_recv() {
                    *cur = back;
                }
                true
            });
            (res, cur)
        });
        let mut handed = Ok(());
        for s in &full_rx {
            match b.hand_over(s, false) {
                Ok(back) => {
                    let _ = empty_tx.send(back);
                }
                Err(e) => {
                    handed = Err(e);
                    break;
                }
            }
        }
        // stops the reader if counting failed
        drop(full_rx);
        (reader.join().expect("the alignment reader panicked"), handed)
    });
    handed?;
    let (res, rest) = res;
    res.map_err(fail)?;
    *seqs = rest;
    Ok(())
}

/// Opens an alignment file (SAM in any compression mmft reads).
fn open(path: &Path, kind: Kind, progress: &Progress) -> anyhow::Result<Counted> {
    let r = match kind {
        Kind::Sam => {
            // mmft counts the bytes as it reads them
            let (src, _) = progress.opener(rayon::current_num_threads().clamp(1, 8)).open_raw(path)?;
            let src: Box<dyn std::io::BufRead + Send> = Box::new(std::io::BufReader::with_capacity(1 << 20, src));
            mmst::AnyReader::Sam(mmst::sam::Reader::new(src)?)
        }
        _ => mmst::open(path)?,
    };
    Ok(Counted { r, progress: progress.clone(), at: 0 })
}

/// An alignment file's reader that adds the bytes it has read to a
/// progress line after each chunk: BAM and CRAM by how far into the file
/// mmst's reader has got (so the last chunk brings it to the file's size);
/// SAM's bytes are counted as mmft reads them.
struct Counted {
    r: mmst::AnyReader,
    progress: Progress,
    /// the position added so far
    at: u64,
}

impl mmst::Source for Counted {
    type Chunk = mmst::source::AnyChunk;

    fn header(&self) -> &mmst::SamHeader {
        self.r.header()
    }

    fn next_chunk(&mut self, want: &mmst::Want) -> mmst::Result<Option<Self::Chunk>> {
        let c = self.r.next_chunk(want)?;
        let at = match &mut self.r {
            mmst::AnyReader::Bam(r) => Some(r.position()?),
            mmst::AnyReader::Cram(r) => Some(r.position()?),
            mmst::AnyReader::Sam(_) => None,
        };
        if let Some(at) = at
            && at > self.at
        {
            self.progress.add(at - self.at);
            self.at = at;
        }
        Ok(c)
    }

    fn decode(c: &Self::Chunk, want: &mmst::Want, ctx: &mmst::Context, out: &mut mmst::Records) -> mmst::Result<()> {
        <mmst::AnyReader as mmst::Source>::decode(c, want, ctx, out)
    }
}

/// Decodes the records of `r` on `pool`, appending those kept (changed by
/// `xf`) to `cur` a container (or chunk) at a time, in file order; after
/// each, `next` may hand `cur` on, or return false to stop.
fn walk(
    r: &mut Counted,
    ctx: &mmst::Context,
    sam: bool,
    xf: Xform,
    pool: &rayon::ThreadPool,
    cur: &mut Sequences,
    mut next: impl FnMut(&mut Sequences) -> bool + Send,
) -> mmst::Result<()> {
    let want = mmst::Want { seq: true, ..Default::default() };
    pool.install(|| {
        let window = 2 * rayon::current_num_threads();
        mmst::par::for_each_container_with(r, window, &want, ctx, |_, recs| Ok(Part::of(recs, sam, xf)), |p| {
            p.append_to(cur);
            next(cur)
        })
    })
}

/// A decoding error, with what was tried for a missing reference.
fn reference_error(e: mmst::Error, given: Option<&Path>, by_md5: bool) -> anyhow::Error {
    match (&e, given) {
        (mmst::Error::Reference(_), None) => {
            // mmst's own advice is about its API
            let s = e.to_string();
            let tried = match by_md5 {
                true => "no @SQ UR tag names a readable file, nor is it in REF_PATH",
                false => "no @SQ UR tag names a readable file",
            };
            anyhow::anyhow!(
                "{}; {tried}: give the reference FASTA (mmkt --reference; ReadOptions::reference)",
                s.split(": give").next().unwrap_or(&s)
            )
        }
        (mmst::Error::Reference(_), Some(p)) => anyhow::anyhow!("{e} (reference {})", p.display()),
        _ => e.into(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    #[cfg(feature = "cli")]
    fn reading_counts_every_byte_once() {
        // the run log's "reading" line on SAM (plain and BGZF, counted by
        // mmft as it reads), BAM (several of mmst's chunks) and CRAM
        // (counted by the reader's position): read through, a file's size
        let d = Path::new(env!("CARGO_MANIFEST_DIR")).join("target/tmp").join(format!("mmkt-align-progress-{}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        let mut seed = 0x2545_f491_4f6c_dd1du64;
        let mut sam = String::from("@HD\tVN:1.6\tSO:unsorted\n");
        for i in 0..2_000 {
            let seq: String = (0..500)
                .map(|_| {
                    seed ^= seed << 13;
                    seed ^= seed >> 7;
                    seed ^= seed << 17;
                    b"ACGT"[(seed >> 40) as usize & 3] as char
                })
                .collect();
            sam.push_str(&format!("r{i}\t4\t*\t0\t0\t*\t*\t0\t0\t{seq}\t*\n"));
        }
        std::fs::write(d.join("r.sam"), &sam).unwrap();
        let mut gz = Vec::new();
        mmst::bgzf::compress(sam.as_bytes(), 6, &mut gz);
        gz.extend(mmst::bgzf::EOF);
        std::fs::write(d.join("r.sam.gz"), gz).unwrap();
        mmst::bam::write::convert(d.join("r.sam"), d.join("r.bam"), None, &Default::default()).unwrap();
        mmst::write::convert(d.join("r.sam"), d.join("r.cram"), None, &Default::default()).unwrap();
        for name in ["r.sam", "r.sam.gz", "r.bam", "r.cram"] {
            let f = d.join(name);
            let size = std::fs::metadata(&f).unwrap().len();
            for threads in [1, 4] {
                for target in [None, Some(5_000usize)] {
                    let tag = format!("{name}, {threads} threads, batches {target:?}");
                    let p = Progress::new("reading", None, crate::runlog::Unit::Bytes);
                    let mut sink = |b: Sequences, _cut: bool| -> anyhow::Result<Sequences> { Ok(b) };
                    let mut b = target.map(|t| Batcher { target: t, then: t, overlap: 20, sink: &mut sink, handed: 0 });
                    let opts = crate::ReadOptions { threads, ..Default::default() };
                    Sequences::new().read_file_with(&f, &opts, b.as_mut(), &p).unwrap();
                    assert_eq!(p.done(), size, "{tag}");
                }
            }
        }
        // (the BAM is several of mmst's 128 KB chunks, so it is counted as
        // it goes)
        assert!(std::fs::metadata(d.join("r.bam")).unwrap().len() > 256 << 10);
        std::fs::remove_dir_all(&d).unwrap();
    }

    #[test]
    fn sam_table_is_fastk_s() {
        // FastK's IUPAC_2_DNA, row by row from 48 ('0') to 127
        let rows: [&[u8]; 5] =
            [b"acgtaaaaaaaaaaaa", b"aaccaaagaaagaaaa", b"aaactaaaacaaaaaa", b"aaccaaagaaagaaaa", b"aaactaaaacaaaaaa"];
        for (r, row) in rows.iter().enumerate() {
            let got: Vec<u8> = (0..16).map(|j| SAM_BASE[48 + 16 * r + j]).collect();
            assert_eq!(&got[..], *row, "row from {}", 48 + 16 * r);
        }
        assert!((0..48).all(|i| SAM_BASE[i] == b'a'));
        assert!((128..256).all(|i| SAM_BASE[i] == 0));
    }

    #[test]
    fn sniffs_formats() {
        assert_eq!(kind_of_text(b"BAM\x01\0\0\0\0"), Some(Kind::Bam));
        assert_eq!(kind_of_text(b"@HD\tVN:1.6\n"), Some(Kind::Sam));
        assert_eq!(kind_of_text(b"r1\t4\t*\t0\t0\t*\t*\t0\t0\tACGT\t*\n"), Some(Kind::Sam));
        assert_eq!(kind_of_text(b"@r1\nACGT\n+\nIIII\n"), None);
        assert_eq!(kind_of_text(b">c\nACGT\n"), None);
        assert_eq!(kind_of_text(b"ID   X; SV 1\n"), None);
    }

    #[test]
    fn ref_path_as_htslib() {
        let v = "/a/cache/%2s/%2s/%s:URL=http://refcache.example.org::8000/%s:/b::c:http://x.org/%s:/d";
        assert_eq!(ref_path_dirs(v), ["/a/cache/%2s/%2s/%s", "/b:c", "/d"]);
        let m5 = "0123456789abcdef0123456789abcdef";
        assert_eq!(expand_ref_path("/a/%2s/%2s/%s", m5), PathBuf::from("/a/01/23/456789abcdef0123456789abcdef"));
        assert_eq!(expand_ref_path("/a/%s.fa", m5), PathBuf::from(format!("/a/{m5}.fa")));
        assert_eq!(expand_ref_path("/d", m5), PathBuf::from(format!("/d/{m5}")));
    }

    #[test]
    fn finds_the_header_s_reference() {
        let d = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("target/tmp/align_ur");
        std::fs::create_dir_all(&d).unwrap();
        let fa = d.join("r.fa");
        std::fs::write(&fa, ">a\nACGT\n").unwrap();
        let text = format!("@HD\tVN:1.6\n@SQ\tSN:a\tLN:4\tUR:/no/such.fa\n@SQ\tSN:b\tLN:4\tUR:file://{}\n", fa.display());
        assert_eq!(header_reference(&text), Some(fa));
        assert_eq!(header_reference("@SQ\tSN:a\tLN:4\n"), None);
    }
}
