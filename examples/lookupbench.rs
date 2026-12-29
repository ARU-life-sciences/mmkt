//! Times looking up many k-mers in a big table, and measures the peak
//! resident memory it takes: `Table::lookup`, `Table::get` one k-mer at a
//! time, or `count_matrix` over the same k-mers as a list.
//!
//! ```text
//! cargo build --release --example lookupbench
//! target/release/examples/lookupbench prep K FASTA N QUERIES   # N k-mers from random places in FASTA
//! target/release/examples/lookupbench run TABLE QUERIES MODE [LIMIT]   # MODE: lookup, get or matrix
//! ```
//!
//! `prep` writes the k-mers (a tenth with the middle base changed, so that
//! some are absent) as 16-byte little-endian codes after an 8-byte k.
//! `run` reads the first LIMIT of them (default all), resets the process's
//! peak RSS (`/proc/self/clear_refs`), looks them up, and prints the time,
//! the peak RSS since the reset, and the counts' sum and order-dependent
//! checksum (the same for `lookup` and `get`; `matrix` counts each
//! distinct k-mer once). Threads: rayon's, so set `RAYON_NUM_THREADS`.
//! `EVICT=1` first drops the table's part files from the page cache, to
//! time a cold run (Linux only).

use mmkt::list::KmerList;
use mmkt::matrix::{count_matrix_each, KmerSet, MatrixOptions};
use mmkt::{Kmer, ReadOptions, Sequences, Table};
use std::io::{Read, Write};
use std::time::Instant;

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
}

/// A value in kB from /proc/self/status.
fn status(key: &str) -> u64 {
    let s = std::fs::read_to_string("/proc/self/status").unwrap();
    s.lines().find(|l| l.starts_with(key)).and_then(|l| l.split_whitespace().nth(1)).and_then(|v| v.parse().ok()).unwrap_or(0)
}

/// The table's part files (`.ROOT.ktab.N` beside `ROOT.ktab`).
fn parts(table: &str) -> Vec<std::path::PathBuf> {
    let p = std::path::Path::new(table);
    let (dir, root) = (p.parent().unwrap(), p.file_name().unwrap().to_str().unwrap().trim_end_matches(".ktab"));
    (1..).map(|i| dir.join(format!(".{root}.ktab.{i}"))).take_while(|f| f.exists()).collect()
}

/// Asks the kernel to drop the table's part files from this node's page
/// cache (`POSIX_FADV_DONTNEED`), for a cold run. (`mincore` cannot check
/// it on a file the process may not write: compare times instead.)
#[cfg(target_os = "linux")]
fn evict(table: &str) {
    use std::os::fd::AsRawFd;
    for f in parts(table) {
        let file = std::fs::File::open(&f).unwrap();
        let r = unsafe { libc::posix_fadvise(file.as_raw_fd(), 0, 0, libc::POSIX_FADV_DONTNEED) };
        assert_eq!(r, 0, "posix_fadvise on {}", f.display());
    }
}

#[cfg(not(target_os = "linux"))]
fn evict(table: &str) {
    panic!("EVICT=1 needs Linux's posix_fadvise; {} not evicted", parts(table).len());
}

fn prep(k: usize, fasta: &str, n: usize, out: &str) {
    let opts = ReadOptions::default();
    let mut total = 0u64;
    Sequences::for_each_batch(&[fasta], &opts, 1 << 28, |s| -> Result<bool, mmkt::Error> {
        total += s.total_bases() as u64;
        Ok(true)
    })
    .unwrap();
    let mut rng = Rng(0x9e37_79b9_7f4a_7c15);
    let mut codes: Vec<u128> = Vec::with_capacity(n);
    Sequences::for_each_batch(&[fasta], &opts, 1 << 28, |s| -> Result<bool, mmkt::Error> {
        for i in 0..s.len() {
            let seq = s.get(i);
            if seq.len() < k {
                continue;
            }
            let want = (n as f64 * seq.len() as f64 / total as f64).round() as usize;
            let (mut got, mut tries) = (0, 0);
            while got < want && tries < 20 * want {
                tries += 1;
                let at = (rng.next() % (seq.len() - k + 1) as u64) as usize;
                let mut w = seq[at..at + k].to_vec();
                if rng.next().is_multiple_of(10) {
                    w[k / 2] = if w[k / 2].eq_ignore_ascii_case(&b'A') { b'C' } else { b'A' };
                }
                if let Ok(x) = Kmer::from_bytes(&w) {
                    codes.push(x.bits());
                    got += 1;
                }
            }
        }
        Ok(true)
    })
    .unwrap();
    let mut f = std::io::BufWriter::new(std::fs::File::create(out).unwrap());
    f.write_all(&(k as u64).to_le_bytes()).unwrap();
    for c in &codes {
        f.write_all(&c.to_le_bytes()).unwrap();
    }
    f.flush().unwrap();
    eprintln!("prep: {} {k}-mers from {total} bases", codes.len());
}

fn run(table: &str, queries: &str, mode: &str, limit: usize) {
    let t = Table::open(table).unwrap();
    let mut b = Vec::new();
    std::fs::File::open(queries).unwrap().read_to_end(&mut b).unwrap();
    let k = u64::from_le_bytes(b[..8].try_into().unwrap()) as usize;
    assert_eq!(k, t.k(), "the queries' k is not the table's");
    let kmers: Vec<Kmer> = b[8..].as_chunks::<16>().0.iter().take(limit).map(|c| Kmer::from_bits(u128::from_le_bytes(*c), k)).collect();
    drop(b);
    let cold = std::env::var_os("EVICT").is_some_and(|v| v == "1");
    if cold {
        evict(table);
    }
    let before = status("VmRSS:");
    std::fs::write("/proc/self/clear_refs", "5").expect("reset the peak RSS");
    let start = Instant::now();
    let (n, found, sum, check) = match mode {
        "lookup" | "get" => {
            let counts: Vec<u16> = if mode == "lookup" { t.lookup(&kmers).unwrap() } else { kmers.iter().map(|&x| t.get(x).unwrap_or(0)).collect() };
            let check = counts.iter().fold(0u64, |h, &c| (h ^ c as u64).wrapping_mul(0x0100_0000_01b3));
            (counts.len(), counts.iter().filter(|&&c| c > 0).count() as u64, counts.iter().map(|&c| c as u64).sum::<u64>(), check)
        }
        "matrix" => {
            let list = KmerList::from_kmers(k, kmers.iter().map(|&x| (x, 1))).unwrap();
            let mut sum = 0u64;
            let st = count_matrix_each(KmerSet::List(&list), std::slice::from_ref(&t), &MatrixOptions::default(), |_, c| sum += c[0] as u64).unwrap();
            (list.len(), st.found[0], sum, 0)
        }
        _ => panic!("MODE: lookup, get or matrix"),
    };
    let secs = start.elapsed().as_secs_f64();
    let gb = |kb: u64| kb as f64 / 1e6;
    println!(
        "{mode}\tk-mers {n}\tfound {found}\tsum {sum}\tchecksum {check:016x}\t{secs:.1} s\t{}\tRSS before {:.2} GB\tpeak {:.2} GB\tfile pages after {:.2} GB",
        if cold { "evicted" } else { "as cached" },
        gb(before),
        gb(status("VmHWM:")),
        gb(status("RssFile:"))
    );
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    match a.first().map(String::as_str) {
        Some("prep") if a.len() == 5 => prep(a[1].parse().expect("K"), &a[2], a[3].parse().expect("N"), &a[4]),
        Some("run") if a.len() == 4 || a.len() == 5 => run(&a[1], &a[2], &a[3], a.get(4).map_or(usize::MAX, |l| l.parse().expect("LIMIT"))),
        _ => {
            eprintln!("usage: lookupbench prep K FASTA N QUERIES | run TABLE QUERIES MODE [LIMIT]");
            std::process::exit(2);
        }
    }
}
