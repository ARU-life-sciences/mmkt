//! Times `Sequences::read_files` alone, for benchmarking the reader:
//!
//! ```text
//! cargo build --release --example readtime
//! target/release/examples/readtime THREADS FILE...
//! ```
//!
//! Prints the read time, the record and base counts, and a digest of every
//! record's bytes in order (computed after the timing, on all threads), so
//! two builds can be checked to read the same arena.

use rayon::prelude::*;
use std::time::Instant;

fn mix(mut h: u64) -> u64 {
    h ^= h >> 33;
    h = h.wrapping_mul(0xff51_afd7_ed55_8ccd);
    h ^= h >> 33;
    h = h.wrapping_mul(0xc4ce_b9fe_1a85_ec53);
    h ^ (h >> 33)
}

/// A position-dependent digest of one record's bytes.
fn digest(s: &[u8]) -> u64 {
    let mut h = 0x9e37_79b9_7f4a_7c15u64 ^ s.len() as u64;
    let mut w = s.chunks_exact(8);
    for c in &mut w {
        h = mix(h ^ u64::from_le_bytes(c.try_into().unwrap()));
    }
    for &b in w.remainder() {
        h = mix(h ^ b as u64);
    }
    h
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.len() < 2 {
        eprintln!("usage: readtime THREADS FILE...");
        std::process::exit(2);
    }
    let threads: usize = args[0].parse().expect("THREADS");
    let files = &args[1..];
    let t = Instant::now();
    let seqs = match mmkt::Sequences::read_files(files, threads) {
        Ok(s) => s,
        Err(e) => {
            eprintln!("readtime: {e:#}");
            std::process::exit(1);
        }
    };
    let read = t.elapsed().as_secs_f64();
    let t = Instant::now();
    // READTIME_DIGEST=0 leaves the digest out (for profiles of the read)
    let d = if std::env::var_os("READTIME_DIGEST").is_some_and(|v| v == "0") {
        0
    } else {
        (0..seqs.len())
            .into_par_iter()
            .map(|i| mix(digest(seqs.get(i)) ^ (i as u64).wrapping_mul(0x2545_f491_4f6c_dd1d)))
            .reduce(|| 0, |a, b| a.wrapping_add(b))
    };
    let hash = t.elapsed().as_secs_f64();
    let t = Instant::now();
    let (n, bases) = (seqs.len(), seqs.total_bases());
    drop(seqs);
    let free = t.elapsed().as_secs_f64();
    println!("read {read:.3} s  records {n}  bases {bases}  digest {d:016x}  (digest {hash:.2} s, free {free:.2} s)");
}
