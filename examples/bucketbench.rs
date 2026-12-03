//! Times the steps of sorting one counting bucket (as `sort_count_bucket`
//! does: one split into groups of about a thousand, then a leaf sort of
//! each), on random keys: `cargo run --release --example bucketbench [N] [BITS]`.
use mmkt::radix::{leaf_sort, split_into, LEAF_MAX};
use std::time::Instant;

fn main() {
    let n: usize = std::env::args().nth(1).map_or(147_000, |s| s.parse().unwrap());
    let bits: u32 = std::env::args().nth(2).map_or(50, |s| s.parse().unwrap());
    let reps = (60_000_000 / n).max(1);
    let mut seed = 1u64;
    let mut rnd = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        seed >> 11
    };
    let data: Vec<Vec<u64>> = (0..reps).map(|_| (0..n).map(|_| rnd() & ((1u64 << bits) - 1)).collect()).collect();
    let mut tmp = vec![0u64; n];
    let lg = 64 - (n as u64).leading_zeros();
    let d = lg.saturating_sub(10).clamp(1, 12).min(bits);
    let (mut ts, mut tl) = (0f64, 0f64);
    let mut check = 0u64;
    for mut ks in data {
        let t = Instant::now();
        let bounds = split_into(&ks, &mut tmp, bits, d);
        ts += t.elapsed().as_secs_f64();
        let t = Instant::now();
        for g in 0..bounds.len() - 1 {
            let (a, b) = (bounds[g], bounds[g + 1]);
            assert!(b - a <= LEAF_MAX);
            leaf_sort(&tmp[a..b], &mut ks[a..b], bits - d);
        }
        tl += t.elapsed().as_secs_f64();
        check ^= ks[n / 2];
    }
    let per = |t: f64| t / (reps * n) as f64 * 1e9;
    println!("n={n} bits={bits} d={d}: split {:.2} ns/key, leaf {:.2} ns/key ({check:x})", per(ts), per(tl));
}
