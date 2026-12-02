use std::time::Instant;
fn main() {
    let m: usize = std::env::args().nth(1).map_or(185_000, |s| s.parse().unwrap());
    let bits = 38u32;
    let reps = (20_000_000 / m).max(1);
    let mut seed = 1u64;
    let mut rnd = || { seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); seed >> 26 };
    let data: Vec<Vec<u64>> = (0..reps).map(|_| (0..m).map(|_| rnd() & ((1u64 << bits) - 1)).collect()).collect();
    let mut tmp = vec![0u64; m];
    let t = Instant::now();
    for mut d in data.into_iter() { mmkt::radix::msd_sort(&mut d, &mut tmp, bits); std::hint::black_box(&d); }
    println!("msd_sort n={m}: {:.2} ns/key", t.elapsed().as_secs_f64() / (reps * m) as f64 * 1e9);
}
