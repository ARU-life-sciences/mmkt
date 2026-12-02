use std::time::Instant;
fn main() {
    let n = 47_000_000usize;
    let mut prof = vec![1u16; n];
    let mut seed = 1u64;
    let pos: Vec<u32> = (0..n).map(|_| { seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); ((seed >> 33) % n as u64) as u32 }).collect();
    let t = Instant::now();
    for (i, &p) in pos.iter().enumerate() { prof[p as usize] = i as u16; }
    let a = t.elapsed().as_secs_f64();
    // bucketed: positions grouped by their top bits first (as if sorted into 4096 windows)
    let mut sorted = pos.clone();
    sorted.sort_unstable_by_key(|&p| p >> 14);
    let t = Instant::now();
    for (i, &p) in sorted.iter().enumerate() { prof[p as usize] = i as u16; }
    let b = t.elapsed().as_secs_f64();
    println!("random u16 writes: {:.1} ns each; grouped by 32 KB windows: {:.1} ns each", a / n as f64 * 1e9, b / n as f64 * 1e9);
    std::hint::black_box(&prof);
}
