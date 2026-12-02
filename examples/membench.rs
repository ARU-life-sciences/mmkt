use std::time::Instant;
fn main() {
    let n = 47_000_000usize;
    let t = Instant::now();
    let mut a = vec![0u64; n];
    for (i, x) in a.iter_mut().enumerate() { *x = (i as u64).wrapping_mul(0x9E3779B97F4A7C15); }
    let t1 = t.elapsed().as_secs_f64();
    let mut b = vec![0u64; n];
    let t = Instant::now(); b.copy_from_slice(&a); let t2 = t.elapsed().as_secs_f64();
    let t = Instant::now(); b.copy_from_slice(&a); let t3 = t.elapsed().as_secs_f64();
    // in-cache scatter: 1.5 MB array, 256 destinations, repeated
    let m = 185_000usize;
    let src: Vec<u64> = a[..m].to_vec();
    let mut dst = vec![0u64; m];
    let t = Instant::now();
    let reps = 50;
    for _ in 0..reps {
        let mut cnt = [0usize; 257];
        for &x in &src { cnt[(x >> 56) as usize + 1] += 1; }
        for i in 1..257 { cnt[i] += cnt[i - 1]; }
        for &x in &src { let p = &mut cnt[(x >> 56) as usize]; dst[*p] = x; *p += 1; }
    }
    let t4 = t.elapsed().as_secs_f64() / (reps * m) as f64 * 1e9;
    println!("first touch+fill 376MB {t1:.3}s; memcpy cold-dst {t2:.3}s; memcpy warm {t3:.3}s ({:.1} GB/s); 256-way scatter of 1.5MB: {t4:.2} ns/key", 376e6 / t3 / 1e9);
    std::hint::black_box((&b, &dst));
}
