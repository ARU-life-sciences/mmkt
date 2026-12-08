//! Whether two profile sets hold the same counts for every sequence,
//! whatever their parts and however each profile is encoded (FastK splits
//! some runs of equal counts in two where mmkt writes one):
//!
//!     cargo run --release --example profeq -- A B
//!
//! Prints the sequences, positions and differing encodings; exits 1 if
//! any counts differ.
use rayon::prelude::*;

fn main() -> anyhow::Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let [a, b] = &args[..] else { anyhow::bail!("usage: profeq A B") };
    let (a, b) = (mmkt::Profiles::open(a)?, mmkt::Profiles::open(b)?);
    if a.len() != b.len() || a.k() != b.k() {
        println!("differ: {} and {} sequences, k {} and {}", a.len(), b.len(), a.k(), b.k());
        std::process::exit(1);
    }
    let n = a.len();
    let step = 1024;
    let (pos, recoded, bad) = (0..n.div_ceil(step))
        .into_par_iter()
        .map(|c| -> anyhow::Result<(u64, u64, Option<usize>)> {
            let (mut x, mut y) = (Vec::new(), Vec::new());
            let (mut pos, mut recoded) = (0u64, 0u64);
            for i in c * step..((c + 1) * step).min(n) {
                if a.encoded(i) == b.encoded(i) {
                    pos += a.get(i)?.len() as u64;
                    continue;
                }
                recoded += 1;
                a.get_into(i, &mut x)?;
                b.get_into(i, &mut y)?;
                if x != y {
                    return Ok((pos, recoded, Some(i)));
                }
                pos += x.len() as u64;
            }
            Ok((pos, recoded, None))
        })
        .try_reduce(|| (0, 0, None), |p, q| Ok((p.0 + q.0, p.1 + q.1, p.2.into_iter().chain(q.2).min())))?;
    match bad {
        Some(i) => {
            println!("differ: sequence {} ({n} sequences)", i + 1);
            std::process::exit(1);
        }
        None => println!("same: {n} sequences, {pos} positions, {recoded} encoded differently"),
    }
    Ok(())
}
