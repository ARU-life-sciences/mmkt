//! `mmkt hist --peaks` prints the library's peaks and depth of one copy.

use std::path::PathBuf;
use std::process::Command;

use mmkt::Histogram;

fn dir(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("mmkt-peaks-{}-{name}", std::process::id()));
    std::fs::create_dir_all(&d).unwrap();
    d
}

fn mmkt(args: &[&str]) -> (bool, String, String) {
    let o = Command::new(env!("CARGO_BIN_EXE_mmkt")).args(args).output().unwrap();
    (o.status.success(), String::from_utf8(o.stdout).unwrap(), String::from_utf8(o.stderr).unwrap())
}

#[test]
fn hist_peaks_cli() {
    let d = dir("cli");
    let mut seed = 7u64;
    let mut rnd = |n: u64| {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (seed >> 33) % n
    };
    // 150 bp reads from two 100 kb haplotypes differing at one base in 60,
    // about 15 deep each
    let hap1: Vec<u8> = (0..100_000).map(|_| b"ACGT"[rnd(4) as usize]).collect();
    let mut hap2 = hap1.clone();
    for i in (0..hap2.len()).step_by(60) {
        hap2[i] = if hap2[i] == b'A' { b'C' } else { b'A' };
    }
    let mut fa = Vec::new();
    for hap in [&hap1, &hap2] {
        for i in 0..12_000 {
            let at = rnd(100_000 - 150) as usize;
            fa.extend_from_slice(format!(">r{i}\n").as_bytes());
            fa.extend_from_slice(&hap[at..at + 150]);
            fa.push(b'\n');
        }
    }
    std::fs::write(d.join("r.fa"), fa).unwrap();
    let r = d.join("r").display().to_string();
    let (ok, _, err) = mmkt(&["count", "-k", "21", "-T", "2", "-o", &r, &d.join("r.fa").display().to_string()]);
    assert!(ok, "{err}");

    let (ok, out, err) = mmkt(&["hist", "--peaks", &r]);
    assert!(ok, "{err}");
    let cd = Histogram::open(&r).unwrap().copy_depth().unwrap();
    let mut want = format!("depth\t{:.2}\n", cd.depth);
    for (p, m) in &cd.peaks {
        want += &format!("peak\t{:.2}\t{:.3}\t{}\n", p.at, p.height, m.unwrap());
    }
    assert_eq!(out, want);
    let lines: Vec<&str> = out.lines().collect();
    assert_eq!(lines.len(), 3, "{out}");
    assert!(lines[1].ends_with("\t1") && lines[2].ends_with("\t2"), "{out}");
    assert!((14.0..17.0).contains(&cd.depth), "{out}");

    // not with the histogram's own options
    let (ok, _, _) = mmkt(&["hist", "--peaks", "-A", &r]);
    assert!(!ok);

    // no peaks: every k-mer once
    let one: String = (0..5000).map(|_| b"ACGT"[rnd(4) as usize] as char).collect();
    std::fs::write(d.join("one.fa"), format!(">one\n{one}\n")).unwrap();
    let o = d.join("one").display().to_string();
    let (ok, _, err) = mmkt(&["count", "-k", "21", "-o", &o, &d.join("one.fa").display().to_string()]);
    assert!(ok, "{err}");
    assert_eq!(mmkt(&["hist", "--peaks", &o]).1, "depth\t-\n");
    std::fs::remove_dir_all(&d).unwrap();
}
